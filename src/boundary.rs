//! Native four-boundary rational surface construction.
//! Compatible rational Coons patches and a bounded N-sided corner fan.
//! No guide, general curved projected loop, or G1/G2 fill is claimed.
use crate::{
    differential::certify_rational_surface_normal,
    nurbs::{Axis, IsoCurve, Surface},
    Error, Point,
};

type HPoint = [f64; 4];

#[derive(Clone, Debug, PartialEq)]
pub struct BoundaryPatch {
    pub surface: Surface,
    /// Conservative native projected-normal bound for the admitted direction.
    pub projected_normal_lower_bound: f64,
}

fn homogeneous(curve: &IsoCurve, scale: f64) -> Result<Vec<HPoint>, Error> {
    if !scale.is_finite() || scale <= 0.0 {
        return Err(Error::InvalidInput);
    }
    curve
        .poles()
        .iter()
        .zip(curve.weights())
        .map(|(p, w)| {
            let weight = w * scale;
            let h = [p[0] * weight, p[1] * weight, p[2] * weight, weight];
            if weight > 0.0 && h.iter().all(|x| x.is_finite()) {
                Ok(h)
            } else {
                Err(Error::InvalidInput)
            }
        })
        .collect()
}

/// The spline coefficients of the normalized linear parameter are the
/// normalized Greville abscissae. Exact in real arithmetic for any
/// admitted clamped polynomial spline basis.
fn greville(axis: &Axis, i: usize) -> f64 {
    let [start, end] = axis.domain();
    axis.knots()[i + 1..=i + axis.degree()]
        .iter()
        .map(|k| (k - start) / (end - start))
        .sum::<f64>()
        / axis.degree() as f64
}

/// The four inputs' orientations are bottom and top in increasing U,
/// left and right in increasing V. Opposite axes must agree exactly.
/// Corner coordinates and scaled homogeneous corners must agree exactly;
/// there is no implicit geometric healing or tolerance widening.
///
/// The homogeneous Coons blend preserves the full four input rational
/// curves under the admitted positive uniform per-curve weight scales.
/// A nonpositive output weight or projected-normal admission failure
/// rejects construction. The sources are not changed.
pub fn coons_patch(
    bottom: &IsoCurve,
    top: &IsoCurve,
    left: &IsoCurve,
    right: &IsoCurve,
    normal_direction: crate::Point,
) -> Result<BoundaryPatch, Error> {
    if bottom.axis() != top.axis() || left.axis() != right.axis() {
        return Err(Error::InvalidInput);
    }
    let nu = bottom.axis().pole_count();
    let nv = left.axis().pole_count();
    let u_last = nu - 1;
    let v_last = nv - 1;
    if bottom.poles()[0] != left.poles()[0]
        || bottom.poles()[u_last] != right.poles()[0]
        || top.poles()[0] != left.poles()[v_last]
        || top.poles()[u_last] != right.poles()[v_last]
    {
        return Err(Error::ConstraintViolation);
    }

    // Each curve has independently normalized weights. A positive
    // homogeneous rescaling changes no curve geometry. Fix the bottom
    // scale and propagate it around the loop; inconsistent cycles fail.
    let b = homogeneous(bottom, 1.0)?;
    let l = homogeneous(left, b[0][3] / left.weights()[0])?;
    let r = homogeneous(right, b[u_last][3] / right.weights()[0])?;
    let t = homogeneous(top, l[v_last][3] / top.weights()[0])?;
    if b[0] != l[0] || b[u_last] != r[0] || t[0] != l[v_last] || t[u_last] != r[v_last] {
        return Err(Error::ConstraintViolation);
    }

    coons_h(
        bottom.axis(),
        left.axis(),
        [&b, &t, &l, &r],
        normal_direction,
    )
}

fn coons_h(
    u_axis: &Axis,
    v_axis: &Axis,
    [b, t, l, r]: [&[HPoint]; 4],
    normal_direction: Point,
) -> Result<BoundaryPatch, Error> {
    let nu = u_axis.pole_count();
    let nv = v_axis.pole_count();
    let u_last = nu - 1;
    let v_last = nv - 1;
    if b.len() != nu
        || t.len() != nu
        || l.len() != nv
        || r.len() != nv
        || b[0] != l[0]
        || b[u_last] != r[0]
        || t[0] != l[v_last]
        || t[u_last] != r[v_last]
    {
        return Err(Error::ConstraintViolation);
    }
    let corners = [b[0], b[u_last], t[0], t[u_last]];
    let mut poles = Vec::with_capacity(nu * nv);
    let mut weights = Vec::with_capacity(nu * nv);
    for j in 0..nv {
        let v = greville(v_axis, j);
        for i in 0..nu {
            let u = greville(u_axis, i);
            // Explicit boundary copying avoids spurious arithmetic
            // cancellation at edges, including the four shared corners.
            let h = if j == 0 {
                b[i]
            } else if j == v_last {
                t[i]
            } else if i == 0 {
                l[j]
            } else if i == u_last {
                r[j]
            } else {
                let q = [(1.0 - u) * (1.0 - v), u * (1.0 - v), (1.0 - u) * v, u * v];
                std::array::from_fn(|k| {
                    (1.0 - v) * b[i][k] + v * t[i][k] + (1.0 - u) * l[j][k] + u * r[j][k]
                        - corners.iter().zip(q).map(|(c, f)| c[k] * f).sum::<f64>()
                })
            };
            let w = h[3];
            if !h.iter().all(|x| x.is_finite()) || w <= 0.0 {
                return Err(Error::ConstraintViolation);
            }
            let p = std::array::from_fn(|k| h[k] / w);
            if !p.iter().all(|x: &f64| x.is_finite()) {
                return Err(Error::InvalidInput);
            }
            poles.push(p);
            weights.push(w);
        }
    }

    let surface = Surface::new(u_axis.clone(), v_axis.clone(), poles, weights)?;
    let regularity = certify_rational_surface_normal(&surface, normal_direction)?;
    Ok(BoundaryPatch {
        surface,
        projected_normal_lower_bound: regularity.lower_bound,
    })
}

/// One regular patch per input corner, ordered as the input loop.
/// Patch i's bottom edge is the first half of boundary i; its left
/// edge is the reversed second half of boundary i-1. The right edge
/// and the next patch's top edge share a straight geometric spoke.
/// This is a G0 multi-patch fill, not a G1/G2 or arbitrary N-sided solver.
#[derive(Clone, Debug, PartialEq)]
pub struct NSidedFill {
    pub patches: Vec<BoundaryPatch>,
    pub center_mm: Point,
    /// Split values in each original boundary's native parameters.
    pub split_parameters: Vec<f64>,
}

const MAX_FILL_EDGES: usize = 32;
const PROJECTED_EDGE_TOL_MM: f64 = 1e-8;

fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] - b[i])
}
fn projected(a: Point, n: Point) -> Point {
    let d = dot(a, n);
    std::array::from_fn(|i| a[i] - d * n[i])
}

/// Use the existing exact rational surface refinement on a two-row
/// constant strip, then take the original first control row. No mesh
/// or fitted intermediate curve. Reverse the second half natively.
fn split_edge(edge: &IsoCurve, t: f64) -> Result<(IsoCurve, IsoCurve), Error> {
    use crate::refine::{split_surface, Direction};
    let a = Axis::new(1, vec![0., 0., 1., 1.])?;
    let strip = Surface::new(
        edge.axis().clone(),
        a,
        edge.poles().iter().chain(edge.poles()).copied().collect(),
        edge.weights()
            .iter()
            .chain(edge.weights())
            .copied()
            .collect(),
    )?;
    let (first, second) = split_surface(&strip, Direction::U, t)?;
    let row = |s: &Surface, reverse: bool| {
        let axis = s.axes().0;
        let n = axis.pole_count();
        let mut poles = s.poles()[..n].to_vec();
        let mut weights = s.weights()[..n].to_vec();
        let axis = if reverse {
            let [lo, hi] = axis.domain();
            poles.reverse();
            weights.reverse();
            Axis::new(
                axis.degree(),
                axis.knots().iter().rev().map(|x| lo + (hi - x)).collect(),
            )?
        } else {
            axis.clone()
        };
        IsoCurve::new(axis, poles, weights)
    };
    Ok((row(&first, false)?, row(&second, true)?))
}

/// Scale the first homogeneous weight to exactly one; original rational
/// geometry is unchanged in real arithmetic.
fn start_unit(edge: &IsoCurve) -> Result<Vec<HPoint>, Error> {
    let first = edge.weights()[0];
    edge.poles()
        .iter()
        .zip(edge.weights())
        .map(|(p, w)| {
            let w = w / first;
            let h = [p[0] * w, p[1] * w, p[2] * w, w];
            if w > 0. && h.iter().all(|x| x.is_finite()) {
                Ok(h)
            } else {
                Err(Error::InvalidInput)
            }
        })
        .collect()
}

/// Linear homogeneous spoke represented in the native spline basis;
/// Euclidean geometry is a straight segment for positive weights.
fn spoke(axis: &Axis, a: HPoint, b: HPoint) -> Vec<HPoint> {
    (0..axis.pole_count())
        .map(|i| {
            if i == 0 {
                a
            } else if i + 1 == axis.pole_count() {
                b
            } else {
                let t = greville(axis, i);
                std::array::from_fn(|k| (1. - t) * a[k] + t * b[k])
            }
        })
        .collect()
}

/// Construct a bounded 3–32-sided loop of regular native rational
/// patches. Inputs are oriented cyclically and exactly closed. The
/// projected corner polygon must be strictly convex in the supplied
/// normal direction; each projected edge control net stays monotone
/// along its chord and either on that chord or in a proved outward
/// convex angular sector. Edges may be rational and curved in 3D. Equal endpoint weights are required
/// per edge, so adjoining spoke parameterizations agree in real arithmetic.
/// Reject unsupported loops rather than quietly refit the boundaries.
pub fn fill_n_sided(edges: &[IsoCurve], normal_direction: Point) -> Result<NSidedFill, Error> {
    fill_n_sided_impl(edges, normal_direction, false)
}

/// Explicit selected-neighbor fan profile for proved convex outward
/// projected curves. The original strict straight-projection native
/// `fill_n_sided` admission remains unchanged.
pub fn fill_curved_projected_n_sided(
    edges: &[IsoCurve],
    normal_direction: Point,
) -> Result<NSidedFill, Error> {
    fill_n_sided_impl(edges, normal_direction, true)
}
fn fill_n_sided_impl(
    edges: &[IsoCurve],
    normal_direction: Point,
    allow_outward_curves: bool,
) -> Result<NSidedFill, Error> {
    let count = edges.len();
    let len = crate::norm(normal_direction);
    if !(3..=MAX_FILL_EDGES).contains(&count) || !len.is_finite() || len <= 0. {
        return Err(Error::InvalidInput);
    }
    let n = normal_direction.map(|x| x / len);
    let vertices: Vec<_> = edges.iter().map(|e| e.poles()[0]).collect();
    let center_mm =
        std::array::from_fn(|k| vertices.iter().map(|p| p[k] / count as f64).sum::<f64>());
    if !center_mm.iter().all(|x| x.is_finite()) {
        return Err(Error::InvalidInput);
    }
    for i in 0..count {
        let e = &edges[i];
        let a = vertices[i];
        let b = vertices[(i + 1) % count];
        if e.poles().last() != Some(&b) || e.weights().first() != e.weights().last() {
            return Err(Error::ConstraintViolation);
        }
        let chord = projected(sub(b, a), n);
        let chord_len = crate::norm(chord);
        if !chord_len.is_finite() || chord_len <= PROJECTED_EDGE_TOL_MM {
            return Err(Error::ConstraintViolation);
        }
        let d = chord.map(|x| x / chord_len);
        // Every nonincident corner lies strictly inside the directed side.
        for (j, v) in vertices.iter().enumerate() {
            if j == i || j == (i + 1) % count {
                continue;
            }
            let side = dot(crate::cross(d, sub(*v, a)), n);
            if !side.is_finite() || side <= PROJECTED_EDGE_TOL_MM {
                return Err(Error::ConstraintViolation);
            }
        }
        let radial_a = projected(sub(a, center_mm), n);
        let radial_b = projected(sub(b, center_mm), n);
        let ra = crate::norm(radial_a);
        let rb = crate::norm(radial_b);
        if ra <= PROJECTED_EDGE_TOL_MM || rb <= PROJECTED_EDGE_TOL_MM {
            return Err(Error::ConstraintViolation);
        }
        let ra = radial_a.map(|x| x / ra);
        let rb = radial_b.map(|x| x / rb);
        let curved = e
            .poles()
            .iter()
            .any(|p| dot(crate::cross(d, sub(*p, a)), n).abs() > PROJECTED_EDGE_TOL_MM);
        if curved && !allow_outward_curves {
            return Err(Error::ConstraintViolation);
        }
        let mut last = 0.;
        for p in e.poles() {
            let q = sub(*p, a);
            let along = dot(q, d);
            let side = dot(crate::cross(d, q), n);
            if !along.is_finite()
                || !side.is_finite()
                || side > PROJECTED_EDGE_TOL_MM
                || along + PROJECTED_EDGE_TOL_MM < last
                || along < -PROJECTED_EDGE_TOL_MM
                || along > chord_len + PROJECTED_EDGE_TOL_MM
            {
                return Err(Error::ConstraintViolation);
            }
            // A genuinely curved projected convex edge may bow only
            // outward, with its entire positive-weight control hull
            // confined to the angular sector of its two endpoints
            // around the interior center. Its neighbors occupy distinct
            // sectors; no sampled or crossing outer boundary is accepted.
            if curved && *p != a && *p != b {
                let q = projected(sub(*p, center_mm), n);
                if dot(crate::cross(ra, q), n) <= PROJECTED_EDGE_TOL_MM
                    || dot(crate::cross(q, rb), n) <= PROJECTED_EDGE_TOL_MM
                {
                    return Err(Error::ConstraintViolation);
                }
            }
            last = along;
        }
    }
    let center = [center_mm[0], center_mm[1], center_mm[2], 1.];
    let mut halves = Vec::with_capacity(count);
    let mut split_parameters = Vec::with_capacity(count);
    for e in edges {
        let [lo, hi] = e.axis().domain();
        let t = lo + (hi - lo) * 0.5;
        halves.push(split_edge(e, t)?);
        split_parameters.push(t);
    }
    let mut patches = Vec::with_capacity(count);
    for i in 0..count {
        let b = &halves[i].0;
        let l = &halves[(i + count - 1) % count].1;
        let bh = start_unit(b)?;
        let lh = start_unit(l)?;
        let t = spoke(b.axis(), *lh.last().ok_or(Error::InvalidInput)?, center);
        let r = spoke(l.axis(), *bh.last().ok_or(Error::InvalidInput)?, center);
        patches.push(coons_h(b.axis(), l.axis(), [&bh, &t, &lh, &r], n)?);
    }
    Ok(NSidedFill {
        patches,
        center_mm,
        split_parameters,
    })
}

mod layout;
pub use layout::{
    close_boundary_loop, coons_aligned_boundary_loop, HoleClosure, QuadLayout, QuadLayoutKind,
    QuadRegion,
};

mod bridge;
pub use bridge::{
    bridge_g1, bridge_g2, bridge_two_curves, bridge_two_curves_for_trim,
    bridge_two_curves_for_trim_denominators, G1Bridge, G2Bridge,
};

mod smooth;
pub use smooth::{smooth_corner_fan, SmoothFan};

mod matching;
pub use matching::{match_boundary_neighbors, EdgeMatch, EdgeMatchReport, MatchedBoundary};

mod planar;
pub use planar::{
    fill_planar_boundary_curves, fill_planar_closed_curve, PlanarClosure, PlanarTrimKind,
    PlaneFrame,
};

mod spatial;
pub use spatial::{
    fill_spatial_boundary_curves, fill_spatial_closed_curve, SpatialBoundaryPatch, SpatialClosure,
    SpatialFillError,
};

mod guides;
pub use guides::{
    fit_surface_guides, BoundaryFlow, GuideFit, GuideFitError, GuideOptions, GuideQuality,
    GuideReport, GuideTolerances, SurfaceGuide,
};

mod trim_matching;
pub(crate) use trim_matching::enclosed;
pub use trim_matching::{
    certify_corresponded_continuity, match_certified_corresponded_trims, CorrespondedTrimMatch,
    TrimCorrespondence,
};
pub use trim_matching::{
    certify_corresponded_side, match_certified_corresponded_sides, CertifiedSideReport,
    CertifiedSidesBoundary, CorrespondedSegment, CorrespondedSideError, CorrespondedSideMatch,
};
pub use trim_matching::{
    certify_neighbor_side, match_certified_neighbor_sides, CertifiedNeighborSides, JunctionMeasure,
    NeighborSegment, NeighborSideError, NeighborSideMatch, NeighborSideReport,
};
pub use trim_matching::{
    certify_segmented_continuity, certify_trim_side, match_segmented_neighbors, CertifiedTrimSide,
    SegmentContinuityBound, SegmentMatchReport, SegmentParameterMap, SegmentedMatchError,
    SegmentedMatchedBoundary, SegmentedSideIssue, SegmentedSideReport, SegmentedTrimMatch,
    TrimSideSegment,
};
pub use trim_matching::{
    certify_trimmed_continuity, match_certified_trimmed_neighbors, CertifiedTrimError,
    CertifiedTrimmedBoundary,
};
pub use trim_matching::{
    match_certified_knotted_sides, measure_corner_conflict, CertifiedKnottedSides, CornerConflict,
    EliminatedKnots, InteriorLine, KnottedSideError, NETWORK_POLES,
};
pub use trim_matching::{
    match_certified_mixed_axis_sides, CertifiedMixedAxisSides, CornerCause, CornerMeasure,
    CornerReport, MixedAxisError,
};
pub use trim_matching::{
    match_mixed_neighbors, match_ruled_bridge_neighbors, match_trimmed_neighbors,
    trim_edge_jet_strip, trim_edge_strip, TrimEdgeMatch, TrimMatchError, TrimMatchReport,
    TrimMatchedBoundary, TrimStripIssue,
};

mod concave_spatial;
pub use concave_spatial::{
    fill_concave_spatial_boundary_curves, fill_concave_spatial_closed_curve, ConcaveSpatialClosure,
    ConcaveSpatialFillError, ConcaveSpatialRegion, SpatialDiagonalReport, SpatialRegionEdge,
};
pub use guides::{
    fit_chart_surface_guides, fit_projected_surface_guides, ChartGuide, ChartGuidePlacement,
    ProjectedChart, ProjectedGuideFit, ProjectedGuideReport, ProjectedGuideSpanReport,
};

mod fan_matching;
pub use fan_matching::{
    match_corner_fan_neighbors, FanEdgeContinuityReport, FanEdgeMatch, FanMatchError,
    FanSpokeReport, MatchedCornerFan,
};

mod bridge_regularity;
pub use bridge_regularity::{certify_boundary_degenerate_bridge, BridgeRegularityCertificate};

mod vertical_hermite;
pub use vertical_hermite::{bridge_opposite_vertical_neighbors, DirectHermiteBridge};

mod infer_map;
pub use infer_map::{
    infer_edge_match_map, EdgeMapEndpointEvidence, EdgeMapInferenceError, InferredEdgeMap,
};

mod concave_g2;
mod concave_smooth;
pub use concave_smooth::{
    fill_g2_concave_spatial_boundary_curves, fill_g2_concave_spatial_closed_curve,
    fill_smooth_concave_spatial_boundary_curves, fill_smooth_concave_spatial_closed_curve,
    ConcaveDiagonalG1Report, ConcaveSmoothError, SmoothedConcaveSpatialClosure,
};

mod corner_diagnostics;

mod fan_trim_matching;
pub use fan_trim_matching::{
    match_certified_corresponded_fan_trims, match_corner_fan_mixed_neighbors,
    CertifiedCorrespondedFan, CertifiedCorrespondedFanError, CertifiedFanTrimEdgeReport,
    CorrespondedFanTrimEdgeMatch, FanTrimEdgeContinuityReport, FanTrimEdgeMatch, FanTrimMatchError,
    MatchedMixedCornerFan,
};

mod closed_trim_ring;
pub use closed_trim_ring::{
    fill_closed_trim_ring_g2, ClosedTrimArc, ClosedTrimRingError, ClosedTrimRingReport,
    MatchedClosedTrimRing,
};

pub use guides::{
    fit_network_chart_guides, fit_network_chart_guides_with_shape, fit_network_guides,
    NetworkChartGuide, NetworkChartGuideFit, NetworkChartGuideReport, NetworkFlowReport,
    NetworkGuideFit, NetworkGuideFitError, NetworkGuideReport, NetworkGuideSeamReport,
    NetworkShapeControls, NetworkShapeReport, NetworkSurfaceGuide,
};

pub use layout::{
    rank_quad_layouts, QuadAlternativeError, QuadAlternativeOptions, QuadDiagonalLink,
    QuadEdgeSegment, QuadSourceLink, QuadSpokeLink, RankedQuadAlternatives,
    VerifiedQuadAlternative,
};

mod spatial_holes;
pub use spatial_holes::{
    fill_spatial_holes, SpatialHoleArcReport, SpatialHoleProjection, SpatialHolesClosure,
    SpatialHolesError,
};

mod fan_spaces;

pub use guides::{
    fit_adaptive_network_chart_guides, NetworkAdaptiveQualityError, NetworkAdaptiveQualityFit,
    NetworkQualityAttempt, NetworkQualityBudget, NetworkQualityMetrics, NetworkQualityOutcome,
};

pub use guides::{
    fit_mixed_routed_network_guides, fit_mixed_routed_network_guides_with_shape,
    fit_multiple_routed_network_guides, fit_routed_closed_network_guide, fit_routed_network_guide,
    ClosedRoutedNetworkGuideCrossing, ClosedRoutedNetworkGuideFit, ClosedRoutedNetworkGuideSegment,
    MultiRoutedNetworkGuideFit, RoutedNetworkGuideCrossing, RoutedNetworkGuideFit,
    RoutedNetworkGuideSegment, RoutedOriginalNetworkGuide, RoutedOriginalNetworkGuideReport,
};
