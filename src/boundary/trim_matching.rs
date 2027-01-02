//! Exact trimmed-edge continuity over a bounded rational Bezier pullback.
//!
//! A trim pcurve C(t) and caller-chosen transverse UV offset d define the
//! strip F(t,s) = S(C(t) + s*d), on 0 <= s <= 1. Each strip piece must
//! fit a single native source knot rectangle. Multi-cell assembly admits
//! monotone native knot-line crossings parallel to the strip coordinates.
//! The homogeneous bivariate Bernstein composition below is algebraic; no
//! sampled fit, polyline substitution or approximate boundary is used.
use super::{matching::match_boundary_neighbors_impl, BoundaryPatch, EdgeMatch, EdgeMatchReport};
use crate::{
    differential::{certify_composed_trim_normal, compare_ordered, NormalAlignment},
    network::{Edge, NetworkError},
    nurbs::{Axis, Surface},
    refine::restrict_surface,
    spline_network::TransverseMap,
    trim::{FreeTrimRegion, UvCurve},
    Error, Point,
};

#[path = "certified_trim.rs"]
mod certified_trim;
pub use certified_trim::{
    certify_trimmed_continuity, match_certified_trimmed_neighbors, CertifiedTrimError,
    CertifiedTrimmedBoundary,
};
#[path = "corresponded_side.rs"]
mod corresponded_side;
pub use corresponded_side::{
    certify_corresponded_side, match_certified_corresponded_sides, CertifiedSideReport,
    CertifiedSidesBoundary, CorrespondedSegment, CorrespondedSideError, CorrespondedSideMatch,
};
#[path = "corresponded_trim.rs"]
mod corresponded_trim;
pub use corresponded_trim::{
    certify_corresponded_continuity, match_certified_corresponded_trims, CorrespondedTrimMatch,
    TrimCorrespondence,
};
#[path = "neighbor_side.rs"]
mod neighbor_side;
pub use neighbor_side::{
    certify_neighbor_side, match_certified_knotted_sides, match_certified_mixed_axis_sides,
    match_certified_neighbor_sides, measure_corner_conflict, CertifiedKnottedSides,
    CertifiedMixedAxisSides, CertifiedNeighborSides, CornerCause, CornerConflict, CornerMeasure,
    CornerReport, EliminatedKnots, InteriorLine, JunctionMeasure, KnottedSideError, MixedAxisError,
    NeighborSegment, NeighborSideError, NeighborSideMatch, NeighborSideReport, NETWORK_POLES,
};
#[path = "segmented_trim.rs"]
mod segmented_trim;
pub(crate) use segmented_trim::enclosed;
pub use segmented_trim::{
    certify_segmented_continuity, certify_trim_side, match_segmented_neighbors, CertifiedTrimSide,
    SegmentContinuityBound, SegmentMatchReport, SegmentParameterMap, SegmentedMatchError,
    SegmentedMatchedBoundary, SegmentedSideIssue, SegmentedSideReport, SegmentedTrimMatch,
    TrimSideSegment,
};
#[path = "trim_jet_extension.rs"]
mod trim_jet_extension;
#[path = "trim_multicell.rs"]
mod trim_multicell;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TrimStripIssue {
    InvalidArcOrInterval,
    DegenerateTransverse,
    OutsideSingleKnotCell,
    DegreeLimit,
    TransverseSide,
    KnotContinuity { required: usize, available: usize },
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum TrimMatchError {
    Unsupported(TrimStripIssue),
    Geometry(Error),
    Network(NetworkError),
    /// Preflight distance only. Angular and curvature tests were not run.
    BoundaryGap {
        ring: usize,
        arc: usize,
        gap_mm: f64,
    },
    /// Two immutable source tangent planes at one coincident corner
    /// differ by more than twice the requested hard angular tolerance.
    /// A regular single patch cannot meet both. The half-angle is a
    /// lower bound on the worst possible endpoint residual, not a
    /// measured residual of a constructed surface.
    CornerConflict {
        first: Edge,
        second: Edge,
        source_normal_angle_deg: f64,
        unavoidable_angle_deg: f64,
    },
    CornerCurvatureConflict {
        first: Edge,
        second: Edge,
        source_shape_operator_gap: f64,
        unavoidable_shape_operator_gap: f64,
    },
    Residual {
        ring: usize,
        arc: usize,
        gap_mm: f64,
        normal_angle_deg: Option<f64>,
        shape_operator_gap: Option<f64>,
    },
}
impl From<Error> for TrimMatchError {
    fn from(value: Error) -> Self {
        Self::Geometry(value)
    }
}
impl From<NetworkError> for TrimMatchError {
    fn from(value: NetworkError) -> Self {
        Self::Network(value)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct TrimEdgeMatch<'a> {
    pub candidate_edge: Edge,
    pub neighbor: &'a FreeTrimRegion,
    pub ring: usize,
    pub arc: usize,
    pub span: [f64; 2],
    pub reverse: bool,
    pub order: usize,
    /// Native UV vector from the trim towards the retained neighboring face.
    /// The auxiliary strip is an exact local support representation, not a
    /// newly trimmed face. The caller selects the inward orientation.
    pub uv_offset: [f64; 2],
    pub widths: [f64; 2],
    pub map: TransverseMap,
    pub shear: [f64; 2],
}
impl<'a> TrimEdgeMatch<'a> {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        candidate_edge: Edge,
        neighbor: &'a FreeTrimRegion,
        ring: usize,
        arc: usize,
        span: [f64; 2],
        reverse: bool,
        order: usize,
        uv_offset: [f64; 2],
    ) -> Self {
        Self {
            candidate_edge,
            neighbor,
            ring,
            arc,
            span,
            reverse,
            order,
            uv_offset,
            widths: [1.; 2],
            map: TransverseMap {
                scale: 1.,
                acceleration: 0.,
                jerk: 0.,
            },
            shear: [0.; 2],
        }
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct TrimMatchReport {
    pub candidate_edge: Edge,
    pub ring: usize,
    pub arc: usize,
    pub neighbor_span: [f64; 2],
    pub reverse: bool,
    pub requested_order: usize,
    pub max_gap_mm: f64,
    pub max_normal_angle_deg: Option<f64>,
    pub max_shape_operator_gap: Option<f64>,
    pub stations: usize,
    /// True for an auxiliary boundary-jet extension, not an original
    /// support-equivalent off-trim collar.
    pub used_auxiliary_jet_strip: bool,
}
#[derive(Clone, Debug, PartialEq)]
pub struct TrimMatchedBoundary {
    pub patch: BoundaryPatch,
    pub native_edges: Vec<EdgeMatchReport>,
    pub edges: Vec<TrimMatchReport>,
    pub max_protected_edge_gap_mm: f64,
    pub bridge_regularity: Option<super::BridgeRegularityCertificate>,
}

/// Exact rational trim-arc strip. Output U is the selected original arc's
/// native parameter interval and V is [0,1], with V=0 on the trim. The
/// trim may be non-isoparametric, polynomial or rational, and curved in
/// UV. Monotone crossings of native knot lines are admitted when the
/// transverse offset does not cross those lines. Unresolved or transverse
/// knot crossings and compositions beyond native degree 12 are refused.
/// A regular map is guaranteed by a signed derivative cone on each arc.
pub fn trim_edge_strip(
    neighbor: &FreeTrimRegion,
    ring: usize,
    arc: usize,
    span: [f64; 2],
    uv_offset: [f64; 2],
) -> Result<Surface, TrimMatchError> {
    Ok(prepare_strip(neighbor, ring, arc, span, uv_offset)?.0)
}

/// Auxiliary exact boundary-jet strip, not a source-equivalent off-trim
/// collar. The declared order (1 or 2) is the maximum source jet order
/// retained at V=0. Monotone crossings of both native knot directions
/// and slanted knot preimages can be admitted when exact homogeneous
/// knot reconstruction proves the assembled strip's requested order.
/// Inward side selection is enforced by the matching operation, not
/// by this standalone auxiliary geometry constructor.
pub fn trim_edge_jet_strip(
    neighbor: &FreeTrimRegion,
    ring: usize,
    arc: usize,
    span: [f64; 2],
    uv_offset: [f64; 2],
    order: usize,
) -> Result<Surface, TrimMatchError> {
    Ok(trim_jet_extension::prepare(neighbor, ring, arc, span, uv_offset, order)?.0)
}

// Keep the exact source knot cell for independent one-sided native jets,
// including trim arcs ending at an internal derivative discontinuity.
fn prepare_strip(
    neighbor: &FreeTrimRegion,
    ring: usize,
    arc: usize,
    span: [f64; 2],
    uv_offset: [f64; 2],
) -> Result<(Surface, Surface), TrimMatchError> {
    use TrimStripIssue::*;
    let original = neighbor
        .loops()
        .get(ring)
        .and_then(|r| r.get(arc))
        .ok_or(TrimMatchError::Unsupported(InvalidArcOrInterval))?;
    if !uv_offset.iter().all(|x| x.is_finite()) {
        return Err(TrimMatchError::Unsupported(InvalidArcOrInterval));
    }
    let curve = restrict_arc(original, span)?;
    prepare_strip_curve(neighbor.surface(), &curve, uv_offset)
}

/// Exact restriction of one original arc to a closed native interval.
fn restrict_arc(original: &UvCurve, span: [f64; 2]) -> Result<UvCurve, TrimMatchError> {
    let [lo, hi] = original.axis().domain();
    if !(lo <= span[0] && span[0] < span[1] && span[1] <= hi) {
        return Err(TrimMatchError::Unsupported(
            TrimStripIssue::InvalidArcOrInterval,
        ));
    }
    let mut curve = original.clone();
    if span[0] > lo {
        curve = curve.split_bezier(span[0])?.1;
    }
    if span[1] < hi {
        curve = curve.split_bezier(span[1])?.0;
    }
    Ok(curve)
}

fn prepare_strip_curve(
    source: &Surface,
    curve: &UvCurve,
    uv_offset: [f64; 2],
) -> Result<(Surface, Surface), TrimMatchError> {
    let axes = [source.axes().0, source.axes().1];
    // The whole strip control hull must fit independently in one span
    // per source axis. Deterministically choose the first containing span.
    let mut bounds = [[0.; 2]; 2];
    for k in 0..2 {
        let mut min = f64::INFINITY;
        let mut max = f64::NEG_INFINITY;
        for p in curve.poles() {
            min = min.min(p[k]).min(p[k] + uv_offset[k]);
            max = max.max(p[k]).max(p[k] + uv_offset[k]);
        }
        let Some(w) = axes[k]
            .knots()
            .windows(2)
            .find(|w| w[0] < w[1] && w[0] <= min && max <= w[1])
        else {
            return trim_multicell::prepare_multicell(source, curve, uv_offset);
        };
        bounds[k] = [w[0], w[1]];
    }
    compose_cell(source, curve, bounds, uv_offset)
}

// Shared exact single-cell composition. Multi-cell admission independently
// certifies each restricted arc's control hull before calling this helper.
fn compose_cell(
    source: &Surface,
    curve: &UvCurve,
    bounds: [[f64; 2]; 2],
    uv_offset: [f64; 2],
) -> Result<(Surface, Surface), TrimMatchError> {
    use TrimStripIssue::*;
    let axes = [source.axes().0, source.axes().1];
    let span = curve.axis().domain();
    let range = bounds.map(|b| b[1] - b[0]);
    let normalized: Vec<[f64; 2]> = curve
        .poles()
        .iter()
        .map(|p| std::array::from_fn(|k| (p[k] - bounds[k][0]) / range[k]))
        .collect();
    let offset: [f64; 2] = std::array::from_fn(|k| uv_offset[k] / range[k]);
    if offset[0].hypot(offset[1]) <= 1e-12 {
        return Err(TrimMatchError::Unsupported(DegenerateTransverse));
    }
    let mut sign = 0.;
    for edge in normalized.windows(2) {
        let d = [edge[1][0] - edge[0][0], edge[1][1] - edge[0][1]];
        let cross = d[0] * offset[1] - d[1] * offset[0];
        if !cross.is_finite()
            || cross.abs() <= 1e-10 * d[0].hypot(d[1]) * offset[0].hypot(offset[1])
            || (sign != 0. && cross.signum() != sign)
        {
            return Err(TrimMatchError::Unsupported(DegenerateTransverse));
        }
        sign = cross.signum();
    }

    let [p, q] = [axes[0].degree(), axes[1].degree()];
    let d = curve.axis().degree();
    let u_degree = d * (p + q);
    let v_degree = usize::from(offset[0] != 0.) * p + usize::from(offset[1] != 0.) * q;
    if u_degree > 12 || v_degree > 12 || v_degree == 0 {
        return Err(TrimMatchError::Unsupported(DegreeLimit));
    }
    let cell = restrict_surface(source, bounds)?;
    if cell.axes().0.pole_count() != p + 1 || cell.axes().1.pole_count() != q + 1 {
        return Err(TrimMatchError::Unsupported(OutsideSingleKnotCell));
    }
    // Exact affine bilinear chart: preserve the original pcurve
    // homogeneous denominator instead of inflating it to W^2 through
    // generic bivariate composition. This enables actual rational
    // selected trims of ordinary planar source faces.
    let two_sum = |a: f64, b: f64| {
        let s = a + b;
        let v = s - a;
        (s, (a - (s - v)) + (b - v))
    };
    if p == 1
        && q == 1
        && cell.weights().iter().all(|w| *w == 1.)
        && (0..3).all(|k| {
            let a = two_sum(cell.poles()[0][k], cell.poles()[3][k]);
            let b = two_sum(cell.poles()[1][k], cell.poles()[2][k]);
            a.0.is_finite() && a == b
        })
        && curve.weights().iter().any(|w| *w != 1.)
    {
        let mut poles = vec![];
        for s in [0., 1.] {
            for uv in curve.poles() {
                poles.push(
                    cell.jet_ordered(uv[0] + s * uv_offset[0], uv[1] + s * uv_offset[1], 0)?[0][0],
                );
            }
        }
        let strip = Surface::new(
            curve.axis().clone(),
            Axis::new(1, vec![0., 0., 1., 1.])?,
            poles,
            curve
                .weights()
                .iter()
                .chain(curve.weights())
                .copied()
                .collect(),
        )?;
        return Ok((strip, cell));
    }
    let homogeneous = crate::bernstein_pullback::compose_bezier_homogeneous(
        &cell,
        &normalized,
        curve.weights(),
        offset,
        [0.; 3],
    )?;
    let mut poles = vec![];
    let mut weights = vec![];
    let polynomial =
        cell.weights().iter().all(|w| *w == 1.) && curve.weights().iter().all(|w| *w == 1.);
    for h in homogeneous {
        if h.iter().any(|x| !x.is_finite()) || h[3] <= 0. {
            return Err(TrimMatchError::Geometry(Error::ConstraintViolation));
        }
        // In polynomial-on-polynomial composition the homogeneous
        // denominator is analytically one. Keep that exact identity
        // after checking its computed residual, not a rational fit.
        let w = if polynomial {
            if (h[3] - 1.).abs() > 1e-12 {
                return Err(TrimMatchError::Geometry(Error::ConstraintViolation));
            }
            1.
        } else {
            h[3]
        };
        poles.push([h[0] / w, h[1] / w, h[2] / w]);
        weights.push(w);
    }
    let axis = |degree: usize, [lo, hi]: [f64; 2]| {
        Axis::new(
            degree,
            [vec![lo; degree + 1], vec![hi; degree + 1]].concat(),
        )
    };
    Ok((
        Surface::new(
            axis(u_degree, span)?,
            axis(v_degree, [0., 1.])?,
            poles,
            weights,
        )?,
        cell,
    ))
}

/// Shared preparation for immutable source strips, including the
/// explicit auxiliary boundary-jet fallback.
pub(super) fn prepare_match_strip(
    m: TrimEdgeMatch<'_>,
) -> Result<(Surface, Surface, bool), TrimMatchError> {
    let invalid = TrimMatchError::Unsupported(TrimStripIssue::InvalidArcOrInterval);
    let original = m
        .neighbor
        .loops()
        .get(m.ring)
        .and_then(|r| r.get(m.arc))
        .ok_or(invalid)?;
    let curve = restrict_arc(original, m.span)?;
    prepare_curve_strip(m.neighbor.surface(), &curve, m.uv_offset, m.order)
}

/// Prepare an original trim under an explicit map in candidate edge
/// direction. The composed strip is a solver input only; callers must
/// independently certify the result against the original source arc.
pub(super) fn prepare_corresponded_match_strip(
    m: CorrespondedTrimMatch<'_>,
) -> Result<(Surface, Surface, bool), TrimMatchError> {
    let e = m.edge;
    let invalid = TrimMatchError::Unsupported(TrimStripIssue::InvalidArcOrInterval);
    let original = e
        .neighbor
        .loops()
        .get(e.ring)
        .and_then(|r| r.get(e.arc))
        .ok_or(invalid)?;
    let mut curve = restrict_arc(original, e.span)?;
    if e.reverse {
        curve = curve.reversed_bezier()?;
    }
    let degree = curve.axis().degree() * (m.correspondence.ordinates().len() - 1);
    if degree > corresponded_trim::MAX_COMPOSED_DEGREE {
        return Err(TrimMatchError::Unsupported(TrimStripIssue::DegreeLimit));
    }
    let composed = corresponded_trim::compose(&curve, m.correspondence)?;
    prepare_curve_strip(e.neighbor.surface(), &composed, e.uv_offset, e.order)
}

fn prepare_curve_strip(
    source: &Surface,
    curve: &UvCurve,
    uv_offset: [f64; 2],
    order: usize,
) -> Result<(Surface, Surface, bool), TrimMatchError> {
    if !uv_offset.iter().all(|x| x.is_finite()) {
        return Err(TrimMatchError::Unsupported(
            TrimStripIssue::InvalidArcOrInterval,
        ));
    }
    let (strip, cell, used_auxiliary) = match prepare_strip_curve(source, curve, uv_offset) {
        Ok((strip, cell)) => (strip, cell, false),
        Err(TrimMatchError::Unsupported(TrimStripIssue::OutsideSingleKnotCell)) => {
            let (strip, cell) =
                trim_jet_extension::prepare_curve(source, curve, uv_offset, order.max(1))?;
            (strip, cell, true)
        }
        Err(e) => return Err(e),
    };
    trim_multicell::require_continuity(&strip, order)?;
    Ok((strip, cell, used_auxiliary))
}

/// Independently prove that the constant transverse offset enters the
/// retained region at a regular arc point. The signed tangent cone
/// admitted during strip preparation makes the side consistent.
pub(super) fn validate_trim_inward(m: TrimEdgeMatch<'_>) -> Result<(), TrimMatchError> {
    let midpoint = m.span[0] + (m.span[1] - m.span[0]) * 0.5;
    let curve = m
        .neighbor
        .loops()
        .get(m.ring)
        .and_then(|r| r.get(m.arc))
        .ok_or(TrimMatchError::Unsupported(
            TrimStripIssue::InvalidArcOrInterval,
        ))?;
    let mid = curve.jet(midpoint)?[0];
    let inward = (0..4).any(|k| {
        let scale = 0.1_f64.powi(k + 1);
        let a = std::array::from_fn(|i| mid[i] - m.uv_offset[i] * scale);
        let b = std::array::from_fn(|i| mid[i] + m.uv_offset[i] * scale);
        m.neighbor.clip_segment(a, b).is_ok_and(|segments| {
            segments.len() == 1
                && (segments[0][0] - 0.5).abs() <= 1e-6
                && (segments[0][1] - 1.).abs() <= 1e-8
        })
    });
    if !inward {
        return Err(TrimMatchError::Unsupported(TrimStripIssue::TransverseSide));
    }
    Ok(())
}

fn uv(surface: &Surface, edge: Edge, f: f64) -> [f64; 2] {
    let (u, v) = surface.axes();
    let a = u.domain();
    let b = v.domain();
    let t = |r: [f64; 2]| {
        if f == 1. {
            r[1]
        } else {
            r[0] + (r[1] - r[0]) * f
        }
    };
    match edge {
        Edge::UMin => [a[0], t(b)],
        Edge::UMax => [a[1], t(b)],
        Edge::VMin => [t(a), b[0]],
        Edge::VMax => [t(a), b[1]],
    }
}

// Evaluate the immutable original source at the selected corner. For
// composed trim entries the auxiliary strip is an exact pullback; its
// regular tangent plane is that of the original support at the trim.
fn endpoint_jet(
    candidate: &Surface,
    m: &EdgeMatch<'_>,
    f: f64,
    order: usize,
) -> Result<Option<crate::Jet>, TrimMatchError> {
    let [a, b] = uv(candidate, m.candidate_edge, f);
    let p = candidate.jet_ordered(a, b, 0)?[0][0];
    let j = super::corner_diagnostics::edge_endpoint_jet(m, f, order)?;
    if crate::distance(p, j[0][0]) > 1e-8 {
        return Ok(None);
    }
    Ok(Some(j))
}
fn check_corners(candidate: &Surface, matches: &[EdgeMatch<'_>]) -> Result<(), TrimMatchError> {
    use super::corner_diagnostics::{corner_mismatch, CornerMismatch};
    for (first, f, second, g) in [
        (Edge::VMin, 0., Edge::UMin, 0.),
        (Edge::VMin, 1., Edge::UMax, 0.),
        (Edge::VMax, 0., Edge::UMin, 1.),
        (Edge::VMax, 1., Edge::UMax, 1.),
    ] {
        let a = matches
            .iter()
            .find(|m| m.candidate_edge == first && m.order > 0);
        let b = matches
            .iter()
            .find(|m| m.candidate_edge == second && m.order > 0);
        let (Some(a), Some(b)) = (a, b) else {
            continue;
        };
        let order = a.order.min(b.order);
        let (Some(ja), Some(jb)) = (
            endpoint_jet(candidate, a, f, order)?,
            endpoint_jet(candidate, b, g, order)?,
        ) else {
            continue;
        };
        match corner_mismatch(&ja, &jb, order)? {
            Some(CornerMismatch::Angular {
                source_gap,
                lower_bound,
            }) => {
                return Err(TrimMatchError::CornerConflict {
                    first,
                    second,
                    source_normal_angle_deg: source_gap,
                    unavoidable_angle_deg: lower_bound,
                })
            }
            Some(CornerMismatch::Curvature {
                source_gap,
                lower_bound,
            }) => {
                return Err(TrimMatchError::CornerCurvatureConflict {
                    first,
                    second,
                    source_shape_operator_gap: source_gap,
                    unavoidable_shape_operator_gap: lower_bound,
                })
            }
            None => {}
        }
    }
    Ok(())
}

/// One simultaneous exact mixed-order solve across native and trim edges.
/// All original candidate boundary poles and every neighbor pole are hard
/// locked. A trim match does not rewrite the source face or trim topology.
/// Source-space residuals use the original pcurve, not the auxiliary strip.
pub fn match_mixed_neighbors(
    candidate: &Surface,
    native: &[EdgeMatch<'_>],
    trimmed: &[TrimEdgeMatch<'_>],
    normal_direction: Point,
) -> Result<TrimMatchedBoundary, TrimMatchError> {
    match_mixed_impl(candidate, native, trimmed, &[], normal_direction, &[])
}

/// Match continuity across the two original opposing V-boundaries of a
/// ruled seed. Its U-boundary rails are synthetic and may move to satisfy
/// the two selected original curves; never releases a supplied boundary.
/// Other fill modes retain the all-four-boundary lock policy.
pub fn match_ruled_bridge_neighbors(
    candidate: &Surface,
    native: &[EdgeMatch<'_>],
    trimmed: &[TrimEdgeMatch<'_>],
    normal_direction: Point,
) -> Result<TrimMatchedBoundary, TrimMatchError> {
    if native
        .iter()
        .any(|e| !matches!(e.candidate_edge, Edge::VMin | Edge::VMax))
        || trimmed
            .iter()
            .any(|e| !matches!(e.candidate_edge, Edge::VMin | Edge::VMax))
    {
        return Err(NetworkError::InvalidInput.into());
    }
    match_mixed_impl(
        candidate,
        native,
        trimmed,
        &[],
        normal_direction,
        &[Edge::UMin, Edge::UMax],
    )
}

/// Prevent unchecked singular normals, including between source stations,
/// on an admitted exact support strip.
fn certify_strip_normal(
    strip: &Surface,
    t: f64,
    normal_direction: Point,
    ruled_bridge: bool,
) -> Result<(), TrimMatchError> {
    let j = strip.jet_ordered(t, 0., 1)?;
    let n = crate::cross(j[1][0], j[0][1]);
    let sign = if n
        .into_iter()
        .zip(normal_direction)
        .map(|(a, b)| a * b)
        .sum::<f64>()
        < 0.
    {
        -1.
    } else {
        1.
    };
    let strict = certify_composed_trim_normal(strip, normal_direction.map(|x| sign * x));
    if let Err(e) = strict {
        if ruled_bridge {
            // Independently prove original source strip regular in
            // its own actual local normal direction for vertical
            // neighbors; candidate still uses dedicated bridge proof.
            certify_composed_trim_normal(strip, n).map_err(|_| e)?;
        } else {
            return Err(e.into());
        }
    }
    Ok(())
}

#[derive(Clone, Copy)]
struct Residuals {
    gap: f64,
    angle: f64,
    curvature: f64,
}
impl Residuals {
    fn gate(self, ring: usize, arc: usize, order: usize) -> Result<(), TrimMatchError> {
        if self.gap > 1e-8 || self.angle > 0.1 || self.curvature > 1e-7 {
            return Err(TrimMatchError::Residual {
                ring,
                arc,
                gap_mm: self.gap,
                normal_angle_deg: (order > 0).then_some(self.angle),
                shape_operator_gap: (order > 1).then_some(self.curvature),
            });
        }
        Ok(())
    }
}

/// Compare a solved edge with original source UV points at given side
/// fractions, using the source's one-sided native cell.
fn measure(
    surface: &Surface,
    edge: Edge,
    cell: &Surface,
    order: usize,
    points: &[(f64, [f64; 2])],
) -> Result<Residuals, TrimMatchError> {
    let mut r = Residuals {
        gap: 0.,
        angle: 0.,
        curvature: 0.,
    };
    for &(f, [u, v]) in points {
        let [a, b] = uv(surface, edge, f);
        let x = surface.jet_ordered(a, b, order)?;
        let y = cell.jet_ordered(u, v, order)?;
        let alignment = if order == 0 {
            NormalAlignment::Same
        } else {
            let p = crate::cross(x[1][0], x[0][1]);
            let q = crate::cross(y[1][0], y[0][1]);
            if p.into_iter().zip(q).map(|(a, b)| a * b).sum::<f64>() >= 0. {
                NormalAlignment::Same
            } else {
                NormalAlignment::Opposite
            }
        };
        let q = compare_ordered(&x, &y, alignment, order)?;
        r.gap = r.gap.max(q.position_gap_mm);
        r.angle = r.angle.max(q.normal_angle_deg.unwrap_or(0.));
        r.curvature = r.curvature.max(q.shape_operator_gap.unwrap_or(0.));
    }
    Ok(r)
}

fn match_mixed_impl(
    candidate: &Surface,
    native: &[EdgeMatch<'_>],
    trimmed: &[TrimEdgeMatch<'_>],
    sides: &[&segmented_trim::SolverSide<'_>],
    normal_direction: Point,
    free_generated_sides: &[Edge],
) -> Result<TrimMatchedBoundary, TrimMatchError> {
    let count = native.len() + trimmed.len() + sides.len();
    if count == 0 || count > 4 || trimmed.iter().any(|m| m.order > 2) {
        return Err(NetworkError::InvalidInput.into());
    }
    const STATIONS: usize = 33;
    let mut strips = vec![];
    let mut cells = vec![];
    let mut auxiliary = vec![];
    for m in trimmed {
        let (strip, cell, used_auxiliary) = prepare_match_strip(*m)?;
        validate_trim_inward(*m)?;
        let curve = &m.neighbor.loops()[m.ring][m.arc];
        // Numeric preflight for an incompatible immutable boundary. This
        // permits a useful measured refusal; successful results still
        // require exact homogeneous network constraints.
        let mut input_gap = 0.0_f64;
        for i in 0..STATIONS {
            let f = i as f64 / (STATIONS - 1) as f64;
            let [a, b] = uv(candidate, m.candidate_edge, f);
            let k = if m.reverse { 1. - f } else { f };
            let t = if k == 1. {
                m.span[1]
            } else {
                m.span[0] + (m.span[1] - m.span[0]) * k
            };
            let [u, v] = curve.jet(t)?[0];
            let p = candidate.jet_ordered(a, b, 0)?[0][0];
            let q = m.neighbor.surface().jet_ordered(u, v, 0)?[0][0];
            input_gap = input_gap.max(crate::norm(std::array::from_fn(|j| p[j] - q[j])));
        }
        if input_gap > 1e-8 {
            return Err(TrimMatchError::BoundaryGap {
                ring: m.ring,
                arc: m.arc,
                gap_mm: input_gap,
            });
        }
        if m.order > 0 {
            certify_strip_normal(
                &strip,
                m.span[0] + (m.span[1] - m.span[0]) * 0.5,
                normal_direction,
                free_generated_sides == [Edge::UMin, Edge::UMax],
            )?;
        }
        strips.push(strip);
        cells.push(cell);
        auxiliary.push(used_auxiliary);
    }
    let mut matches = native.to_vec();
    for (m, strip) in trimmed.iter().zip(&strips) {
        let mut edge = EdgeMatch::new(
            m.candidate_edge,
            strip,
            Edge::VMin,
            m.span,
            m.reverse,
            m.order,
        );
        edge.widths = m.widths;
        edge.map = m.map;
        edge.shear = m.shear;
        matches.push(edge);
    }
    for p in sides {
        let m = &p.source;
        // The strip already runs in the candidate edge's direction.
        let mut edge = EdgeMatch::new(
            m.candidate_edge,
            &p.strip,
            Edge::VMin,
            [0., 1.],
            false,
            p.order,
        );
        edge.widths = m.widths;
        edge.map = m.map;
        edge.shear = m.shear;
        matches.push(edge);
    }
    check_corners(candidate, &matches)?;
    let solved = match_boundary_neighbors_impl(
        candidate,
        &matches,
        normal_direction,
        true,
        free_generated_sides,
    )?;
    // Other aligned seams may introduce additional knots. Do not claim
    // the requested boundary order if the resulting candidate's along
    // basis has weaker continuity.
    let require_along = |edge: Edge, order: usize| {
        let (u, v) = solved.patch.surface.axes();
        let along = match edge {
            Edge::UMin | Edge::UMax => v,
            Edge::VMin | Edge::VMax => u,
        };
        trim_multicell::require_axis_continuity(along, order)
    };
    let mut reports = vec![];
    for (((m, cell), strip), used_auxiliary) in
        trimmed.iter().zip(&cells).zip(&strips).zip(auxiliary)
    {
        if used_auxiliary {
            require_along(m.candidate_edge, m.order)?;
        }
        let fractions = trim_multicell::validation_fractions(strip, m.reverse);
        let mut points = vec![];
        for &f in &fractions {
            let k = if m.reverse { 1. - f } else { f };
            let t = if k == 1. {
                m.span[1]
            } else {
                m.span[0] + (m.span[1] - m.span[0]) * k
            };
            points.push((f, m.neighbor.loops()[m.ring][m.arc].jet(t)?[0]));
        }
        let r = measure(
            &solved.patch.surface,
            m.candidate_edge,
            cell,
            m.order,
            &points,
        )?;
        r.gate(m.ring, m.arc, m.order)?;
        let Residuals {
            gap,
            angle,
            curvature,
        } = r;
        reports.push(TrimMatchReport {
            candidate_edge: m.candidate_edge,
            ring: m.ring,
            arc: m.arc,
            neighbor_span: m.span,
            reverse: m.reverse,
            requested_order: m.order,
            max_gap_mm: gap,
            max_normal_angle_deg: (m.order > 0).then_some(angle),
            max_shape_operator_gap: (m.order > 1).then_some(curvature),
            stations: fractions.len(),
            used_auxiliary_jet_strip: used_auxiliary,
        });
    }
    for p in sides {
        if p.used_auxiliary {
            require_along(p.source.candidate_edge, p.order)?;
        }
    }
    Ok(TrimMatchedBoundary {
        patch: solved.patch,
        native_edges: solved.edges[..native.len()].to_vec(),
        edges: reports,
        max_protected_edge_gap_mm: solved.max_protected_edge_gap_mm,
        bridge_regularity: solved.bridge_regularity,
    })
}
pub fn match_trimmed_neighbors(
    candidate: &Surface,
    matches: &[TrimEdgeMatch<'_>],
    normal_direction: Point,
) -> Result<TrimMatchedBoundary, TrimMatchError> {
    match_mixed_neighbors(candidate, &[], matches, normal_direction)
}
