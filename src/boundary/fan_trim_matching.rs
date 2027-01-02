//! Joint corner-fan matching to native and actual trimmed neighboring
//! boundaries. Each original edge's two fan halves retain explicit
//! native pcurve correspondence. Actual-equivalent strips or admitted
//! auxiliary boundary-jet strips serve only as immutable solver inputs;
//! all reported trimmed residuals independently use original source
//! pcurves and one-sided native cells. The joint fixed-weight hard
//! constraints refuse incompatible seam denominator jets.
use super::{
    match_corner_fan_neighbors,
    trim_matching::{prepare_match_strip, validate_trim_inward},
    BoundaryPatch, EdgeMatch, FanEdgeContinuityReport, FanEdgeMatch, FanMatchError, FanSpokeReport,
    NSidedFill, TrimEdgeMatch, TrimMatchError, TrimMatchReport,
};
use crate::{
    differential::{
        certify_composed_trim_normal, compare_ordered, NormalAlignment, OrderedSeamReport,
    },
    network::Edge,
    nurbs::Surface,
    trim::FreeTrimRegion,
    Error, Point,
};
use std::collections::BTreeSet;

const STATIONS: usize = 33;
const GAP_MM: f64 = 1e-8;
const ANGLE: f64 = 0.1;
const SHAPE: f64 = 1e-7;

#[derive(Clone, Copy, Debug)]
pub struct FanTrimEdgeMatch<'a> {
    pub boundary_index: usize,
    /// In fan order: patch i VMin (start->mid), patch i+1 UMin (end->mid).
    pub halves: [TrimEdgeMatch<'a>; 2],
}
impl<'a> FanTrimEdgeMatch<'a> {
    /// Split the original native trim interval at its affine midpoint,
    /// with traversal matching the corner fan's two original halves.
    /// Explicit half correspondences can also be supplied by struct.
    #[allow(clippy::too_many_arguments)]
    pub fn from_single_neighbor(
        boundary_index: usize,
        neighbor: &'a FreeTrimRegion,
        ring: usize,
        arc: usize,
        span: [f64; 2],
        reverse: bool,
        order: usize,
        uv_offset: [f64; 2],
    ) -> Result<Self, FanTrimMatchError> {
        let curve = neighbor
            .loops()
            .get(ring)
            .and_then(|r| r.get(arc))
            .ok_or(invalid(Some(boundary_index), "missing source trim arc"))?;
        let [lo, hi] = curve.axis().domain();
        if !(lo <= span[0] && span[0] < span[1] && span[1] <= hi)
            || order > 2
            || uv_offset.iter().any(|x| !x.is_finite())
        {
            return Err(invalid(
                Some(boundary_index),
                "source trim interval, offset or order",
            ));
        }
        let mid = span[0] + (span[1] - span[0]) * 0.5;
        if !(span[0] < mid && mid < span[1]) {
            return Err(invalid(Some(boundary_index), "source trim midpoint"));
        }
        let left = [span[0], mid];
        let right = [mid, span[1]];
        let [a, b] = if reverse {
            [right, left]
        } else {
            [left, right]
        };
        Ok(Self {
            boundary_index,
            halves: [
                TrimEdgeMatch::new(
                    Edge::VMin,
                    neighbor,
                    ring,
                    arc,
                    a,
                    reverse,
                    order,
                    uv_offset,
                ),
                TrimEdgeMatch::new(
                    Edge::UMin,
                    neighbor,
                    ring,
                    arc,
                    b,
                    !reverse,
                    order,
                    uv_offset,
                ),
            ],
        })
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct FanTrimEdgeContinuityReport {
    pub boundary_index: usize,
    pub requested_order: usize,
    pub halves: [TrimMatchReport; 2],
}
#[derive(Clone, Debug, PartialEq)]
pub struct MatchedMixedCornerFan {
    pub patches: Vec<BoundaryPatch>,
    pub native_edges: Vec<FanEdgeContinuityReport>,
    pub trimmed_edges: Vec<FanTrimEdgeContinuityReport>,
    pub spokes: Vec<FanSpokeReport>,
    pub max_boundary_gap_mm: f64,
    pub max_center_gap_mm: f64,
    pub max_neighbor_pole_gap_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum FanTrimMatchError {
    InvalidInput {
        boundary: Option<usize>,
        reason: &'static str,
    },
    Unsupported {
        boundary: usize,
        half: usize,
        reason: &'static str,
    },
    Trim {
        boundary: usize,
        half: usize,
        cause: TrimMatchError,
    },
    MidpointConflict {
        boundary: usize,
        gap_mm: f64,
        normal_angle_deg: Option<f64>,
        shape_operator_gap: Option<f64>,
    },
    Fan(FanMatchError),
}
impl std::fmt::Display for FanTrimMatchError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "corner fan trimmed match: {self:?}")
    }
}
impl std::error::Error for FanTrimMatchError {}
fn invalid(boundary: Option<usize>, reason: &'static str) -> FanTrimMatchError {
    FanTrimMatchError::InvalidInput { boundary, reason }
}
fn trim_error(boundary: usize, half: usize, cause: TrimMatchError) -> FanTrimMatchError {
    FanTrimMatchError::Trim {
        boundary,
        half,
        cause,
    }
}
struct Prepared {
    strip: Surface,
    cell: Surface,
    auxiliary: bool,
}
fn prepare_half(
    m: TrimEdgeMatch<'_>,
    boundary: usize,
    half: usize,
) -> Result<Prepared, FanTrimMatchError> {
    let err = |cause| trim_error(boundary, half, cause);
    let (mut strip, cell, auxiliary) = prepare_match_strip(m).map_err(err)?;
    if m.neighbor.surface().weights().iter().all(|&w| w == 1.)
        && m.neighbor.loops()[m.ring][m.arc]
            .weights()
            .iter()
            .all(|&w| w == 1.)
    {
        strip = super::fan_spaces::canonical_unit(strip).map_err(|e| err(e.into()))?;
    }
    validate_trim_inward(m).map_err(err)?;
    // Bounded multi-span positive-weight strips; exact seam-space
    // propagation will preserve all original native knots/domains.
    if !super::fan_spaces::admitted_fixed_weights(&strip) {
        return Err(FanTrimMatchError::Unsupported {
            boundary,
            half,
            reason:
                "bounded positive-weight trim half degree <=6 with at most four spans per axis required",
        });
    }
    if m.order > 0 {
        // Prove source strip regular using its own local orientation,
        // independently of the fill's reference projection direction.
        let t = m.span[0] + (m.span[1] - m.span[0]) * 0.5;
        let j = strip.jet_ordered(t, 0., 1).map_err(|e| err(e.into()))?;
        certify_composed_trim_normal(&strip, crate::cross(j[1][0], j[0][1]))
            .map_err(|e| err(e.into()))?;
    }
    Ok(Prepared {
        strip,
        cell,
        auxiliary,
    })
}
fn parameter([a, b]: [f64; 2], f: f64) -> f64 {
    if f == 0. {
        a
    } else if f == 1. {
        b
    } else {
        a + (b - a) * f
    }
}
fn actual_jet(m: TrimEdgeMatch<'_>, prepared: &Prepared, f: f64) -> Result<crate::Jet, Error> {
    let t = parameter(m.span, if m.reverse { 1. - f } else { f });
    let [u, v] = m.neighbor.loops()[m.ring][m.arc].jet(t)?[0];
    // The actual restricted native cell retains the correct one-sided
    // endpoint jet if the selected arc ends exactly on a native knot.
    prepared.cell.jet_ordered(u, v, m.order)
}
fn candidate_jet(s: &Surface, e: Edge, f: f64, order: usize) -> Result<crate::Jet, Error> {
    let (u, v) = s.axes();
    let uv = match e {
        Edge::VMin => [parameter(u.domain(), f), v.domain()[0]],
        Edge::UMin => [u.domain()[0], parameter(v.domain(), f)],
        _ => return Err(Error::InvalidInput),
    };
    s.jet_ordered(uv[0], uv[1], order)
}
fn audit(a: &crate::Jet, b: &crate::Jet, order: usize) -> Result<OrderedSeamReport, Error> {
    let alignment = if order == 0 {
        NormalAlignment::Same
    } else {
        let p = crate::cross(a[1][0], a[0][1]);
        let q = crate::cross(b[1][0], b[0][1]);
        if p.into_iter().zip(q).map(|(x, y)| x * y).sum::<f64>() >= 0. {
            NormalAlignment::Same
        } else {
            NormalAlignment::Opposite
        }
    };
    compare_ordered(a, b, alignment, order)
}
fn passes(gap: f64, angle: Option<f64>, shape: Option<f64>) -> bool {
    gap <= GAP_MM && angle.is_none_or(|a| a <= ANGLE) && shape.is_none_or(|s| s <= SHAPE)
}

/// Match all selected original grid and trimmed edges in ONE joint
/// corner-fan solve. No source mutation, sequential half solve, or
/// continuity downgrade. Trimmed midpoint compatibility and every
/// original-source half jet are independently checked; all previous
/// fan solver constraints, center/perimeter locks and spoke reports
/// remain in force. The auxiliary path is explicitly identified in
/// each half's report; it does not imply off-trim source equivalence.
pub fn match_corner_fan_mixed_neighbors(
    fill: &NSidedFill,
    native: &[FanEdgeMatch<'_>],
    trimmed: &[FanTrimEdgeMatch<'_>],
    spoke_orders: &[usize],
    normal: Point,
) -> Result<MatchedMixedCornerFan, FanTrimMatchError> {
    let n = fill.patches.len();
    if !(3..=8).contains(&n) || trimmed.is_empty() || native.len() + trimmed.len() > n {
        return Err(invalid(None, "fan size or trim selection"));
    }
    let mut used = BTreeSet::new();
    for m in native {
        if m.boundary_index >= n || !used.insert(m.boundary_index) {
            return Err(invalid(
                Some(m.boundary_index),
                "duplicate or invalid native boundary",
            ));
        }
    }
    let mut prepared = vec![];
    for m in trimmed {
        let i = m.boundary_index;
        if i >= n
            || !used.insert(i)
            || m.halves[0].candidate_edge != Edge::VMin
            || m.halves[1].candidate_edge != Edge::UMin
            || m.halves[0].order != m.halves[1].order
            || m.halves[0].order > 2
        {
            return Err(invalid(
                Some(i),
                "duplicate, invalid half or different requested half orders",
            ));
        }
        let a = prepare_half(m.halves[0], i, 0)?;
        let b = prepare_half(m.halves[1], i, 1)?;
        // Both halves traverse from an original endpoint toward the
        // common midpoint. Do not report G2 across a one-sided source
        // curvature discontinuity there, even if each half alone fits.
        let order = m.halves[0].order;
        let ja = actual_jet(m.halves[0], &a, 1.).map_err(|e| trim_error(i, 0, e.into()))?;
        let jb = actual_jet(m.halves[1], &b, 1.).map_err(|e| trim_error(i, 1, e.into()))?;
        let v = audit(&ja, &jb, order).map_err(|e| trim_error(i, 0, e.into()))?;
        if !passes(v.position_gap_mm, v.normal_angle_deg, v.shape_operator_gap) {
            return Err(FanTrimMatchError::MidpointConflict {
                boundary: i,
                gap_mm: v.position_gap_mm,
                normal_angle_deg: v.normal_angle_deg,
                shape_operator_gap: v.shape_operator_gap,
            });
        }
        prepared.push([a, b]);
    }
    let mut matches = native.to_vec();
    for (m, parts) in trimmed.iter().zip(&prepared) {
        let halves = std::array::from_fn(|h| {
            let original = m.halves[h];
            let mut edge = EdgeMatch::new(
                original.candidate_edge,
                &parts[h].strip,
                Edge::VMin,
                original.span,
                original.reverse,
                original.order,
            );
            edge.widths = original.widths;
            edge.map = original.map;
            edge.shear = original.shear;
            edge
        });
        matches.push(FanEdgeMatch {
            boundary_index: m.boundary_index,
            halves,
        });
    }
    let solved = match_corner_fan_neighbors(fill, &matches, spoke_orders, normal)
        .map_err(FanTrimMatchError::Fan)?;
    let mut trimmed_edges = vec![];
    for (m, parts) in trimmed.iter().zip(&prepared) {
        let mut halves = vec![];
        for h in 0..2 {
            let x = m.halves[h];
            let s = &solved.patches[(m.boundary_index + h) % n].surface;
            let mut gap = 0.0_f64;
            let mut angle = 0.0_f64;
            let mut shape = 0.0_f64;
            let err = |cause| trim_error(m.boundary_index, h, cause);
            let fractions = super::fan_spaces::audit_fractions(
                &[
                    (super::fan_matching::along_axis(s, x.candidate_edge), false),
                    (parts[h].strip.axes().0, x.reverse),
                ],
                STATIONS,
            );
            let stations = fractions.len();
            for f in fractions {
                let a =
                    candidate_jet(s, x.candidate_edge, f, x.order).map_err(|e| err(e.into()))?;
                let b = actual_jet(x, &parts[h], f).map_err(|e| err(e.into()))?;
                let v = audit(&a, &b, x.order).map_err(|e| err(e.into()))?;
                gap = gap.max(v.position_gap_mm);
                angle = angle.max(v.normal_angle_deg.unwrap_or(0.));
                shape = shape.max(v.shape_operator_gap.unwrap_or(0.));
            }
            let angle = (x.order > 0).then_some(angle);
            let shape = (x.order > 1).then_some(shape);
            if !passes(gap, angle, shape) {
                return Err(err(TrimMatchError::Residual {
                    ring: x.ring,
                    arc: x.arc,
                    gap_mm: gap,
                    normal_angle_deg: angle,
                    shape_operator_gap: shape,
                }));
            }
            halves.push(TrimMatchReport {
                candidate_edge: x.candidate_edge,
                ring: x.ring,
                arc: x.arc,
                neighbor_span: x.span,
                reverse: x.reverse,
                requested_order: x.order,
                max_gap_mm: gap,
                max_normal_angle_deg: angle,
                max_shape_operator_gap: shape,
                stations,
                used_auxiliary_jet_strip: parts[h].auxiliary,
            });
        }
        trimmed_edges.push(FanTrimEdgeContinuityReport {
            boundary_index: m.boundary_index,
            requested_order: m.halves[0].order,
            halves: halves
                .try_into()
                .map_err(|_| invalid(Some(m.boundary_index), "missing half report"))?,
        });
    }
    Ok(MatchedMixedCornerFan {
        patches: solved.patches,
        native_edges: solved.edges[..native.len()].to_vec(),
        trimmed_edges,
        spokes: solved.spokes,
        max_boundary_gap_mm: solved.max_boundary_gap_mm,
        max_center_gap_mm: solved.max_center_gap_mm,
        max_neighbor_pole_gap_mm: solved.max_neighbor_pole_gap_mm,
    })
}

/// An original fan edge's two independently mapped original trim halves.
/// The first runs patch i VMin from start to midpoint; the second runs
/// patch i+1 UMin from end to midpoint. Both request the same order.
#[derive(Clone, Copy, Debug)]
pub struct CorrespondedFanTrimEdgeMatch<'a> {
    pub boundary_index: usize,
    pub halves: [super::CorrespondedTrimMatch<'a>; 2],
}

/// Whole-domain one-sided certificates of the two original trim halves.
/// Spokes and any selected native-grid edges remain the existing numerical
/// station diagnostics, not whole-domain certificates.
#[derive(Clone, Debug, PartialEq)]
pub struct CertifiedFanTrimEdgeReport {
    pub boundary_index: usize,
    pub requested_order: usize,
    pub halves: [super::SegmentContinuityBound; 2],
}

#[derive(Clone, Debug, PartialEq)]
pub struct CertifiedCorrespondedFan {
    pub fan: super::MatchedCornerFan,
    pub trimmed_edges: Vec<CertifiedFanTrimEdgeReport>,
}

#[derive(Clone, Debug, PartialEq)]
pub enum CertifiedCorrespondedFanError {
    Match(FanTrimMatchError),
    Certificate {
        boundary: usize,
        half: usize,
        cause: super::CertifiedTrimError,
    },
}
impl std::fmt::Display for CertifiedCorrespondedFanError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "certified corresponded fan trim: {self:?}")
    }
}
impl std::error::Error for CertifiedCorrespondedFanError {}
impl From<FanTrimMatchError> for CertifiedCorrespondedFanError {
    fn from(value: FanTrimMatchError) -> Self {
        Self::Match(value)
    }
}

fn prepare_mapped_half(
    m: super::CorrespondedTrimMatch<'_>,
    boundary: usize,
    half: usize,
) -> Result<Prepared, FanTrimMatchError> {
    let e = m.edge;
    let err = |cause| trim_error(boundary, half, cause);
    let (mut strip, cell, auxiliary) =
        super::trim_matching::prepare_corresponded_match_strip(m).map_err(err)?;
    validate_trim_inward(e).map_err(err)?;
    if e.neighbor.surface().weights().iter().all(|&w| w == 1.)
        && e.neighbor.loops()[e.ring][e.arc]
            .weights()
            .iter()
            .all(|&w| w == 1.)
        && m.correspondence.weights().iter().all(|&w| w == 1.)
    {
        strip = super::fan_spaces::canonical_unit(strip).map_err(|e| err(e.into()))?;
    }
    if !super::fan_spaces::admitted_fixed_weights(&strip) {
        return Err(FanTrimMatchError::Unsupported {
            boundary,
            half,
            reason: "bounded positive-weight mapped trim half degree <=6 with at most four spans per axis required",
        });
    }
    if e.order > 0 {
        let j = strip.jet_ordered(0.5, 0., 1).map_err(|e| err(e.into()))?;
        certify_composed_trim_normal(&strip, crate::cross(j[1][0], j[0][1]))
            .map_err(|e| err(e.into()))?;
    }
    Ok(Prepared {
        strip,
        cell,
        auxiliary,
    })
}

/// Joint corner fan solve with explicit nonuniform correspondence on each
/// selected original trim half. The prepared native strip is not the final
/// proof input. Admit a solution only after whole-half original-source
/// certification with the same map, chart, and requested order. Source
/// endpoints, midpoint checks, native fan constraints and degree/span
/// budgets remain unchanged. No whole-domain assertion for corner/spoke
/// neighborhoods or other unproved native-grid edges is made.
pub fn match_certified_corresponded_fan_trims(
    fill: &NSidedFill,
    native: &[FanEdgeMatch<'_>],
    trimmed: &[CorrespondedFanTrimEdgeMatch<'_>],
    spoke_orders: &[usize],
    normal: Point,
) -> Result<CertifiedCorrespondedFan, CertifiedCorrespondedFanError> {
    let n = fill.patches.len();
    if !(3..=8).contains(&n) || trimmed.is_empty() || native.len() + trimmed.len() > n {
        return Err(invalid(None, "fan size or trim selection").into());
    }
    let mut used = BTreeSet::new();
    for m in native {
        if m.boundary_index >= n || !used.insert(m.boundary_index) {
            return Err(invalid(
                Some(m.boundary_index),
                "duplicate or invalid native boundary",
            )
            .into());
        }
    }
    let mut prepared = Vec::new();
    for m in trimmed {
        let i = m.boundary_index;
        let [a, b] = m.halves;
        if i >= n
            || !used.insert(i)
            || a.edge.candidate_edge != Edge::VMin
            || b.edge.candidate_edge != Edge::UMin
            || a.edge.order != b.edge.order
            || a.edge.order > 2
        {
            return Err(invalid(
                Some(i),
                "duplicate, invalid half or different requested half orders",
            )
            .into());
        }
        let pa = prepare_mapped_half(a, i, 0)?;
        let pb = prepare_mapped_half(b, i, 1)?;
        // Both monotone maps fix their endpoints; the original midpoint
        // is therefore the same native endpoint selected by the affine
        // path's one-sided cell audit, not a re-inferred world point.
        let ja = actual_jet(a.edge, &pa, 1.).map_err(|e| trim_error(i, 0, e.into()))?;
        let jb = actual_jet(b.edge, &pb, 1.).map_err(|e| trim_error(i, 1, e.into()))?;
        let report = audit(&ja, &jb, a.edge.order).map_err(|e| trim_error(i, 0, e.into()))?;
        if !passes(
            report.position_gap_mm,
            report.normal_angle_deg,
            report.shape_operator_gap,
        ) {
            return Err(FanTrimMatchError::MidpointConflict {
                boundary: i,
                gap_mm: report.position_gap_mm,
                normal_angle_deg: report.normal_angle_deg,
                shape_operator_gap: report.shape_operator_gap,
            }
            .into());
        }
        prepared.push([pa, pb]);
    }
    let mut matches = native.to_vec();
    for (m, parts) in trimmed.iter().zip(&prepared) {
        let halves = std::array::from_fn(|h| {
            let original = m.halves[h].edge;
            // The composed strip is already oriented in candidate direction.
            // Never reverse it a second time or use the original native span.
            let mut edge = EdgeMatch::new(
                original.candidate_edge,
                &parts[h].strip,
                Edge::VMin,
                [0., 1.],
                false,
                original.order,
            );
            edge.widths = original.widths;
            edge.map = original.map;
            edge.shear = original.shear;
            edge
        });
        matches.push(FanEdgeMatch {
            boundary_index: m.boundary_index,
            halves,
        });
    }
    let fan = match_corner_fan_neighbors(fill, &matches, spoke_orders, normal)
        .map_err(FanTrimMatchError::Fan)?;
    let mut trimmed_edges = Vec::new();
    for m in trimmed {
        let prove = |half: usize| {
            let p = &fan.patches[(m.boundary_index + half) % n].surface;
            super::certify_corresponded_continuity(p, &m.halves[half]).map_err(|cause| {
                CertifiedCorrespondedFanError::Certificate {
                    boundary: m.boundary_index,
                    half,
                    cause,
                }
            })
        };
        trimmed_edges.push(CertifiedFanTrimEdgeReport {
            boundary_index: m.boundary_index,
            requested_order: m.halves[0].edge.order,
            halves: [prove(0)?, prove(1)?],
        });
    }
    Ok(CertifiedCorrespondedFan { fan, trimmed_edges })
}
