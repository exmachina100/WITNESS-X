//! One joint hard-constraint solve for selected original corner-fan edges
//! and the fan's own internal spokes. No sequential patch drift.
use super::{
    fan_spaces::{admitted_fixed_weights, align_fan_spaces, audit_fractions, canonical_unit},
    smooth::seam_map,
    BoundaryPatch, EdgeMatch, EdgeMatchReport, NSidedFill,
};
use crate::{
    differential::{
        certify_rational_surface_normal, compare_ordered, NormalAlignment, OrderedSeamReport,
    },
    network::{Edge, EdgeRef, Edit, NetworkError, Seam},
    nurbs::Surface,
    refine::{elevate_degree, restrict_surface, Direction},
    spline_network::{SplineNetwork, TransverseMap},
    Error, Point,
};
use std::collections::BTreeSet;

const MAX_EDGES: usize = 8;
const STATIONS: usize = 33;
const GAP_MM: f64 = 1e-8;
const ANGLE: f64 = 0.1;
const SHAPE: f64 = 1e-7;

/// One original outer edge of a corner fan. Its first half comes from
/// patch i VMin (start -> midpoint); its second comes from patch i+1 UMin
/// (end -> midpoint). The caller supplies exact original native source
/// correspondence for each half; both request the same G0/G1/G2 order.
/// This allows either two spans of one face or two neighboring faces.
#[derive(Clone, Copy, Debug)]
pub struct FanEdgeMatch<'a> {
    pub boundary_index: usize,
    pub halves: [EdgeMatch<'a>; 2],
}
impl<'a> FanEdgeMatch<'a> {
    /// Split one original neighboring native interval at its affine
    /// midpoint. This corresponds to the existing corner fan's midpoint
    /// subdivision. Each half's transverse map can subsequently be set
    /// independently; the requested continuity order remains per edge.
    pub fn from_single_neighbor(
        boundary_index: usize,
        neighbor: &'a Surface,
        neighbor_edge: Edge,
        span: [f64; 2],
        reverse: bool,
        order: usize,
    ) -> Result<Self, FanMatchError> {
        let native = along(neighbor, neighbor_edge);
        if !(native[0] <= span[0] && span[0] < span[1] && span[1] <= native[1]) || order > 2 {
            return Err(invalid(Some(boundary_index), "neighbor interval or order"));
        }
        let midpoint = span[0] + (span[1] - span[0]) * 0.5;
        if !(span[0] < midpoint && midpoint < span[1]) {
            return Err(invalid(Some(boundary_index), "neighbor interval midpoint"));
        }
        let left = [span[0], midpoint];
        let right = [midpoint, span[1]];
        let [a, b] = if reverse {
            [right, left]
        } else {
            [left, right]
        };
        Ok(Self {
            boundary_index,
            halves: [
                EdgeMatch::new(Edge::VMin, neighbor, neighbor_edge, a, reverse, order),
                EdgeMatch::new(Edge::UMin, neighbor, neighbor_edge, b, !reverse, order),
            ],
        })
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct FanEdgeContinuityReport {
    pub boundary_index: usize,
    pub requested_order: usize,
    pub halves: [EdgeMatchReport; 2],
}
#[derive(Clone, Debug, PartialEq)]
pub struct FanSpokeReport {
    pub spoke_index: usize,
    pub requested_order: usize,
    pub max_gap_mm: f64,
    pub max_normal_angle_deg: Option<f64>,
    pub max_shape_operator_gap: Option<f64>,
    pub stations: usize,
}
#[derive(Clone, Debug, PartialEq)]
pub struct MatchedCornerFan {
    pub patches: Vec<BoundaryPatch>,
    pub edges: Vec<FanEdgeContinuityReport>,
    pub spokes: Vec<FanSpokeReport>,
    pub max_boundary_gap_mm: f64,
    pub max_center_gap_mm: f64,
    pub max_neighbor_pole_gap_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum FanMatchError {
    InvalidInput {
        boundary: Option<usize>,
        reason: &'static str,
    },
    Unsupported {
        boundary: Option<usize>,
        reason: &'static str,
    },
    /// Source/fan mismatch before any solve.
    BoundaryGap {
        boundary: usize,
        half: usize,
        gap_mm: f64,
    },
    Geometry(Error),
    /// Preflight measured gap; the solver's cause is explicit. May be an
    /// incompatible extraordinary junction, not evidence of a bad surface.
    Solve {
        cause: NetworkError,
        max_input_boundary_gap_mm: f64,
    },
    /// Fixed rational denominator jets are incompatible under the selected map.
    DenominatorConflict {
        seam_index: usize,
        requested_order: usize,
        max_normalized_weight_jet_gap: f64,
        target: f64,
    },
    CornerConflict {
        boundary_a: usize,
        boundary_b: usize,
        source_gap: f64,
        unavoidable_gap: f64,
        curvature: bool,
    },
    Residual {
        boundary: Option<usize>,
        half: Option<usize>,
        gap_mm: f64,
        normal_angle_deg: Option<f64>,
        shape_operator_gap: Option<f64>,
    },
}
impl From<Error> for FanMatchError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl std::fmt::Display for FanMatchError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "corner fan match: {self:?}")
    }
}
impl std::error::Error for FanMatchError {}

fn invalid(boundary: Option<usize>, reason: &'static str) -> FanMatchError {
    FanMatchError::InvalidInput { boundary, reason }
}
fn unsupported(boundary: Option<usize>, reason: &'static str) -> FanMatchError {
    FanMatchError::Unsupported { boundary, reason }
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
pub(super) fn along_axis(s: &Surface, e: Edge) -> &crate::nurbs::Axis {
    if matches!(e, Edge::UMin | Edge::UMax) {
        s.axes().1
    } else {
        s.axes().0
    }
}
fn along(s: &Surface, e: Edge) -> [f64; 2] {
    if matches!(e, Edge::UMin | Edge::UMax) {
        s.axes().1.domain()
    } else {
        s.axes().0.domain()
    }
}
fn uv(s: &Surface, e: Edge, t: f64) -> [f64; 2] {
    let (u, v) = s.axes();
    match e {
        Edge::UMin => [u.domain()[0], t],
        Edge::UMax => [u.domain()[1], t],
        Edge::VMin => [t, v.domain()[0]],
        Edge::VMax => [t, v.domain()[1]],
    }
}
fn sample(s: &Surface, e: Edge, t: f64, order: usize) -> Result<crate::Jet, Error> {
    let [u, v] = uv(s, e, t);
    s.jet_ordered(u, v, order)
}
fn audit(a: &crate::Jet, b: &crate::Jet, order: usize) -> Result<OrderedSeamReport, Error> {
    let alignment = if order == 0 {
        NormalAlignment::Same
    } else {
        let x = crate::cross(a[1][0], a[0][1]);
        let y = crate::cross(b[1][0], b[0][1]);
        if x.into_iter().zip(y).map(|(x, y)| x * y).sum::<f64>() >= 0. {
            NormalAlignment::Same
        } else {
            NormalAlignment::Opposite
        }
    };
    compare_ordered(a, b, alignment, order)
}
#[derive(Default)]
struct Audit {
    gap: f64,
    angle: f64,
    shape: f64,
}
impl Audit {
    fn add(&mut self, r: OrderedSeamReport) {
        self.gap = self.gap.max(r.position_gap_mm);
        self.angle = self.angle.max(r.normal_angle_deg.unwrap_or(0.));
        self.shape = self.shape.max(r.shape_operator_gap.unwrap_or(0.));
    }
    fn verify(
        &self,
        boundary: Option<usize>,
        half: Option<usize>,
        order: usize,
    ) -> Result<(), FanMatchError> {
        if self.gap > GAP_MM || self.angle > ANGLE || self.shape > SHAPE {
            return Err(FanMatchError::Residual {
                boundary,
                half,
                gap_mm: self.gap,
                normal_angle_deg: (order > 0).then_some(self.angle),
                shape_operator_gap: (order > 1).then_some(self.shape),
            });
        }
        Ok(())
    }
}
fn elevate(mut s: Surface, dir: Direction, target: usize) -> Result<Surface, Error> {
    loop {
        let d = if dir == Direction::U {
            s.axes().0.degree()
        } else {
            s.axes().1.degree()
        };
        if d >= target {
            return Ok(s);
        }
        let polynomial = s.weights().iter().all(|&w| w == 1.);
        s = elevate_degree(&s, dir)?;
        if polynomial {
            s = canonical_unit(s)?;
        }
    }
}
fn restricted_neighbor(m: EdgeMatch<'_>) -> Result<Surface, Error> {
    let mut bounds = [m.neighbor.axes().0.domain(), m.neighbor.axes().1.domain()];
    bounds[usize::from(matches!(m.neighbor_edge, Edge::UMin | Edge::UMax))] = m.neighbor_span;
    let s = restrict_surface(m.neighbor, bounds)?;
    if m.neighbor.weights().iter().all(|&w| w == 1.) {
        canonical_unit(s)
    } else {
        Ok(s)
    }
}
fn map_identity() -> TransverseMap {
    TransverseMap {
        scale: 1.,
        acceleration: 0.,
        jerk: 0.,
    }
}

/// Solve a compatible fixed-weight rational, bounded multi-span, projected-straight
/// corner fan with 3–8 patches, per-original-boundary G0/G1/G2 choices,
/// and per-spoke G0/G1/G2 choices. All external source poles and all
/// candidate outer rows and original center are hard locked. Exact
/// degree elevation and exact knot insertion align connected seams before one canonical
/// SplineNetwork solve. Incompatible homogeneous seam denominators, excessive multispan or infeasible
/// extraordinary junctions reject; no continuity downgrade.
pub fn match_corner_fan_neighbors(
    fill: &NSidedFill,
    matches: &[FanEdgeMatch<'_>],
    spoke_orders: &[usize],
    normal: Point,
) -> Result<MatchedCornerFan, FanMatchError> {
    let n = fill.patches.len();
    let len = crate::norm(normal);
    if !(3..=MAX_EDGES).contains(&n)
        || fill.split_parameters.len() != n
        || spoke_orders.len() != n
        || spoke_orders.iter().any(|&o| o > 2)
        || matches.is_empty() && spoke_orders.iter().all(|&order| order == 0)
        || matches.len() > n
        || !len.is_finite()
        || len <= 0.
    {
        return Err(invalid(None, "fan size, normal or continuity orders"));
    }
    let direction = normal.map(|x| x / len);
    let mut used = BTreeSet::new();
    let mut degree = 5;
    let mut sources = Vec::new();
    let mut max_input_boundary_gap_mm = 0.0_f64;
    for m in matches {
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
                "duplicate, invalid half edge or different requested half orders",
            ));
        }
        for (h, m) in m.halves.iter().copied().enumerate() {
            let s = restricted_neighbor(m)?;
            if !admitted_fixed_weights(&s) {
                return Err(unsupported(
                    Some(i),
                    "bounded positive-weight source interval degree <=6 and at most four spans per axis required",
                ));
            }
            let a = if matches!(m.neighbor_edge, Edge::UMin | Edge::UMax) {
                s.axes().1
            } else {
                s.axes().0
            };
            degree = degree.max(a.degree());
            let patch = &fill.patches[(i + h) % n].surface;
            let ar = along(patch, m.candidate_edge);
            let mut gap = 0.0_f64;
            for f in audit_fractions(
                &[
                    (along_axis(patch, m.candidate_edge), false),
                    (along_axis(&s, m.neighbor_edge), m.reverse),
                ],
                STATIONS,
            ) {
                let x = sample(patch, m.candidate_edge, parameter(ar, f), 0)?[0][0];
                let y = sample(
                    m.neighbor,
                    m.neighbor_edge,
                    parameter(m.neighbor_span, if m.reverse { 1. - f } else { f }),
                    0,
                )?[0][0];
                gap = gap.max(crate::distance(x, y));
            }
            if gap > GAP_MM {
                return Err(FanMatchError::BoundaryGap {
                    boundary: i,
                    half: h,
                    gap_mm: gap,
                });
            }
            max_input_boundary_gap_mm = max_input_boundary_gap_mm.max(gap);
            sources.push(s);
        }
    }
    // At each original vertex two source halves belong to the same
    // regular fan patch. At each original edge midpoint the two halves
    // meet across a spoke; only its selected continuity constrains both.
    use super::corner_diagnostics::{corner_mismatch, CornerMismatch};
    let by_index = |idx| matches.iter().find(|m| m.boundary_index == idx);
    for (i, &spoke_order) in spoke_orders.iter().enumerate() {
        for (a, ha, b, hb, end, limit) in [
            (i, 0, (i + n - 1) % n, 1, 0, 2),
            (i, 0, i, 1, 1, spoke_order),
        ] {
            let (Some(a_match), Some(b_match)) = (by_index(a), by_index(b)) else {
                continue;
            };
            let x = a_match.halves[ha];
            let y = b_match.halves[hb];
            let order = x.order.min(y.order).min(limit);
            if order == 0 {
                continue;
            }
            let jx = super::corner_diagnostics::edge_endpoint_jet(&x, end as f64, order)?;
            let jy = super::corner_diagnostics::edge_endpoint_jet(&y, end as f64, order)?;
            if let Some(conflict) = corner_mismatch(&jx, &jy, order)? {
                let (source_gap, unavoidable_gap, curvature) = match conflict {
                    CornerMismatch::Angular {
                        source_gap,
                        lower_bound,
                    } => (source_gap, lower_bound, false),
                    CornerMismatch::Curvature {
                        source_gap,
                        lower_bound,
                    } => (source_gap, lower_bound, true),
                };
                return Err(FanMatchError::CornerConflict {
                    boundary_a: a,
                    boundary_b: b,
                    source_gap,
                    unavoidable_gap,
                    curvature,
                });
            }
        }
    }
    for b in &fill.patches {
        if !admitted_fixed_weights(&b.surface) {
            return Err(unsupported(
                None,
                "bounded positive-weight fan degree <=6 and at most four spans per axis required",
            ));
        }
        degree = degree
            .max(b.surface.axes().0.degree())
            .max(b.surface.axes().1.degree());
    }
    let fail = |cause| FanMatchError::Solve {
        cause,
        max_input_boundary_gap_mm,
    };
    let mut surfaces = Vec::new();
    let mut width = 1.0_f64;
    for b in &fill.patches {
        let s = elevate(
            elevate(b.surface.clone(), Direction::U, degree)?,
            Direction::V,
            degree,
        )?;
        for &p in s.poles() {
            width = width.max(crate::distance(p, fill.center_mm));
        }
        surfaces.push(s);
    }
    if !width.is_finite() || width > 1e3 {
        return Err(unsupported(None, "fan width budget"));
    }
    let mut seams = Vec::new();
    let mut maps = Vec::new();
    let mut shears = Vec::new();
    for (i, &order) in spoke_orders.iter().enumerate() {
        let j = (i + 1) % n;
        let (map, shear) = if order == 0 {
            (map_identity(), [0.; 2])
        } else {
            seam_map(&surfaces[i], &surfaces[j], direction, width).map_err(fail)?
        };
        seams.push(Seam {
            a: EdgeRef {
                patch: i,
                edge: Edge::UMax,
            },
            b: EdgeRef {
                patch: j,
                edge: Edge::VMax,
            },
            reverse: false,
            order,
            widths: [width; 2],
        });
        maps.push(map);
        shears.push(shear);
    }
    let mut source_iter = sources.into_iter();
    for m in matches {
        for (h, x) in m.halves.iter().copied().enumerate() {
            let s = source_iter
                .next()
                .ok_or(invalid(Some(m.boundary_index), "missing restricted source"))?;
            let axis = if matches!(x.neighbor_edge, Edge::UMin | Edge::UMax) {
                Direction::V
            } else {
                Direction::U
            };
            let source_index = surfaces.len();
            surfaces.push(elevate(s, axis, degree)?);
            seams.push(Seam {
                a: EdgeRef {
                    patch: (m.boundary_index + h) % n,
                    edge: x.candidate_edge,
                },
                b: EdgeRef {
                    patch: source_index,
                    edge: x.neighbor_edge,
                },
                reverse: x.reverse,
                order: x.order,
                widths: x.widths,
            });
            maps.push(x.map);
            shears.push(x.shear);
        }
    }
    // Refine only actual connected seam axes; preserve every native domain.
    let surfaces = align_fan_spaces(surfaces, &seams).map_err(fail)?;
    for (i, seam) in seams.iter().enumerate() {
        if shears[i] == [0.; 2] {
            if let Some(gap) =
                super::fan_spaces::denominator_residual(&surfaces, seam, maps[i]).map_err(fail)?
            {
                if gap > 1e-12 {
                    return Err(FanMatchError::DenominatorConflict {
                        seam_index: i,
                        requested_order: seam.order,
                        max_normalized_weight_jet_gap: gap,
                        target: 1e-12,
                    });
                }
            }
        }
    }
    let mut locks = Vec::new();
    for (i, s) in surfaces.iter().enumerate() {
        let (nu, nv) = (s.axes().0.pole_count(), s.axes().1.pole_count());
        for v in 0..nv {
            for u in 0..nu {
                if i >= n || u == 0 || v == 0 || (u + 1 == nu && v + 1 == nv) {
                    locks.push(Edit::Pole {
                        patch: i,
                        u,
                        v,
                        target: s.poles()[v * nu + u],
                    });
                }
            }
        }
    }
    let network =
        SplineNetwork::new_variable_shear(surfaces, seams, maps, shears, true).map_err(fail)?;
    let solved = network.propose_fixed_poles(&locks).map_err(fail)?;
    let mut patches = Vec::new();
    let mut max_boundary_gap_mm = 0.0_f64;
    let mut max_center_gap_mm = 0.0_f64;
    let mut max_neighbor_pole_gap_mm = 0.0_f64;
    for (i, s) in solved.surfaces.iter().enumerate() {
        if i >= n {
            for (&p, &q) in s.poles().iter().zip(network.surfaces()[i].poles()) {
                max_neighbor_pole_gap_mm = max_neighbor_pole_gap_mm.max(crate::distance(p, q));
            }
            continue;
        }
        for e in [Edge::UMin, Edge::VMin] {
            let old = &fill.patches[i].surface;
            let a = along(old, e);
            let b = along(s, e);
            for f in audit_fractions(
                &[(along_axis(old, e), false), (along_axis(s, e), false)],
                STATIONS,
            ) {
                max_boundary_gap_mm = max_boundary_gap_mm.max(crate::distance(
                    sample(old, e, parameter(a, f), 0)?[0][0],
                    sample(s, e, parameter(b, f), 0)?[0][0],
                ));
            }
        }
        let center = s.jet_ordered(s.axes().0.domain()[1], s.axes().1.domain()[1], 0)?[0][0];
        max_center_gap_mm = max_center_gap_mm.max(crate::distance(center, fill.center_mm));
        let c = certify_rational_surface_normal(s, direction)?;
        patches.push(BoundaryPatch {
            surface: s.clone(),
            projected_normal_lower_bound: c.lower_bound,
        });
    }
    let max_lock_gap = max_boundary_gap_mm
        .max(max_center_gap_mm)
        .max(max_neighbor_pole_gap_mm);
    if max_lock_gap > GAP_MM {
        return Err(FanMatchError::Residual {
            boundary: None,
            half: None,
            gap_mm: max_lock_gap,
            normal_angle_deg: None,
            shape_operator_gap: None,
        });
    }
    let mut spokes = Vec::new();
    for (i, &order) in spoke_orders.iter().enumerate() {
        let a = &patches[i].surface;
        let b = &patches[(i + 1) % n].surface;
        let ar = along(a, Edge::UMax);
        let br = along(b, Edge::VMax);
        let mut v = Audit::default();
        let fractions = audit_fractions(
            &[
                (along_axis(a, Edge::UMax), false),
                (along_axis(b, Edge::VMax), false),
            ],
            STATIONS,
        );
        let stations = fractions.len();
        for f in fractions {
            v.add(audit(
                &sample(a, Edge::UMax, parameter(ar, f), order)?,
                &sample(b, Edge::VMax, parameter(br, f), order)?,
                order,
            )?);
        }
        v.verify(None, Some(i), order)?;
        spokes.push(FanSpokeReport {
            spoke_index: i,
            requested_order: order,
            max_gap_mm: v.gap,
            max_normal_angle_deg: (order > 0).then_some(v.angle),
            max_shape_operator_gap: (order > 1).then_some(v.shape),
            stations,
        });
    }
    let mut edges = Vec::new();
    for m in matches {
        let mut halves = Vec::new();
        for (h, x) in m.halves.iter().copied().enumerate() {
            let s = &patches[(m.boundary_index + h) % n].surface;
            let mut v = Audit::default();
            let fractions = audit_fractions(&[(along_axis(s, x.candidate_edge), false)], STATIONS);
            let stations = fractions.len();
            for f in fractions {
                let a = sample(
                    s,
                    x.candidate_edge,
                    parameter(along(s, x.candidate_edge), f),
                    x.order,
                )?;
                let b = sample(
                    x.neighbor,
                    x.neighbor_edge,
                    parameter(x.neighbor_span, if x.reverse { 1. - f } else { f }),
                    x.order,
                )?;
                v.add(audit(&a, &b, x.order)?);
            }
            v.verify(Some(m.boundary_index), Some(h), x.order)?;
            halves.push(EdgeMatchReport {
                candidate_edge: x.candidate_edge,
                neighbor_edge: x.neighbor_edge,
                neighbor_span: x.neighbor_span,
                reverse: x.reverse,
                requested_order: x.order,
                max_gap_mm: v.gap,
                max_normal_angle_deg: (x.order > 0).then_some(v.angle),
                max_shape_operator_gap: (x.order > 1).then_some(v.shape),
                stations,
            });
        }
        edges.push(FanEdgeContinuityReport {
            boundary_index: m.boundary_index,
            requested_order: m.halves[0].order,
            halves: halves
                .try_into()
                .map_err(|_| invalid(Some(m.boundary_index), "missing half report"))?,
        });
    }
    Ok(MatchedCornerFan {
        patches,
        edges,
        spokes,
        max_boundary_gap_mm,
        max_center_gap_mm,
        max_neighbor_pole_gap_mm,
    })
}
