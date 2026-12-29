//! Match one candidate patch to explicitly selected native full or partial
//! isoparametric neighboring edges. Original neighbors remain immutable.
use super::*;
use crate::{
    differential::{compare_ordered, NormalAlignment},
    network::{Edge, EdgeRef, Edit, NetworkError, Seam},
    refine::{align_mixed_network, elevate_degree, restrict_surface, Direction},
    spline_network::{SplineNetwork, TransverseMap},
};
use std::collections::BTreeSet;

#[derive(Clone, Copy, Debug)]
pub struct EdgeMatch<'a> {
    pub candidate_edge: Edge,
    pub neighbor: &'a Surface,
    pub neighbor_edge: Edge,
    /// Selected interval in the original neighbor's native along domain.
    pub neighbor_span: [f64; 2],
    pub reverse: bool,
    pub order: usize,
    pub widths: [f64; 2],
    pub map: TransverseMap,
    pub shear: [f64; 2],
}
impl<'a> EdgeMatch<'a> {
    pub fn new(
        candidate_edge: Edge,
        neighbor: &'a Surface,
        neighbor_edge: Edge,
        neighbor_span: [f64; 2],
        reverse: bool,
        order: usize,
    ) -> Self {
        Self {
            candidate_edge,
            neighbor,
            neighbor_edge,
            neighbor_span,
            reverse,
            order,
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
pub struct EdgeMatchReport {
    pub candidate_edge: Edge,
    pub neighbor_edge: Edge,
    pub neighbor_span: [f64; 2],
    pub reverse: bool,
    pub requested_order: usize,
    pub max_gap_mm: f64,
    pub max_normal_angle_deg: Option<f64>,
    pub max_shape_operator_gap: Option<f64>,
    pub stations: usize,
}
#[derive(Clone, Debug, PartialEq)]
pub struct MatchedBoundary {
    pub patch: BoundaryPatch,
    pub edges: Vec<EdgeMatchReport>,
    pub max_protected_edge_gap_mm: f64,
    pub bridge_regularity: Option<BridgeRegularityCertificate>,
}

fn along(s: &Surface, e: Edge) -> [f64; 2] {
    let (u, v) = s.axes();
    match e {
        Edge::UMin | Edge::UMax => v.domain(),
        _ => u.domain(),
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
fn parameter(r: [f64; 2], f: f64) -> f64 {
    if f == 0. {
        r[0]
    } else if f == 1. {
        r[1]
    } else {
        r[0] + (r[1] - r[0]) * f
    }
}
fn restrict_neighbor(m: EdgeMatch<'_>) -> Result<Surface, NetworkError> {
    let (u, v) = m.neighbor.axes();
    let mut rect = [u.domain(), v.domain()];
    let k = match m.neighbor_edge {
        Edge::UMin | Edge::UMax => 1,
        _ => 0,
    };
    rect[k] = m.neighbor_span;
    restrict_surface(m.neighbor, rect).map_err(NetworkError::Geometry)
}
fn border(u: usize, v: usize, nu: usize, nv: usize, selected: &BTreeSet<Edge>) -> bool {
    (u == 0 && !selected.contains(&Edge::UMin))
        || (u + 1 == nu && !selected.contains(&Edge::UMax))
        || (v == 0 && !selected.contains(&Edge::VMin))
        || (v + 1 == nv && !selected.contains(&Edge::VMax))
}
fn normal_alignment(a: &crate::Jet, b: &crate::Jet) -> NormalAlignment {
    let x = crate::cross(a[1][0], a[0][1]);
    let y = crate::cross(b[1][0], b[0][1]);
    if x.into_iter().zip(y).map(|(a, b)| a * b).sum::<f64>() >= 0. {
        NormalAlignment::Same
    } else {
        NormalAlignment::Opposite
    }
}

/// Solve requested continuity on up to four distinct native candidate
/// edges against fixed neighbor full/partial isoparametric boundary
/// intervals. Exact surface restriction, degree elevation and knot
/// union align bases. Existing native network solver handles admitted
/// rational denominator compatibility and specified local maps.
/// All unselected candidate edges and every neighbor pole are hard
/// locked. Independent source-space samples validate each seam.
/// Free-form trim pcurves and automatic nonlinear map discovery are
/// separate future capabilities, not silently approximated here.
pub fn match_boundary_neighbors(
    candidate: &Surface,
    matches: &[EdgeMatch<'_>],
    normal_direction: Point,
) -> Result<MatchedBoundary, NetworkError> {
    match_boundary_neighbors_impl(candidate, matches, normal_direction, false, &[])
}

pub(super) fn match_boundary_neighbors_impl(
    candidate: &Surface,
    matches: &[EdgeMatch<'_>],
    normal_direction: Point,
    lock_all_boundaries: bool,
    free_generated_sides: &[Edge],
) -> Result<MatchedBoundary, NetworkError> {
    if matches.is_empty() || matches.len() > 4 {
        return Err(NetworkError::InvalidInput);
    }
    // Exact Hermite rows are preferred only for the separately certified
    // two-real-vertical-neighbor profile. A failed admission continues
    // with the same requested order through the existing network solver.
    if lock_all_boundaries && free_generated_sides == [Edge::UMin, Edge::UMax] && matches.len() == 2
    {
        if let Ok(d) = bridge_opposite_vertical_neighbors(candidate, matches, normal_direction) {
            return Ok(MatchedBoundary {
                patch: d.patch,
                edges: d.edges,
                max_protected_edge_gap_mm: d.max_protected_edge_gap_mm,
                bridge_regularity: Some(d.regularity),
            });
        }
    }
    let mut selected = BTreeSet::new();
    let mut surfaces = Vec::with_capacity(matches.len() + 1);
    let mut refined = candidate.clone();
    for dir in [Direction::U, Direction::V] {
        loop {
            let degree = match dir {
                Direction::U => refined.axes().0.degree(),
                Direction::V => refined.axes().1.degree(),
            };
            if degree >= 5 {
                break;
            }
            refined = elevate_degree(&refined, dir).map_err(NetworkError::Geometry)?;
        }
    }
    surfaces.push(refined);
    let mut seams = Vec::new();
    let mut maps = Vec::new();
    let mut shears = Vec::new();
    for (i, m) in matches.iter().copied().enumerate() {
        if m.order > 2 || !selected.insert(m.candidate_edge) {
            return Err(NetworkError::InvalidInput);
        }
        surfaces.push(restrict_neighbor(m)?);
        seams.push(Seam {
            a: EdgeRef {
                patch: 0,
                edge: m.candidate_edge,
            },
            b: EdgeRef {
                patch: i + 1,
                edge: m.neighbor_edge,
            },
            reverse: m.reverse,
            order: m.order,
            widths: m.widths,
        });
        maps.push(m.map);
        shears.push(m.shear);
    }
    let aligned = align_mixed_network(&surfaces, &seams)?;
    if free_generated_sides.iter().any(|e| selected.contains(e)) {
        return Err(NetworkError::InvalidInput);
    }
    let mut unlocked_edges = if lock_all_boundaries {
        BTreeSet::new()
    } else {
        selected.clone()
    };
    unlocked_edges.extend(free_generated_sides.iter().copied());
    let mut locks = Vec::new();
    for (patch, s) in aligned.iter().enumerate() {
        let nu = s.axes().0.pole_count();
        let nv = s.axes().1.pole_count();
        for v in 0..nv {
            for u in 0..nu {
                if patch != 0 || border(u, v, nu, nv, &unlocked_edges) {
                    locks.push(Edit::Pole {
                        patch,
                        u,
                        v,
                        target: s.poles()[v * nu + u],
                    });
                }
            }
        }
    }
    let network = SplineNetwork::new_variable_shear(aligned, seams, maps, shears, true)?;
    let solved = network.propose(&locks)?;
    let surface = solved.surfaces[0].clone();
    let strict = if lock_all_boundaries {
        crate::differential::certify_composed_trim_normal(&surface, normal_direction)
    } else {
        certify_rational_surface_normal(&surface, normal_direction)
    };
    let (bound, bridge_regularity) = match strict {
        Ok(cert) => (cert.lower_bound, None),
        Err(e) if free_generated_sides == [Edge::UMin, Edge::UMax] => {
            let certificate = certify_boundary_degenerate_bridge(&surface, normal_direction)
                .map_err(|_| NetworkError::Geometry(e))?;
            (certificate.projected_normal_lower_bound, Some(certificate))
        }
        Err(e) => return Err(NetworkError::Geometry(e)),
    };
    const STATIONS: usize = 33;
    let mut reports = Vec::with_capacity(matches.len());
    for m in matches {
        let cr = along(&surface, m.candidate_edge);
        let mut gap = 0.0_f64;
        let mut angle = 0.0_f64;
        let mut curvature = 0.0_f64;
        for i in 0..STATIONS {
            let f = i as f64 / (STATIONS - 1) as f64;
            let [a, b] = uv(&surface, m.candidate_edge, parameter(cr, f));
            let [c, d] = uv(
                m.neighbor,
                m.neighbor_edge,
                parameter(m.neighbor_span, if m.reverse { 1. - f } else { f }),
            );
            let x = surface
                .jet_ordered(a, b, m.order)
                .map_err(NetworkError::Geometry)?;
            let y = m
                .neighbor
                .jet_ordered(c, d, m.order)
                .map_err(NetworkError::Geometry)?;
            let alignment = if m.order > 0 {
                normal_alignment(&x, &y)
            } else {
                NormalAlignment::Same
            };
            let q = compare_ordered(&x, &y, alignment, m.order).map_err(NetworkError::Geometry)?;
            gap = gap.max(q.position_gap_mm);
            if let Some(a) = q.normal_angle_deg {
                angle = angle.max(a);
            }
            if let Some(c) = q.shape_operator_gap {
                curvature = curvature.max(c);
            }
        }
        if gap > 1e-8 || angle > 0.1 || curvature > 1e-7 {
            return Err(NetworkError::Validation);
        }
        reports.push(EdgeMatchReport {
            candidate_edge: m.candidate_edge,
            neighbor_edge: m.neighbor_edge,
            neighbor_span: m.neighbor_span,
            reverse: m.reverse,
            requested_order: m.order,
            max_gap_mm: gap,
            max_normal_angle_deg: (m.order > 0).then_some(angle),
            max_shape_operator_gap: (m.order > 1).then_some(curvature),
            stations: STATIONS,
        });
    }
    let mut protected_gap = 0.0_f64;
    for e in [Edge::UMin, Edge::UMax, Edge::VMin, Edge::VMax] {
        if unlocked_edges.contains(&e) {
            continue;
        }
        let ar = along(candidate, e);
        let br = along(&surface, e);
        for i in 0..STATIONS {
            let f = i as f64 / (STATIONS - 1) as f64;
            let [a, b] = uv(candidate, e, parameter(ar, f));
            let [c, d] = uv(&surface, e, parameter(br, f));
            let x = candidate
                .jet_ordered(a, b, 0)
                .map_err(NetworkError::Geometry)?[0][0];
            let y = surface
                .jet_ordered(c, d, 0)
                .map_err(NetworkError::Geometry)?[0][0];
            let gap = crate::norm(std::array::from_fn(|k| x[k] - y[k]));
            if !gap.is_finite() {
                return Err(NetworkError::Validation);
            }
            protected_gap = protected_gap.max(gap);
        }
    }
    if protected_gap > 1e-8 {
        return Err(NetworkError::Validation);
    }
    Ok(MatchedBoundary {
        patch: BoundaryPatch {
            surface,
            projected_normal_lower_bound: bound,
        },
        edges: reports,
        max_protected_edge_gap_mm: protected_gap,
        bridge_regularity,
    })
}
