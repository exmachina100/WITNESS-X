//! One hard mapped-guide solve across a connected native spline network.
//! Exterior control rows are immutable; internal seams may move but their
//! compatible affine parametric equations remain simultaneous hard rows.
use super::*;
use crate::{
    differential::{compare_ordered, NormalAlignment},
    network::{Edge, EdgeRef, Seam},
    refine::align_mixed_network,
};
use std::collections::BTreeSet;

#[derive(Clone, Copy, Debug)]
pub struct NetworkSurfaceGuide<'a> {
    pub patch: usize,
    pub guide: SurfaceGuide<'a>,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NetworkGuideReport {
    pub guide_index: usize,
    pub patch: usize,
    pub report: GuideReport,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NetworkGuideSeamReport {
    pub a: EdgeRef,
    pub b: EdgeRef,
    pub requested_order: usize,
    pub max_gap_mm: f64,
    pub max_normal_angle_deg: Option<f64>,
    pub max_shape_operator_gap: Option<f64>,
    pub stations: usize,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NetworkGuideFit {
    pub patches: Vec<BoundaryPatch>,
    pub guides: Vec<NetworkGuideReport>,
    pub seams: Vec<NetworkGuideSeamReport>,
    pub max_outer_gap_mm: f64,
    /// Independent native derivative-jet difference across protected
    /// exterior rows, through the requested external continuity order.
    pub max_outer_jet_gap: f64,
    pub max_seam_residual: f64,
    pub max_protected_boundary_pole_displacement_mm: f64,
    pub rank: usize,
    pub options: GuideOptions,
}
#[derive(Clone, Debug, PartialEq)]
pub enum NetworkGuideFitError {
    Guide(GuideFitError),
    Seam {
        seam_index: usize,
        requested_order: usize,
        max_gap_mm: f64,
        max_normal_angle_deg: Option<f64>,
        max_shape_operator_gap: Option<f64>,
    },
    Exterior {
        patch: usize,
        edge: Edge,
        max_gap_mm: f64,
        max_jet_gap: f64,
    },
}
impl From<GuideFitError> for NetworkGuideFitError {
    fn from(value: GuideFitError) -> Self {
        Self::Guide(value)
    }
}
const MAX_NETWORK_PATCHES: usize = 8;
pub(super) const MAX_NETWORK_POLES: usize = 256;
pub(super) const EDGES: [Edge; 4] = [Edge::UMin, Edge::UMax, Edge::VMin, Edge::VMax];

pub(super) fn solve_error(cause: NetworkError, seed_gap: f64) -> NetworkGuideFitError {
    GuideFitError::Solve {
        cause,
        max_seed_guide_gap_mm: seed_gap,
    }
    .into()
}
pub(super) fn external(used: &BTreeSet<EdgeRef>, patch: usize, edge: Edge) -> bool {
    !used.contains(&EdgeRef { patch, edge })
}
pub(super) fn protected_outer(
    orders: [usize; 4],
    used: &BTreeSet<EdgeRef>,
    patch: usize,
    u: usize,
    v: usize,
    nu: usize,
    nv: usize,
) -> bool {
    let distances = [u, nu - u - 1, v, nv - v - 1];
    EDGES
        .iter()
        .enumerate()
        .any(|(i, &e)| external(used, patch, e) && distances[i] <= orders[i])
}
pub(super) fn validate_graph(
    count: usize,
    seams: &[Seam],
) -> Result<BTreeSet<EdgeRef>, GuideFitError> {
    if !(2..=MAX_NETWORK_PATCHES).contains(&count) || seams.is_empty() || seams.len() > 2 * count {
        return Err(invalid("network patch or seam count", count as f64));
    }
    let mut used = BTreeSet::new();
    for s in seams {
        if s.a.patch >= count
            || s.b.patch >= count
            || s.a.patch == s.b.patch
            || s.order > 2
            || !s.widths.iter().all(|x| (1e-3..=1e3).contains(x))
            || !used.insert(s.a)
            || !used.insert(s.b)
        {
            return Err(invalid("network seam topology or order", s.order as f64));
        }
    }
    let mut connected = BTreeSet::from([0]);
    for _ in 0..count {
        for s in seams {
            if connected.contains(&s.a.patch) || connected.contains(&s.b.patch) {
                connected.insert(s.a.patch);
                connected.insert(s.b.patch);
            }
        }
    }
    if connected.len() != count {
        return Err(unsupported(
            "disconnected guide network",
            connected.len() as f64,
        ));
    }
    Ok(used)
}
fn validate_local(s: &Surface, g: SurfaceGuide<'_>) -> Result<(), GuideFitError> {
    let [lo, hi] = axis(s, g.direction).domain();
    let [a, b] = axis(s, other(g.direction)).domain();
    if !(a < g.fixed && g.fixed < b) {
        return Err(invalid("fixed interior parameter", g.fixed));
    }
    if !(lo <= g.span[0] && g.span[0] < g.span[1] && g.span[1] <= hi) {
        return Err(invalid("guide native span", g.span[1] - g.span[0]));
    }
    let [a, b] = g.curve.axis().domain();
    let ends = gap(
        g.curve.jet_ordered(a, 0).map_err(geo("guide start"))?[0],
        g.curve.jet_ordered(b, 0).map_err(geo("guide end"))?[0],
    );
    if ends <= 1e-12 {
        return Err(unsupported("closed iso guide endpoint gap mm", ends));
    }
    Ok(())
}
pub(super) fn prepare_patch(
    seed: &Surface,
    local: &[SurfaceGuide<'_>],
    floor: usize,
    orders: [usize; 4],
    patch: usize,
    used: &BTreeSet<EdgeRef>,
) -> Result<Surface, GuideFitError> {
    let mut s = seed.clone();
    for dir in [Direction::U, Direction::V] {
        let i = if dir == Direction::U { 0 } else { 2 };
        let lock_depth = (if external(used, patch, EDGES[i]) {
            orders[i] + 1
        } else {
            0
        }) + (if external(used, patch, EDGES[i + 1]) {
            orders[i + 1] + 1
        } else {
            0
        });
        let degree = local
            .iter()
            .filter(|g| g.direction == dir)
            .map(|g| g.curve.axis().degree())
            .chain([axis(seed, dir).degree(), floor, lock_depth])
            .max()
            .unwrap_or(floor);
        if degree > 6 {
            return Err(unsupported(
                "network projected-normal degree budget",
                degree as f64,
            ));
        }
        s = elevate(s, dir, degree)?;
    }
    for (i, &g) in local.iter().enumerate() {
        validate_local(seed, g)?;
        let d = axis(&s, g.direction).degree();
        let target = elevate(map_guide(g)?, Direction::U, d)?;
        s = add_knots(s, g.direction, &interior_groups(target.axes().0))?;
        s = add_knots(s, g.direction, &[(g.span[0], d - 1), (g.span[1], d - 1)])?;
        if local[..i]
            .iter()
            .any(|p| p.direction == g.direction && p.fixed != g.fixed)
        {
            s = add_knots(s, other(g.direction), &[(g.fixed, 1)])?;
        }
    }
    Ok(s)
}

#[derive(Clone, Copy)]
struct Endpoint {
    guide: usize,
    edge: EdgeRef,
    along: f64,
    target: Point,
}
fn boundary_endpoint(s: &Surface, ng: NetworkSurfaceGuide<'_>, t: f64) -> Option<(EdgeRef, f64)> {
    let g = ng.guide;
    let [lo, hi] = axis(s, g.direction).domain();
    let edge = match (g.direction, t == lo, t == hi) {
        (Direction::U, true, _) => Edge::UMin,
        (Direction::U, _, true) => Edge::UMax,
        (Direction::V, true, _) => Edge::VMin,
        (Direction::V, _, true) => Edge::VMax,
        _ => return None,
    };
    let [a, b] = axis(s, other(g.direction)).domain();
    Some((
        EdgeRef {
            patch: ng.patch,
            edge,
        },
        (g.fixed - a) / (b - a),
    ))
}
fn conflicts(
    seeds: &[Surface],
    seams: &[Seam],
    guides: &[NetworkSurfaceGuide<'_>],
    used: &BTreeSet<EdgeRef>,
) -> Result<(), GuideFitError> {
    let targets = guides
        .iter()
        .map(|g| map_guide(g.guide))
        .collect::<Result<Vec<_>, _>>()?;
    let mut hits = Vec::new();
    for (i, &ng) in guides.iter().enumerate() {
        let g = ng.guide;
        let seed = &seeds[ng.patch];
        for t in g.span {
            if let Some((edge, along)) = boundary_endpoint(seed, ng, t) {
                let target = targets[i]
                    .jet_ordered(t, 0., 0)
                    .map_err(geo("network guide endpoint"))?[0][0];
                if external(used, edge.patch, edge.edge) {
                    let [u, v] = uv(g, t);
                    let before = seed
                        .jet_ordered(u, v, 0)
                        .map_err(geo("network fixed exterior endpoint"))?[0][0];
                    let d = gap(before, target);
                    if d > SOLVE_CONFLICT_TOL_MM {
                        return Err(GuideFitError::Conflict {
                            guide_a: i,
                            guide_b: None,
                            max_gap_mm: d,
                            target_mm: SOLVE_CONFLICT_TOL_MM,
                        });
                    }
                }
                hits.push(Endpoint {
                    guide: i,
                    edge,
                    along,
                    target,
                });
            }
        }
        for (j, prev) in guides[..i].iter().enumerate() {
            let p = prev.guide;
            if ng.patch == prev.patch
                && p.direction != g.direction
                && (p.span[0]..=p.span[1]).contains(&g.fixed)
                && (g.span[0]..=g.span[1]).contains(&p.fixed)
            {
                let a = targets[i]
                    .jet_ordered(p.fixed, 0., 0)
                    .map_err(geo("network crossing guide"))?[0][0];
                let b = targets[j]
                    .jet_ordered(g.fixed, 0., 0)
                    .map_err(geo("network crossing guide"))?[0][0];
                let d = gap(a, b);
                if d > SOLVE_CONFLICT_TOL_MM {
                    return Err(GuideFitError::Conflict {
                        guide_a: i,
                        guide_b: Some(j),
                        max_gap_mm: d,
                        target_mm: SOLVE_CONFLICT_TOL_MM,
                    });
                }
            }
        }
    }
    // An internal seam is free to move, but two mapped guide endpoints
    // targeting the same oriented seam station must prescribe one position.
    for s in seams {
        for a in hits.iter().filter(|p| p.edge == s.a) {
            for b in hits.iter().filter(|p| p.edge == s.b) {
                let f = if s.reverse { 1. - b.along } else { b.along };
                if (a.along - f).abs() <= 1e-12 {
                    let d = gap(a.target, b.target);
                    if d > SOLVE_CONFLICT_TOL_MM {
                        return Err(GuideFitError::Conflict {
                            guide_a: a.guide,
                            guide_b: Some(b.guide),
                            max_gap_mm: d,
                            target_mm: SOLVE_CONFLICT_TOL_MM,
                        });
                    }
                }
            }
        }
    }
    Ok(())
}
pub(super) fn edge_uv(s: &Surface, e: Edge, t: f64) -> [f64; 2] {
    let u = s.axes().0.domain();
    let v = s.axes().1.domain();
    match e {
        Edge::UMin => [u[0], mapped(v, t)],
        Edge::UMax => [u[1], mapped(v, t)],
        Edge::VMin => [mapped(u, t), v[0]],
        Edge::VMax => [mapped(u, t), v[1]],
    }
}
pub(super) fn verify_seam(
    surfaces: &[Surface],
    seam: Seam,
    index: usize,
    stations: usize,
) -> Result<NetworkGuideSeamReport, NetworkGuideFitError> {
    let a = &surfaces[seam.a.patch];
    let b = &surfaces[seam.b.patch];
    let mut position = 0.0_f64;
    let mut angle = 0.0_f64;
    let mut shape = 0.0_f64;
    for i in 0..stations {
        let f = i as f64 / (stations - 1) as f64;
        let [u, v] = edge_uv(a, seam.a.edge, f);
        let [x, y] = edge_uv(b, seam.b.edge, if seam.reverse { 1. - f } else { f });
        let ja = a
            .jet_ordered(u, v, seam.order)
            .map_err(geo("network seam source A"))?;
        let jb = b
            .jet_ordered(x, y, seam.order)
            .map_err(geo("network seam source B"))?;
        let alignment = if seam.order == 0
            || dot(
                crate::cross(ja[1][0], ja[0][1]),
                crate::cross(jb[1][0], jb[0][1]),
            ) >= 0.
        {
            NormalAlignment::Same
        } else {
            NormalAlignment::Opposite
        };
        let report = compare_ordered(&ja, &jb, alignment, seam.order)
            .map_err(geo("network seam geometric verification"))?;
        position = position.max(report.position_gap_mm);
        if let Some(x) = report.normal_angle_deg {
            angle = angle.max(x);
        }
        if let Some(x) = report.shape_operator_gap {
            shape = shape.max(x);
        }
    }
    let r = NetworkGuideSeamReport {
        a: seam.a,
        b: seam.b,
        requested_order: seam.order,
        max_gap_mm: position,
        max_normal_angle_deg: (seam.order > 0).then_some(angle),
        max_shape_operator_gap: (seam.order > 1).then_some(shape),
        stations,
    };
    if !position.is_finite()
        || !angle.is_finite()
        || !shape.is_finite()
        || position > 1e-8
        || angle > 0.1
        || shape > 1e-7
    {
        return Err(NetworkGuideFitError::Seam {
            seam_index: index,
            requested_order: seam.order,
            max_gap_mm: position,
            max_normal_angle_deg: r.max_normal_angle_deg,
            max_shape_operator_gap: r.max_shape_operator_gap,
        });
    }
    Ok(r)
}

/// Bounded joint full-edge affine C0/C1/C2 spline-network and mapped
/// guide solve. Guide curves are exact on admitted fixed-weight compatible
/// bases; outer edges and requested exterior parametric jets are locked.
/// Internal seam rows and every guide row share one native hard solve.
/// Free-form trimmed seams and arbitrary nonlinear correspondence remain
/// outside this entry point.
pub fn fit_network_guides(
    seeds: &[Surface],
    seams: &[Seam],
    guides: &[NetworkSurfaceGuide<'_>],
    normal_directions: &[Point],
    options: GuideOptions,
) -> Result<NetworkGuideFit, NetworkGuideFitError> {
    validate_options(options)?;
    let used = validate_graph(seeds.len(), seams)?;
    if guides.is_empty()
        || guides.len() > MAX_GUIDES
        || guides.iter().any(|g| g.patch >= seeds.len())
        || normal_directions.len() != seeds.len()
    {
        return Err(invalid(
            "network guide count/index/normal count",
            guides.len() as f64,
        )
        .into());
    }
    for ng in guides {
        validate_local(&seeds[ng.patch], ng.guide)?;
    }
    conflicts(seeds, seams, guides, &used)?;
    let mut normals = Vec::new();
    for (s, &direction) in seeds.iter().zip(normal_directions) {
        let norm = crate::norm(direction);
        if !norm.is_finite() || norm <= 0. {
            return Err(invalid("network normal length", norm).into());
        }
        let n = direction.map(|x| x / norm);
        certify_rational_surface_normal(s, n).map_err(geo("original network regularity"))?;
        normals.push(n);
    }
    let (floor, stations) = match options.quality {
        GuideQuality::Auto => (3, 17),
        GuideQuality::High => (4, 33),
        GuideQuality::Max => (5, 65),
    };
    let mut candidates = Vec::new();
    for (i, seed) in seeds.iter().enumerate() {
        let local: Vec<_> = guides
            .iter()
            .filter(|g| g.patch == i)
            .map(|g| g.guide)
            .collect();
        candidates.push(prepare_patch(
            seed,
            &local,
            floor,
            options.protected_continuity,
            i,
            &used,
        )?);
    }
    // Refinement is shared before *any* row indices are assigned.
    let candidates = align_mixed_network(&candidates, seams).map_err(|e| solve_error(e, 0.))?;
    let total = candidates.iter().map(|s| s.poles().len()).sum::<usize>();
    if total > MAX_NETWORK_POLES
        || candidates
            .iter()
            .any(|s| s.axes().0.degree() > 6 || s.axes().1.degree() > 6)
    {
        return Err(
            unsupported("network aligned control net or degree budget", total as f64).into(),
        );
    }
    let mut edits = Vec::new();
    for (patch, s) in candidates.iter().enumerate() {
        let (nu, nv) = (s.axes().0.pole_count(), s.axes().1.pole_count());
        for v in 0..nv {
            for u in 0..nu {
                if protected_outer(options.protected_continuity, &used, patch, u, v, nu, nv) {
                    edits.push(Edit::Pole {
                        patch,
                        u,
                        v,
                        target: s.poles()[v * nu + u],
                    });
                }
            }
        }
    }
    let mut aligned = Vec::new();
    let mut seed_gap = 0.0_f64;
    for (i, ng) in guides.iter().enumerate() {
        let g = ng.guide;
        let candidate = &candidates[ng.patch];
        let target = elevate(
            map_guide(g)?,
            Direction::U,
            axis(candidate, g.direction).degree(),
        )?;
        let original = restrict_iso(candidate, g)?;
        let target = aligned_guide(target, &original)?;
        let (_, wd) = curve_bound(&original, &target);
        if wd > WEIGHT_TOL {
            return Err(GuideFitError::IncompatibleWeights {
                guide: i,
                max_normalized_weight_difference: wd,
            }
            .into());
        }
        let a = target.axis();
        let p = a.degree();
        let [lo, hi] = a.domain();
        for j in 0..a.pole_count() {
            let t = if j == 0 {
                lo
            } else if j + 1 == a.pole_count() {
                hi
            } else {
                a.knots()[j + 1..=j + p]
                    .iter()
                    .map(|v| (v - lo) / p as f64)
                    .sum::<f64>()
                    + lo
            };
            let target_point = target
                .jet_ordered(t, 0)
                .map_err(geo("network guide coefficient collocation"))?[0];
            let [u, v] = uv(g, t);
            seed_gap = seed_gap.max(gap(
                candidate
                    .jet_ordered(u, v, 0)
                    .map_err(geo("network seed guide station"))?[0][0],
                target_point,
            ));
            edits.push(Edit::Point {
                patch: ng.patch,
                uv: [u, v],
                target: target_point,
            });
        }
        aligned.push(target);
    }
    let references = candidates
        .iter()
        .zip(&normals)
        .map(|(s, &n)| reference_bias(s, n, options))
        .collect::<Result<Vec<_>, _>>()?;
    let network = SplineNetwork::new_sparse(references, seams.to_vec())
        .map_err(|e| solve_error(e, seed_gap))?;
    // Exactly one global solve: seam equations, exterior rows, and all
    // mapped guide equations are simultaneous immutable hard constraints.
    let solved = network
        .propose(&edits)
        .map_err(|e| solve_error(e, seed_gap))?;

    let mut patches = Vec::new();
    let mut protected_gap = 0.0_f64;
    let mut outer_gap = 0.0_f64;
    let mut outer_jet = 0.0_f64;
    for (i, (candidate, s)) in candidates.iter().zip(&solved.surfaces).enumerate() {
        let (nu, nv) = (s.axes().0.pole_count(), s.axes().1.pole_count());
        for v in 0..nv {
            for u in 0..nu {
                if protected_outer(options.protected_continuity, &used, i, u, v, nu, nv) {
                    protected_gap = protected_gap
                        .max(gap(candidate.poles()[v * nu + u], s.poles()[v * nu + u]));
                }
            }
        }
        let cert = certify_rational_surface_normal(s, normals[i])
            .map_err(geo("network candidate regularity"))?;
        patches.push(BoundaryPatch {
            surface: s.clone(),
            projected_normal_lower_bound: cert.lower_bound,
        });
        for (k, &edge) in EDGES.iter().enumerate() {
            if !external(&used, i, edge) {
                continue;
            }
            let order = options.protected_continuity[k];
            let mut d = 0.0_f64;
            let mut jet_gap = 0.0_f64;
            for j in 0..stations {
                let f = j as f64 / (stations - 1) as f64;
                let [u, v] = edge_uv(s, edge, f);
                let before = seeds[i]
                    .jet_ordered(u, v, order)
                    .map_err(geo("original exterior guide-network edge"))?;
                let after = s
                    .jet_ordered(u, v, order)
                    .map_err(geo("solved exterior guide-network edge"))?;
                d = d.max(gap(before[0][0], after[0][0]));
                for du in 0..=order {
                    for dv in 0..=order - du {
                        if du + dv > 0 {
                            jet_gap = jet_gap.max(gap(before[du][dv], after[du][dv]));
                        }
                    }
                }
            }
            if !d.is_finite() || !jet_gap.is_finite() || d > 1e-8 || jet_gap > 1e-7 {
                return Err(NetworkGuideFitError::Exterior {
                    patch: i,
                    edge,
                    max_gap_mm: d,
                    max_jet_gap: jet_gap,
                });
            }
            outer_gap = outer_gap.max(d);
            outer_jet = outer_jet.max(jet_gap);
        }
    }
    if protected_gap > PROTECTED_TOL_MM {
        return Err(GuideFitError::BoundaryTolerance {
            max_pole_displacement_mm: protected_gap,
            target_mm: PROTECTED_TOL_MM,
        }
        .into());
    }
    let seam_reports = seams
        .iter()
        .enumerate()
        .map(|(i, &s)| verify_seam(&solved.surfaces, s, i, stations))
        .collect::<Result<Vec<_>, _>>()?;
    let tolerance = if options.satisfy_tolerances {
        options.tolerances
    } else {
        GuideTolerances::default()
    };
    let mut reports = Vec::new();
    for (i, (ng, target)) in guides.iter().zip(&aligned).enumerate() {
        let g = ng.guide;
        let actual = restrict_iso(&solved.surfaces[ng.patch], g)?;
        let (bound, _) = curve_bound(&actual, target);
        let source = row(&map_guide(g)?)?;
        let mut sample_gap = 0.0_f64;
        let mut angle = 0.0_f64;
        for j in 0..stations {
            let t = mapped(g.span, j as f64 / (stations - 1) as f64);
            let a = actual
                .jet_ordered(t, 1)
                .map_err(geo("network guide verification iso"))?;
            let b = source
                .jet_ordered(t, 1)
                .map_err(geo("network guide verification source"))?;
            sample_gap = sample_gap.max(gap(a[0], b[0]));
            angle = angle.max(tangent_angle(a[1], b[1]));
        }
        if !bound.is_finite()
            || !angle.is_finite()
            || bound.max(sample_gap) > tolerance.distance_mm
            || angle > tolerance.angle_deg
        {
            return Err(GuideFitError::Tolerance {
                guide: i,
                distance_bound_mm: bound.max(sample_gap),
                tangent_angle_deg: angle,
                distance_target_mm: tolerance.distance_mm,
                angle_target_deg: tolerance.angle_deg,
            }
            .into());
        }
        reports.push(NetworkGuideReport {
            guide_index: i,
            patch: ng.patch,
            report: GuideReport {
                direction: g.direction,
                fixed: g.fixed,
                span: g.span,
                reverse: g.reverse,
                max_distance_bound_mm: bound,
                max_sample_distance_mm: sample_gap,
                max_sample_tangent_angle_deg: angle,
                stations,
            },
        });
    }
    Ok(NetworkGuideFit {
        patches,
        guides: reports,
        seams: seam_reports,
        max_outer_gap_mm: outer_gap,
        max_outer_jet_gap: outer_jet,
        max_seam_residual: solved.max_seam_residual,
        max_protected_boundary_pole_displacement_mm: protected_gap,
        rank: solved.rank,
        options,
    })
}
