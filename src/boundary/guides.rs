//! Bounded native guide fitting on one existing regular tensor-product support.
//! An explicit full or partial isoparametric path binds every admitted guide;
//! This entry point accepts explicit iso paths; a separate certified affine
//! chart entry point admits non-isoparametric floating and closed paths.
use super::BoundaryPatch;
use crate::{
    differential::certify_rational_surface_normal,
    network::{Edit, NetworkError},
    nurbs::{Axis, IsoCurve, Surface},
    refine::{elevate_degree, insert_knot, restrict_surface, Direction},
    spline_network::SplineNetwork,
    Error, Point,
};

#[derive(Clone, Copy, Debug)]
pub struct SurfaceGuide<'a> {
    pub curve: &'a IsoCurve,
    /// Varies in this native parameter; the other parameter is fixed.
    pub direction: Direction,
    pub fixed: f64,
    /// Entire source curve maps affinely to this interval of the support.
    pub span: [f64; 2],
    pub reverse: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GuideQuality {
    Auto,
    High,
    Max,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BoundaryFlow {
    Natural,
    Normal,
    Next,
    Adjacent,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GuideTolerances {
    pub distance_mm: f64,
    pub angle_deg: f64,
}
impl Default for GuideTolerances {
    fn default() -> Self {
        Self {
            distance_mm: 0.01,
            angle_deg: 0.1,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GuideOptions {
    /// Planar reference bias, toward the plane through the perimeter
    /// control-point centroid with the supplied normal.
    pub flatness: f64,
    /// Local control-net Laplacian reference bias.
    pub tension: f64,
    /// This entry point always constructs one four-sided native support.
    pub quad_sided: bool,
    pub boundary_flow: BoundaryFlow,
    pub quality: GuideQuality,
    pub satisfy_tolerances: bool,
    pub tolerances: GuideTolerances,
    /// Preserve G0/G1/G2 parameter jets of the input support on each
    /// perimeter edge in order UMin, UMax, VMin, VMax; other side fixed.
    pub protected_continuity: [usize; 4],
}
impl Default for GuideOptions {
    fn default() -> Self {
        Self {
            flatness: 0.95,
            tension: 0.5,
            quad_sided: false,
            boundary_flow: BoundaryFlow::Natural,
            quality: GuideQuality::Auto,
            satisfy_tolerances: false,
            tolerances: GuideTolerances::default(),
            protected_continuity: [0; 4],
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct GuideReport {
    pub direction: Direction,
    pub fixed: f64,
    pub span: [f64; 2],
    pub reverse: bool,
    /// Bound over the entire mapped interval using the common rational
    /// control net, not just samples. Floating-point arithmetic (not intervals).
    pub max_distance_bound_mm: f64,
    pub max_sample_distance_mm: f64,
    /// Along-guide tangent angular discrepancy sampled independently.
    pub max_sample_tangent_angle_deg: f64,
    pub stations: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub struct GuideFit {
    pub patch: BoundaryPatch,
    pub guides: Vec<GuideReport>,
    pub max_protected_boundary_pole_displacement_mm: f64,
    pub rank: usize,
    pub options: GuideOptions,
}

#[derive(Clone, Debug, PartialEq)]
pub enum GuideFitError {
    InvalidInput {
        field: &'static str,
        value: f64,
    },
    Unsupported {
        feature: &'static str,
        requested: f64,
    },
    Geometry {
        stage: &'static str,
        cause: Error,
    },
    IncompatibleWeights {
        guide: usize,
        max_normalized_weight_difference: f64,
    },
    Solve {
        cause: NetworkError,
        max_seed_guide_gap_mm: f64,
    },
    Tolerance {
        guide: usize,
        distance_bound_mm: f64,
        tangent_angle_deg: f64,
        distance_target_mm: f64,
        angle_target_deg: f64,
    },
    Conflict {
        guide_a: usize,
        guide_b: Option<usize>,
        max_gap_mm: f64,
        target_mm: f64,
    },
    Regularity {
        min_sample_projected_normal: f64,
        cause: Error,
    },
    BoundaryTolerance {
        max_pole_displacement_mm: f64,
        target_mm: f64,
    },
}

const MAX_GUIDES: usize = 8;
const MAX_POLES: usize = 256;
const WEIGHT_TOL: f64 = 1e-10;
const PROTECTED_TOL_MM: f64 = 1e-8;
const SOLVE_CONFLICT_TOL_MM: f64 = 1e-8;

fn geo(stage: &'static str) -> impl Fn(Error) -> GuideFitError {
    move |cause| GuideFitError::Geometry { stage, cause }
}
fn invalid(field: &'static str, value: f64) -> GuideFitError {
    GuideFitError::InvalidInput { field, value }
}
fn unsupported(feature: &'static str, requested: f64) -> GuideFitError {
    GuideFitError::Unsupported { feature, requested }
}
fn axis(s: &Surface, dir: Direction) -> &Axis {
    match dir {
        Direction::U => s.axes().0,
        Direction::V => s.axes().1,
    }
}
fn other(dir: Direction) -> Direction {
    match dir {
        Direction::U => Direction::V,
        Direction::V => Direction::U,
    }
}
fn uv(g: SurfaceGuide<'_>, t: f64) -> [f64; 2] {
    match g.direction {
        Direction::U => [t, g.fixed],
        Direction::V => [g.fixed, t],
    }
}
fn mapped([lo, hi]: [f64; 2], f: f64) -> f64 {
    if f <= 0.0 {
        lo
    } else if f >= 1.0 {
        hi
    } else {
        lo + (hi - lo) * f
    }
}

fn strip(c: &IsoCurve) -> Result<Surface, GuideFitError> {
    Surface::new(
        c.axis().clone(),
        Axis::new(1, vec![0., 0., 1., 1.]).map_err(geo("strip axis"))?,
        c.poles().iter().chain(c.poles()).copied().collect(),
        c.weights().iter().chain(c.weights()).copied().collect(),
    )
    .map_err(geo("curve strip"))
}
fn row(s: &Surface) -> Result<IsoCurve, GuideFitError> {
    s.iso_curve(Direction::U, 0.).map_err(geo("curve row"))
}

/// Re-express the source guide in the native target interval. Exact affine
/// knot mapping and optional control-net reversal.
fn map_guide(g: SurfaceGuide<'_>) -> Result<Surface, GuideFitError> {
    let [lo, hi] = g.curve.axis().domain();
    let f = |x: f64| {
        mapped(
            g.span,
            if g.reverse {
                (hi - x) / (hi - lo)
            } else {
                (x - lo) / (hi - lo)
            },
        )
    };
    let mut knots: Vec<f64> = g.curve.axis().knots().iter().map(|&x| f(x)).collect();
    let mut poles = g.curve.poles().to_vec();
    let mut weights = g.curve.weights().to_vec();
    if g.reverse {
        knots.reverse();
        poles.reverse();
        weights.reverse();
    }
    let c = IsoCurve::new(
        Axis::new(g.curve.axis().degree(), knots).map_err(geo("guide affine knots"))?,
        poles,
        weights,
    )
    .map_err(geo("guide affine curve"))?;
    strip(&c)
}
fn elevate(mut s: Surface, dir: Direction, degree: usize) -> Result<Surface, GuideFitError> {
    while axis(&s, dir).degree() < degree {
        s = elevate_degree(&s, dir).map_err(geo("degree elevation"))?;
    }
    Ok(s)
}
fn interior_groups(a: &Axis) -> Vec<(f64, usize)> {
    let [lo, hi] = a.domain();
    let mut result: Vec<(f64, usize)> = Vec::new();
    for &k in a.knots().iter().filter(|&&k| lo < k && k < hi) {
        match result.last_mut() {
            Some((x, n)) if *x == k => *n += 1,
            _ => result.push((k, 1)),
        }
    }
    result
}
fn add_knots(
    mut s: Surface,
    dir: Direction,
    goal: &[(f64, usize)],
) -> Result<Surface, GuideFitError> {
    let [lo, hi] = axis(&s, dir).domain();
    for &(t, n) in goal {
        if !(lo < t && t < hi) {
            continue;
        }
        let count = axis(&s, dir).knots().iter().filter(|&&k| k == t).count();
        for _ in count..n {
            if s.poles().len() + axis(&s, other(dir)).pole_count() > MAX_POLES {
                return Err(unsupported("control net budget", MAX_POLES as f64));
            }
            s = insert_knot(&s, dir, t).map_err(geo("guide knot refinement"))?;
        }
    }
    Ok(s)
}
fn restrict_iso(s: &Surface, g: SurfaceGuide<'_>) -> Result<IsoCurve, GuideFitError> {
    let mut bounds = [s.axes().0.domain(), s.axes().1.domain()];
    match g.direction {
        Direction::U => bounds[0] = g.span,
        Direction::V => bounds[1] = g.span,
    }
    let slice = restrict_surface(s, bounds).map_err(geo("guide span restriction"))?;
    slice
        .iso_curve(g.direction, g.fixed)
        .map_err(geo("guide iso extraction"))
}
fn aligned_guide(mapped_strip: Surface, actual: &IsoCurve) -> Result<IsoCurve, GuideFitError> {
    let target = add_knots(mapped_strip, Direction::U, &interior_groups(actual.axis()))?;
    let c = row(&target)?;
    if c.axis() != actual.axis() {
        return Err(unsupported(
            "guide basis mismatch",
            c.axis().pole_count() as f64,
        ));
    }
    Ok(c)
}
fn gap(a: Point, b: Point) -> f64 {
    crate::distance(a, b)
}
fn dot(a: Point, b: Point) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn protected(u: usize, v: usize, nu: usize, nv: usize, k: [usize; 4]) -> bool {
    u <= k[0] || nu - u - 1 <= k[1] || v <= k[2] || nv - v - 1 <= k[3]
}
fn validate_options(options: GuideOptions) -> Result<(), GuideFitError> {
    for (name, value) in [("flatness", options.flatness), ("tension", options.tension)] {
        if !(0.0..=1.0).contains(&value) {
            return Err(invalid(name, value));
        }
    }
    if !options.tolerances.distance_mm.is_finite() || options.tolerances.distance_mm <= 0. {
        return Err(invalid(
            "distance tolerance",
            options.tolerances.distance_mm,
        ));
    }
    if !(0.0..=180.).contains(&options.tolerances.angle_deg) || options.tolerances.angle_deg == 0. {
        return Err(invalid("angle tolerance", options.tolerances.angle_deg));
    }
    if let Some(k) = options.protected_continuity.into_iter().find(|&k| k > 2) {
        return Err(unsupported("protected continuity order", k as f64));
    }
    Ok(())
}
fn greville_normalized(a: &Axis, i: usize) -> f64 {
    let [lo, hi] = a.domain();
    a.knots()[i + 1..=i + a.degree()]
        .iter()
        .map(|x| (x - lo) / (hi - lo))
        .sum::<f64>()
        / a.degree() as f64
}

/// Reference-flow choices control the preferred interior control-net flow,
/// not hard seam continuity. Hard guides, boundary rows and regularity
/// verification take precedence. Adjacent means the seed-adjacent row;
/// this API has no separate neighbor-surface differential input.
fn flow_reference(s: &Surface, i: usize, j: usize, flow: BoundaryFlow) -> Option<Point> {
    if flow == BoundaryFlow::Natural {
        return None;
    }
    let (u, v) = s.axes();
    let (nu, nv) = (u.pole_count(), v.pole_count());
    let at = |i: usize, j: usize| s.poles()[j * nu + i];
    let old = at(i, j);
    let mut sum = [0.; 3];
    let mut weight = 0.;
    for edge in 0..4 {
        let (b, opposite, next, near, far, distance, first) = match edge {
            0 => (
                at(0, j),
                at(nu - 1, j),
                at(1, j),
                at(0, j - 1),
                at(0, j + 1),
                greville_normalized(u, i),
                greville_normalized(u, 1),
            ),
            1 => (
                at(nu - 1, j),
                at(0, j),
                at(nu - 2, j),
                at(nu - 1, j - 1),
                at(nu - 1, j + 1),
                1. - greville_normalized(u, i),
                1. - greville_normalized(u, nu - 2),
            ),
            2 => (
                at(i, 0),
                at(i, nv - 1),
                at(i, 1),
                at(i - 1, 0),
                at(i + 1, 0),
                greville_normalized(v, j),
                greville_normalized(v, 1),
            ),
            _ => (
                at(i, nv - 1),
                at(i, 0),
                at(i, nv - 2),
                at(i - 1, nv - 1),
                at(i + 1, nv - 1),
                1. - greville_normalized(v, j),
                1. - greville_normalized(v, nv - 2),
            ),
        };
        let delta: Point = std::array::from_fn(|d| old[d] - b[d]);
        let tangent: Point = std::array::from_fn(|d| far[d] - near[d]);
        let denom = dot(tangent, tangent);
        if !denom.is_finite() || denom <= 1e-24 || first <= 1e-12 || distance <= 0. {
            continue;
        }
        let target: Point = match flow {
            BoundaryFlow::Natural => old,
            BoundaryFlow::Normal => {
                let shear = dot(delta, tangent) / denom;
                std::array::from_fn(|d| old[d] - shear * tangent[d])
            }
            BoundaryFlow::Next => std::array::from_fn(|d| b[d] + distance * (opposite[d] - b[d])),
            BoundaryFlow::Adjacent => {
                std::array::from_fn(|d| b[d] + (distance / first) * (next[d] - b[d]))
            }
        };
        // Strongest influence at nearby borders; average corner influence
        // rather than changing hard boundary values or imposing arbitrary
        // cross-edge derivative directions.
        let w = 1. / distance.max(0.05).powi(2);
        for d in 0..3 {
            sum[d] += w * target[d];
        }
        weight += w;
    }
    (weight > 0.).then(|| sum.map(|x| x / weight))
}

fn reference_bias(s: &Surface, n: Point, opt: GuideOptions) -> Result<Surface, GuideFitError> {
    let (u, v) = s.axes();
    let (nu, nv) = (u.pole_count(), v.pole_count());
    let mut centroid = [0.; 3];
    let mut count = 0;
    for j in 0..nv {
        for i in 0..nu {
            if protected(i, j, nu, nv, [0; 4]) {
                for (x, p) in centroid.iter_mut().zip(s.poles()[j * nu + i]) {
                    *x += p;
                }
                count += 1;
            }
        }
    }
    centroid = centroid.map(|x| x / count as f64);
    let mut p = s.poles().to_vec();
    for j in 1..nv - 1 {
        for i in 1..nu - 1 {
            if protected(i, j, nu, nv, opt.protected_continuity) {
                continue;
            }
            let k = j * nu + i;
            let old = s.poles()[k];
            let avg: Point = std::array::from_fn(|d| {
                (s.poles()[k - 1][d]
                    + s.poles()[k + 1][d]
                    + s.poles()[k - nu][d]
                    + s.poles()[k + nu][d])
                    * 0.25
            });
            let height = dot(std::array::from_fn(|d| old[d] - centroid[d]), n);
            // A deterministic weighted reference (not a proprietary XNURBS objective).
            // The subsequent hard solve—not this bias—enforces the exact guides.
            let flow = flow_reference(s, i, j, opt.boundary_flow);
            p[k] = std::array::from_fn(|d| {
                old[d] - opt.flatness * height * n[d]
                    + 0.5 * opt.tension * (avg[d] - old[d])
                    + flow.map_or(0., |target| 0.45 * (target[d] - old[d]))
            });
        }
    }
    Surface::new(u.clone(), v.clone(), p, s.weights().to_vec()).map_err(geo("reference bias"))
}

/// Whole-curve discrepancy bound: compare common normalized positive
/// denominators and control points, accounting for residual weight differences.
/// The relative term uses the diameter bound of the target poles. For identical
/// weight vectors the usual convex-hull maximum pole error suffices.
fn curve_bound(a: &IsoCurve, b: &IsoCurve) -> (f64, f64) {
    let wd = a
        .weights()
        .iter()
        .zip(b.weights())
        .map(|(x, y)| (x - y).abs())
        .fold(0., f64::max);
    let minw = a.weights().iter().copied().fold(f64::INFINITY, f64::min);
    let center = b.poles()[0];
    let radius = b.poles().iter().map(|&p| gap(p, center)).fold(0., f64::max);
    let pd = a
        .poles()
        .iter()
        .zip(b.poles())
        .map(|(&x, &y)| gap(x, y))
        .fold(0., f64::max);
    (pd + 2. * radius * wd / minw, wd)
}
fn tangent_angle(a: Point, b: Point) -> f64 {
    let la = crate::norm(a);
    let lb = crate::norm(b);
    if !la.is_finite() || !lb.is_finite() || la <= 1e-12 || lb <= 1e-12 {
        return f64::INFINITY;
    }
    let a = a.map(|x| x / la);
    let b = b.map(|x| x / lb);
    crate::norm(crate::cross(a, b))
        .atan2(dot(a, b))
        .to_degrees()
}

/// Fit one or more native guide curves while protecting all original
/// boundaries and optionally their first/second parametric derivatives.
/// The admissible guide must have a fixed native iso path and compatible
/// rational weights; floating partial guides may start/end inside the patch.
/// Solve at the common spline's Greville parameters, then independently
/// check the full coefficient bound and sample tangent angles. Unsupported
/// closed/arbitrary UV guides and incompatible denominators are reported
/// explicitly; no approximating fallback. Empty guides allow flow/shape
/// reference optimization while retaining protected boundary rows.
pub fn fit_surface_guides(
    seed: &Surface,
    guides: &[SurfaceGuide<'_>],
    normal_direction: Point,
    options: GuideOptions,
) -> Result<GuideFit, GuideFitError> {
    validate_options(options)?;
    if guides.len() > MAX_GUIDES {
        return Err(invalid("guide count", guides.len() as f64));
    }
    if seed.poles().len() > MAX_POLES {
        return Err(unsupported("control net budget", seed.poles().len() as f64));
    }
    let len = crate::norm(normal_direction);
    if !len.is_finite() || len <= 0. {
        return Err(invalid("normal direction length", len));
    }
    let n = normal_direction.map(|x| x / len);
    let (floor, stations) = match options.quality {
        GuideQuality::Auto => (3, 17),
        GuideQuality::High => (4, 33),
        GuideQuality::Max => (5, 65),
    };
    let mut candidate = seed.clone();
    for dir in [Direction::U, Direction::V] {
        let i = if dir == Direction::U { 0 } else { 2 };
        let degree = guides
            .iter()
            .filter(|g| g.direction == dir)
            .map(|g| g.curve.axis().degree())
            .chain([
                axis(seed, dir).degree(),
                floor,
                options.protected_continuity[i] + options.protected_continuity[i + 1] + 2,
            ])
            .max()
            .unwrap_or(floor);
        if degree > 6 {
            return Err(unsupported("projected-normal degree budget", degree as f64));
        }
        candidate = elevate(candidate, dir, degree)?;
        if candidate.poles().len() > MAX_POLES {
            return Err(unsupported(
                "control net budget",
                candidate.poles().len() as f64,
            ));
        }
    }
    let mut targets = Vec::new();
    for (i, &g) in guides.iter().enumerate() {
        let [lo, hi] = axis(seed, g.direction).domain();
        let [a, b] = axis(seed, other(g.direction)).domain();
        if !(a < g.fixed && g.fixed < b) {
            return Err(invalid("fixed interior parameter", g.fixed));
        }
        if !(lo <= g.span[0] && g.span[0] < g.span[1] && g.span[1] <= hi) {
            return Err(invalid("guide native span", g.span[1] - g.span[0]));
        }
        let [ca, cb] = g.curve.axis().domain();
        let ends = gap(
            g.curve.jet_ordered(ca, 0).map_err(geo("guide start"))?[0],
            g.curve.jet_ordered(cb, 0).map_err(geo("guide end"))?[0],
        );
        if ends <= 1e-12 {
            return Err(unsupported("closed iso guide endpoint gap mm", ends));
        }
        let degree = axis(&candidate, g.direction).degree();
        let strip = elevate(map_guide(g)?, Direction::U, degree)?;
        candidate = add_knots(candidate, g.direction, &interior_groups(strip.axes().0))?;
        // For a fully interior segment, a genuine transition region outside
        // the guide is needed. C1 joins at exact endpoints retain smoothness.
        let endpoints = [(g.span[0], degree - 1), (g.span[1], degree - 1)];
        candidate = add_knots(candidate, g.direction, &endpoints)?;
        let transverse = other(g.direction);
        // Additional native degrees of freedom for distinct iso guides.
        if guides[..i]
            .iter()
            .any(|p| p.direction == g.direction && p.fixed != g.fixed)
        {
            candidate = add_knots(candidate, transverse, &[(g.fixed, 1)])?;
        }
        targets.push(strip);
    }
    let (nu, nv) = (
        candidate.axes().0.pole_count(),
        candidate.axes().1.pole_count(),
    );
    let mut edits = Vec::new();
    for v in 0..nv {
        for u in 0..nu {
            if protected(u, v, nu, nv, options.protected_continuity) {
                edits.push(Edit::Pole {
                    patch: 0,
                    u,
                    v,
                    target: candidate.poles()[v * nu + u],
                });
            }
        }
    }
    // At fixed perimeter intersections and crossing UV paths, a single
    // surface point cannot equal two different targets. Report the measured
    // conflict before sending an inconsistent system to the linear solver.
    let seed_target =
        |g: SurfaceGuide<'_>, target: &Surface, t: f64| -> Result<f64, GuideFitError> {
            let [u, v] = uv(g, t);
            let a = seed
                .jet_ordered(u, v, 0)
                .map_err(geo("protected guide intersection"))?[0][0];
            let b = target
                .jet_ordered(t, 0., 0)
                .map_err(geo("source guide intersection"))?[0][0];
            Ok(gap(a, b))
        };
    for (i, &g) in guides.iter().enumerate() {
        let native = axis(seed, g.direction).domain();
        for t in g.span {
            if native.contains(&t) {
                let d = seed_target(g, &targets[i], t)?;
                if d > SOLVE_CONFLICT_TOL_MM {
                    return Err(GuideFitError::Conflict {
                        guide_a: i,
                        guide_b: None,
                        max_gap_mm: d,
                        target_mm: SOLVE_CONFLICT_TOL_MM,
                    });
                }
            }
        }
        for (j, p) in guides[..i].iter().copied().enumerate() {
            if p.direction != g.direction
                && (p.span[0]..=p.span[1]).contains(&g.fixed)
                && (g.span[0]..=g.span[1]).contains(&p.fixed)
            {
                let a = targets[i]
                    .jet_ordered(p.fixed, 0., 0)
                    .map_err(geo("crossing guide"))?[0][0];
                let b = targets[j]
                    .jet_ordered(g.fixed, 0., 0)
                    .map_err(geo("crossing guide"))?[0][0];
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
    let mut seed_gap = 0.0_f64;
    let mut aligned = Vec::new();
    for (i, (&g, target)) in guides.iter().zip(targets).enumerate() {
        let original = restrict_iso(&candidate, g)?;
        let target = aligned_guide(target, &original)?;
        let (_, wd) = curve_bound(&original, &target);
        if wd > WEIGHT_TOL {
            return Err(GuideFitError::IncompatibleWeights {
                guide: i,
                max_normalized_weight_difference: wd,
            });
        }
        let axis = target.axis();
        let p = axis.degree();
        let [lo, hi] = axis.domain();
        for j in 0..axis.pole_count() {
            let t = if j == 0 {
                lo
            } else if j + 1 == axis.pole_count() {
                hi
            } else {
                axis.knots()[j + 1..=j + p]
                    .iter()
                    .map(|v| (v - lo) / p as f64)
                    .sum::<f64>()
                    + lo
            };
            let target_point = target.jet_ordered(t, 0).map_err(geo("guide collocation"))?[0];
            let [u, v] = uv(g, t);
            seed_gap = seed_gap.max(gap(
                candidate
                    .jet_ordered(u, v, 0)
                    .map_err(geo("seed guide station"))?[0][0],
                target_point,
            ));
            edits.push(Edit::Point {
                patch: 0,
                uv: [u, v],
                target: target_point,
            });
        }
        aligned.push(target);
    }
    let reference = reference_bias(&candidate, n, options)?;
    let network = SplineNetwork::new_sparse(vec![reference], vec![]).map_err(|cause| {
        GuideFitError::Solve {
            cause,
            max_seed_guide_gap_mm: seed_gap,
        }
    })?;
    let solved = network
        .propose(&edits)
        .map_err(|cause| GuideFitError::Solve {
            cause,
            max_seed_guide_gap_mm: seed_gap,
        })?;
    let surface = solved.surfaces[0].clone();
    let mut protected_gap = 0.0_f64;
    for v in 0..nv {
        for u in 0..nu {
            if protected(u, v, nu, nv, options.protected_continuity) {
                protected_gap = protected_gap.max(gap(
                    surface.poles()[v * nu + u],
                    candidate.poles()[v * nu + u],
                ));
            }
        }
    }
    if protected_gap > PROTECTED_TOL_MM {
        return Err(GuideFitError::BoundaryTolerance {
            max_pole_displacement_mm: protected_gap,
            target_mm: PROTECTED_TOL_MM,
        });
    }
    let cert = certify_rational_surface_normal(&surface, n).map_err(|cause| {
        let mut min_sample = f64::INFINITY;
        for i in 0..=16 {
            for j in 0..=16 {
                let u = mapped(surface.axes().0.domain(), i as f64 / 16.);
                let v = mapped(surface.axes().1.domain(), j as f64 / 16.);
                if let Ok(jet) = surface.jet_ordered(u, v, 1) {
                    min_sample = min_sample.min(dot(crate::cross(jet[1][0], jet[0][1]), n));
                }
            }
        }
        GuideFitError::Regularity {
            min_sample_projected_normal: min_sample,
            cause,
        }
    })?;
    let tolerance = if options.satisfy_tolerances {
        options.tolerances
    } else {
        GuideTolerances::default()
    };
    let mut reports = Vec::new();
    for (i, (&g, target)) in guides.iter().zip(&aligned).enumerate() {
        let actual = restrict_iso(&surface, g)?;
        let (bound, _) = curve_bound(&actual, target);
        let mut sample_gap = 0.0_f64;
        let mut angle = 0.0_f64;
        // Compare independently at a denser quality-specific grid against
        // the original mapped curve (not just the collocation targets).
        let source = map_guide(g)?;
        let source = row(&source)?;
        for j in 0..stations {
            let t = mapped(g.span, j as f64 / (stations - 1) as f64);
            let a = actual
                .jet_ordered(t, 1)
                .map_err(geo("guide verification iso"))?;
            let b = source
                .jet_ordered(t, 1)
                .map_err(geo("guide verification source"))?;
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
            });
        }
        reports.push(GuideReport {
            direction: g.direction,
            fixed: g.fixed,
            span: g.span,
            reverse: g.reverse,
            max_distance_bound_mm: bound,
            max_sample_distance_mm: sample_gap,
            max_sample_tangent_angle_deg: angle,
            stations,
        });
    }
    Ok(GuideFit {
        patch: BoundaryPatch {
            surface,
            projected_normal_lower_bound: cert.lower_bound,
        },
        guides: reports,
        max_protected_boundary_pole_displacement_mm: protected_gap,
        rank: solved.rank,
        options,
    })
}

mod projected;
pub use projected::{
    fit_chart_surface_guides, fit_network_chart_guides, fit_network_chart_guides_with_shape,
    fit_projected_surface_guides, ChartGuide, ChartGuidePlacement, NetworkChartGuide,
    NetworkChartGuideFit, NetworkChartGuideReport, NetworkFlowReport, NetworkShapeControls,
    NetworkShapeReport, ProjectedChart, ProjectedGuideFit, ProjectedGuideReport,
    ProjectedGuideSpanReport,
};

mod network_guides;
pub use network_guides::{
    fit_network_guides, NetworkGuideFit, NetworkGuideFitError, NetworkGuideReport,
    NetworkGuideSeamReport, NetworkSurfaceGuide,
};

pub use projected::{
    fit_adaptive_network_chart_guides, NetworkAdaptiveQualityError, NetworkAdaptiveQualityFit,
    NetworkQualityAttempt, NetworkQualityBudget, NetworkQualityMetrics, NetworkQualityOutcome,
};

pub use projected::{
    fit_mixed_routed_network_guides, fit_mixed_routed_network_guides_with_shape,
    fit_multiple_routed_network_guides, fit_routed_closed_network_guide, fit_routed_network_guide,
    ClosedRoutedNetworkGuideCrossing, ClosedRoutedNetworkGuideFit, ClosedRoutedNetworkGuideSegment,
    MultiRoutedNetworkGuideFit, RoutedNetworkGuideCrossing, RoutedNetworkGuideFit,
    RoutedNetworkGuideSegment, RoutedOriginalNetworkGuide, RoutedOriginalNetworkGuideReport,
};
