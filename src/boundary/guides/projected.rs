//! Exact Bernstein control-row composition on an admitted affine chart.
//! Only height is free; in-plane source coordinates are retained.
use super::*;
use crate::constraints::PivotedFactorization;

#[derive(Clone, Debug, PartialEq)]
pub struct ProjectedGuideReport {
    /// Polynomial or rational path controls in the surface's native UV domains.
    pub uv_poles: Vec<[f64; 2]>,
    /// Positive normalized native UV weights (one per path control).
    pub uv_weights: Vec<f64>,
    /// Minimum positive Bernstein coefficient of the common composed denominator.
    pub min_composed_denominator: f64,
    pub source_domain: [f64; 2],
    /// Whole-path Bernstein convex-hull bound, floating point.
    pub max_distance_bound_mm: f64,
    pub max_sample_distance_mm: f64,
    pub max_sample_tangent_angle_deg: f64,
    pub stations: usize,
    pub closed: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ProjectedGuideFit {
    pub patch: BoundaryPatch,
    pub guides: Vec<ProjectedGuideReport>,
    pub max_protected_boundary_pole_displacement_mm: f64,
    pub rank: usize,
    pub options: GuideOptions,
}

#[derive(Clone, Copy)]
struct Chart {
    origin: Point,
    u: Point,
    v: Point,
    n: Point,
    gram: [f64; 3],
    det: f64,
}
fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|d| a[d] - b[d])
}
fn planar(a: Point, n: Point) -> Point {
    let h = dot(a, n);
    std::array::from_fn(|d| a[d] - h * n[d])
}
impl Chart {
    fn new(s: &Surface, n: Point) -> Result<Self, GuideFitError> {
        let nu = s.axes().0.pole_count();
        let nv = s.axes().1.pole_count();
        let origin = s.poles()[0];
        let u = planar(sub(s.poles()[nu - 1], origin), n);
        let v = planar(sub(s.poles()[(nv - 1) * nu], origin), n);
        let gram = [dot(u, u), dot(u, v), dot(v, v)];
        let det = gram[0] * gram[2] - gram[1] * gram[1];
        let area = dot(crate::cross(u, v), n);
        if !det.is_finite()
            || !area.is_finite()
            || area <= 1e-10
            || det <= 1e-12 * gram[0] * gram[2]
        {
            return Err(unsupported("degenerate projected affine chart", area));
        }
        let chart = Self {
            origin,
            u,
            v,
            n,
            gram,
            det,
        };
        // Require a globally affine projected chart at all native controls.
        // Positive weights must be unit, and axes one-span, so identities
        // of Bernstein controls certify the full polynomial projection.
        let mut max_gap = 0.0_f64;
        for j in 0..nv {
            for i in 0..nu {
                let p = planar(sub(s.poles()[j * nu + i], origin), n);
                let expected = std::array::from_fn(|d| {
                    u[d] * i as f64 / (nu - 1) as f64 + v[d] * j as f64 / (nv - 1) as f64
                });
                max_gap = max_gap.max(gap(p, expected));
            }
        }
        if !max_gap.is_finite() || max_gap > 1e-8 {
            return Err(unsupported("projected chart control deviation mm", max_gap));
        }
        Ok(chart)
    }
    fn map(self, p: Point) -> [f64; 2] {
        let q = sub(p, self.origin);
        let a = dot(q, self.u);
        let b = dot(q, self.v);
        [
            (a * self.gram[2] - b * self.gram[1]) / self.det,
            (b * self.gram[0] - a * self.gram[1]) / self.det,
        ]
    }
    fn height(self, p: Point) -> f64 {
        dot(sub(p, self.origin), self.n)
    }
}
fn unit_bezier(axis: &Axis, weights: &[f64]) -> bool {
    axis.pole_count() == axis.degree() + 1 && weights.iter().all(|w| *w == 1.)
}
fn choose(n: usize, k: usize) -> f64 {
    (0..k.min(n - k)).fold(1., |a, i| a * (n - i) as f64 / (i + 1) as f64)
}
fn multiply(a: &[f64], b: &[f64]) -> Vec<f64> {
    let p = a.len() - 1;
    let q = b.len() - 1;
    let mut out = vec![0.; p + q + 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            out[i + j] += x * y * choose(p, i) * choose(q, j) / choose(p + q, i + j);
        }
    }
    out
}
fn elevate_coefficients(a: &[f64], degree: usize) -> Vec<f64> {
    multiply(a, &vec![1.; degree + 2 - a.len()])
}
fn power(a: &[f64], n: usize) -> Vec<f64> {
    (0..n).fold(vec![1.], |p, _| multiply(&p, a))
}
// Homogeneous Bernstein basis B_i^degree(A/W) * W^degree.
// The coefficients of A and W-A are nonnegative in the admitted chart.
fn compose_basis(a: &[f64], w: &[f64], degree: usize) -> Vec<Vec<f64>> {
    let complement: Vec<_> = a.iter().zip(w).map(|(x, w)| w - x).collect();
    (0..=degree)
        .map(|i| {
            multiply(&power(a, i), &power(&complement, degree - i))
                .into_iter()
                .map(|x| x * choose(degree, i))
                .collect()
        })
        .collect()
}
/// Try simultaneous degree reduction for a projected path. Verify the
/// re-elevated coordinates; the final full 3D bound independently includes
/// any reduction discrepancy, so it cannot silently move a hard guide.
fn reduce(mut path: Vec<[f64; 2]>) -> Vec<[f64; 2]> {
    while path.len() > 2 {
        let degree = path.len() - 1;
        let mut q = vec![path[0]];
        for (i, &p) in path.iter().enumerate().take(degree).skip(1) {
            let a = i as f64 / degree as f64;
            let prior = q[i - 1];
            q.push(std::array::from_fn(|d| (p[d] - a * prior[d]) / (1. - a)));
        }
        let mut err = 0.0_f64;
        for d in 0..2 {
            let coeff: Vec<_> = q.iter().map(|p| p[d]).collect();
            let elevated = elevate_coefficients(&coeff, degree);
            for (i, p) in elevated.iter().enumerate() {
                err = err.max((p - path[i][d]).abs());
            }
        }
        if err > 1e-12 || q.iter().flatten().any(|x| !x.is_finite()) {
            break;
        }
        path = q;
    }
    path
}
fn eval(a: &[f64], t: f64) -> f64 {
    let mut p = a.to_vec();
    for k in (1..p.len()).rev() {
        for i in 0..k {
            p[i] = (1. - t) * p[i] + t * p[i + 1];
        }
    }
    p[0]
}
fn derivative(a: &[f64], t: f64) -> f64 {
    let d = (a.len() - 1) as f64;
    eval(
        &a.windows(2).map(|p| d * (p[1] - p[0])).collect::<Vec<_>>(),
        t,
    )
}

struct Path<'a> {
    source: &'a IsoCurve,
    uv: Vec<[f64; 2]>,
    uv_weights: Vec<f64>,
    /// All tensor homogeneous coefficients divided by the corresponding
    /// positive common denominator coefficient, for normalized solve rows.
    basis: Vec<Vec<f64>>,
    target: Vec<f64>,
    degree: usize,
    denominator: Vec<f64>,
    source_multiplier: Option<Vec<f64>>,
}
impl<'a> Path<'a> {
    fn new(source: &'a IsoCurve, s: &Surface, chart: Chart) -> Result<Self, GuideFitError> {
        if source.axis().pole_count() != source.axis().degree() + 1 {
            return Err(unsupported(
                "projected guide requires single span",
                source.axis().degree() as f64,
            ));
        }
        let polynomial = source.weights().iter().all(|w| *w == 1.);
        let source_uv: Vec<_> = source.poles().iter().map(|&p| chart.map(p)).collect();
        let uv = if polynomial {
            reduce(source_uv)
        } else {
            source_uv
        };
        let outside = uv
            .iter()
            .flatten()
            .map(|&x| (-x).max(x - 1.).max(0.))
            .fold(0., f64::max);
        if outside > 1e-12 || uv.iter().flatten().any(|x| !x.is_finite()) {
            return Err(unsupported(
                "projected guide outside control hull of chart",
                outside,
            ));
        }
        // Tiny floating error at the exact chart border is clamped only in
        // the native path; the physical guide discrepancy is bounded later.
        let uv: Vec<_> = uv.into_iter().map(|p| p.map(|x| x.clamp(0., 1.))).collect();
        // Retain every rational source control and its exact normalized
        // weight. Degree reduction applies only to polynomial UV paths.
        let uv_weights = if polynomial {
            vec![1.; uv.len()]
        } else {
            source.weights().to_vec()
        };
        let u: Vec<_> = uv.iter().zip(&uv_weights).map(|(p, w)| p[0] * w).collect();
        let v: Vec<_> = uv.iter().zip(&uv_weights).map(|(p, w)| p[1] * w).collect();
        let p = s.axes().0.degree();
        let q = s.axes().1.degree();
        let degree = ((uv.len() - 1) * (p + q)).max(source.axis().degree());
        if degree > 72 {
            return Err(unsupported(
                "projected composition degree budget",
                degree as f64,
            ));
        }
        let bu = compose_basis(&u, &uv_weights, p);
        let bv = compose_basis(&v, &uv_weights, q);
        let denominator = if polynomial {
            vec![1.; degree + 1]
        } else {
            elevate_coefficients(&power(&uv_weights, p + q), degree)
        };
        let max = denominator.iter().copied().fold(0., f64::max);
        let min = denominator.iter().copied().fold(f64::INFINITY, f64::min);
        if !min.is_finite() || !max.is_finite() || max <= 0. || min <= 0. || min / max < 1e-12 {
            return Err(unsupported(
                "projected composed denominator ratio",
                min / max,
            ));
        }
        let mut basis: Vec<_> = bv
            .iter()
            .flat_map(|b| {
                bu.iter()
                    .map(move |a| elevate_coefficients(&multiply(a, b), degree))
            })
            .collect();
        // Every normalized coefficient is a nonnegative convex weight in
        // the tensor control net. Verify the independently expanded W^(p+q)
        // denominator against the actual sum before generating hard rows.
        for row in &mut basis {
            for (x, w) in row.iter_mut().zip(&denominator) {
                *x /= w;
                if !x.is_finite() || *x < 0. {
                    return Err(unsupported(
                        "projected negative composition coefficient",
                        *x,
                    ));
                }
            }
        }
        for k in 0..=degree {
            let sum: f64 = basis.iter().map(|b| b[k]).sum();
            if !sum.is_finite() || (sum - 1.).abs() > 1e-10 {
                return Err(unsupported(
                    "projected denominator partition residual",
                    (sum - 1.).abs(),
                ));
            }
        }
        // Source rational XYZ numerator is N_source/W; lift it to the
        // same denominator W^(p+q) without changing geometry. For
        // polynomial source the existing degree-elevation route applies.
        let source_multiplier = (!polynomial).then(|| power(source.weights(), p + q - 1));
        let height: Vec<_> = source.poles().iter().map(|&p| chart.height(p)).collect();
        let mut path = Self {
            source,
            uv,
            uv_weights,
            basis,
            target: vec![],
            degree,
            denominator,
            source_multiplier,
        };
        path.target = path.source_coefficients(&height);
        Ok(path)
    }
    fn source_coefficients(&self, coordinates: &[f64]) -> Vec<f64> {
        if let Some(multiplier) = &self.source_multiplier {
            let homogeneous: Vec<_> = coordinates
                .iter()
                .zip(self.source.weights())
                .map(|(x, w)| x * w)
                .collect();
            elevate_coefficients(&multiply(&homogeneous, multiplier), self.degree)
                .into_iter()
                .zip(&self.denominator)
                .map(|(x, w)| x / w)
                .collect()
        } else {
            elevate_coefficients(coordinates, self.degree)
        }
    }
}

pub fn fit_projected_surface_guides(
    seed: &Surface,
    guides: &[&IsoCurve],
    normal_direction: Point,
    options: GuideOptions,
) -> Result<ProjectedGuideFit, GuideFitError> {
    validate_options(options)?;
    if guides.is_empty() || guides.len() > MAX_GUIDES {
        return Err(invalid("guide count", guides.len() as f64));
    }
    if !unit_bezier(seed.axes().0, seed.weights()) || !unit_bezier(seed.axes().1, seed.weights()) {
        return Err(unsupported(
            "projected guide seed requires polynomial single span",
            seed.poles().len() as f64,
        ));
    }
    let len = crate::norm(normal_direction);
    if !len.is_finite() || len <= 0. {
        return Err(invalid("normal direction length", len));
    }
    let n = normal_direction.map(|x| x / len);
    let chart = Chart::new(seed, n)?;
    let (floor, stations) = match options.quality {
        GuideQuality::Auto => (3, 17),
        GuideQuality::High => (4, 33),
        GuideQuality::Max => (5, 65),
    };
    let mut candidate = seed.clone();
    for dir in [Direction::U, Direction::V] {
        let i = if dir == Direction::U { 0 } else { 2 };
        let degree = axis(seed, dir)
            .degree()
            .max(floor)
            .max(options.protected_continuity[i] + options.protected_continuity[i + 1] + 2);
        if degree > 6 {
            return Err(unsupported(
                "projected surface degree budget",
                degree as f64,
            ));
        }
        candidate = elevate(candidate, dir, degree)?;
    }
    if !candidate.weights().iter().all(|w| *w == 1.) {
        return Err(unsupported(
            "polynomial elevation produced nonunit weights",
            candidate
                .weights()
                .iter()
                .map(|w| (1. - w).abs())
                .fold(0., f64::max),
        ));
    }
    let (nu, nv) = (
        candidate.axes().0.pole_count(),
        candidate.axes().1.pole_count(),
    );
    let reference = reference_bias(&candidate, n, options)?;
    let original_height: Vec<_> = candidate.poles().iter().map(|&p| chart.height(p)).collect();
    let reference_height: Vec<_> = reference
        .poles()
        .iter()
        .map(|&p| [chart.height(p), 0., 0.])
        .collect();
    let mut terms = Vec::new();
    let mut targets = Vec::new();
    for j in 0..nv {
        for i in 0..nu {
            if protected(i, j, nu, nv, options.protected_continuity) {
                let k = j * nu + i;
                terms.push(vec![(k, 1.)]);
                targets.push([original_height[k], 0., 0.]);
            }
        }
    }
    let mut paths = Vec::new();
    let mut initial_gap = 0.0_f64;
    for source in guides {
        let path = Path::new(source, &candidate, chart)?;
        for k in 0..=path.degree {
            let row: Vec<_> = path
                .basis
                .iter()
                .enumerate()
                .filter_map(|(i, b)| (b[k] != 0.).then_some((i, b[k])))
                .collect();
            let old: f64 = row.iter().map(|(i, c)| original_height[*i] * c).sum();
            initial_gap = initial_gap.max((old - path.target[k]).abs());
            terms.push(row);
            targets.push([path.target[k], 0., 0.]);
        }
        paths.push(path);
    }
    // Factor every original coefficient row with deterministic rank
    // revelation (no discarded hard equations). Only scalar height varies.
    let factors = PivotedFactorization::new(reference_height.len(), &terms).map_err(|e| {
        GuideFitError::Solve {
            cause: NetworkError::Solve(e),
            max_seed_guide_gap_mm: initial_gap,
        }
    })?;
    let solved =
        factors
            .project(&reference_height, &targets)
            .map_err(|e| GuideFitError::Solve {
                cause: NetworkError::Solve(e),
                max_seed_guide_gap_mm: initial_gap,
            })?;
    let mut protected_gap = 0.0_f64;
    let mut poles = Vec::new();
    for j in 0..nv {
        for i in 0..nu {
            let k = j * nu + i;
            let displacement = solved.points[k][0] - original_height[k];
            let before = candidate.poles()[k];
            let p = std::array::from_fn(|d| before[d] + displacement * n[d]);
            if protected(i, j, nu, nv, options.protected_continuity) {
                protected_gap = protected_gap.max(gap(p, before));
            }
            poles.push(p);
        }
    }
    if protected_gap > PROTECTED_TOL_MM {
        return Err(GuideFitError::BoundaryTolerance {
            max_pole_displacement_mm: protected_gap,
            target_mm: PROTECTED_TOL_MM,
        });
    }
    let surface = Surface::new(
        candidate.axes().0.clone(),
        candidate.axes().1.clone(),
        poles,
        candidate.weights().to_vec(),
    )
    .map_err(geo("projected guide surface"))?;
    let cert =
        certify_rational_surface_normal(&surface, n).map_err(geo("projected guide regularity"))?;
    let tolerance = if options.satisfy_tolerances {
        options.tolerances
    } else {
        GuideTolerances::default()
    };
    let mut reports = Vec::new();
    let [ulo, uhi] = surface.axes().0.domain();
    let [vlo, vhi] = surface.axes().1.domain();
    for (i, path) in paths.iter().enumerate() {
        let mut bound = 0.0_f64;
        let source_coefficients: Vec<_> = (0..3)
            .map(|d| {
                path.source_coefficients(
                    &path.source.poles().iter().map(|p| p[d]).collect::<Vec<_>>(),
                )
            })
            .collect();
        // Independently evaluate every native composition coefficient in
        // XYZ, not only the scalar rows used by the solve. A common
        // Bernstein basis with positive common denominator gives a
        // rational convex-hull bound: each normalized XYZ difference
        // coefficient is weighted by D_k B_k / sum(D_k B_k).
        for k in 0..=path.degree {
            let actual: Point = std::array::from_fn(|d| {
                surface
                    .poles()
                    .iter()
                    .zip(&path.basis)
                    .map(|(p, b)| p[d] * b[k])
                    .sum()
            });
            let target = std::array::from_fn(|d| source_coefficients[d][k]);
            bound = bound.max(gap(actual, target));
        }
        let u: Vec<_> = path
            .uv
            .iter()
            .zip(&path.uv_weights)
            .map(|(p, w)| p[0] * w)
            .collect();
        let v: Vec<_> = path
            .uv
            .iter()
            .zip(&path.uv_weights)
            .map(|(p, w)| p[1] * w)
            .collect();
        let [lo, hi] = path.source.axis().domain();
        let mut sample_gap = 0.0_f64;
        let mut angle = 0.0_f64;
        for k in 0..stations {
            let t = k as f64 / (stations - 1) as f64;
            let w = eval(&path.uv_weights, t);
            let dw = derivative(&path.uv_weights, t);
            if !w.is_finite() || w <= 0. {
                return Err(unsupported(
                    "projected guide nonpositive evaluated denominator",
                    w,
                ));
            }
            let a = (eval(&u, t) / w).clamp(0., 1.);
            let b = (eval(&v, t) / w).clamp(0., 1.);
            let jet = surface
                .jet_ordered(mapped([ulo, uhi], a), mapped([vlo, vhi], b), 1)
                .map_err(geo("projected guide verification"))?;
            let target = path
                .source
                .jet_ordered(mapped([lo, hi], t), 1)
                .map_err(geo("projected source verification"))?;
            sample_gap = sample_gap.max(gap(jet[0][0], target[0]));
            // Native quotient derivatives, then chain into the original
            // source-parameter tangent independently of coefficient solve.
            let du = (derivative(&u, t) - a * dw) / w * (uhi - ulo);
            let dv = (derivative(&v, t) - b * dw) / w * (vhi - vlo);
            let tangent = std::array::from_fn(|d| jet[1][0][d] * du + jet[0][1][d] * dv);
            angle = angle.max(tangent_angle(tangent, target[1].map(|x| x * (hi - lo))));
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
        let uv_poles = path
            .uv
            .iter()
            .map(|p| [mapped([ulo, uhi], p[0]), mapped([vlo, vhi], p[1])])
            .collect();
        let closed = gap(
            path.source.poles()[0],
            *path
                .source
                .poles()
                .last()
                .ok_or(invalid("empty guide", 0.))?,
        ) <= 1e-8;
        reports.push(ProjectedGuideReport {
            uv_poles,
            uv_weights: path.uv_weights.clone(),
            min_composed_denominator: path
                .denominator
                .iter()
                .copied()
                .fold(f64::INFINITY, f64::min),
            source_domain: [lo, hi],
            max_distance_bound_mm: bound,
            max_sample_distance_mm: sample_gap,
            max_sample_tangent_angle_deg: angle,
            stations,
            closed,
        });
    }
    Ok(ProjectedGuideFit {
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
