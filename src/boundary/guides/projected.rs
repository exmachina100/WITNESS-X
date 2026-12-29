//! Exact Bernstein control-row composition on an admitted affine chart.
//! Only height is free; in-plane source coordinates are retained.
use super::*;
use crate::constraints::PivotedFactorization;

/// A source guide whose chart path is either inferred from its world-space
/// projection or explicitly prescribed by the caller through an iso map.
#[derive(Clone, Copy, Debug)]
pub enum ChartGuide<'a> {
    Mapped(SurfaceGuide<'a>),
    Projected(&'a IsoCurve),
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ChartGuidePlacement {
    Mapped {
        direction: Direction,
        fixed: f64,
        span: [f64; 2],
        reverse: bool,
    },
    Projected,
}
impl<'a> ChartGuide<'a> {
    fn source(self) -> &'a IsoCurve {
        match self {
            Self::Mapped(g) => g.curve,
            Self::Projected(c) => c,
        }
    }
    fn placement(self) -> ChartGuidePlacement {
        match self {
            Self::Mapped(g) => ChartGuidePlacement::Mapped {
                direction: g.direction,
                fixed: g.fixed,
                span: g.span,
                reverse: g.reverse,
            },
            Self::Projected(_) => ChartGuidePlacement::Projected,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct ProjectedGuideReport {
    /// Input guide identity within this call; exactly one report per input.
    pub guide_index: usize,
    pub placement: ChartGuidePlacement,
    /// Explicit caller-map in-plane discrepancy bound, if mapped.
    pub max_mapping_error_bound_mm: Option<f64>,
    /// Full native UV knot vector and degree. For a single polynomial
    /// span these describe the verified reduced path; multispan retains
    /// the original source axis.
    pub uv_degree: usize,
    pub uv_knots: Vec<f64>,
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
    /// Number of original native guide evaluations (shared knots counted once).
    pub stations: usize,
    pub closed: bool,
    /// Exact native Bézier span mapping and independent one-sided evidence.
    pub spans: Vec<ProjectedGuideSpanReport>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ProjectedGuideSpanReport {
    pub source_domain: [f64; 2],
    pub uv_degree: usize,
    pub uv_poles: Vec<[f64; 2]>,
    pub uv_weights: Vec<f64>,
    pub min_composed_denominator: f64,
    pub max_distance_bound_mm: f64,
    pub max_sample_distance_mm: f64,
    pub max_sample_tangent_angle_deg: f64,
    pub stations: usize,
}

/// Analytically invertible projection of the single polynomial support.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ProjectedChart {
    Affine,
    /// In the admitted affine corner frame, a=u, b=v+k*u*(1-u).
    TriangularQuadraticShear {
        coefficient: f64,
    },
    /// Transposed profile a=u+k*v*(1-v), b=v in the same positive frame.
    TransposedQuadraticShear {
        coefficient: f64,
    },
}

#[derive(Clone, Debug, PartialEq)]
pub struct ProjectedGuideFit {
    pub patch: BoundaryPatch,
    pub chart: ProjectedChart,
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
    shear: f64,
    transposed: bool,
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
        let mut chart = Self {
            origin,
            u,
            v,
            n,
            gram,
            det,
            shear: 0.,
            transposed: false,
        };
        // Unit weights and single clamped spans are checked by the caller.
        // A coefficient identity certifies the entire polynomial projected
        // chart. First try the preexisting affine profile.
        let p = nu - 1;
        let q = nv - 1;
        let chart_gap = |k: f64, transpose: bool| -> f64 {
            let mut max_gap = 0.0_f64;
            for j in 0..nv {
                for i in 0..nu {
                    let mut a = i as f64 / p as f64;
                    let mut b = j as f64 / q as f64;
                    if transpose {
                        let shape = if q >= 2 {
                            (j * (q - j)) as f64 / (q * (q - 1)) as f64
                        } else {
                            0.
                        };
                        a += k * shape;
                    } else {
                        let shape = if p >= 2 {
                            (i * (p - i)) as f64 / (p * (p - 1)) as f64
                        } else {
                            0.
                        };
                        b += k * shape;
                    }
                    let actual = planar(sub(s.poles()[j * nu + i], origin), n);
                    let expected = std::array::from_fn(|d| u[d] * a + v[d] * b);
                    let error = gap(actual, expected);
                    if !error.is_finite() {
                        return f64::INFINITY;
                    }
                    max_gap = max_gap.max(error);
                }
            }
            max_gap
        };
        let affine_gap = chart_gap(0., false);
        if affine_gap <= 1e-8 {
            return Ok(chart);
        }
        // The two triangular quadratic profiles are distinct orientations
        // in the same positively oriented corner frame, not a UV swap.
        // a=u,b=v+k*u*(1-u) or a=u+k*v*(1-v),b=v.
        // Each has determinant 1 and a unique analytic inverse. Infer the
        // coefficient from the appropriate first border control, then
        // certify every projected Bernstein control in world units.
        let mut best_gap = affine_gap;
        for transpose in [false, true] {
            let degree = if transpose { q } else { p };
            if degree < 2 {
                continue;
            }
            let k = if transpose {
                chart.map(s.poles()[nu])[0] * q as f64
            } else {
                chart.map(s.poles()[1])[1] * p as f64
            };
            if !k.is_finite() || k.abs() > 0.5 || k.abs() <= 1e-12 {
                continue;
            }
            let residual = chart_gap(k, transpose);
            best_gap = best_gap.min(residual);
            if residual <= 1e-8 {
                chart.shear = k;
                chart.transposed = transpose;
                return Ok(chart);
            }
        }
        Err(unsupported(
            "projected quadratic chart control deviation mm",
            best_gap,
        ))
    }
    fn kind(self) -> ProjectedChart {
        if self.shear == 0. {
            ProjectedChart::Affine
        } else if self.transposed {
            ProjectedChart::TransposedQuadraticShear {
                coefficient: self.shear,
            }
        } else {
            ProjectedChart::TriangularQuadraticShear {
                coefficient: self.shear,
            }
        }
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

/// Verify the common positive denominator and independently check every
/// tensor partition identity after row normalization.
fn normalize_composition(basis: &mut [Vec<f64>], denominator: &[f64]) -> Result<(), GuideFitError> {
    if denominator.iter().any(|w| !w.is_finite() || *w <= 0.)
        || basis.iter().any(|r| r.len() != denominator.len())
    {
        return Err(unsupported(
            "projected invalid composition denominator or row length",
            denominator.len() as f64,
        ));
    }
    let max = denominator.iter().copied().fold(0., f64::max);
    let min = denominator.iter().copied().fold(f64::INFINITY, f64::min);
    if !min.is_finite() || !max.is_finite() || max <= 0. || min <= 0. || min / max < 1e-12 {
        return Err(unsupported(
            "projected composed denominator ratio",
            min / max,
        ));
    }
    for row in basis.iter_mut() {
        for (x, w) in row.iter_mut().zip(denominator) {
            *x /= w;
            if !x.is_finite() || *x < 0. {
                return Err(unsupported(
                    "projected negative composition coefficient",
                    *x,
                ));
            }
        }
    }
    for k in 0..denominator.len() {
        let sum: f64 = basis.iter().map(|b| b[k]).sum();
        if !sum.is_finite() || (sum - 1.).abs() > 1e-10 {
            return Err(unsupported(
                "projected denominator partition residual",
                (sum - 1.).abs(),
            ));
        }
    }
    Ok(())
}

fn validate_mapped(s: &Surface, g: SurfaceGuide<'_>) -> Result<(), GuideFitError> {
    let [lo, hi] = axis(s, g.direction).domain();
    let [a, b] = axis(s, other(g.direction)).domain();
    if !(a < g.fixed && g.fixed < b) {
        return Err(invalid("fixed interior parameter", g.fixed));
    }
    if !(lo <= g.span[0] && g.span[0] < g.span[1] && g.span[1] <= hi) {
        return Err(invalid("guide native span", g.span[1] - g.span[0]));
    }
    Ok(())
}
fn prescribed_native(g: SurfaceGuide<'_>, t: f64) -> [f64; 2] {
    let [lo, hi] = g.curve.axis().domain();
    let f = (t - lo) / (hi - lo);
    uv(g, mapped(g.span, if g.reverse { 1. - f } else { f }))
}
fn prescribed_normalized(s: &Surface, g: SurfaceGuide<'_>, t: f64) -> [f64; 2] {
    let [u, v] = prescribed_native(g, t);
    let [a, b] = s.axes().0.domain();
    let [c, d] = s.axes().1.domain();
    [(u - a) / (b - a), (v - c) / (d - c)]
}

/// The source physical in-plane curve must already correspond to the
/// caller-selected native affine iso map. Check the entire rational
/// discrepancy numerator in a common elevated Bernstein basis before
/// admitting the height constraints. No nearest-point remapping.
fn mapped_projection_bound(source: &IsoCurve, path: &[[f64; 2]; 2], chart: Chart) -> f64 {
    // The explicit native path remains affine over the original source
    // parameter. Forward-compose that path through the admitted chart
    // before comparing the source: the triangular shear contributes an
    // exact quadratic Bernstein term to the projected world coordinates.
    let u = path.map(|p| p[0]);
    let v = path.map(|p| p[1]);
    let (a, b) = if chart.shear == 0. {
        (u.to_vec(), v.to_vec())
    } else if chart.transposed {
        let q = multiply(&v, &v.map(|x| 1. - x));
        let ue = elevate_coefficients(&u, 2);
        (
            ue.into_iter()
                .zip(q)
                .map(|(x, y)| x + chart.shear * y)
                .collect(),
            elevate_coefficients(&v, 2),
        )
    } else {
        let q = multiply(&u, &u.map(|x| 1. - x));
        let ve = elevate_coefficients(&v, 2);
        (
            elevate_coefficients(&u, 2),
            ve.into_iter()
                .zip(q)
                .map(|(x, y)| x + chart.shear * y)
                .collect(),
        )
    };
    let degree = source.axis().degree() + a.len() - 1;
    let w = source.weights();
    let denominator = elevate_coefficients(w, degree);
    let expected: Vec<_> = (0..3)
        .map(|d| {
            let projected: Vec<_> = a
                .iter()
                .zip(&b)
                .map(|(a, b)| chart.u[d] * a + chart.v[d] * b)
                .collect();
            multiply(&projected, w)
        })
        .collect();
    let actual: Vec<_> = (0..3)
        .map(|d| {
            let h: Vec<_> = source
                .poles()
                .iter()
                .zip(w)
                .map(|(&p, &w)| planar(sub(p, chart.origin), chart.n)[d] * w)
                .collect();
            elevate_coefficients(&h, degree)
        })
        .collect();
    let mut bound = 0.0_f64;
    for k in 0..=degree {
        if !denominator[k].is_finite() || denominator[k] <= 0. {
            return f64::INFINITY;
        }
        let difference: Point =
            std::array::from_fn(|d| (actual[d][k] - expected[d][k]) / denominator[k]);
        let magnitude = crate::norm(difference);
        if !magnitude.is_finite() {
            return f64::INFINITY;
        }
        bound = bound.max(magnitude);
    }
    bound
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
    fn new(
        source: &'a IsoCurve,
        s: &Surface,
        chart: Chart,
        allow_reduce: bool,
    ) -> Result<Self, GuideFitError> {
        if source.axis().pole_count() != source.axis().degree() + 1 {
            return Err(unsupported(
                "projected guide requires single span",
                source.axis().degree() as f64,
            ));
        }
        if chart.shear != 0. {
            return Self::new_sheared(source, s, chart, allow_reduce, [None; 2]);
        }
        let polynomial = source.weights().iter().all(|w| *w == 1.);
        let source_uv: Vec<_> = source.poles().iter().map(|&p| chart.map(p)).collect();
        let uv = if polynomial && allow_reduce {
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
        let mut basis: Vec<_> = bv
            .iter()
            .flat_map(|b| {
                bu.iter()
                    .map(move |a| elevate_coefficients(&multiply(a, b), degree))
            })
            .collect();
        normalize_composition(&mut basis, &denominator)?;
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
    /// Exact rational inverse of the admitted triangular quadratic chart.
    /// World-space projected coordinates a=A/W, b=B/W yield
    /// u=A/W and v=B/W-k*(A/W)*(1-A/W). Form homogeneous UV controls
    /// U=A*W, V=B*W-k*A*(W-A), D=W^2 by Bernstein multiplication.
    /// The transposed chart instead uses U=A*W-k*B*(W-B), V=B*W.
    fn new_sheared(
        source: &'a IsoCurve,
        s: &Surface,
        chart: Chart,
        allow_reduce: bool,
        anchors: [Option<[f64; 2]>; 2],
    ) -> Result<Self, GuideFitError> {
        let polynomial = source.weights().iter().all(|w| *w == 1.);
        let w = source.weights();
        let affine_uv: Vec<_> = source.poles().iter().map(|&p| chart.map(p)).collect();
        let a: Vec<_> = affine_uv.iter().zip(w).map(|(uv, w)| uv[0] * w).collect();
        let b: Vec<_> = affine_uv.iter().zip(w).map(|(uv, w)| uv[1] * w).collect();
        let aw = multiply(&a, w);
        let bw = multiply(&b, w);
        // In the transposed profile u=a-k*b*(1-b), v=b.
        // Both orientations share the same exact positive denominator W².
        let (au, bv) = if chart.transposed {
            let complement: Vec<_> = w.iter().zip(&b).map(|(w, b)| w - b).collect();
            let bend = multiply(&b, &complement);
            (
                aw.iter()
                    .zip(&bend)
                    .map(|(x, y)| x - chart.shear * y)
                    .collect::<Vec<_>>(),
                bw,
            )
        } else {
            let complement: Vec<_> = w.iter().zip(&a).map(|(w, a)| w - a).collect();
            let bend = multiply(&a, &complement);
            (
                aw,
                bw.iter()
                    .zip(&bend)
                    .map(|(x, y)| x - chart.shear * y)
                    .collect::<Vec<_>>(),
            )
        };
        let d = if polynomial {
            vec![1.; 2 * source.axis().degree() + 1]
        } else {
            multiply(w, w)
        };
        let scale = d.iter().copied().fold(0., f64::max);
        if !scale.is_finite()
            || scale <= 0.
            || d.iter()
                .any(|w| !w.is_finite() || *w <= 0. || *w / scale < 1e-12)
        {
            return Err(unsupported(
                "projected quadratic inverse denominator",
                scale,
            ));
        }
        let raw_uv: Vec<_> = au
            .iter()
            .zip(&bv)
            .zip(&d)
            .map(|((u, v), w)| [u / w, v / w])
            .collect();
        let uv = if polynomial && allow_reduce {
            reduce(raw_uv)
        } else {
            raw_uv
        };
        let outside = uv
            .iter()
            .flatten()
            .map(|&x| (-x).max(x - 1.).max(0.))
            .fold(0., f64::max);
        if outside > 1e-12 || uv.iter().flatten().any(|x| !x.is_finite()) {
            return Err(unsupported(
                "projected quadratic inverse outside chart control hull",
                outside,
            ));
        }
        // Exact inverse path admission is based on its positive rational
        // control hull. Tiny numerical endpoint clamping is included in
        // the later full original-source 3D correspondence bound.
        let mut uv: Vec<_> = uv.into_iter().map(|p| p.map(|x| x.clamp(0., 1.))).collect();
        // A shared original knot has one exact inverse. Reconcile only
        // floating-point extraction residue at that knot, before
        // composition and the hard solve. Every adjusted endpoint then
        // participates in the whole original-source XYZ coefficient bound.
        for (index, anchor) in [0, uv.len() - 1].into_iter().zip(anchors) {
            if let Some(a) = anchor {
                let error = (a[0] - uv[index][0]).hypot(a[1] - uv[index][1]);
                if !error.is_finite() || error > 1e-12 {
                    return Err(unsupported(
                        "quadratic inverse shared-knot UV discrepancy",
                        error,
                    ));
                }
                uv[index] = a;
            }
        }
        let uv_weights = if polynomial {
            vec![1.; uv.len()]
        } else {
            d.iter().map(|w| w / scale).collect()
        };
        let u: Vec<_> = uv.iter().zip(&uv_weights).map(|(p, w)| p[0] * w).collect();
        let v: Vec<_> = uv.iter().zip(&uv_weights).map(|(p, w)| p[1] * w).collect();
        let p = s.axes().0.degree();
        let q = s.axes().1.degree();
        let m = p + q;
        let degree = ((uv.len() - 1) * m).max(source.axis().degree());
        if degree > 72 {
            return Err(unsupported(
                "projected quadratic composition degree budget",
                degree as f64,
            ));
        }
        let bu = compose_basis(&u, &uv_weights, p);
        let bv = compose_basis(&v, &uv_weights, q);
        let denominator = if polynomial {
            vec![1.; degree + 1]
        } else {
            elevate_coefficients(&power(&uv_weights, m), degree)
        };
        let mut basis: Vec<_> = bv
            .iter()
            .flat_map(|b| {
                bu.iter()
                    .map(move |a| elevate_coefficients(&multiply(a, b), degree))
            })
            .collect();
        normalize_composition(&mut basis, &denominator)?;
        // The normalized inverse denominator is D/scale=W^2/scale.
        // Its tensor composition denominator is W^(2m)/scale^m.
        // Lift the *original* world numerator by W^(2m-1)/scale^m.
        let source_multiplier = if polynomial {
            None
        } else {
            let divisor = scale.powi(m as i32);
            if !divisor.is_finite() || divisor <= 0. {
                return Err(unsupported(
                    "projected quadratic denominator normalization",
                    divisor,
                ));
            }
            Some(
                power(w, 2 * m - 1)
                    .into_iter()
                    .map(|x| x / divisor)
                    .collect(),
            )
        };
        let height: Vec<_> = source.poles().iter().map(|&p| chart.height(p)).collect();
        let mut result = Self {
            source,
            uv,
            uv_weights,
            basis,
            target: vec![],
            degree,
            denominator,
            source_multiplier,
        };
        result.target = result.source_coefficients(&height);
        Ok(result)
    }

    fn new_mapped(
        source: &'a IsoCurve,
        s: &Surface,
        chart: Chart,
        g: SurfaceGuide<'_>,
        guide_index: usize,
    ) -> Result<(Self, f64), GuideFitError> {
        let path = source
            .axis()
            .domain()
            .map(|t| prescribed_normalized(s, g, t));
        let bound = mapped_projection_bound(source, &path, chart);
        const MAP_TOL: f64 = 1e-8;
        if !bound.is_finite() || bound > MAP_TOL {
            return Err(GuideFitError::Conflict {
                guide_a: guide_index,
                guide_b: None,
                max_gap_mm: bound,
                target_mm: MAP_TOL,
            });
        }
        // The actual solve follows the explicitly prescribed polynomial
        // affine path, even if a tiny floating-point map discrepancy was
        // admitted. For a rational source, multiply every polynomial
        // surface-composition basis by its original W to obtain the same
        // positive denominator as the source numerator.
        let uv = path.to_vec();
        let uv_weights = vec![1.; 2];
        let u = path.map(|p| p[0]);
        let v = path.map(|p| p[1]);
        let p = s.axes().0.degree();
        let q = s.axes().1.degree();
        let rational = source.weights().iter().any(|w| *w != 1.);
        let degree = if rational {
            p + q + source.axis().degree()
        } else {
            (p + q).max(source.axis().degree())
        };
        if degree > 72 {
            return Err(unsupported(
                "mapped composition degree budget",
                degree as f64,
            ));
        }
        let bu = compose_basis(&u, &uv_weights, p);
        let bv = compose_basis(&v, &uv_weights, q);
        let denominator = if rational {
            elevate_coefficients(source.weights(), degree)
        } else {
            vec![1.; degree + 1]
        };
        let mut basis: Vec<_> = bv
            .iter()
            .flat_map(|b| {
                bu.iter().map(move |a| {
                    let product = multiply(a, b);
                    let weighted = if rational {
                        multiply(&product, source.weights())
                    } else {
                        product
                    };
                    elevate_coefficients(&weighted, degree)
                })
            })
            .collect();
        normalize_composition(&mut basis, &denominator)?;
        let height: Vec<_> = source.poles().iter().map(|&p| chart.height(p)).collect();
        let mut result = Self {
            source,
            uv,
            uv_weights,
            basis,
            target: vec![],
            degree,
            denominator,
            source_multiplier: rational.then_some(vec![1.]),
        };
        result.target = result.source_coefficients(&height);
        Ok((result, bound))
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

const MAX_PROJECTED_SPANS: usize = 16;
const MAX_PROJECTED_ROWS: usize = 1024;

fn native_span_domains(c: &IsoCurve) -> Vec<[f64; 2]> {
    c.axis()
        .knots()
        .windows(2)
        .filter(|w| w[0] < w[1])
        .map(|w| [w[0], w[1]])
        .collect()
}

/// Exact native rational knot insertion/subdivision on the constant strip.
/// No resampling and no fitting. Verify original interval coverage.
fn extract_guide_spans(c: &IsoCurve) -> Result<Vec<IsoCurve>, GuideFitError> {
    let domains = native_span_domains(c);
    if domains.len() == 1 {
        return Ok(vec![c.clone()]);
    }
    let cells = crate::refine::bezier_cells(&strip(c)?)
        .map_err(geo("projected guide native span extraction"))?;
    let spans: Vec<_> = cells.iter().map(row).collect::<Result<_, _>>()?;
    if spans.len() != domains.len()
        || spans
            .iter()
            .zip(&domains)
            .any(|(s, d)| s.axis().domain() != *d || s.axis().pole_count() != s.axis().degree() + 1)
    {
        return Err(unsupported(
            "projected guide extraction coverage",
            spans.len() as f64,
        ));
    }
    Ok(spans)
}

fn verify_span(
    path: &Path<'_>,
    surface: &Surface,
    stations: usize,
) -> Result<ProjectedGuideSpanReport, GuideFitError> {
    let mut bound = 0.0_f64;
    let source_coefficients: Vec<_> = (0..3)
        .map(|d| {
            path.source_coefficients(&path.source.poles().iter().map(|p| p[d]).collect::<Vec<_>>())
        })
        .collect();
    // All 3D residual numerator coefficients share the positive denominator:
    // the normalized differences enclose the whole span by convexity.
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
    let [ulo, uhi] = surface.axes().0.domain();
    let [vlo, vhi] = surface.axes().1.domain();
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
            .map_err(geo("projected guide span verification"))?;
        let target = path
            .source
            .jet_ordered(mapped([lo, hi], t), 1)
            .map_err(geo("projected source span verification"))?;
        sample_gap = sample_gap.max(gap(jet[0][0], target[0]));
        let du = (derivative(&u, t) - a * dw) / w * (uhi - ulo);
        let dv = (derivative(&v, t) - b * dw) / w * (vhi - vlo);
        let tangent = std::array::from_fn(|d| jet[1][0][d] * du + jet[0][1][d] * dv);
        angle = angle.max(tangent_angle(tangent, target[1].map(|x| x * (hi - lo))));
    }
    let uv_poles = path
        .uv
        .iter()
        .map(|p| [mapped([ulo, uhi], p[0]), mapped([vlo, vhi], p[1])])
        .collect();
    Ok(ProjectedGuideSpanReport {
        source_domain: [lo, hi],
        uv_degree: path.uv.len() - 1,
        uv_poles,
        uv_weights: path.uv_weights.clone(),
        min_composed_denominator: path
            .denominator
            .iter()
            .copied()
            .fold(f64::INFINITY, f64::min),
        max_distance_bound_mm: bound.max(sample_gap),
        max_sample_distance_mm: sample_gap,
        max_sample_tangent_angle_deg: angle,
        stations,
    })
}

/// Join already-certified inverse Bézier paths as one native clamped
/// rational B-spline with full interior multiplicity. A positive constant
/// homogeneous rescaling leaves each span's locus and parameterization
/// unchanged. Match weights at the shared control; normalize globally.
type JoinedInverseUv = (usize, Vec<f64>, Vec<[f64; 2]>, Vec<f64>);
fn join_inverse_uv_spans(
    spans: &[ProjectedGuideSpanReport],
) -> Result<JoinedInverseUv, GuideFitError> {
    let first = spans.first().ok_or(invalid("inverse span count", 0.))?;
    let degree = first.uv_degree;
    let mut knots = vec![first.source_domain[0]; degree + 1];
    let mut poles: Vec<[f64; 2]> = Vec::new();
    let mut weights: Vec<f64> = Vec::new();
    for (i, span) in spans.iter().enumerate() {
        if span.uv_degree != degree
            || span.uv_poles.len() != degree + 1
            || span.uv_weights.len() != degree + 1
        {
            return Err(unsupported(
                "quadratic inverse joined span degree",
                span.uv_degree as f64,
            ));
        }
        if i > 0 {
            if spans[i - 1].source_domain[1] != span.source_domain[0]
                || poles.last() != span.uv_poles.first()
            {
                return Err(unsupported(
                    "quadratic inverse joined span continuity",
                    i as f64,
                ));
            }
            knots.extend(vec![span.source_domain[0]; degree]);
        }
        let scale = if i == 0 {
            1.
        } else {
            weights[weights.len() - 1] / span.uv_weights[0]
        };
        if !scale.is_finite() || scale <= 0. {
            return Err(unsupported("quadratic inverse joined weight scale", scale));
        }
        for (&p, &w) in span
            .uv_poles
            .iter()
            .zip(&span.uv_weights)
            .skip(usize::from(i > 0))
        {
            let scaled = w * scale;
            if !scaled.is_finite() || scaled <= 0. {
                return Err(unsupported("quadratic inverse joined weight", scaled));
            }
            poles.push(p);
            weights.push(scaled);
        }
    }
    let end = spans
        .last()
        .ok_or(invalid("inverse span count", 0.))?
        .source_domain[1];
    knots.extend(vec![end; degree + 1]);
    let max = weights.iter().copied().fold(0., f64::max);
    if !max.is_finite() || max <= 0. {
        return Err(unsupported("quadratic inverse joined denominator", max));
    }
    for w in &mut weights {
        *w /= max;
        if !w.is_finite() || *w < 1e-12 {
            return Err(unsupported(
                "quadratic inverse joined denominator ratio",
                *w,
            ));
        }
    }
    Axis::new(degree, knots.clone()).map_err(geo("quadratic inverse joined native axis"))?;
    Ok((degree, knots, poles, weights))
}

fn original_proof(
    surface: &Surface,
    source: &IsoCurve,
    uv: &IsoCurve,
    domains: &[[f64; 2]],
    stations: usize,
) -> Result<(f64, f64, usize), GuideFitError> {
    let [ulo, uhi] = surface.axes().0.domain();
    let [vlo, vhi] = surface.axes().1.domain();
    let mut max_gap = 0.0_f64;
    let mut angle = 0.0_f64;
    let mut count = 0;
    for (index, &domain) in domains.iter().enumerate() {
        for k in 0..stations {
            // At shared knots, the original curve has the native
            // right-sided convention. Evaluate it once, at the next span's
            // start; the isolated span verification tests both sides.
            if k + 1 == stations && index + 1 < domains.len() {
                continue;
            }
            let t = mapped(domain, k as f64 / (stations - 1) as f64);
            let path = uv
                .jet_ordered(t, 1)
                .map_err(geo("original native UV path verification"))?;
            let target = source
                .jet_ordered(t, 1)
                .map_err(geo("original guide verification"))?;
            let a = (path[0][0] - ulo) / (uhi - ulo);
            let b = (path[0][1] - vlo) / (vhi - vlo);
            let outside = (-a).max(a - 1.).max(-b).max(b - 1.).max(0.);
            if !outside.is_finite() || outside > 1e-10 {
                return Err(unsupported(
                    "original projected UV observation outside domain",
                    outside,
                ));
            }
            let jet = surface
                .jet_ordered(path[0][0].clamp(ulo, uhi), path[0][1].clamp(vlo, vhi), 1)
                .map_err(geo("original projected surface verification"))?;
            max_gap = max_gap.max(gap(jet[0][0], target[0]));
            let tangent =
                std::array::from_fn(|d| jet[1][0][d] * path[1][0] + jet[0][1][d] * path[1][1]);
            angle = angle.max(tangent_angle(tangent, target[1]));
            count += 1;
        }
    }
    Ok((max_gap, angle, count))
}

pub fn fit_projected_surface_guides(
    seed: &Surface,
    guides: &[&IsoCurve],
    normal_direction: Point,
    options: GuideOptions,
) -> Result<ProjectedGuideFit, GuideFitError> {
    let chart_guides: Vec<_> = guides.iter().map(|&c| ChartGuide::Projected(c)).collect();
    fit_chart_surface_guides(seed, &chart_guides, normal_direction, options)
}

/// One canonical hard-constraint height solve for any mixture of
/// explicitly mapped isoparametric guides and automatically projected
/// polynomial or rational guides on either admitted chart profile.
pub fn fit_chart_surface_guides(
    seed: &Surface,
    guides: &[ChartGuide<'_>],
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
    for guide in guides {
        if let ChartGuide::Mapped(g) = *guide {
            validate_mapped(&candidate, g)?;
        }
    }
    let total_spans = guides
        .iter()
        .map(|guide| native_span_domains(guide.source()).len())
        .sum::<usize>();
    if total_spans > MAX_PROJECTED_SPANS {
        return Err(unsupported(
            "projected guide span budget",
            total_spans as f64,
        ));
    }
    let extracted: Vec<_> = guides
        .iter()
        .map(|guide| extract_guide_spans(guide.source()))
        .collect::<Result<_, _>>()?;
    let mut paths = Vec::new();
    let mut map_bounds = Vec::new();
    let mut initial_gap = 0.0_f64;
    for (guide_index, (guide, source_spans)) in guides.iter().zip(&extracted).enumerate() {
        let mut group: Vec<Path<'_>> = Vec::new();
        let mut max_map_bound = 0.0_f64;
        // Multispan retains each source UV Bézier basis exactly, so the
        // original native full UV mapping and its span restrictions agree.
        let allow_reduce = source_spans.len() == 1;
        for (span_index, span) in source_spans.iter().enumerate() {
            let path = match *guide {
                ChartGuide::Projected(source) if chart.shear != 0. && !allow_reduce => {
                    let start = group.last().and_then(|p| p.uv.last().copied());
                    let end = if span_index + 1 == source_spans.len()
                        && source
                            .poles()
                            .first()
                            .zip(source.poles().last())
                            .is_some_and(|(a, b)| gap(*a, *b) <= 1e-12)
                    {
                        group.first().map(|p| p.uv[0])
                    } else {
                        None
                    };
                    Path::new_sheared(span, &candidate, chart, false, [start, end])?
                }
                ChartGuide::Projected(_) => Path::new(span, &candidate, chart, allow_reduce)?,
                ChartGuide::Mapped(g) => {
                    let (path, bound) = Path::new_mapped(span, &candidate, chart, g, guide_index)?;
                    max_map_bound = max_map_bound.max(bound);
                    path
                }
            };
            if terms.len() + path.degree + 1 > MAX_PROJECTED_ROWS {
                return Err(unsupported(
                    "projected guide coefficient row budget",
                    (terms.len() + path.degree + 1) as f64,
                ));
            }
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
            group.push(path);
        }
        paths.push(group);
        map_bounds.push(matches!(guide, ChartGuide::Mapped(_)).then_some(max_map_bound));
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
    for (i, (guide, group)) in guides.iter().zip(&paths).enumerate() {
        let source = guide.source();
        let spans = group
            .iter()
            .map(|path| verify_span(path, &surface, stations))
            .collect::<Result<Vec<_>, _>>()?;
        let domains: Vec<_> = spans.iter().map(|s| s.source_domain).collect();
        let [lo, hi] = source.axis().domain();
        let (uv_degree, uv_knots, uv_poles, uv_weights) = if let ChartGuide::Mapped(g) = *guide {
            // Keep the full prescribed native map: one affine path over
            // the original guide domain, regardless of source knot count.
            (
                1,
                vec![lo, lo, hi, hi],
                vec![prescribed_native(g, lo), prescribed_native(g, hi)],
                vec![1.; 2],
            )
        } else if spans.len() == 1 {
            let span = &spans[0];
            let d = span.uv_degree;
            (
                d,
                vec![lo; d + 1].into_iter().chain(vec![hi; d + 1]).collect(),
                span.uv_poles.clone(),
                span.uv_weights.clone(),
            )
        } else if chart.shear != 0. {
            join_inverse_uv_spans(&spans)?
        } else {
            // The full original B-spline chart map is affine in rational
            // control points and retains original knots, multiplicities,
            // weights and native parameterization. Some full controls can
            // lie outside even when every exact span hull is admitted;
            // do not clamp or otherwise change those controls.
            let uv_poles = source
                .poles()
                .iter()
                .map(|&p| {
                    let a = chart.map(p);
                    [ulo + (uhi - ulo) * a[0], vlo + (vhi - vlo) * a[1]]
                })
                .collect();
            (
                source.axis().degree(),
                source.axis().knots().to_vec(),
                uv_poles,
                source.weights().to_vec(),
            )
        };
        let uv_curve = IsoCurve::new(
            Axis::new(uv_degree, uv_knots.clone()).map_err(geo("full native projected UV axis"))?,
            uv_poles.iter().map(|p| [p[0], p[1], 0.]).collect(),
            uv_weights.clone(),
        )
        .map_err(geo("full native projected UV curve"))?;
        let (original_gap, original_angle, original_stations) =
            original_proof(&surface, source, &uv_curve, &domains, stations)?;
        let bound = spans
            .iter()
            .map(|s| s.max_distance_bound_mm)
            .fold(original_gap, f64::max);
        let sample_gap = spans
            .iter()
            .map(|s| s.max_sample_distance_mm)
            .fold(original_gap, f64::max);
        let angle = spans
            .iter()
            .map(|s| s.max_sample_tangent_angle_deg)
            .fold(original_angle, f64::max);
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
        let closed = gap(
            source.poles()[0],
            *source.poles().last().ok_or(invalid("empty guide", 0.))?,
        ) <= 1e-8;
        let min_composed_denominator = spans
            .iter()
            .map(|s| s.min_composed_denominator)
            .fold(f64::INFINITY, f64::min);
        reports.push(ProjectedGuideReport {
            guide_index: i,
            placement: guide.placement(),
            max_mapping_error_bound_mm: map_bounds[i],
            uv_degree,
            uv_knots,
            uv_poles,
            uv_weights,
            min_composed_denominator,
            source_domain: [lo, hi],
            max_distance_bound_mm: bound,
            max_sample_distance_mm: sample_gap,
            max_sample_tangent_angle_deg: angle,
            stations: original_stations,
            closed,
            spans,
        });
    }
    Ok(ProjectedGuideFit {
        patch: BoundaryPatch {
            surface,
            projected_normal_lower_bound: cert.lower_bound,
        },
        chart: chart.kind(),
        guides: reports,
        max_protected_boundary_pole_displacement_mm: protected_gap,
        rank: solved.rank,
        options,
    })
}
