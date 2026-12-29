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

/// World guide associated with one support in a connected native graph.
#[derive(Clone, Copy, Debug)]
pub struct NetworkChartGuide<'a> {
    pub patch: usize,
    pub guide: ChartGuide<'a>,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NetworkChartGuideReport {
    pub patch: usize,
    pub guide_index: usize,
    pub placement: ChartGuidePlacement,
    pub chart: ProjectedChart,
    pub mapping_bound_mm: Option<f64>,
    pub path: ProjectedGuideSpanReport,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NetworkChartGuideFit {
    pub patches: Vec<BoundaryPatch>,
    pub guides: Vec<NetworkChartGuideReport>,
    pub seams: Vec<NetworkGuideSeamReport>,
    pub max_outer_gap_mm: f64,
    pub max_outer_jet_gap: f64,
    pub max_projected_chart_pole_gap_mm: f64,
    pub shape: Option<NetworkShapeReport>,
    pub rank: usize,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NetworkShapeControls {
    pub flatness: f64,
    pub tension: f64,
    pub fairness: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NetworkFlowReport {
    pub mode: BoundaryFlow,
    pub exterior_paths: usize,
    pub cross_seam_paths: usize,
    pub objective_rows: usize,
    pub before_mm2: f64,
    pub after_mm2: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NetworkShapeReport {
    pub controls: NetworkShapeControls,
    pub flow: Option<NetworkFlowReport>,
    pub objective_history: Vec<f64>,
    pub flatness_before: f64,
    pub flatness_after: f64,
    pub tension_before: f64,
    pub tension_after: f64,
    pub fairness_before: f64,
    pub fairness_after: f64,
    pub bending_before: f64,
    pub bending_after: f64,
    pub curvature_variation_before: f64,
    pub curvature_variation_after: f64,
}

/// One joint exact coefficient solve on admitted single-span native charts;
/// polynomial and rational world guide paths and prescribed iso maps share
/// the original hard seam and exterior equations.
pub fn fit_network_chart_guides(
    seeds: &[Surface],
    seams: &[crate::network::Seam],
    guides: &[NetworkChartGuide<'_>],
    normal_directions: &[Point],
    options: GuideOptions,
) -> Result<NetworkChartGuideFit, NetworkGuideFitError> {
    fit_network_chart_guides_impl(seeds, seams, guides, normal_directions, options, None, None)
}
/// Add explicit joint normal-height, second/third-difference shape controls.
pub fn fit_network_chart_guides_with_shape(
    seeds: &[Surface],
    seams: &[crate::network::Seam],
    guides: &[NetworkChartGuide<'_>],
    normal_directions: &[Point],
    options: GuideOptions,
    shape: NetworkShapeControls,
) -> Result<NetworkChartGuideFit, NetworkGuideFitError> {
    for (name, value) in [
        ("network flatness", shape.flatness),
        ("network tension", shape.tension),
        ("network fairness", shape.fairness),
    ] {
        if !(0.0..=1.0).contains(&value) {
            return Err(invalid(name, value).into());
        }
    }
    fit_network_chart_guides_impl(
        seeds,
        seams,
        guides,
        normal_directions,
        options,
        Some(shape),
        None,
    )
}
fn fit_network_chart_guides_impl(
    seeds: &[Surface],
    seams: &[crate::network::Seam],
    guides: &[NetworkChartGuide<'_>],
    normal_directions: &[Point],
    options: GuideOptions,
    shape: Option<NetworkShapeControls>,
    trial: Option<(usize, usize, usize)>,
) -> Result<NetworkChartGuideFit, NetworkGuideFitError> {
    use super::network_guides::*;
    use crate::constraints::Constraint;
    validate_options(options)?;
    let used = validate_graph(seeds.len(), seams)?;
    if guides.is_empty()
        || guides.len() > MAX_GUIDES
        || guides.iter().any(|g| g.patch >= seeds.len())
        || normal_directions.len() != seeds.len()
    {
        return Err(invalid(
            "network projected guide count or index",
            guides.len() as f64,
        )
        .into());
    }
    let (floor, stations) = match options.quality {
        GuideQuality::Auto => (3, 17),
        GuideQuality::High => (4, 33),
        GuideQuality::Max => (5, 65),
    };
    let (floor, degree_budget, pole_budget) = trial.unwrap_or((floor, 6, MAX_NETWORK_POLES));
    let mut normals = Vec::new();
    let mut charts = Vec::new();
    let mut candidates = Vec::new();
    for (i, (s, &direction)) in seeds.iter().zip(normal_directions).enumerate() {
        if !unit_bezier(s.axes().0, s.weights()) || !unit_bezier(s.axes().1, s.weights()) {
            return Err(unsupported(
                "network projected chart requires polynomial single-span supports",
                i as f64,
            )
            .into());
        }
        let len = crate::norm(direction);
        if !len.is_finite() || len <= 0. {
            return Err(invalid("network projected normal length", len).into());
        }
        let n = direction.map(|x| x / len);
        charts.push(Chart::new(s, n)?);
        normals.push(n);
        candidates.push(prepare_patch(
            s,
            &[],
            floor,
            options.protected_continuity,
            i,
            &used,
        )?);
    }
    let candidates =
        crate::refine::align_mixed_network(&candidates, seams).map_err(|e| solve_error(e, 0.))?;
    let total = candidates.iter().map(|s| s.poles().len()).sum::<usize>();
    if total > pole_budget
        || candidates.iter().any(|s| {
            !unit_bezier(s.axes().0, s.weights())
                || !unit_bezier(s.axes().1, s.weights())
                || s.axes().0.degree() > degree_budget
                || s.axes().1.degree() > degree_budget
        })
    {
        return Err(unsupported("network projected aligned support budget", total as f64).into());
    }
    let mut edits = Vec::new();
    let mut references = Vec::new();
    let mut offsets = Vec::new();
    let mut offset = 0;
    for (patch, s) in candidates.iter().enumerate() {
        offsets.push(offset);
        offset += s.poles().len();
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
        let bias_options = if shape.is_some() {
            GuideOptions {
                boundary_flow: BoundaryFlow::Natural,
                ..options
            }
        } else {
            options
        };
        let bias = reference_bias(s, normals[patch], bias_options)?;
        let n = normals[patch];
        let poles = s
            .poles()
            .iter()
            .zip(bias.poles())
            .map(|(&a, &b)| {
                let h = dot(sub(b, a), n);
                std::array::from_fn(|d| a[d] + h * n[d])
            })
            .collect();
        references.push(
            Surface::new(
                s.axes().0.clone(),
                s.axes().1.clone(),
                poles,
                s.weights().to_vec(),
            )
            .map_err(geo("network projected reference"))?,
        );
    }
    let mut paths = Vec::new();
    let mut rows = Vec::new();
    let mut seed_gap = 0.0_f64;
    for (i, g) in guides.iter().enumerate() {
        let s = &candidates[g.patch];
        let chart = charts[g.patch];
        let source = g.guide.source();
        if source.axis().pole_count() != source.axis().degree() + 1 {
            return Err(unsupported(
                "network projected guide requires single native span",
                i as f64,
            )
            .into());
        }
        let (path, bound) = match g.guide {
            ChartGuide::Projected(c) => (Path::new(c, s, chart, true)?, None),
            ChartGuide::Mapped(m) => {
                validate_mapped(s, m)?;
                let (p, b) = Path::new_mapped(source, s, chart, m, i)?;
                (p, Some(b))
            }
        };
        let src: Vec<_> = (0..3)
            .map(|d| {
                path.source_coefficients(&source.poles().iter().map(|p| p[d]).collect::<Vec<_>>())
            })
            .collect();
        for k in 0..=path.degree {
            let target = std::array::from_fn(|d| src[d][k]);
            let before = std::array::from_fn(|d| {
                s.poles()
                    .iter()
                    .zip(&path.basis)
                    .map(|(p, b)| p[d] * b[k])
                    .sum()
            });
            seed_gap = seed_gap.max(gap(target, before));
            rows.push(Constraint {
                terms: path
                    .basis
                    .iter()
                    .enumerate()
                    .filter_map(|(j, b)| (b[k] != 0.).then_some((offsets[g.patch] + j, b[k])))
                    .collect(),
                target,
            });
        }
        paths.push((path, bound));
    }
    let mut hits: Vec<(usize, crate::network::EdgeRef, f64, Point)> = Vec::new();
    for (i, (g, (path, _))) in guides.iter().zip(&paths).enumerate() {
        let [lo, hi] = path.source.axis().domain();
        for (&p, t) in [
            (path.uv.first().unwrap(), lo),
            (path.uv.last().unwrap(), hi),
        ] {
            let target = path
                .source
                .jet_ordered(t, 0)
                .map_err(geo("network projected endpoint"))?[0];
            for (edge, on, along) in [
                (EDGES[0], p[0], p[1]),
                (EDGES[1], 1. - p[0], p[1]),
                (EDGES[2], p[1], p[0]),
                (EDGES[3], 1. - p[1], p[0]),
            ] {
                if on.abs() > 1e-12 {
                    continue;
                }
                let edge_ref = crate::network::EdgeRef {
                    patch: g.patch,
                    edge,
                };
                if external(&used, g.patch, edge) {
                    let [u, v] = edge_uv(&seeds[g.patch], edge, along);
                    let before = seeds[g.patch]
                        .jet_ordered(u, v, 0)
                        .map_err(geo("network projected fixed endpoint"))?[0][0];
                    let d = gap(before, target);
                    if d > SOLVE_CONFLICT_TOL_MM {
                        return Err(GuideFitError::Conflict {
                            guide_a: i,
                            guide_b: None,
                            max_gap_mm: d,
                            target_mm: SOLVE_CONFLICT_TOL_MM,
                        }
                        .into());
                    }
                }
                for &(other, peer, f, x) in &hits {
                    for seam in seams {
                        if (seam.a == edge_ref && seam.b == peer)
                            || (seam.b == edge_ref && seam.a == peer)
                        {
                            let f = if seam.reverse { 1. - f } else { f };
                            if (along - f).abs() <= 1e-12 {
                                let d = gap(target, x);
                                if d > SOLVE_CONFLICT_TOL_MM {
                                    return Err(GuideFitError::Conflict {
                                        guide_a: other,
                                        guide_b: Some(i),
                                        max_gap_mm: d,
                                        target_mm: SOLVE_CONFLICT_TOL_MM,
                                    }
                                    .into());
                                }
                            }
                        }
                    }
                }
                hits.push((i, edge_ref, along, target));
            }
        }
    }
    let network = SplineNetwork::new_sparse(references, seams.to_vec())
        .map_err(|e| solve_error(e, seed_gap))?;
    let (solved, shape_report) = if let Some(controls) = shape {
        if normals
            .iter()
            .any(|&n| (1. - dot(normals[0], n).abs()).abs() > 1e-12)
        {
            return Err(unsupported("joint shape requires parallel projection frames", 1.).into());
        }
        let design = shape_rows(&candidates, &normals);
        let mut objectives = design
            .iter()
            .zip([controls.flatness, controls.tension, controls.fairness])
            .flat_map(|(rows, w)| {
                rows.iter()
                    .filter(move |_| w > 0.)
                    .map(move |r| crate::constraints::Objective {
                        row: r.clone(),
                        weight: 20. * w,
                    })
            })
            .collect::<Vec<_>>();
        let (flow_rows, exterior_paths, cross_seam_paths) =
            network_flow_rows(&candidates, seams, &used, &normals, options.boundary_flow)?;
        objectives.extend(flow_rows.iter().map(|r| crate::constraints::Objective {
            row: r.clone(),
            weight: 20.,
        }));
        let (baseline, next, history) = network
            .propose_coefficient_shape(&edits, &rows, &objectives)
            .map_err(|e| solve_error(e, seed_gap))?;
        let before = shape_metrics(&baseline.surfaces, &design)?;
        let after = shape_metrics(&next.surfaces, &design)?;
        let flow = if options.boundary_flow == BoundaryFlow::Natural {
            None
        } else {
            Some(NetworkFlowReport {
                mode: options.boundary_flow,
                exterior_paths,
                cross_seam_paths,
                objective_rows: flow_rows.len(),
                before_mm2: flow_metric(&baseline.surfaces, &flow_rows),
                after_mm2: flow_metric(&next.surfaces, &flow_rows),
            })
        };
        (
            next,
            Some(NetworkShapeReport {
                controls,
                flow,
                objective_history: history,
                flatness_before: before[0],
                flatness_after: after[0],
                tension_before: before[1],
                tension_after: after[1],
                fairness_before: before[2],
                fairness_after: after[2],
                bending_before: before[3],
                bending_after: after[3],
                curvature_variation_before: before[4],
                curvature_variation_after: after[4],
            }),
        )
    } else {
        (
            network
                .propose_coefficient_rows(&edits, &rows)
                .map_err(|e| solve_error(e, seed_gap))?,
            None,
        )
    };
    let mut patches = Vec::new();
    let mut chart_gap = 0.0_f64;
    let mut outer_gap = 0.0_f64;
    let mut outer_jet = 0.0_f64;
    for (i, (a, b)) in candidates.iter().zip(&solved.surfaces).enumerate() {
        for (&x, &y) in a.poles().iter().zip(b.poles()) {
            chart_gap = chart_gap.max(crate::norm(planar(sub(x, y), normals[i])));
        }
        let cert = certify_rational_surface_normal(b, normals[i])
            .map_err(geo("network projected regularity"))?;
        patches.push(BoundaryPatch {
            surface: b.clone(),
            projected_normal_lower_bound: cert.lower_bound,
        });
        for (k, &edge) in EDGES.iter().enumerate() {
            if !external(&used, i, edge) {
                continue;
            }
            let order = options.protected_continuity[k];
            let mut d = 0.0_f64;
            let mut jet = 0.0_f64;
            for j in 0..stations {
                let [u, v] = edge_uv(b, edge, j as f64 / (stations - 1) as f64);
                let x = seeds[i]
                    .jet_ordered(u, v, order)
                    .map_err(geo("network projected exterior source"))?;
                let y = b
                    .jet_ordered(u, v, order)
                    .map_err(geo("network projected exterior result"))?;
                d = d.max(gap(x[0][0], y[0][0]));
                for du in 0..=order {
                    for dv in 0..=order - du {
                        if du + dv > 0 {
                            jet = jet.max(gap(x[du][dv], y[du][dv]));
                        }
                    }
                }
            }
            if !d.is_finite() || !jet.is_finite() || d > 1e-8 || jet > 1e-7 {
                return Err(NetworkGuideFitError::Exterior {
                    patch: i,
                    edge,
                    max_gap_mm: d,
                    max_jet_gap: jet,
                });
            }
            outer_gap = outer_gap.max(d);
            outer_jet = outer_jet.max(jet);
        }
    }
    if !chart_gap.is_finite() || chart_gap > 1e-8 {
        return Err(unsupported("network projected chart pole drift mm", chart_gap).into());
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
    for (i, (g, (path, bound))) in guides.iter().zip(&paths).enumerate() {
        let report = verify_span(path, &solved.surfaces[g.patch], stations)?;
        if !report.max_distance_bound_mm.is_finite()
            || !report.max_sample_tangent_angle_deg.is_finite()
            || report.max_distance_bound_mm > tolerance.distance_mm
            || report.max_sample_tangent_angle_deg > tolerance.angle_deg
        {
            return Err(GuideFitError::Tolerance {
                guide: i,
                distance_bound_mm: report.max_distance_bound_mm,
                tangent_angle_deg: report.max_sample_tangent_angle_deg,
                distance_target_mm: tolerance.distance_mm,
                angle_target_deg: tolerance.angle_deg,
            }
            .into());
        }
        reports.push(NetworkChartGuideReport {
            patch: g.patch,
            guide_index: i,
            placement: g.guide.placement(),
            chart: charts[g.patch].kind(),
            mapping_bound_mm: *bound,
            path: report,
        });
    }
    Ok(NetworkChartGuideFit {
        patches,
        guides: reports,
        seams: seam_reports,
        max_outer_gap_mm: outer_gap,
        max_outer_jet_gap: outer_jet,
        max_projected_chart_pole_gap_mm: chart_gap,
        shape: shape_report,
        rank: solved.rank,
    })
}
fn shape_rows(surfaces: &[Surface], normals: &[Point]) -> [Vec<crate::constraints::Constraint>; 3] {
    use crate::constraints::Constraint;
    let mut groups: [Vec<Constraint>; 3] = std::array::from_fn(|_| Vec::new());
    let mut offset = 0;
    for (s, &n) in surfaces.iter().zip(normals) {
        let (nu, nv) = (s.axes().0.pole_count(), s.axes().1.pole_count());
        let mut centroid = [0.; 3];
        let mut count = 0;
        for v in 0..nv {
            for u in 0..nu {
                if u == 0 || v == 0 || u + 1 == nu || v + 1 == nv {
                    for (a, b) in centroid.iter_mut().zip(s.poles()[v * nu + u]) {
                        *a += b;
                    }
                    count += 1;
                }
            }
        }
        centroid = centroid.map(|x| x / count as f64);
        for (i, &p) in s.poles().iter().enumerate() {
            let h = dot(sub(p, centroid), n);
            groups[0].push(Constraint {
                terms: vec![(offset + i, 1.)],
                target: std::array::from_fn(|d| p[d] - h * n[d]),
            });
        }
        for (group, coefficients) in [(1, &[1., -2., 1.][..]), (2, &[-1., 3., -3., 1.][..])] {
            let len = coefficients.len();
            let norm = coefficients.iter().map(|x| x * x).sum::<f64>().sqrt();
            for v in 0..nv {
                for u in 0..nu {
                    for stride in [1, nu] {
                        if (stride == 1 && u + len > nu) || (stride == nu && v + len > nv) {
                            continue;
                        }
                        let terms: Vec<_> = coefficients
                            .iter()
                            .enumerate()
                            .map(|(j, &c)| (v * nu + u + j * stride, c / norm))
                            .collect();
                        let value = std::array::from_fn(|d| {
                            terms.iter().map(|&(i, c)| s.poles()[i][d] * c).sum()
                        });
                        groups[group].push(Constraint {
                            terms: terms.into_iter().map(|(i, c)| (offset + i, c)).collect(),
                            target: planar(value, n),
                        });
                    }
                }
            }
        }
        offset += s.poles().len();
    }
    groups
}
fn shape_metrics(
    surfaces: &[Surface],
    rows: &[Vec<crate::constraints::Constraint>; 3],
) -> Result<[f64; 5], GuideFitError> {
    let points = surfaces
        .iter()
        .flat_map(|s| s.poles())
        .copied()
        .collect::<Vec<_>>();
    let mut out = [0.; 5];
    for (i, group) in rows.iter().enumerate() {
        for row in group {
            let actual =
                std::array::from_fn(|d| row.terms.iter().map(|&(j, c)| points[j][d] * c).sum());
            out[i] += gap(actual, row.target).powi(2);
        }
    }
    for s in surfaces {
        let energy =
            crate::energy::surface_energy(s, 2).map_err(geo("network independent shape energy"))?;
        out[3] += energy.bending;
        out[4] += energy.variation;
    }
    Ok(out)
}

type FlowRows = (Vec<crate::constraints::Constraint>, usize, usize);
/// Preferences are built along complete real exterior-to-exterior native
/// control strips. Canonical shared seam orientation maps the along index.
fn network_flow_rows(
    surfaces: &[Surface],
    seams: &[crate::network::Seam],
    used: &std::collections::BTreeSet<crate::network::EdgeRef>,
    normals: &[Point],
    mode: BoundaryFlow,
) -> Result<FlowRows, GuideFitError> {
    use super::network_guides::{external, EDGES};
    use crate::{
        constraints::Constraint,
        network::{Edge, EdgeRef},
    };
    if mode == BoundaryFlow::Natural {
        return Ok((Vec::new(), 0, 0));
    }
    let opposite = |e| match e {
        Edge::UMin => Edge::UMax,
        Edge::UMax => Edge::UMin,
        Edge::VMin => Edge::VMax,
        Edge::VMax => Edge::VMin,
    };
    let dims = |s: &Surface, e| match e {
        Edge::UMin | Edge::UMax => (
            s.axes().1.pole_count(),
            s.axes().0.pole_count(),
            Direction::U,
        ),
        Edge::VMin | Edge::VMax => (
            s.axes().0.pole_count(),
            s.axes().1.pole_count(),
            Direction::V,
        ),
    };
    let index = |s: &Surface, e, along, depth| {
        let nu = s.axes().0.pole_count();
        let nv = s.axes().1.pole_count();
        match e {
            Edge::UMin => along * nu + depth,
            Edge::UMax => along * nu + nu - 1 - depth,
            Edge::VMin => depth * nu + along,
            Edge::VMax => (nv - 1 - depth) * nu + along,
        }
    };
    let mut offsets = Vec::new();
    let mut total = 0;
    for s in surfaces {
        offsets.push(total);
        total += s.poles().len();
    }
    let mut targets = vec![[0.; 3]; total];
    let mut weights = vec![0.; total];
    let mut paths = 0;
    let mut cross_paths = 0;
    for (patch, s) in surfaces.iter().enumerate() {
        for edge in EDGES {
            if !external(used, patch, edge) {
                continue;
            }
            let (along_count, _, _) = dims(s, edge);
            for along in 1..along_count - 1 {
                let begin = s.poles()[index(s, edge, along, 0)];
                let near = s.poles()[index(s, edge, along - 1, 0)];
                let far = s.poles()[index(s, edge, along + 1, 0)];
                let tangent = sub(far, near);
                let tangent_norm = dot(tangent, tangent);
                let first = s.poles()[index(s, edge, along, 1)];
                let mut path = Vec::new();
                let mut current = EdgeRef { patch, edge };
                let mut column = along;
                let mut length = 0.;
                let mut visited = std::collections::BTreeSet::new();
                let mut first_station = 0.;
                let end = loop {
                    if !visited.insert(current) || visited.len() > surfaces.len() {
                        return Err(unsupported(
                            "cyclic network flow strip",
                            visited.len() as f64,
                        ));
                    }
                    let p = &surfaces[current.patch];
                    let (count, depth_count, dir) = dims(p, current.edge);
                    if column >= count {
                        return Err(unsupported("network flow aligned column", column as f64));
                    }
                    let entry = p.poles()[index(p, current.edge, column, 0)];
                    let exit = p.poles()[index(p, current.edge, column, depth_count - 1)];
                    let span = gap(entry, exit);
                    if !span.is_finite() || span <= 1e-10 {
                        return Err(unsupported("network flow transverse chord mm", span));
                    }
                    for d in 0..depth_count {
                        let i = index(p, current.edge, column, d);
                        let axis = axis(p, dir);
                        let f = if matches!(current.edge, Edge::UMin | Edge::VMin) {
                            greville_normalized(axis, d)
                        } else {
                            1. - greville_normalized(axis, depth_count - 1 - d)
                        };
                        let station = length + span * f;
                        if visited.len() == 1 && d == 1 {
                            first_station = station;
                        }
                        path.push((current.patch, i, station));
                    }
                    length += span;
                    let outgoing = EdgeRef {
                        patch: current.patch,
                        edge: opposite(current.edge),
                    };
                    if external(used, outgoing.patch, outgoing.edge) {
                        break exit;
                    }
                    let (next, reverse) = seams
                        .iter()
                        .find_map(|seam| {
                            if seam.a == outgoing {
                                Some((seam.b, seam.reverse))
                            } else if seam.b == outgoing {
                                Some((seam.a, seam.reverse))
                            } else {
                                None
                            }
                        })
                        .ok_or(unsupported(
                            "network flow missing seam",
                            current.patch as f64,
                        ))?;
                    let (next_count, _, _) = dims(&surfaces[next.patch], next.edge);
                    if next_count != count {
                        return Err(unsupported(
                            "network flow incompatible along count",
                            next_count as f64,
                        ));
                    }
                    if reverse {
                        column = count - 1 - column;
                    }
                    current = next;
                };
                if !first_station.is_finite() || first_station <= 1e-12 || tangent_norm <= 1e-24 {
                    return Err(unsupported(
                        "network flow degenerate external direction",
                        first_station,
                    ));
                }
                paths += 1;
                if visited.len() > 1 {
                    cross_paths += 1;
                }
                for (p, i, station) in path {
                    if station <= 1e-12 || length - station <= 1e-12 {
                        continue;
                    }
                    let old = surfaces[p].poles()[i];
                    let t = station / length;
                    let preferred: Point = match mode {
                        BoundaryFlow::Natural => old,
                        BoundaryFlow::Normal => {
                            let shear = dot(sub(old, begin), tangent) / tangent_norm;
                            std::array::from_fn(|d| old[d] - shear * tangent[d])
                        }
                        BoundaryFlow::Next => {
                            std::array::from_fn(|d| begin[d] + t * (end[d] - begin[d]))
                        }
                        BoundaryFlow::Adjacent => std::array::from_fn(|d| {
                            begin[d] + station / first_station * (first[d] - begin[d])
                        }),
                    };
                    let h = dot(sub(preferred, old), normals[p]);
                    let k = offsets[p] + i;
                    let w = 1. / t.max(0.05).powi(2);
                    for (d, a) in targets[k].iter_mut().enumerate() {
                        *a += w * (old[d] + h * normals[p][d]);
                    }
                    weights[k] += w;
                }
            }
        }
    }
    let rows = targets
        .into_iter()
        .zip(weights)
        .enumerate()
        .filter(|(_, (_, w))| *w > 0.)
        .map(|(i, (target, w))| Constraint {
            terms: vec![(i, 1.)],
            target: target.map(|x| x / w),
        })
        .collect::<Vec<_>>();
    if rows.is_empty() || cross_paths == 0 {
        return Err(unsupported(
            "network flow requires complete cross-seam exterior strips",
            cross_paths as f64,
        ));
    }
    Ok((rows, paths, cross_paths))
}
fn flow_metric(surfaces: &[Surface], rows: &[crate::constraints::Constraint]) -> f64 {
    let points = surfaces
        .iter()
        .flat_map(|s| s.poles())
        .copied()
        .collect::<Vec<_>>();
    rows.iter()
        .map(|r| gap(points[r.terms[0].0], r.target).powi(2))
        .sum()
}

/// Explicit bounded refinement search. Degree elevations are exact; each
/// alternative is solved from the original support, with the same locks.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct NetworkQualityBudget {
    pub max_degree: usize,
    pub max_attempts: usize,
    pub max_total_poles: usize,
}
impl Default for NetworkQualityBudget {
    fn default() -> Self {
        Self {
            max_degree: 6,
            max_attempts: 4,
            max_total_poles: 256,
        }
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct NetworkQualityMetrics {
    pub total_poles: usize,
    pub max_actual_degree: usize,
    /// Maximum residual divided by its corresponding admission tolerance.
    pub max_normalized_residual: f64,
    pub bending: f64,
    pub curvature_variation: f64,
    /// Integrated bending plus 1 mm² times integrated curvature variation.
    pub geometric_objective: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum NetworkQualityOutcome {
    Feasible(NetworkQualityMetrics),
    Refused(NetworkGuideFitError),
}
#[derive(Clone, Debug, PartialEq)]
pub struct NetworkQualityAttempt {
    pub degree_floor: usize,
    pub outcome: NetworkQualityOutcome,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NetworkAdaptiveQualityFit {
    pub selected: NetworkChartGuideFit,
    pub selected_attempt: usize,
    /// Ordered native refinement alternatives, including precise refusals.
    pub attempts: Vec<NetworkQualityAttempt>,
}
#[derive(Clone, Debug, PartialEq)]
pub enum NetworkAdaptiveQualityError {
    InvalidBudget(NetworkQualityBudget),
    InvalidShape(GuideFitError),
    NoFeasible {
        attempts: Vec<NetworkQualityAttempt>,
    },
}

fn network_quality_metrics(
    fit: &NetworkChartGuideFit,
    opt: GuideOptions,
) -> Result<NetworkQualityMetrics, NetworkGuideFitError> {
    let tolerance = if opt.satisfy_tolerances {
        opt.tolerances
    } else {
        GuideTolerances::default()
    };
    let mut residual = (fit.max_outer_gap_mm / 1e-8)
        .max(fit.max_outer_jet_gap / 1e-7)
        .max(fit.max_projected_chart_pole_gap_mm / 1e-8);
    for g in &fit.guides {
        residual = residual
            .max(g.path.max_distance_bound_mm / tolerance.distance_mm)
            .max(g.path.max_sample_tangent_angle_deg / tolerance.angle_deg);
    }
    for s in &fit.seams {
        residual = residual.max(s.max_gap_mm / 1e-8);
        if let Some(a) = s.max_normal_angle_deg {
            residual = residual.max(a / 0.1);
        }
        if let Some(a) = s.max_shape_operator_gap {
            residual = residual.max(a / 1e-7);
        }
    }
    let mut total_poles = 0;
    let mut max_degree = 0;
    let mut bending = 0.;
    let mut variation = 0.;
    for p in &fit.patches {
        total_poles += p.surface.poles().len();
        max_degree = max_degree
            .max(p.surface.axes().0.degree())
            .max(p.surface.axes().1.degree());
        let e = crate::energy::surface_energy(&p.surface, 2)
            .map_err(geo("adaptive network independent curvature energy"))?;
        bending += e.bending;
        variation += e.variation;
    }
    let geometric_objective = bending + variation;
    if !residual.is_finite() || !geometric_objective.is_finite() {
        return Err(unsupported("adaptive network nonfinite ranking metric", residual).into());
    }
    Ok(NetworkQualityMetrics {
        total_poles,
        max_actual_degree: max_degree,
        max_normalized_residual: residual,
        bending,
        curvature_variation: variation,
        geometric_objective,
    })
}
/// Residuals below one millionth of their tolerance are rounding-equivalent.
/// Then compare physical geometric objective and complexity, rather than
/// inventing rankings from differences in machine-precision hard residuals.
fn compare_quality(a: &NetworkQualityMetrics, b: &NetworkQualityMetrics) -> std::cmp::Ordering {
    let bucket = |x: f64| (x / 1e-6).floor();
    bucket(a.max_normalized_residual)
        .total_cmp(&bucket(b.max_normalized_residual))
        .then_with(|| a.geometric_objective.total_cmp(&b.geometric_objective))
        .then_with(|| a.total_poles.cmp(&b.total_poles))
        .then_with(|| a.max_actual_degree.cmp(&b.max_actual_degree))
}

/// Ordered exact degree-elevation search for the bounded connected chart
/// profile. A larger degree can resolve an infeasible lower-degree system;
/// each attempted surface is independently verified from the original seed,
/// never from a previous trial's modified candidate. All failure reasons
/// are retained, and an exhausted search does not return an approximation.
pub fn fit_adaptive_network_chart_guides(
    seeds: &[Surface],
    seams: &[crate::network::Seam],
    guides: &[NetworkChartGuide<'_>],
    normal_directions: &[Point],
    options: GuideOptions,
    shape: Option<NetworkShapeControls>,
    budget: NetworkQualityBudget,
) -> Result<NetworkAdaptiveQualityFit, NetworkAdaptiveQualityError> {
    let minimum = match options.quality {
        GuideQuality::Auto => 3,
        GuideQuality::High => 4,
        GuideQuality::Max => 5,
    };
    if !(minimum..=6).contains(&budget.max_degree)
        || !(1..=4).contains(&budget.max_attempts)
        || !(1..=256).contains(&budget.max_total_poles)
    {
        return Err(NetworkAdaptiveQualityError::InvalidBudget(budget));
    }
    if let Some(shape) = shape {
        for (name, value) in [
            ("network flatness", shape.flatness),
            ("network tension", shape.tension),
            ("network fairness", shape.fairness),
        ] {
            if !(0.0..=1.0).contains(&value) {
                return Err(NetworkAdaptiveQualityError::InvalidShape(invalid(
                    name, value,
                )));
            }
        }
    }
    let mut attempts = Vec::new();
    let mut selected: Option<(usize, NetworkChartGuideFit, NetworkQualityMetrics)> = None;
    for floor in (minimum..=budget.max_degree).take(budget.max_attempts) {
        let candidate = fit_network_chart_guides_impl(
            seeds,
            seams,
            guides,
            normal_directions,
            options,
            shape,
            Some((floor, budget.max_degree, budget.max_total_poles)),
        )
        .and_then(|fit| network_quality_metrics(&fit, options).map(|m| (fit, m)));
        let outcome = match candidate {
            Ok((fit, m)) => {
                if selected
                    .as_ref()
                    .is_none_or(|(_, _, old)| compare_quality(&m, old).is_lt())
                {
                    selected = Some((attempts.len(), fit, m.clone()));
                }
                NetworkQualityOutcome::Feasible(m)
            }
            Err(e) => NetworkQualityOutcome::Refused(e),
        };
        attempts.push(NetworkQualityAttempt {
            degree_floor: floor,
            outcome,
        });
    }
    match selected {
        Some((selected_attempt, selected, _)) => Ok(NetworkAdaptiveQualityFit {
            selected,
            selected_attempt,
            attempts,
        }),
        None => Err(NetworkAdaptiveQualityError::NoFeasible { attempts }),
    }
}
/// One exact original-world-guide segment, automatically assigned to a chart.
#[derive(Clone, Debug, PartialEq)]
pub struct RoutedNetworkGuideSegment {
    pub patch: usize,
    pub source_domain: [f64; 2],
    /// Native output inverse-path certificate, in the original source interval.
    pub path: ProjectedGuideSpanReport,
}
#[derive(Clone, Debug, PartialEq)]
pub struct RoutedNetworkGuideCrossing {
    pub source_parameter: f64,
    pub from: crate::network::EdgeRef,
    pub to: crate::network::EdgeRef,
    pub from_normalized_along: f64,
    pub to_normalized_along: f64,
    pub max_normalized_projection_error: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct RoutedNetworkGuideFit {
    pub fit: NetworkChartGuideFit,
    pub original_source_domain: [f64; 2],
    pub segments: Vec<RoutedNetworkGuideSegment>,
    pub crossings: Vec<RoutedNetworkGuideCrossing>,
    pub max_original_sample_gap_mm: f64,
    pub max_original_sample_tangent_angle_deg: f64,
    /// Both-sided checks at chart crossings included.
    pub original_stations: usize,
}

const ROUTE_TOL: f64 = 1e-12;

fn routed_bezier_split(c: &IsoCurve, t: f64) -> Result<(IsoCurve, IsoCurve), GuideFitError> {
    let [lo, hi] = c.axis().domain();
    if !(lo < t && t < hi) {
        return Err(unsupported("routed split native parameter", t));
    }
    let f = (t - lo) / (hi - lo);
    let degree = c.axis().degree();
    let mut level: Vec<[f64; 4]> = c
        .poles()
        .iter()
        .zip(c.weights())
        .map(|(p, &w)| [p[0] * w, p[1] * w, p[2] * w, w])
        .collect();
    let mut left = vec![level[0]];
    let mut right = vec![level[degree]];
    for _ in 0..degree {
        level = level
            .windows(2)
            .map(|w| std::array::from_fn(|d| (1. - f) * w[0][d] + f * w[1][d]))
            .collect();
        left.push(level[0]);
        right.push(*level.last().ok_or(invalid("routed split level", 0.))?);
    }
    right.reverse();
    let build = |h: Vec<[f64; 4]>, domain: [f64; 2]| {
        if h.iter().any(|p| !p[3].is_finite() || p[3] <= 0.) {
            return Err(unsupported("routed split denominator", 0.));
        }
        let axis = Axis::new(
            degree,
            vec![domain[0]; degree + 1]
                .into_iter()
                .chain(vec![domain[1]; degree + 1])
                .collect(),
        )
        .map_err(geo("routed split axis"))?;
        let poles = h
            .iter()
            .map(|p| [p[0] / p[3], p[1] / p[3], p[2] / p[3]])
            .collect();
        let weights = h.iter().map(|p| p[3]).collect();
        IsoCurve::new(axis, poles, weights).map_err(geo("routed split homogeneous curve"))
    };
    Ok((build(left, [lo, t])?, build(right, [t, hi])?))
}

fn route_signed(e: crate::network::Edge, uv: [f64; 2]) -> f64 {
    use crate::network::Edge;
    match e {
        Edge::UMin => uv[0],
        Edge::UMax => 1. - uv[0],
        Edge::VMin => uv[1],
        Edge::VMax => 1. - uv[1],
    }
}
fn route_along(e: crate::network::Edge, uv: [f64; 2]) -> f64 {
    use crate::network::Edge;
    match e {
        Edge::UMin | Edge::UMax => uv[1],
        Edge::VMin | Edge::VMax => uv[0],
    }
}
/// Exact inverse of a world point in the certified chart frame.
fn route_inverse(chart: Chart, p: Point) -> [f64; 2] {
    let [a, b] = chart.map(p);
    if chart.transposed {
        [a - chart.shear * b * (1. - b), b]
    } else {
        [a, b - chart.shear * a * (1. - a)]
    }
}
/// Homogeneous Bernstein inverse. Transforming individual Cartesian controls
/// through a nonlinear inverse is not valid; multiply Bernstein numerators
/// and denominators instead, with no sampling or fitted roots.
fn route_inverse_controls(
    chart: Chart,
    c: &IsoCurve,
) -> Result<(Vec<[f64; 2]>, Vec<f64>), GuideFitError> {
    let w = c.weights();
    let affine: Vec<_> = c.poles().iter().map(|&p| chart.map(p)).collect();
    if chart.shear == 0. {
        return Ok((affine, w.to_vec()));
    }
    let a: Vec<_> = affine.iter().zip(w).map(|(p, w)| p[0] * w).collect();
    let b: Vec<_> = affine.iter().zip(w).map(|(p, w)| p[1] * w).collect();
    let mut au = multiply(&a, w);
    let mut bv = multiply(&b, w);
    let (bend, target) = if chart.transposed {
        (
            multiply(
                &b,
                &w.iter().zip(&b).map(|(w, b)| w - b).collect::<Vec<_>>(),
            ),
            &mut au,
        )
    } else {
        (
            multiply(
                &a,
                &w.iter().zip(&a).map(|(w, a)| w - a).collect::<Vec<_>>(),
            ),
            &mut bv,
        )
    };
    for (x, y) in target.iter_mut().zip(bend) {
        *x -= chart.shear * y;
    }
    let d = multiply(w, w);
    let scale = d.iter().copied().fold(0.0_f64, f64::max);
    if !scale.is_finite() || scale <= 0. || d.iter().any(|&x| !x.is_finite() || x / scale < 1e-12) {
        return Err(unsupported("routed quadratic inverse denominator", scale));
    }
    let uv: Vec<_> = au
        .iter()
        .zip(&bv)
        .zip(&d)
        .map(|((u, v), w)| [u / w, v / w])
        .collect();
    if uv.iter().flatten().any(|x| !x.is_finite()) {
        return Err(unsupported(
            "routed quadratic inverse nonfinite hull",
            scale,
        ));
    }
    Ok((uv, d.iter().map(|w| w / scale).collect()))
}
fn chart_outside(chart: Chart, c: &IsoCurve) -> Result<f64, GuideFitError> {
    Ok(route_inverse_controls(chart, c)?
        .0
        .into_iter()
        .flatten()
        .map(|v| (-v).max(v - 1.).max(0.))
        .fold(0., f64::max))
}

/// Positive rational denominator means the numerator's Bernstein sign
/// variation bounds the number of edge roots. Exactly one sign change and
/// opposite endpoint signs certify one crossing; do not approximate a
/// possible tangential, retraced, or multi-crossing path.
fn route_exit(
    chart: Chart,
    c: &IsoCurve,
    e: crate::network::Edge,
) -> Result<Option<f64>, GuideFitError> {
    let (uv, weights) = route_inverse_controls(chart, c)?;
    let signed: Vec<_> = uv.iter().map(|&p| route_signed(e, p)).collect();
    if signed.iter().all(|&x| x >= -ROUTE_TOL) {
        return Ok(None);
    }
    if signed[0] < -ROUTE_TOL || *signed.last().unwrap() >= -ROUTE_TOL {
        return Err(unsupported(
            "ambiguous projected guide crossing or outside hull",
            signed.iter().copied().fold(0., f64::min),
        ));
    }
    let numer: Vec<_> = signed.iter().zip(&weights).map(|(&x, &w)| x * w).collect();
    // Ignore exact zero coefficients; numerically tiny negative values are
    // treated as negative, so near ambiguity refuses rather than hiding roots.
    let signs: Vec<_> = numer
        .iter()
        .filter(|&&x| x != 0.)
        .map(|&x| x.is_sign_positive())
        .collect();
    let changes = signs.windows(2).filter(|w| w[0] != w[1]).count();
    if changes != 1 || numer[0] <= 0. {
        return Err(unsupported(
            "projected guide seam crossing sign variations",
            changes as f64,
        ));
    }
    let mut a = 0.;
    let mut b = 1.;
    for _ in 0..80 {
        let m = 0.5 * (a + b);
        if m == a || m == b {
            break;
        }
        if eval(&numer, m) > 0. {
            a = m;
        } else {
            b = m;
        }
    }
    let f = 0.5 * (a + b);
    let domain = c.axis().domain();
    let t = mapped(domain, f);
    let p = c.jet_ordered(t, 0).map_err(geo("routed seam root"))?[0];
    let residual = route_signed(e, route_inverse(chart, p)).abs();
    if !residual.is_finite() || residual > ROUTE_TOL || !(domain[0] < t && t < domain[1]) {
        return Err(unsupported("routed seam root residual", residual));
    }
    Ok(Some(t))
}

/// Automatically route one original positive-weight rational or polynomial
/// Bezier world guide across a connected affine support graph. The unique
/// initial chart must contain its start strictly; each exit is certified by
/// one Bernstein numerator sign change and a shared seam. Exact rational
/// subdivision keeps original native domains. All segments are submitted
/// together to the existing one-shot network hard coefficient solve.
/// Ambiguous intersecting charts, retraced crossings, corners, trimmed or
/// non-affine charts and unsupported paths refuse quantitatively.
pub fn fit_routed_network_guide(
    seeds: &[Surface],
    seams: &[crate::network::Seam],
    source: &IsoCurve,
    normal_directions: &[Point],
    options: GuideOptions,
) -> Result<RoutedNetworkGuideFit, NetworkGuideFitError> {
    use super::network_guides::{validate_graph, EDGES};
    use crate::network::EdgeRef;
    validate_options(options)?;
    let used = validate_graph(seeds.len(), seams)?;
    if normal_directions.len() != seeds.len()
        || source.axis().pole_count() != source.axis().degree() + 1
    {
        return Err(unsupported(
            "routed guide requires one source Bezier span and matching normals",
            source.axis().pole_count() as f64,
        )
        .into());
    }
    let mut charts = Vec::new();
    let mut normals = Vec::new();
    for (i, (s, &n)) in seeds.iter().zip(normal_directions).enumerate() {
        if !unit_bezier(s.axes().0, s.weights()) || !unit_bezier(s.axes().1, s.weights()) {
            return Err(unsupported(
                "routed guide requires polynomial single-span charts",
                i as f64,
            )
            .into());
        }
        let len = crate::norm(n);
        if !len.is_finite() || len <= 0. {
            return Err(invalid("routed projection normal length", len).into());
        }
        let n = n.map(|x| x / len);
        let chart = Chart::new(s, n)?;
        if chart.shear != 0. {
            return Err(unsupported("routed guide requires affine chart", i as f64).into());
        }
        charts.push(chart);
        normals.push(n);
    }
    if normals
        .iter()
        .any(|&n| (1. - dot(normals[0], n).abs()).abs() > ROUTE_TOL)
    {
        return Err(unsupported("routed guide requires parallel projection frames", 1.).into());
    }
    let original = source.axis().domain();
    let begin = source
        .jet_ordered(original[0], 0)
        .map_err(geo("routed original start"))?[0];
    let starts: Vec<_> = charts
        .iter()
        .enumerate()
        .filter_map(|(i, chart)| {
            let uv = chart.map(begin);
            uv.iter()
                .all(|&x| x > ROUTE_TOL && x < 1. - ROUTE_TOL)
                .then_some(i)
        })
        .collect();
    if starts.len() != 1 {
        return Err(unsupported("routed guide unique start chart", starts.len() as f64).into());
    }
    let mut current = starts[0];
    let mut remaining = source.clone();
    let mut parts = Vec::new();
    let mut crossings = Vec::new();
    let mut visited = std::collections::BTreeSet::new();
    loop {
        if !visited.insert(current) || parts.len() >= MAX_GUIDES {
            return Err(unsupported(
                "routed guide repeated chart or segment budget",
                parts.len() as f64,
            )
            .into());
        }
        let chart = charts[current];
        let outside = chart_outside(chart, &remaining)?;
        if outside <= ROUTE_TOL {
            parts.push((current, remaining));
            break;
        }
        let mut exits = Vec::new();
        for edge in EDGES {
            if let Some(t) = route_exit(chart, &remaining, edge)? {
                exits.push((edge, t));
            }
        }
        exits.sort_by(|a, b| a.1.total_cmp(&b.1));
        let Some(&(edge, t)) = exits.first() else {
            return Err(
                unsupported("routed guide outside chart without certified exit", outside).into(),
            );
        };
        let [lo, hi] = remaining.axis().domain();
        if exits
            .get(1)
            .is_some_and(|x| (x.1 - t).abs() <= ROUTE_TOL * (hi - lo))
        {
            return Err(unsupported("routed guide ambiguous corner crossing", t).into());
        }
        let from = EdgeRef {
            patch: current,
            edge,
        };
        if !used.contains(&from) {
            return Err(unsupported("routed guide exits graph exterior", current as f64).into());
        }
        let (to, reverse) = seams
            .iter()
            .find_map(|s| {
                if s.a == from {
                    Some((s.b, s.reverse))
                } else if s.b == from {
                    Some((s.a, s.reverse))
                } else {
                    None
                }
            })
            .ok_or(unsupported("routed guide missing seam", current as f64))?;
        let (left, right) = routed_bezier_split(&remaining, t)?;
        let left_outside = chart_outside(chart, &left)?;
        if left_outside > ROUTE_TOL {
            return Err(unsupported("routed split outside source chart hull", left_outside).into());
        }
        let point = left
            .jet_ordered(t, 0)
            .map_err(geo("routed split endpoint"))?[0];
        let a = chart.map(point);
        let b = charts[to.patch].map(point);
        let fa = route_along(from.edge, a);
        let fb = route_along(to.edge, b);
        let expected = if reverse { 1. - fa } else { fa };
        let projection_error = (fb - expected)
            .abs()
            .max(route_signed(from.edge, a).abs())
            .max(route_signed(to.edge, b).abs());
        if projection_error > ROUTE_TOL || !(ROUTE_TOL < fa && fa < 1. - ROUTE_TOL) {
            return Err(unsupported("routed seam correspondence error", projection_error).into());
        }
        // The first non-seam control of the remainder must enter the
        // neighboring chart; an exterior tangent/retrace is refused.
        let direction = right
            .poles()
            .iter()
            .map(|&p| route_signed(to.edge, charts[to.patch].map(p)))
            .find(|x| x.abs() > ROUTE_TOL)
            .unwrap_or(0.);
        if direction <= ROUTE_TOL {
            return Err(
                unsupported("routed guide does not enter adjacent chart", direction).into(),
            );
        }
        crossings.push(RoutedNetworkGuideCrossing {
            source_parameter: t,
            from,
            to,
            from_normalized_along: fa,
            to_normalized_along: fb,
            max_normalized_projection_error: projection_error,
        });
        parts.push((current, left));
        current = to.patch;
        remaining = right;
    }
    if crossings.is_empty() {
        return Err(unsupported("routed guide has no cross-support path", 0.).into());
    }
    let guides: Vec<_> = parts
        .iter()
        .map(|(patch, c)| NetworkChartGuide {
            patch: *patch,
            guide: ChartGuide::Projected(c),
        })
        .collect();
    let fit = fit_network_chart_guides(seeds, seams, &guides, normal_directions, options)?;
    let stations = match options.quality {
        GuideQuality::Auto => 17,
        GuideQuality::High => 33,
        GuideQuality::Max => 65,
    };
    let mut segments = Vec::new();
    let mut max_gap = 0.0_f64;
    let mut angle = 0.0_f64;
    let mut count = 0;
    for ((patch, curve), report) in parts.iter().zip(&fit.guides) {
        let d = report.path.uv_degree;
        let interval = curve.axis().domain();
        let uv = IsoCurve::new(
            Axis::new(
                d,
                vec![interval[0]; d + 1]
                    .into_iter()
                    .chain(vec![interval[1]; d + 1])
                    .collect(),
            )
            .map_err(geo("routed original UV axis"))?,
            report
                .path
                .uv_poles
                .iter()
                .map(|p| [p[0], p[1], 0.])
                .collect(),
            report.path.uv_weights.clone(),
        )
        .map_err(geo("routed original UV curve"))?;
        let (g, a, n) = original_proof(
            &fit.patches[*patch].surface,
            source,
            &uv,
            &[interval],
            stations,
        )?;
        max_gap = max_gap.max(g);
        angle = angle.max(a);
        count += n;
        segments.push(RoutedNetworkGuideSegment {
            patch: *patch,
            source_domain: interval,
            path: report.path.clone(),
        });
    }
    let tolerance = if options.satisfy_tolerances {
        options.tolerances
    } else {
        GuideTolerances::default()
    };
    if !max_gap.is_finite()
        || !angle.is_finite()
        || max_gap > tolerance.distance_mm
        || angle > tolerance.angle_deg
    {
        return Err(GuideFitError::Tolerance {
            guide: 0,
            distance_bound_mm: max_gap,
            tangent_angle_deg: angle,
            distance_target_mm: tolerance.distance_mm,
            angle_target_deg: tolerance.angle_deg,
        }
        .into());
    }
    Ok(RoutedNetworkGuideFit {
        fit,
        original_source_domain: original,
        segments,
        crossings,
        max_original_sample_gap_mm: max_gap,
        max_original_sample_tangent_angle_deg: angle,
        original_stations: count,
    })
}

/// Exact original native closed-curve span identity and routed interval.
#[derive(Clone, Debug, PartialEq)]
pub struct ClosedRoutedNetworkGuideSegment {
    pub original_span_index: usize,
    pub segment: RoutedNetworkGuideSegment,
}
#[derive(Clone, Debug, PartialEq)]
pub struct ClosedRoutedNetworkGuideCrossing {
    pub crossing: RoutedNetworkGuideCrossing,
    pub at_original_knot: bool,
    pub periodic_closure: bool,
}
#[derive(Clone, Debug, PartialEq)]
pub struct ClosedRoutedNetworkGuideFit {
    pub fit: NetworkChartGuideFit,
    pub original_source_domain: [f64; 2],
    pub original_span_count: usize,
    pub segments: Vec<ClosedRoutedNetworkGuideSegment>,
    pub crossings: Vec<ClosedRoutedNetworkGuideCrossing>,
    pub source_periodic_gap_mm: f64,
    pub source_periodic_angle_deg: f64,
    pub max_source_knot_gap_mm: f64,
    pub max_source_knot_angle_deg: f64,
    pub output_periodic_gap_mm: f64,
    pub output_periodic_angle_deg: f64,
    pub max_segment_distance_bound_mm: f64,
    pub max_original_sample_gap_mm: f64,
    pub max_original_sample_tangent_angle_deg: f64,
    pub original_stations: usize,
}
/// Unique chart entrance defined by the first non-seam original control.
fn closed_route_start(
    charts: &[Chart],
    used: &std::collections::BTreeSet<crate::network::EdgeRef>,
    curve: &IsoCurve,
) -> Result<usize, GuideFitError> {
    use super::network_guides::EDGES;
    use crate::network::EdgeRef;
    let start = curve.poles()[0];
    let mut candidates = Vec::new();
    for (patch, chart) in charts.iter().enumerate() {
        let uv = route_inverse(*chart, start);
        if uv
            .iter()
            .any(|&x| !x.is_finite() || !(-ROUTE_TOL..=1. + ROUTE_TOL).contains(&x))
        {
            continue;
        }
        let (controls, _) = route_inverse_controls(*chart, curve)?;
        let mut admitted = true;
        for edge in EDGES {
            if route_signed(edge, uv).abs() <= ROUTE_TOL {
                let direction = controls
                    .iter()
                    .skip(1)
                    .map(|&p| route_signed(edge, p))
                    .find(|x| x.abs() > ROUTE_TOL)
                    .unwrap_or(0.);
                if !used.contains(&EdgeRef { patch, edge }) || direction <= ROUTE_TOL {
                    admitted = false;
                    break;
                }
            }
        }
        if admitted {
            candidates.push(patch);
        }
    }
    if candidates.len() != 1 {
        return Err(unsupported(
            "routed original unique entering chart",
            candidates.len() as f64,
        ));
    }
    Ok(candidates[0])
}
fn closed_route_transition(
    charts: &[Chart],
    seams: &[crate::network::Seam],
    from: usize,
    to: usize,
    point: Point,
    t: f64,
) -> Result<RoutedNetworkGuideCrossing, GuideFitError> {
    let a = route_inverse(charts[from], point);
    let b = route_inverse(charts[to], point);
    let mut found = Vec::new();
    for seam in seams {
        let (from_edge, to_edge) = if seam.a.patch == from && seam.b.patch == to {
            (seam.a, seam.b)
        } else if seam.b.patch == from && seam.a.patch == to {
            (seam.b, seam.a)
        } else {
            continue;
        };
        let fa = route_along(from_edge.edge, a);
        let fb = route_along(to_edge.edge, b);
        let expected = if seam.reverse { 1. - fa } else { fa };
        let error = (expected - fb)
            .abs()
            .max(route_signed(from_edge.edge, a).abs())
            .max(route_signed(to_edge.edge, b).abs());
        if error <= ROUTE_TOL && ROUTE_TOL < fa && fa < 1. - ROUTE_TOL {
            found.push(RoutedNetworkGuideCrossing {
                source_parameter: t,
                from: from_edge,
                to: to_edge,
                from_normalized_along: fa,
                to_normalized_along: fb,
                max_normalized_projection_error: error,
            });
        }
    }
    if found.len() != 1 {
        return Err(unsupported(
            "closed routed guide unambiguous seam correspondence",
            found.len() as f64,
        ));
    }
    found.pop().ok_or(invalid("closed routing seam count", 0.))
}
fn closed_route_part_admission(
    chart: Chart,
    curve: &IsoCurve,
    patch: usize,
    used: &std::collections::BTreeSet<crate::network::EdgeRef>,
) -> Result<(), GuideFitError> {
    use super::network_guides::EDGES;
    use crate::network::EdgeRef;
    let outside = chart_outside(chart, curve)?;
    if outside > ROUTE_TOL {
        return Err(unsupported(
            "closed routed part outside chart hull",
            outside,
        ));
    }
    for edge in EDGES {
        if !used.contains(&EdgeRef { patch, edge }) {
            let minimum = route_inverse_controls(chart, curve)?
                .0
                .iter()
                .map(|&p| route_signed(edge, p))
                .fold(f64::INFINITY, f64::min);
            if minimum <= ROUTE_TOL {
                return Err(unsupported(
                    "closed floating guide touches actual exterior hull",
                    minimum,
                ));
            }
        }
    }
    Ok(())
}
fn closed_endpoint_jet(
    surface: &Surface,
    uv: &IsoCurve,
    t: f64,
) -> Result<(Point, Point), GuideFitError> {
    let path = uv
        .jet_ordered(t, 1)
        .map_err(geo("closed periodic UV endpoint"))?;
    let [a, b] = surface.axes().0.domain();
    let [c, d] = surface.axes().1.domain();
    let jet = surface
        .jet_ordered(path[0][0].clamp(a, b), path[0][1].clamp(c, d), 1)
        .map_err(geo("closed periodic surface endpoint"))?;
    let tangent = std::array::from_fn(|i| jet[1][0][i] * path[1][0] + jet[0][1][i] * path[1][1]);
    Ok((jet[0][0], tangent))
}

#[derive(Clone, Copy, Debug)]
pub struct RoutedOriginalNetworkGuide<'a> {
    pub source: &'a IsoCurve,
    pub closed: bool,
}
#[derive(Clone, Debug, PartialEq)]
pub struct RoutedOriginalNetworkGuideReport {
    pub original_index: usize,
    pub closed: bool,
    pub original_source_domain: [f64; 2],
    pub original_span_count: usize,
    pub segments: Vec<ClosedRoutedNetworkGuideSegment>,
    pub crossings: Vec<ClosedRoutedNetworkGuideCrossing>,
    pub source_periodic: Option<(f64, f64)>,
    pub output_periodic: Option<(f64, f64)>,
    pub max_source_knot_gap_mm: f64,
    pub max_source_knot_angle_deg: f64,
    pub max_segment_distance_bound_mm: f64,
    pub max_original_sample_gap_mm: f64,
    pub max_original_sample_tangent_angle_deg: f64,
    pub original_stations: usize,
}
#[derive(Clone, Debug, PartialEq)]
pub struct MultiRoutedNetworkGuideFit {
    pub fit: NetworkChartGuideFit,
    pub originals: Vec<RoutedOriginalNetworkGuideReport>,
}
struct RoutedPrepared {
    original: [f64; 2],
    span_count: usize,
    parts: Vec<(usize, usize, IsoCurve)>,
    crossings: Vec<ClosedRoutedNetworkGuideCrossing>,
    first: usize,
    last: usize,
    source_gap: f64,
    source_angle: f64,
    periodic: Option<(f64, f64)>,
}
fn prepare_routed_original(
    seeds: &[Surface],
    seams: &[crate::network::Seam],
    source: &IsoCurve,
    closed: bool,
    normal_directions: &[Point],
    original_index: usize,
) -> Result<RoutedPrepared, NetworkGuideFitError> {
    use super::network_guides::{validate_graph, EDGES};
    use crate::network::EdgeRef;
    let used = validate_graph(seeds.len(), seams)?;
    if normal_directions.len() != seeds.len() {
        return Err(invalid(
            "routed original normal count",
            normal_directions.len() as f64,
        )
        .into());
    }
    let original = source.axis().domain();
    let spans = extract_guide_spans(source)?;
    if spans.is_empty() || spans.len() > MAX_GUIDES || (closed && spans.len() < 2) {
        return Err(unsupported("routed original original span count", spans.len() as f64).into());
    }
    let mut source_gap = 0.0_f64;
    let mut source_angle = 0.0_f64;
    let mut periodic_gap = 0.0_f64;
    let mut periodic_angle = 0.0_f64;
    for i in 0..if closed { spans.len() } else { spans.len() - 1 } {
        let a = &spans[i];
        let j = (i + 1) % spans.len();
        let b = &spans[j];
        let x = a
            .jet_ordered(a.axis().domain()[1], 1)
            .map_err(geo("routed original source knot left"))?;
        let y = b
            .jet_ordered(b.axis().domain()[0], 1)
            .map_err(geo("routed original source knot right"))?;
        let d = gap(x[0], y[0]);
        let angle = tangent_angle(x[1], y[1]);
        if !d.is_finite() || !angle.is_finite() || d > 1e-8 || angle > 1e-7 {
            return Err(GuideFitError::Tolerance {
                guide: original_index,
                distance_bound_mm: d,
                tangent_angle_deg: angle,
                distance_target_mm: 1e-8,
                angle_target_deg: 1e-7,
            }
            .into());
        }
        source_gap = source_gap.max(d);
        source_angle = source_angle.max(angle);
        if j == 0 {
            periodic_gap = d;
            periodic_angle = angle;
        }
    }
    let mut charts = Vec::new();
    let mut normals = Vec::new();
    for (i, (s, &n)) in seeds.iter().zip(normal_directions).enumerate() {
        if !unit_bezier(s.axes().0, s.weights()) || !unit_bezier(s.axes().1, s.weights()) {
            return Err(unsupported(
                "routed original guide requires polynomial single-span chart",
                i as f64,
            )
            .into());
        }
        let len = crate::norm(n);
        if !len.is_finite() || len <= 0. {
            return Err(invalid("routed original normal length", len).into());
        }
        let n = n.map(|x| x / len);
        let chart = Chart::new(s, n)?;
        charts.push(chart);
        normals.push(n);
    }
    if normals
        .iter()
        .any(|&n| (1. - dot(normals[0], n).abs()).abs() > ROUTE_TOL)
    {
        return Err(unsupported(
            "routed original guide requires parallel projection frames",
            1.,
        )
        .into());
    }
    let mut parts: Vec<(usize, usize, IsoCurve)> = Vec::new();
    let mut crossings = Vec::new();
    let mut first_patch = None;
    let mut last_patch = None;
    for (span_index, span) in spans.iter().enumerate() {
        let mut current = closed_route_start(&charts, &used, span)?;
        if let Some(last) = last_patch {
            if last != current {
                let t = span.axis().domain()[0];
                let point = span
                    .jet_ordered(t, 0)
                    .map_err(geo("routed original knot crossing"))?[0];
                crossings.push(ClosedRoutedNetworkGuideCrossing {
                    crossing: closed_route_transition(&charts, seams, last, current, point, t)?,
                    at_original_knot: true,
                    periodic_closure: false,
                });
            }
        } else {
            first_patch = Some(current);
        }
        let mut remaining = span.clone();
        let mut visited = std::collections::BTreeSet::new();
        loop {
            if !visited.insert(current) || parts.len() >= MAX_GUIDES {
                return Err(unsupported(
                    "routed original per-span repeated chart or part budget",
                    parts.len() as f64,
                )
                .into());
            }
            let chart = charts[current];
            let outside = chart_outside(chart, &remaining)?;
            if outside <= ROUTE_TOL {
                closed_route_part_admission(chart, &remaining, current, &used)?;
                parts.push((span_index, current, remaining));
                last_patch = Some(current);
                break;
            }
            let mut exits = Vec::new();
            for edge in EDGES {
                if let Some(t) = route_exit(chart, &remaining, edge)? {
                    exits.push((edge, t));
                }
            }
            exits.sort_by(|a, b| a.1.total_cmp(&b.1));
            let Some(&(edge, t)) = exits.first() else {
                return Err(
                    unsupported("routed original outside hull without exit", outside).into(),
                );
            };
            let [lo, hi] = remaining.axis().domain();
            if exits
                .get(1)
                .is_some_and(|x| (x.1 - t).abs() <= ROUTE_TOL * (hi - lo))
            {
                return Err(unsupported("routed original ambiguous corner crossing", t).into());
            }
            let from = EdgeRef {
                patch: current,
                edge,
            };
            let next = seams
                .iter()
                .find_map(|s| {
                    if s.a == from {
                        Some(s.b)
                    } else if s.b == from {
                        Some(s.a)
                    } else {
                        None
                    }
                })
                .ok_or(unsupported(
                    "routed original guide exits graph exterior",
                    current as f64,
                ))?;
            let (left, right) = routed_bezier_split(&remaining, t)?;
            closed_route_part_admission(chart, &left, current, &used)?;
            let point = left
                .jet_ordered(t, 0)
                .map_err(geo("routed original split endpoint"))?[0];
            let transition =
                closed_route_transition(&charts, seams, current, next.patch, point, t)?;
            if transition.from != from {
                return Err(unsupported("routed original exit seam mismatch", t).into());
            }
            let entering = closed_route_start(&charts, &used, &right)?;
            if entering != next.patch {
                return Err(unsupported(
                    "routed original wrong adjacent entering chart",
                    entering as f64,
                )
                .into());
            }
            crossings.push(ClosedRoutedNetworkGuideCrossing {
                crossing: transition,
                at_original_knot: false,
                periodic_closure: false,
            });
            parts.push((span_index, current, left));
            current = next.patch;
            remaining = right;
        }
    }
    let first = first_patch.ok_or(invalid("routed original starting chart", 0.))?;
    let last = last_patch.ok_or(invalid("routed original final chart", 0.))?;
    if closed && first != last {
        let p = source
            .jet_ordered(original[1], 0)
            .map_err(geo("routed original periodic crossing"))?[0];
        crossings.push(ClosedRoutedNetworkGuideCrossing {
            crossing: closed_route_transition(&charts, seams, last, first, p, original[1])?,
            at_original_knot: true,
            periodic_closure: true,
        });
    }
    if !closed {
        for (patch, t) in [(first, original[0]), (last, original[1])] {
            let point = source
                .jet_ordered(t, 0)
                .map_err(geo("open routed endpoint"))?[0];
            let uv = route_inverse(charts[patch], point);
            if EDGES
                .iter()
                .any(|&edge| route_signed(edge, uv) <= ROUTE_TOL)
            {
                return Err(
                    unsupported("open floating endpoint must be strictly interior", t).into(),
                );
            }
        }
        let a = source
            .jet_ordered(original[0], 0)
            .map_err(geo("open source start"))?[0];
        let b = source
            .jet_ordered(original[1], 0)
            .map_err(geo("open source end"))?[0];
        if gap(a, b) <= 1e-8 {
            return Err(unsupported("open source has coincident endpoints", gap(a, b)).into());
        }
    }
    if crossings.is_empty() {
        return Err(unsupported("routed original guide does not cross supports", 0.).into());
    }

    Ok(RoutedPrepared {
        original,
        span_count: spans.len(),
        parts,
        crossings,
        first,
        last,
        source_gap,
        source_angle,
        periodic: closed.then_some((periodic_gap, periodic_angle)),
    })
}
fn prove_routed_original(
    prepared: RoutedPrepared,
    input: RoutedOriginalNetworkGuide<'_>,
    original_index: usize,
    fit: &NetworkChartGuideFit,
    offset: usize,
    options: GuideOptions,
) -> Result<RoutedOriginalNetworkGuideReport, NetworkGuideFitError> {
    let RoutedPrepared {
        original,
        span_count,
        parts,
        crossings,
        first,
        last,
        source_gap,
        source_angle,
        periodic,
    } = prepared;
    let source = input.source;
    let stations = match options.quality {
        GuideQuality::Auto => 17,
        GuideQuality::High => 33,
        GuideQuality::Max => 65,
    };
    let mut segments = Vec::new();
    let mut uv_paths = Vec::new();
    let mut max_gap = 0.0_f64;
    let mut angle = 0.0_f64;
    let mut bound = 0.0_f64;
    let mut count = 0;
    for ((span_index, patch, curve), report) in
        parts.iter().zip(&fit.guides[offset..offset + parts.len()])
    {
        let d = report.path.uv_degree;
        let interval = curve.axis().domain();
        let uv = IsoCurve::new(
            Axis::new(
                d,
                vec![interval[0]; d + 1]
                    .into_iter()
                    .chain(vec![interval[1]; d + 1])
                    .collect(),
            )
            .map_err(geo("closed routed original UV axis"))?,
            report
                .path
                .uv_poles
                .iter()
                .map(|p| [p[0], p[1], 0.])
                .collect(),
            report.path.uv_weights.clone(),
        )
        .map_err(geo("closed routed original UV curve"))?;
        let (g, a, n) = original_proof(
            &fit.patches[*patch].surface,
            source,
            &uv,
            &[interval],
            stations,
        )?;
        max_gap = max_gap.max(g);
        angle = angle.max(a);
        count += n;
        bound = bound.max(report.path.max_distance_bound_mm);
        segments.push(ClosedRoutedNetworkGuideSegment {
            original_span_index: *span_index,
            segment: RoutedNetworkGuideSegment {
                patch: *patch,
                source_domain: interval,
                path: report.path.clone(),
            },
        });
        uv_paths.push(uv);
    }
    let output_periodic = if input.closed {
        let x = closed_endpoint_jet(
            &fit.patches[first].surface,
            uv_paths
                .first()
                .ok_or(invalid("closed routed first UV", 0.))?,
            original[0],
        )?;
        let y = closed_endpoint_jet(
            &fit.patches[last].surface,
            uv_paths
                .last()
                .ok_or(invalid("closed routed last UV", 0.))?,
            original[1],
        )?;
        let output_gap = gap(x.0, y.0);
        let output_angle = tangent_angle(x.1, y.1);
        Some((output_gap, output_angle))
    } else {
        None
    };
    let (output_gap, output_angle) = output_periodic.unwrap_or((0., 0.));
    let tol = if options.satisfy_tolerances {
        options.tolerances
    } else {
        GuideTolerances::default()
    };
    let distance = bound.max(max_gap).max(output_gap);
    let tangent = angle.max(output_angle);
    if !distance.is_finite()
        || !tangent.is_finite()
        || distance > tol.distance_mm
        || tangent > tol.angle_deg
    {
        return Err(GuideFitError::Tolerance {
            guide: original_index,
            distance_bound_mm: distance,
            tangent_angle_deg: tangent,
            distance_target_mm: tol.distance_mm,
            angle_target_deg: tol.angle_deg,
        }
        .into());
    }

    Ok(RoutedOriginalNetworkGuideReport {
        original_index,
        closed: input.closed,
        original_source_domain: original,
        original_span_count: span_count,
        segments,
        crossings,
        source_periodic: periodic,
        output_periodic,
        max_source_knot_gap_mm: source_gap,
        max_source_knot_angle_deg: source_angle,
        max_segment_distance_bound_mm: bound,
        max_original_sample_gap_mm: max_gap,
        max_original_sample_tangent_angle_deg: angle,
        original_stations: count,
    })
}
/// Route each original floating curve independently in immutable seed charts,
/// then make one simultaneous hard solver call for their combined equations.
/// No sequential fitting; source indices and native domains survive splitting.
pub fn fit_multiple_routed_network_guides(
    seeds: &[Surface],
    seams: &[crate::network::Seam],
    sources: &[RoutedOriginalNetworkGuide<'_>],
    normal_directions: &[Point],
    options: GuideOptions,
) -> Result<MultiRoutedNetworkGuideFit, NetworkGuideFitError> {
    fit_mixed_routed_network_guides(seeds, seams, &[], sources, normal_directions, options)
}

/// One canonical solve for original automatically routed open/closed
/// curves and caller-authored chart placements; the mapped prefix is
/// retained by index and the routed originals retain their own domain
/// and independently measured crossing/periodic source proof.
pub fn fit_mixed_routed_network_guides(
    seeds: &[Surface],
    seams: &[crate::network::Seam],
    mapped: &[NetworkChartGuide<'_>],
    sources: &[RoutedOriginalNetworkGuide<'_>],
    normal_directions: &[Point],
    options: GuideOptions,
) -> Result<MultiRoutedNetworkGuideFit, NetworkGuideFitError> {
    fit_mixed_routed_network_guides_impl(
        seeds,
        seams,
        mapped,
        sources,
        normal_directions,
        options,
        None,
    )
}
/// Joint shape objective over original mapped and automatically routed
/// guides, preserving all the original hard constraints and proofs.
pub fn fit_mixed_routed_network_guides_with_shape(
    seeds: &[Surface],
    seams: &[crate::network::Seam],
    mapped: &[NetworkChartGuide<'_>],
    sources: &[RoutedOriginalNetworkGuide<'_>],
    normal_directions: &[Point],
    options: GuideOptions,
    shape: NetworkShapeControls,
) -> Result<MultiRoutedNetworkGuideFit, NetworkGuideFitError> {
    fit_mixed_routed_network_guides_impl(
        seeds,
        seams,
        mapped,
        sources,
        normal_directions,
        options,
        Some(shape),
    )
}

fn fit_mixed_routed_network_guides_impl(
    seeds: &[Surface],
    seams: &[crate::network::Seam],
    mapped: &[NetworkChartGuide<'_>],
    sources: &[RoutedOriginalNetworkGuide<'_>],
    normal_directions: &[Point],
    options: GuideOptions,
    shape: Option<NetworkShapeControls>,
) -> Result<MultiRoutedNetworkGuideFit, NetworkGuideFitError> {
    validate_options(options)?;
    if sources.is_empty() || sources.len() + mapped.len() > MAX_GUIDES {
        return Err(invalid("routed original count", sources.len() as f64).into());
    }
    let mut prepared = Vec::new();
    let mut part_count = mapped.len();
    for (i, input) in sources.iter().enumerate() {
        let p = prepare_routed_original(
            seeds,
            seams,
            input.source,
            input.closed,
            normal_directions,
            i,
        )?;
        part_count += p.parts.len();
        if part_count > MAX_GUIDES {
            return Err(unsupported("combined routed part budget", part_count as f64).into());
        }
        prepared.push(p);
    }
    let mut guides = mapped.to_vec();
    guides.extend(
        prepared
            .iter()
            .flat_map(|p| p.parts.iter())
            .map(|(_, patch, c)| NetworkChartGuide {
                patch: *patch,
                guide: ChartGuide::Projected(c),
            }),
    );
    let fit = if let Some(shape) = shape {
        fit_network_chart_guides_with_shape(
            seeds,
            seams,
            &guides,
            normal_directions,
            options,
            shape,
        )?
    } else {
        fit_network_chart_guides(seeds, seams, &guides, normal_directions, options)?
    };
    let mut originals = Vec::new();
    let mut offset = mapped.len();
    for (i, (p, input)) in prepared.into_iter().zip(sources.iter()).enumerate() {
        let n = p.parts.len();
        originals.push(prove_routed_original(p, *input, i, &fit, offset, options)?);
        offset += n;
    }
    Ok(MultiRoutedNetworkGuideFit { fit, originals })
}

/// Smooth original closed multi-span floating guide on the admitted
/// chart graph, using the same simultaneous routing and proof engine.
pub fn fit_routed_closed_network_guide(
    seeds: &[Surface],
    seams: &[crate::network::Seam],
    source: &IsoCurve,
    normal_directions: &[Point],
    options: GuideOptions,
) -> Result<ClosedRoutedNetworkGuideFit, NetworkGuideFitError> {
    let MultiRoutedNetworkGuideFit { fit, mut originals } = fit_multiple_routed_network_guides(
        seeds,
        seams,
        &[RoutedOriginalNetworkGuide {
            source,
            closed: true,
        }],
        normal_directions,
        options,
    )?;
    let r = originals
        .pop()
        .ok_or(invalid("missing routed original report", 0.))?;
    let (source_periodic_gap_mm, source_periodic_angle_deg) = r
        .source_periodic
        .ok_or(invalid("missing source periodic proof", 0.))?;
    let (output_periodic_gap_mm, output_periodic_angle_deg) = r
        .output_periodic
        .ok_or(invalid("missing output periodic proof", 0.))?;
    Ok(ClosedRoutedNetworkGuideFit {
        fit,
        original_source_domain: r.original_source_domain,
        original_span_count: r.original_span_count,
        segments: r.segments,
        crossings: r.crossings,
        source_periodic_gap_mm,
        source_periodic_angle_deg,
        max_source_knot_gap_mm: r.max_source_knot_gap_mm,
        max_source_knot_angle_deg: r.max_source_knot_angle_deg,
        output_periodic_gap_mm,
        output_periodic_angle_deg,
        max_segment_distance_bound_mm: r.max_segment_distance_bound_mm,
        max_original_sample_gap_mm: r.max_original_sample_gap_mm,
        max_original_sample_tangent_angle_deg: r.max_original_sample_tangent_angle_deg,
        original_stations: r.original_stations,
    })
}
