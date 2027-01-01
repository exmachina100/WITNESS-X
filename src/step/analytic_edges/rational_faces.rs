//! Bounded rational pcurves and trimmed NURBS STEP faces.
//! Homogeneous Bernstein composition gives a sufficient positional bound
//! on the entire curve, not just a sampled endpoint check.
use super::super::{complex, flags, knots};
use super::*;
use crate::correspondence::ProjectedGraph;
use crate::nurbs::Surface;
use crate::trim::{lift_jet, MonotoneTrimLoop, MonotoneTrimRegion, TrimLocation, UvCurve};

mod multi_span;
use multi_span::{piecewise_bound, span_count, PiecewiseBound};

type Uv = [f64; 2];
type Poly = Vec<f64>;
type Homogeneous = [Poly; 4];

impl StepFile {
    /// Native UV coordinates are parameter values, not world lengths.
    /// Admit bounded clamped nonperiodic splines of degree <=3 (<=32 spans).
    pub fn uv_spline(&self, id: u64) -> Result<UvCurve, StepError> {
        self.uv_spline_profile(id, false)
    }

    /// Bounded internal admission only for the exact shared tensor edge
    /// reader. The owning native boundary and both whole-curve lifts must
    /// still pass the caller's proof. The general public parser is unchanged.
    pub(crate) fn uv_spline_tensor_boundary(&self, id: u64) -> Result<UvCurve, StepError> {
        self.uv_spline_profile(id, true)
    }

    fn uv_spline_profile(&self, id: u64, tensor_boundary: bool) -> Result<UvCurve, StepError> {
        let e = self.entity(id)?;
        let (b, k, w) = if e.components.len() == 1 {
            let a = e.simple("B_SPLINE_CURVE_WITH_KNOTS", 9)?;
            name(&a[0], id)?;
            (&a[1..6], &a[6..9], None)
        } else {
            let (b, k, w) = complex(
                e,
                "B_SPLINE_CURVE",
                "B_SPLINE_CURVE_WITH_KNOTS",
                "RATIONAL_B_SPLINE_CURVE",
                &["BOUNDED_CURVE", "CURVE", "GEOMETRIC_REPRESENTATION_ITEM"],
                5,
                3,
            )?;
            (b, k, Some(list(&w[0], id)?))
        };
        flags(&b[2], &b[3..4], &b[4], id)?;
        enumeration(&k[2], id)?;
        let axis = knots(&b[0], &k[0], &k[1], id)?;
        let bounded_tensor_path = tensor_boundary
            && axis.degree() == 5
            && span_count(&axis) == 1
            && axis.domain() == [0., 1.];
        if (axis.degree() > 3 && !bounded_tensor_path) || span_count(&axis) > 32 {
            return Err(StepError::UnsupportedEntity(id));
        }
        let refs = list(&b[1], id)?;
        if refs.len() != axis.pole_count() {
            return Err(invalid(id));
        }
        let mut poles = Vec::new();
        for r in refs {
            let pid = reference(r, id)?;
            let a = self.entity(pid)?.simple("CARTESIAN_POINT", 2)?;
            name(&a[0], pid)?;
            let [u, v] = list(&a[1], pid)? else {
                return Err(invalid(pid));
            };
            poles.push([number(u, pid)?, number(v, pid)?]);
        }
        let weights = if let Some(w) = w {
            if w.len() != poles.len() {
                return Err(invalid(id));
            }
            w.iter()
                .map(|v| number(v, id))
                .collect::<Result<Vec<_>, _>>()?
        } else {
            vec![1.0; poles.len()]
        };
        Ok(UvCurve::new(axis, poles, weights)?)
    }

    fn uv_representation(&self, id: u64) -> Result<UvCurve, StepError> {
        let r = self.entity(id)?.simple("DEFINITIONAL_REPRESENTATION", 3)?;
        name(&r[0], id)?;
        let [item] = list(&r[1], id)? else {
            return Err(invalid(id));
        };
        let cid = reference(&r[2], id)?;
        let context = self.entity(cid)?;
        // ISO 10303 definitional_representation uses a parametric
        // representation context. Retain legacy explicit 2D contexts for
        // already supported imports; neither context applies length units.
        let a = if context.components.len() == 1 {
            context.simple("PARAMETRIC_REPRESENTATION_CONTEXT", 2)?
        } else if context.components.len() == 2
            && context.component("GEOMETRIC_REPRESENTATION_CONTEXT")
                == Some(&[Value::Integer(2)][..])
        {
            context
                .component("REPRESENTATION_CONTEXT")
                .ok_or(invalid(cid))?
        } else {
            return Err(StepError::UnsupportedEntity(cid));
        };
        let [a, b] = a else {
            return Err(invalid(cid));
        };
        name(a, cid)?;
        name(b, cid)?;
        self.uv_spline(reference(item, id)?)
    }

    pub(super) fn explicit_nurbs_pcurve(
        &self,
        id: u64,
        edge: &StepEdge,
    ) -> Result<NurbsStepPcurve, StepError> {
        let a = self.entity(id)?.simple("PCURVE", 3)?;
        name(&a[0], id)?;
        let surface_id = reference(&a[1], id)?;
        let support = self.surface(surface_id)?;
        let full_side = admit_support(&support)?;
        let original = self.uv_representation(reference(&a[2], id)?)?;
        if full_side
            && !full_domain_affine_side(&support, &original, edge)
            && !partial_ruled_affine_side(&support, &original, edge)
        {
            return Err(StepError::UnsupportedEntity(id));
        }
        let flipped = original.reversed()?;
        let origin = edge.vertices[0].point;
        let mut accepted = Vec::new();
        for (reversed, uv) in [(false, original), (true, flipped)] {
            // Eliminate the wrong traversal before attempting its partition.
            let mut matches = true;
            for (q, vertex) in [
                uv.poles()[0],
                *uv.poles().last().ok_or(Error::InvalidInput)?,
            ]
            .into_iter()
            .zip(edge.vertices)
            {
                let [u, v] = q;
                let j = support.jet_ordered(u, v, 0)?;
                let gap = distance(j[0][0], vertex.point);
                if !gap.is_finite() || gap > ENDPOINT_MM {
                    matches = false;
                }
            }
            if !matches {
                continue;
            }
            let (u, v) = support.axes();
            let simple = [u, v, uv.axis()].iter().all(|a| span_count(a) == 1)
                && match &edge.curve {
                    EdgeGeometry::Line(_) => true,
                    EdgeGeometry::Circle { .. } => false,
                    EdgeGeometry::Spline(c) => span_count(c.axis()) == 1,
                };
            let PiecewiseBound {
                degree,
                bound,
                parts,
            } = if simple {
                let lifted = compose_homogeneous(&support, &uv, origin)?;
                let target = edge_coefficients(edge, origin)?;
                PiecewiseBound {
                    degree: lifted[3].len() - 1,
                    bound: position_bound(&lifted, &target)?,
                    parts: vec![[0., 1.]],
                }
            } else {
                piecewise_bound(&support, &uv, edge)?
            };
            if bound <= ENDPOINT_MM {
                accepted.push(NurbsStepPcurve {
                    pcurve_id: id,
                    surface_id,
                    edge: edge.clone(),
                    support: support.clone(),
                    uv,
                    reversed,
                    degree,
                    bound,
                    parts,
                });
            }
        }
        if accepted.len() != 1 {
            return Err(Error::ConstraintViolation.into());
        }
        let out = accepted.pop().ok_or(Error::ConstraintViolation)?;
        for part in &out.parts {
            out.jet(part[0], 0)?;
            out.jet(part[1], 0)?;
        }
        Ok(out)
    }

    pub fn nurbs_pcurve(&self, id: u64, edge: u64) -> Result<NurbsStepPcurve, StepError> {
        self.explicit_nurbs_pcurve(id, &self.edge(edge)?)
    }
}

fn high_degree(s: &Surface) -> bool {
    s.axes().0.degree() > 3 || s.axes().1.degree() > 3
}

/// Higher-degree pcurves are only affine, full native isoparametric sides.
/// This excludes general higher-degree rational/composed trims and
/// multi-cell supports from the newly admitted profile.
fn full_domain_affine_side(s: &Surface, c: &UvCurve, edge: &StepEdge) -> bool {
    let (u, v) = s.axes();
    let [u0, u1] = u.domain();
    let [v0, v1] = v.domain();
    let [a, b] = match c.poles() {
        [a, b] if c.axis().degree() == 1 && c.weights()[0] == c.weights()[1] => [*a, *b],
        _ => return false,
    };
    let corners = [[u0, v0], [u0, v1], [u1, v0], [u1, v1]];
    if !corners.contains(&a) || !corners.contains(&b) || (a[0] == b[0]) == (a[1] == b[1]) {
        return false;
    }
    match &edge.curve {
        EdgeGeometry::Line(_) => true,
        EdgeGeometry::Circle { .. } => false,
        EdgeGeometry::Spline(c) => c.axis().degree() <= 6 && span_count(c.axis()) == 1,
    }
}

// Narrow extension for positive quadratic-by-linear, single-cell, unit
// weight ruled walls. Their existing global nonfolding proof applies to
// every native subrectangle, not only the full support rectangle. The
// higher-degree path remains limited to full native sides.
fn partial_ruled_profile(s: &Surface) -> bool {
    let (u, v) = s.axes();
    matches!([u.degree(), v.degree()], [2, 1] | [1, 2])
        && [u, v]
            .iter()
            .all(|a| a.pole_count() == a.degree() + 1 && a.domain() == [0., 1.])
        && s.weights().iter().all(|&w| w == 1.)
        && ruled_wall(s)
}
fn partial_ruled_affine_side(s: &Surface, c: &UvCurve, edge: &StepEdge) -> bool {
    if !partial_ruled_profile(s)
        || c.axis().degree() != 1
        || c.poles().len() != 2
        || c.weights().iter().any(|&w| w != 1.)
    {
        return false;
    }
    let a = c.poles()[0];
    let b = c.poles()[1];
    if a.iter().chain(&b).any(|x| !(0. ..=1.).contains(x)) || (a[0] == b[0]) == (a[1] == b[1]) {
        return false;
    }
    match &edge.curve {
        EdgeGeometry::Line(_) => true,
        EdgeGeometry::Circle { .. } => false,
        EdgeGeometry::Spline(c) => c.axis().degree() <= 2 && span_count(c.axis()) == 1,
    }
}
fn affine_subrectangle(curves: &[UvCurve]) -> bool {
    if curves.len() != 4
        || curves.iter().any(|c| {
            c.axis().degree() != 1 || c.poles().len() != 2 || c.weights().iter().any(|&w| w != 1.)
        })
    {
        return false;
    }
    let mut lo = [f64::INFINITY; 2];
    let mut hi = [f64::NEG_INFINITY; 2];
    for c in curves {
        for p in c.poles() {
            for k in 0..2 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
    }
    if (0..2).any(|k| !(0. <= lo[k] && lo[k] < hi[k] && hi[k] <= 1.)) {
        return false;
    }
    let corners = [
        [lo[0], lo[1]],
        [hi[0], lo[1]],
        [hi[0], hi[1]],
        [lo[0], hi[1]],
    ];
    curves.iter().all(|c| {
        let a = c.poles()[0];
        let b = c.poles()[1];
        corners.contains(&a) && corners.contains(&b) && ((a[0] == b[0]) != (a[1] == b[1]))
    }) && corners
        .iter()
        .all(|p| curves.iter().filter(|c| c.poles()[0] == *p).count() == 1)
}

// Exact original clipped diagonal affine side. Lower/upper Z graph
// arcs may turn in V but are globally monotone in U. Select the alternate
// exact ray axis only on this bounded support.
fn diagonal_original_chart(s: &Surface) -> bool {
    let (u, v) = s.axes();
    let p = s.poles();
    if u.degree() != 1
        || v.degree() != 1
        || u.pole_count() != 2
        || v.pole_count() != 2
        || u.domain() != [0., 1.]
        || s.weights().iter().any(|&w| w != 1.)
    {
        return false;
    }
    let c = p[0][1];
    let z = v.domain();
    0. < c && c < 1. && p == [[1., c, z[0]], [c, 1., z[0]], [1., c, z[1]], [c, 1., z[1]]]
}

fn admit_support(s: &Surface) -> Result<bool, StepError> {
    let (u, v) = s.axes();
    if [u, v].iter().any(|a| a.degree() > 6) || span_count(u) * span_count(v) > 128 {
        return Err(Error::InvalidInput.into());
    }
    // The existing general projected rational STEP profile remains at
    // degree <=3. The higher-degree path below is strictly polynomial,
    // one-span, separable and admits only full-domain affine sides.
    let original_error = if high_degree(s) {
        Error::InvalidInput
    } else {
        match ProjectedGraph::new(s) {
            Ok(_) => return Ok(false),
            Err(e) => e,
        }
    };
    // Exact original C26 fixed-frame tensor-product sweep, full sides only.
    if crate::step::sweep_sheet::fixed_sweep_full_support(s) {
        return Ok(true);
    }
    // Exact C28 original rational toroidal quarter profile, full sides only.
    if crate::step::graph_lens::torus_patch_admitted(s) {
        return Ok(true);
    }
    // A polynomial graph can use another world-axis pair. Only exact
    // separable monotone control coordinates qualify for this extension.
    let nu = u.pole_count();
    let nv = v.pole_count();
    if nu != u.degree() + 1
        || nv != v.degree() + 1
        || s.weights().iter().any(|&w| w != s.weights()[0])
    {
        return Err(original_error.into());
    }
    let monotone =
        |a: &[f64]| a.windows(2).all(|w| w[0] < w[1]) || a.windows(2).all(|w| w[0] > w[1]);
    for x in 0..3 {
        for y in 0..3 {
            if x == y {
                continue;
            }
            let xs: Vec<_> = (0..nu).map(|i| s.poles()[i][x]).collect();
            let ys: Vec<_> = (0..nv).map(|j| s.poles()[j * nu][y]).collect();
            if monotone(&xs)
                && monotone(&ys)
                && s.poles()
                    .iter()
                    .enumerate()
                    .all(|(i, p)| p[x] == xs[i % nu] && p[y] == ys[i / nu])
            {
                let z = 3 - x - y;
                let transformed = Surface::new(
                    u.clone(),
                    v.clone(),
                    s.poles().iter().map(|p| [p[x], p[y], p[z]]).collect(),
                    s.weights().to_vec(),
                )?;
                if ProjectedGraph::new(&transformed).is_ok() {
                    return Ok(high_degree(s));
                }
            }
        }
    }
    if ruled_wall(s) {
        return Ok(true);
    }
    Err(original_error.into())
}

// Called only after one-span, <=6, constant-weight validation. A fixed
// world coordinate and strictly monotone common horizontal coordinate
// prove that the linear-height rulings cannot fold or intersect.
fn ruled_wall(s: &Surface) -> bool {
    let (u, v) = s.axes();
    for swap in [false, true] {
        let (n, m) = if swap {
            (v.pole_count(), u.pole_count())
        } else {
            (u.pole_count(), v.pole_count())
        };
        if !(3..=7).contains(&n) || m != 2 {
            continue;
        }
        let pole = |i: usize, j: usize| {
            if swap {
                s.poles()[i * u.pole_count() + j]
            } else {
                s.poles()[j * u.pole_count() + i]
            }
        };
        for fixed in 0..3 {
            for along in 0..3 {
                if fixed == along {
                    continue;
                }
                let height = 3 - fixed - along;
                let x: Vec<_> = (0..n).map(|i| pole(i, 0)[along]).collect();
                if !(x.windows(2).all(|w| w[0] < w[1]) || x.windows(2).all(|w| w[0] > w[1])) {
                    continue;
                }
                let c = pole(0, 0)[fixed];
                if !(0..n).all(|i| {
                    pole(i, 0)[fixed] == c && pole(i, 1)[fixed] == c && pole(i, 1)[along] == x[i]
                }) {
                    continue;
                }
                if (0..n).all(|i| pole(i, 0)[height] < pole(i, 1)[height])
                    || (0..n).all(|i| pole(i, 0)[height] > pole(i, 1)[height])
                {
                    return true;
                }
            }
        }
    }
    false
}

fn choose(n: usize, k: usize) -> f64 {
    (0..k).fold(1.0, |a, i| a * (n - i) as f64 / (i + 1) as f64)
}
fn product(a: &[f64], b: &[f64]) -> Poly {
    let n = a.len() - 1;
    let m = b.len() - 1;
    let mut out = vec![0.0; n + m + 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            out[i + j] += x * y * choose(n, i) * choose(m, j) / choose(n + m, i + j);
        }
    }
    out
}
fn power(a: &[f64], n: usize) -> Poly {
    (0..n).fold(vec![1.0], |p, _| product(&p, a))
}
fn factors(a: &[f64], b: &[f64], n: usize) -> Vec<Poly> {
    (0..=n)
        .map(|i| {
            let mut c = product(&power(a, i), &power(b, n - i));
            for v in &mut c {
                *v *= choose(n, i);
            }
            c
        })
        .collect()
}

/// Given UV=(U/W,V/W), substitute into homogeneous tensor Bernstein
/// polynomials after clearing W^(p+q). Positive denominator coefficients
/// permit a convex-hull bound on the cross-multiplied discrepancy.
fn compose_homogeneous(s: &Surface, uv: &UvCurve, origin: Point) -> Result<Homogeneous, StepError> {
    let (u, v) = s.axes();
    let bounds = [u.domain(), v.domain()];
    let mut factors_uv = Vec::new();
    for (k, axis) in [u, v].into_iter().enumerate() {
        let [lo, hi] = bounds[k];
        let mut a = Vec::new();
        let mut b = Vec::new();
        for (p, &w) in uv.poles().iter().zip(uv.weights()) {
            if !(lo..=hi).contains(&p[k]) {
                return Err(Error::ConstraintViolation.into());
            }
            a.push(w * ((p[k] - lo) / (hi - lo)));
            b.push(w * ((hi - p[k]) / (hi - lo)));
        }
        factors_uv.push(factors(&a, &b, axis.degree()));
    }
    let degree = (u.degree() + v.degree()) * uv.axis().degree();
    let mut out: Homogeneous = std::array::from_fn(|_| vec![0.0; degree + 1]);
    for (j, b) in factors_uv[1].iter().enumerate() {
        for (i, a) in factors_uv[0].iter().enumerate() {
            let k = j * u.pole_count() + i;
            let h = product(a, b);
            let w = s.weights()[k];
            for (d, coeff) in out.iter_mut().enumerate() {
                let x = if d == 3 {
                    w
                } else {
                    w * (s.poles()[k][d] - origin[d])
                };
                for (p, &q) in coeff.iter_mut().zip(&h) {
                    *p += x * q;
                }
            }
        }
    }
    validate_homogeneous(&out)?;
    Ok(out)
}

fn validate_homogeneous(h: &Homogeneous) -> Result<(), StepError> {
    if !h.iter().flatten().all(|x| x.is_finite()) || h[3].iter().any(|&w| w <= 0.0) {
        return Err(Error::Singular.into());
    }
    Ok(())
}
fn edge_coefficients(edge: &StepEdge, origin: Point) -> Result<Homogeneous, StepError> {
    let (mut poles, mut weights) = match &edge.curve {
        EdgeGeometry::Line(_) => (
            vec![edge.jet(0.0, 0)?[0], edge.jet(1.0, 0)?[0]],
            vec![1.0; 2],
        ),
        EdgeGeometry::Circle { .. } => return Err(StepError::UnsupportedEntity(edge.curve_id)),
        EdgeGeometry::Spline(c) => {
            if c.axis().pole_count() != c.axis().degree() + 1 {
                return Err(Error::InvalidInput.into());
            }
            (c.poles().to_vec(), c.weights().to_vec())
        }
    };
    if matches!(edge.curve, EdgeGeometry::Spline(_)) && edge.params[1] < edge.params[0] {
        poles.reverse();
        weights.reverse();
    }
    let h = std::array::from_fn(|d| {
        poles
            .iter()
            .zip(&weights)
            .map(|(p, &w)| if d == 3 { w } else { w * (p[d] - origin[d]) })
            .collect()
    });
    validate_homogeneous(&h)?;
    Ok(h)
}

fn position_bound(a: &Homogeneous, b: &Homogeneous) -> Result<f64, StepError> {
    let den = product(&a[3], &b[3]);
    let numerator: [(Poly, Poly); 3] =
        std::array::from_fn(|k| (product(&a[k], &b[3]), product(&b[k], &a[3])));
    let mut bound = 0.0_f64;
    // Positive denominator Bernstein coefficients: ratio is a convex
    // combination of coefficient ratios. Include a floating-point guard;
    // not a formal outward-rounded interval certificate.
    for (i, &w) in den.iter().enumerate() {
        if !w.is_finite() || w <= 0.0 {
            return Err(Error::Singular.into());
        }
        let e: Point = std::array::from_fn(|k| {
            let (x, y) = (&numerator[k].0, &numerator[k].1);
            ((x[i] - y[i]).abs() + 128.0 * f64::EPSILON * (x[i].abs() + y[i].abs())) / w
        });
        let gap = crate::norm(e);
        if !gap.is_finite() {
            return Err(Error::Singular.into());
        }
        bound = bound.max(gap);
    }
    Ok(bound)
}

fn normalized_uv_jet(uv: &UvCurve, s: f64, order: usize) -> Result<[Uv; 4], StepError> {
    if order > 3 || !(0.0..=1.0).contains(&s) {
        return Err(Error::InvalidInput.into());
    }
    let [lo, hi] = uv.axis().domain();
    let dt = hi - lo;
    let t = if s == 0.0 {
        lo
    } else if s == 1.0 {
        hi
    } else {
        lo + s * dt
    };
    let mut out = uv.jet(t)?;
    for (k, p) in out.iter_mut().enumerate().skip(1) {
        *p = if k <= order {
            p.map(|x| x * dt.powi(k as i32))
        } else {
            [0.0; 2]
        };
    }
    if !out.iter().flatten().all(|x| x.is_finite()) {
        return Err(Error::Singular.into());
    }
    Ok(out)
}

/// Pcurve in the original support domain, oriented to the topological
/// edge. Normalized evaluation checks independent original XYZ geometry.
#[derive(Clone, Debug, PartialEq)]
pub struct NurbsStepPcurve {
    pcurve_id: u64,
    surface_id: u64,
    edge: StepEdge,
    support: Surface,
    uv: UvCurve,
    reversed: bool,
    degree: usize,
    bound: f64,
    parts: Vec<[f64; 2]>,
}
impl NurbsStepPcurve {
    pub fn pcurve_id(&self) -> u64 {
        self.pcurve_id
    }
    pub fn surface_id(&self) -> u64 {
        self.surface_id
    }
    pub fn edge_id(&self) -> u64 {
        self.edge.id
    }
    pub fn reversed(&self) -> bool {
        self.reversed
    }
    pub fn composition_degree(&self) -> usize {
        self.degree
    }
    /// Normalized complete coverage, including native knot and support crossings.
    pub fn partitions(&self) -> &[[f64; 2]] {
        &self.parts
    }
    pub fn position_bound_mm(&self) -> f64 {
        self.bound
    }
    pub fn curve(&self) -> &UvCurve {
        &self.uv
    }
    pub fn uv_jet(&self, s: f64, order: usize) -> Result<[Uv; 4], StepError> {
        normalized_uv_jet(&self.uv, s, order)
    }
    pub fn jet(&self, s: f64, order: usize) -> Result<[Point; 4], StepError> {
        let uv = self.uv_jet(s, order)?;
        let mut lifted = lift_jet(&self.support, &uv)?;
        let actual = self.edge.jet(s, order)?;
        for (k, p) in lifted.iter_mut().enumerate() {
            if k > order {
                *p = [0.0; 3];
                continue;
            }
            let gap = distance(*p, actual[k]);
            if !gap.is_finite() || gap > ENDPOINT_MM {
                return Err(Error::ConstraintViolation.into());
            }
        }
        Ok(lifted)
    }
}

#[derive(Clone, Debug, PartialEq)]
struct NurbsBound {
    id: u64,
    outer: bool,
    edges: Vec<(NurbsStepPcurve, bool)>,
    arc_map: Vec<(usize, [f64; 2])>,
    domain: MonotoneTrimLoop,
}

/// For a simple monotone loop, the leftmost transverse intersection
/// with a horizontal ray is downward for CCW traversal. Require a
/// separated, non-endpoint ray; do not infer winding by polygon sampling.
fn ccw(loop_: &MonotoneTrimLoop) -> Result<bool, StepError> {
    let bounds = loop_.bounds();
    let ray = loop_.ray_axis();
    let transverse = 1 - ray;
    let mut ys: Vec<_> = loop_.curves().iter().map(|c| c.poles()[0][ray]).collect();
    ys.sort_by(f64::total_cmp);
    ys.dedup();
    for y in ys.windows(2) {
        let target = y[0] + (y[1] - y[0]) * 0.5;
        if !(y[0] < target && target < y[1]) {
            continue;
        }
        let mut crossings = Vec::new();
        for arc in loop_.curves() {
            let a = arc.poles()[0];
            let b = *arc.poles().last().ok_or(Error::InvalidInput)?;
            if !(a[ray].min(b[ray]) < target && target < a[ray].max(b[ray])) {
                continue;
            }
            let increasing = b[ray] > a[ray];
            let [mut lo, mut hi] = arc.axis().domain();
            for _ in 0..64 {
                let mid = lo + (hi - lo) * 0.5;
                if (arc.bezier_point(mid)?[ray] < target) == increasing {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let p = arc.bezier_point(lo + (hi - lo) * 0.5)?;
            if (p[ray] - target).abs() / (bounds[ray][1] - bounds[ray][0]) > 1e-10 {
                return Err(Error::ConstraintViolation.into());
            }
            crossings.push((p[transverse], increasing));
        }
        crossings.sort_by(|a, b| a.0.total_cmp(&b.0));
        if crossings.len() >= 2
            && crossings.len() % 2 == 0
            && crossings.windows(2).all(|p| {
                (p[1].0 - p[0].0) / (bounds[transverse][1] - bounds[transverse][0]) > 1e-10
            })
        {
            return Ok(if ray == 1 {
                !crossings[0].1
            } else {
                crossings[0].1
            });
        }
    }
    Err(Error::ConstraintViolation.into())
}

#[derive(Clone, Debug, PartialEq)]
pub struct NurbsStepFace {
    id: u64,
    surface_id: u64,
    support: Surface,
    same_sense: bool,
    loops: Vec<NurbsBound>,
    domain: MonotoneTrimRegion,
}
impl NurbsStepFace {
    pub fn id(&self) -> u64 {
        self.id
    }
    pub fn surface_id(&self) -> u64 {
        self.surface_id
    }
    pub fn surface(&self) -> &Surface {
        &self.support
    }
    pub fn domain(&self) -> &MonotoneTrimRegion {
        &self.domain
    }
    pub fn bound_ids(&self) -> Vec<u64> {
        self.loops.iter().map(|l| l.id).collect()
    }
    pub fn edge_ids(&self, index: usize) -> Result<Vec<u64>, StepError> {
        Ok(self
            .loops
            .get(index)
            .ok_or(Error::InvalidInput)?
            .edges
            .iter()
            .map(|(p, _)| p.edge_id())
            .collect())
    }
    pub fn classify(&self, uv: Uv) -> Result<TrimLocation, StepError> {
        Ok(self.domain.classify(uv)?)
    }
    pub fn jet(&self, uv: Uv, order: usize) -> Result<Jet, StepError> {
        if self.classify(uv)? == TrimLocation::Outside {
            return Err(Error::ConstraintViolation.into());
        }
        Ok(self.support.jet_ordered(uv[0], uv[1], order)?)
    }
    pub fn same_sense(&self) -> bool {
        self.same_sense
    }
    pub fn normal(&self, uv: Uv) -> Result<Point, StepError> {
        let j = self.jet(uv, 1)?;
        let n = crate::cross(j[1][0], j[0][1]);
        let l = crate::norm(n);
        if !l.is_finite() || l <= 0.0 {
            return Err(Error::Singular.into());
        }
        Ok(n.map(|x| if self.same_sense { x / l } else { -x / l }))
    }
    /// Resolve a classified Bezier trim arc back to its original STEP edge.
    pub fn trim_arc_edge(&self, loop_index: usize, arc: usize) -> Result<u64, StepError> {
        let l = self.loops.get(loop_index).ok_or(Error::InvalidInput)?;
        let (e, _) = *l.arc_map.get(arc).ok_or(Error::InvalidInput)?;
        Ok(l.edges[e].0.edge_id())
    }

    /// Derivatives in normalized classified trim-arc fraction, on the original edge.
    pub fn trim_arc_boundary_jet(
        &self,
        loop_index: usize,
        arc: usize,
        s: f64,
        order: usize,
    ) -> Result<[Point; 4], StepError> {
        if !(0.0..=1.0).contains(&s) || order > 3 {
            return Err(Error::InvalidInput.into());
        }
        let l = self.loops.get(loop_index).ok_or(Error::InvalidInput)?;
        let (e, [a, b]) = *l.arc_map.get(arc).ok_or(Error::InvalidInput)?;
        let t = if s == 0.0 {
            a
        } else if s == 1.0 {
            b
        } else {
            a + (b - a) * s
        };
        let mut j = self.boundary_jet(loop_index, e, t, order)?;
        for (k, p) in j.iter_mut().enumerate().take(order + 1).skip(1) {
            *p = p.map(|x| x * (b - a).powi(k as i32));
        }
        if !j.iter().flatten().all(|x| x.is_finite()) {
            return Err(Error::Singular.into());
        }
        Ok(j)
    }

    /// Original topological edge index, not the decomposed trim-arc index.
    pub fn boundary_jet(
        &self,
        loop_index: usize,
        arc: usize,
        s: f64,
        order: usize,
    ) -> Result<[Point; 4], StepError> {
        if !(0.0..=1.0).contains(&s) {
            return Err(Error::InvalidInput.into());
        }
        let (p, forward) = self
            .loops
            .get(loop_index)
            .and_then(|l| l.edges.get(arc))
            .ok_or(Error::InvalidInput)?;
        let mut j = p.jet(if *forward { s } else { 1.0 - s }, order)?;
        if !forward {
            for x in j.iter_mut().take(order + 1).skip(1).step_by(2) {
                *x = x.map(|v| -v);
            }
        }
        Ok(j)
    }
}
impl StepFile {
    /// Curved STEP faces are separate from planar shell import. Require
    /// explicit, fully validated pcurves for every edge and an admitted
    /// injective projected support. Preserve the original native surface.
    pub fn nurbs_face(&self, id: u64) -> Result<NurbsStepFace, StepError> {
        let a = self.entity(id)?.simple("ADVANCED_FACE", 4)?;
        name(&a[0], id)?;
        let sid = reference(&a[2], id)?;
        let support = self.surface(sid)?;
        let full_side = admit_support(&support)?;
        let same_sense = boolean(&a[3], id)?;
        let bounds = [support.axes().0.domain(), support.axes().1.domain()];
        let refs = list(&a[1], id)?;
        if !(1..=17).contains(&refs.len()) || (full_side && refs.len() != 1) {
            return Err(invalid(id));
        }
        let mut loops = Vec::new();
        let mut bound_ids = BTreeSet::new();
        let mut edges_used = BTreeSet::new();
        let mut vertices_used = BTreeSet::new();
        for r in refs {
            let bid = reference(r, id)?;
            if !bound_ids.insert(bid) {
                return Err(invalid(bid));
            }
            let entity = self.entity(bid)?;
            let outer = entity.component("FACE_OUTER_BOUND").is_some();
            let a = entity.simple(
                if outer {
                    "FACE_OUTER_BOUND"
                } else {
                    "FACE_BOUND"
                },
                3,
            )?;
            name(&a[0], bid)?;
            let mut edges = self.edge_loop(reference(&a[1], bid)?)?.edges;
            if !boolean(&a[2], bid)? {
                edges.reverse();
                for e in &mut edges {
                    e.forward = !e.forward;
                }
            }
            if full_side && (!outer || edges.len() != 4) {
                return Err(invalid(bid));
            }
            let mut curves = Vec::new();
            let mut mapped = Vec::new();
            let mut arc_map = Vec::new();
            for e in &edges {
                if !edges_used.insert(e.edge_id()) || !vertices_used.insert(e.vertices()[0]) {
                    return Err(invalid(bid));
                }
                let (_, ids) = self.surface_curve_refs(e.edge.curve_id)?;
                let mut found = None;
                for pc in ids {
                    let a = self.entity(pc)?.simple("PCURVE", 3)?;
                    if reference(&a[1], pc)? == sid
                        && found
                            .replace(self.explicit_nurbs_pcurve(pc, &e.edge)?)
                            .is_some()
                    {
                        return Err(invalid(pc));
                    }
                }
                let pc = found.ok_or(invalid(e.edge.curve_id))?;
                let oriented = if e.forward {
                    pc.uv.clone()
                } else {
                    pc.uv.reversed()?
                };
                let [lo, hi] = oriented.axis().domain();
                for arc in oriented.bezier_spans()? {
                    let interval = arc.axis().domain().map(|t| (t - lo) / (hi - lo));
                    if interval[1] <= interval[0] || curves.len() >= 64 {
                        return Err(StepError::Limit);
                    }
                    arc_map.push((mapped.len(), interval));
                    curves.push(arc);
                }
                mapped.push((pc, e.forward));
            }
            if full_side && partial_ruled_profile(&support) && !affine_subrectangle(&curves) {
                return Err(invalid(bid));
            }
            // Preserve every previously admitted V-ray loop. Only when
            // that monotonicity admission refuses on the exact original
            // diagonal chart may the identical U-ray proof be attempted.
            let domain = match MonotoneTrimLoop::new(bounds, curves.clone()) {
                Ok(domain) => domain,
                Err(Error::InvalidInput) if diagonal_original_chart(&support) => {
                    MonotoneTrimLoop::new_with_ray_axis(bounds, curves, 0)?
                }
                Err(e) => return Err(e.into()),
            };
            if ccw(&domain)? != (outer == same_sense) {
                return Err(invalid(bid));
            }
            loops.push(NurbsBound {
                id: bid,
                outer,
                edges: mapped,
                arc_map,
                domain,
            });
        }
        if loops.iter().filter(|l| l.outer).count() != 1 {
            return Err(invalid(id));
        }
        let i = loops.iter().position(|l| l.outer).ok_or(invalid(id))?;
        loops.swap(0, i);
        let domain = MonotoneTrimRegion::new(
            loops[0].domain.clone(),
            loops[1..].iter().map(|l| l.domain.clone()).collect(),
        )?;
        Ok(NurbsStepFace {
            id,
            surface_id: sid,
            support,
            same_sense,
            loops,
            domain,
        })
    }
}

impl NurbsStepFace {
    pub(super) fn shell_uses(&self) -> Vec<super::StepFaceEdgeUse> {
        let mut out = Vec::new();
        for (li, l) in self.loops.iter().enumerate() {
            for (ei, (p, forward)) in l.edges.iter().enumerate() {
                let mut vertices = p.edge.vertices();
                if !forward {
                    vertices.reverse();
                }
                out.push(super::StepFaceEdgeUse {
                    face: self.id,
                    bound: l.id,
                    loop_index: li,
                    edge_index: ei,
                    edge: p.edge_id(),
                    vertices,
                    bound_mm: p.position_bound_mm(),
                });
            }
        }
        out
    }
    pub(super) fn shell_sample(
        &self,
        li: usize,
        ei: usize,
        t: f64,
        order: usize,
    ) -> Result<([Point; 4], Point), StepError> {
        let (p, _) = self
            .loops
            .get(li)
            .and_then(|l| l.edges.get(ei))
            .ok_or(Error::InvalidInput)?;
        // Canonical original edge fraction, independent of coedge orientation.
        let j = p.jet(t, order)?;
        let [u, v] = p.uv_jet(t, 0)?[0];
        let sj = self.support.jet_ordered(u, v, 1)?;
        let n = crate::cross(sj[1][0], sj[0][1]);
        let len = crate::norm(n);
        if !len.is_finite() || len <= 0.0 {
            return Err(Error::Singular.into());
        }
        Ok((
            j,
            n.map(|x| if self.same_sense { x / len } else { -x / len }),
        ))
    }
}

#[cfg(test)]
mod high_degree_profile_tests {
    use super::admit_support;
    use crate::nurbs::{Axis, Surface};

    fn support(degree: usize, multispan: bool, rational: bool, coupled: bool) -> Surface {
        let mut knots = vec![0.; degree + 1];
        if multispan {
            knots.push(0.5);
        }
        knots.extend(vec![1.; degree + 1]);
        let u = Axis::new(degree, knots.clone()).unwrap();
        let v = Axis::new(degree, knots).unwrap();
        let n = u.pole_count();
        let mut poles = Vec::new();
        for j in 0..n {
            for i in 0..n {
                let x = i as f64;
                let y = j as f64;
                poles.push([
                    x + if coupled && i == 1 && j == 1 {
                        0.125
                    } else {
                        0.
                    },
                    y,
                    (i * j) as f64 * 0.0625,
                ]);
            }
        }
        let mut weights = vec![1.; n * n];
        if rational {
            weights[n + 1] = 0.5;
        }
        Surface::new(u, v, poles, weights).unwrap()
    }

    #[test]
    fn higher_degree_profile_refuses_nonseparable_rational_multispan_and_degree_seven() {
        assert!(admit_support(&support(6, false, false, false)).is_ok());
        assert!(admit_support(&support(4, false, true, false)).is_err());
        assert!(admit_support(&support(4, true, false, false)).is_err());
        assert!(admit_support(&support(4, false, false, true)).is_err());
        assert!(admit_support(&support(7, false, false, false)).is_err());
    }
}
