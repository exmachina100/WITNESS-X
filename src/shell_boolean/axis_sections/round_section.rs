//! Complete regular plane section on a bounded original rational ruled
//! quadratic/linear chart: v = N(u)/D(u). An outward Bernstein sign proof
//! establishes that the entire graph is inside both native support
//! rectangles. Partial, uncertain, tangent and denominator-crossing cases
//! are deliberately left to the original solver.
use super::{curve, plane, Plane};
use crate::{
    intersection::{validate_paired_pcurves_with_proof, LiftProof, PairedPcurveSegment},
    nurbs::Surface,
    Point,
};

#[derive(Clone, Copy)]
struct I {
    lo: f64,
    hi: f64,
}
impl I {
    const ZERO: Self = Self { lo: 0., hi: 0. };
    fn point(x: f64) -> Option<Self> {
        x.is_finite().then_some(Self { lo: x, hi: x })
    }
    fn out(lo: f64, hi: f64) -> Option<Self> {
        let (lo, hi) = (lo.next_down(), hi.next_up());
        (lo.is_finite() && hi.is_finite() && lo <= hi).then_some(Self { lo, hi })
    }
    fn add(self, b: Self) -> Option<Self> {
        if self.lo == 0. && self.hi == 0. {
            return Some(b);
        }
        if b.lo == 0. && b.hi == 0. {
            return Some(self);
        }
        Self::out(self.lo + b.lo, self.hi + b.hi)
    }
    fn sub(self, b: Self) -> Option<Self> {
        if self.lo == self.hi && b.lo == self.lo && b.hi == self.hi {
            return Some(Self::ZERO);
        }
        Self::out(self.lo - b.hi, self.hi - b.lo)
    }
    fn neg(self) -> Self {
        Self {
            lo: -self.hi,
            hi: -self.lo,
        }
    }
    fn mul(self, b: Self) -> Option<Self> {
        if (self.lo == 0. && self.hi == 0.) || (b.lo == 0. && b.hi == 0.) {
            return Some(Self::ZERO);
        }
        let p = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        if p.iter().any(|x| !x.is_finite()) {
            return None;
        }
        Self::out(
            p.into_iter().fold(f64::INFINITY, f64::min),
            p.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }
    fn div_pos(self, d: f64) -> Option<Self> {
        if !(d.is_finite() && d > 0.) {
            return None;
        }
        Self::out(self.lo / d, self.hi / d)
    }
}

type Quadratic = [I; 3];

/// Exact Bernstein product of two quadratics, enclosed outward. Integer
/// binomial values are exactly representable; only ratios are rounded.
fn product(a: Quadratic, b: Quadratic) -> Option<[I; 5]> {
    const C2: [f64; 3] = [1., 2., 1.];
    const C4: [f64; 5] = [1., 4., 6., 4., 1.];
    let mut out = [I::ZERO; 5];
    for (i, x) in a.into_iter().enumerate() {
        for (j, y) in b.into_iter().enumerate() {
            let k = i + j;
            let q = x.mul(y)?.mul(I::point(C2[i] * C2[j])?)?.div_pos(C4[k])?;
            out[k] = out[k].add(q)?;
        }
    }
    Some(out)
}

/// Degree-seven numerator of (f/g)' for two degree-four polynomials.
fn derivative_numerator(f: [I; 5], g: [I; 5]) -> Option<[I; 8]> {
    const C3: [f64; 4] = [1., 3., 3., 1.];
    const C4: [f64; 5] = [1., 4., 6., 4., 1.];
    const C7: [f64; 8] = [1., 7., 21., 35., 35., 21., 7., 1.];
    let mut result = [I::ZERO; 8];
    for i in 0..4 {
        let fp = f[i + 1].sub(f[i])?.mul(I::point(4.)?)?;
        let gp = g[i + 1].sub(g[i])?.mul(I::point(4.)?)?;
        for j in 0..5 {
            let k = i + j;
            let x = fp.mul(g[j])?.sub(gp.mul(f[j])?)?;
            let term = x.mul(I::point(C3[i] * C4[j])?)?.div_pos(C7[k])?;
            result[k] = result[k].add(term)?;
        }
    }
    Some(result)
}

/// Proof-only subdivision of an enclosed derivative polynomial. At
/// least one planar derivative component must have a strict sign on
/// every subinterval. This proves the physical graph has nonzero
/// tangent, including endpoints; a degenerate ruled patch cannot enter.
fn split_half(p: [I; 8]) -> Option<([I; 8], [I; 8])> {
    let mut l = [I::ZERO; 8];
    let mut r = [I::ZERO; 8];
    let mut q = p;
    l[0] = q[0];
    r[7] = q[7];
    let half = I::point(0.5)?;
    for k in 1..8 {
        for i in 0..8 - k {
            q[i] = q[i].mul(half)?.add(q[i + 1].mul(half)?)?;
        }
        l[k] = q[0];
        r[7 - k] = q[7 - k];
    }
    Some((l, r))
}
fn regular(q: [[I; 8]; 2], depth: usize) -> Option<()> {
    if q.iter()
        .any(|c| c.iter().all(|v| v.lo > 0.) || c.iter().all(|v| v.hi < 0.))
    {
        return Some(());
    }
    if depth == 5 {
        return None;
    }
    let (a, b) = split_half(q[0])?;
    let (c, d) = split_half(q[1])?;
    regular([a, c], depth + 1)?;
    regular([b, d], depth + 1)
}

/// Original homogeneous weighted coordinates relative to a common origin.
/// Each difference is evaluated as an interval of the exact stored numbers.
struct Chart {
    origin: Point,
    w: Quadratic,
    a: [Quadratic; 3],
    b: [Quadratic; 3],
    n: Quadratic,
    d: Quadratic,
    sign: f64,
}
fn chart(s: &Surface, p: Plane) -> Option<Chart> {
    let (u, v) = s.axes();
    let w = s.weights();
    if u.degree() != 2
        || u.pole_count() != 3
        || v.degree() != 1
        || v.pole_count() != 2
        || w.len() != 6
        || w[..3] != w[3..]
        || w.iter().any(|x| !x.is_finite() || *x <= 0.)
    {
        return None;
    }
    let q = s.poles();
    let origin = q[0];
    let mut out = Chart {
        origin,
        w: [I::ZERO; 3],
        a: [[I::ZERO; 3]; 3],
        b: [[I::ZERO; 3]; 3],
        n: [I::ZERO; 3],
        d: [I::ZERO; 3],
        sign: 1.,
    };
    let k = p.const_axis;
    for i in 0..3 {
        let wi = I::point(w[i])?;
        out.w[i] = wi;
        for (j, &o) in origin.iter().enumerate() {
            out.a[j][i] = I::point(q[i][j])?.sub(I::point(o)?)?.mul(wi)?;
            out.b[j][i] = I::point(q[i + 3][j])?.sub(I::point(q[i][j])?)?.mul(wi)?;
        }
        out.n[i] = I::point(p.constant)?.sub(I::point(q[i][k])?)?.mul(wi)?;
        out.d[i] = out.b[k][i];
    }
    // Every actual D coefficient must have the same strict sign. The
    // normalized graph is unique and transverse for each angular u.
    if out.d.iter().all(|x| x.hi < 0.) {
        out.sign = -1.;
        out.n = out.n.map(I::neg);
        out.d = out.d.map(I::neg);
    }
    if out.d.iter().any(|x| x.lo <= 0.) {
        return None;
    }
    // Entire v graph must lie strictly inside its native interval.
    // Boundary or partially clipped graphs are intentionally refused here.
    for (n, d) in out.n.into_iter().zip(out.d) {
        if n.lo <= 0. || d.sub(n)?.lo <= 0. {
            return None;
        }
    }
    // Prove the original (not the candidate homothetic simplification)
    // plane projection lies strictly inside both coordinate ranges.
    // F_j=(A_j D+B_j N), G=W D, both degree four. Every coefficient of
    // F_j-lo G and hi G-F_j must have positive lower bound.
    let g = product(out.w, out.d)?;
    let mut tangent = [[I::ZERO; 8]; 2];
    for (index, j) in p.world.into_iter().enumerate() {
        let [lo, hi] = p.interval(j)?;
        let lo = I::point(lo)?.sub(I::point(origin[j])?)?;
        let hi = I::point(hi)?.sub(I::point(origin[j])?)?;
        let ad = product(out.a[j], out.d)?;
        let bn = product(out.b[j], out.n)?;
        let mut numerator = [I::ZERO; 5];
        for i in 0..5 {
            let f = ad[i].add(bn[i])?;
            numerator[i] = f;
            if f.sub(lo.mul(g[i])?)?.lo <= 0. || hi.mul(g[i])?.sub(f)?.lo <= 0. {
                return None;
            }
        }
        tangent[index] = derivative_numerator(numerator, g)?;
    }
    regular(tangent, 0)?;
    Some(out)
}

/// A candidate rational quadratic plane curve for a cylinder or frustum.
/// In local coordinates B = alpha A + T W; then
/// S_j=( (T_k+alpha c) A_j + T_j N ) / D.
/// The structural identity is a construction hypothesis only: the
/// candidate must pass the original-support outward whole-lift check.
/// Completeness was separately proved without this hypothesis by chart().
fn candidate(
    plane_s: &Surface,
    s: &Surface,
    p: Plane,
    c: Chart,
    tol: f64,
) -> Option<PairedPcurveSegment> {
    let q = s.poles();
    let w = s.weights();
    let k = p.const_axis;
    let o = c.origin;
    // Estimate alpha from the best-conditioned pole difference; no
    // assumption about exact representability of float-generated cones.
    let mut pair: (f64, f64) = (0., 0.);
    for i in 0..3 {
        for j in 0..3 {
            for z in 0..3 {
                let x = q[i][z] - q[j][z];
                let y = (q[i + 3][z] - q[i][z]) - (q[j + 3][z] - q[j][z]);
                if x.abs() > pair.0.abs() {
                    pair = (x, y);
                }
            }
        }
    }
    if pair.0 == 0. {
        return None;
    }
    let alpha = pair.1 / pair.0;
    if !alpha.is_finite() {
        return None;
    }
    let t: Point = std::array::from_fn(|j| q[3][j] - q[0][j]);
    let constant = p.constant - o[k];
    let m = t[k] + alpha * constant;
    let mut n = [0.; 3];
    let mut d = [0.; 3];
    let mut planar = Vec::with_capacity(3);
    for i in 0..3 {
        let a: Point = std::array::from_fn(|j| (q[i][j] - o[j]) * w[i]);
        n[i] = c.sign * (p.constant - q[i][k]) * w[i];
        d[i] = c.sign * (q[i + 3][k] - q[i][k]) * w[i];
        if !d[i].is_finite() || d[i] <= 0. {
            return None;
        }
        let x = std::array::from_fn(|j| o[j] + (c.sign * m * a[j] + t[j] * n[i]) / d[i]);
        planar.push(p.map(x)?);
    }
    let ca = curve(planar, d.to_vec())?;
    // v is rational quadratic. The native U coordinate is affine in u;
    // multiply its linear numerator by D and degree-elevate N,D to a
    // shared cubic denominator, with positive weights.
    let elevate = |x: [f64; 3]| [x[0], (x[0] + 2. * x[1]) / 3., (2. * x[1] + x[2]) / 3., x[2]];
    let d3 = elevate(d);
    let n3 = elevate(n);
    let td = [0., d[0] / 3., 2. * d[1] / 3., d[2]];
    let [u0, u1] = s.axes().0.domain();
    let [v0, v1] = s.axes().1.domain();
    let mut curved = Vec::with_capacity(4);
    for i in 0..4 {
        let u = match i {
            0 => u0,
            3 => u1,
            _ => u0 + (u1 - u0) * td[i] / d3[i],
        };
        let v = v0 + (v1 - v0) * n3[i] / d3[i];
        if !(u0..=u1).contains(&u) || !(v0..=v1).contains(&v) {
            return None;
        }
        curved.push([u, v]);
    }
    // Positive rational weights with strictly ordered U controls give
    // a strictly monotone native angular parameter from u0 to u1, even
    // for the stored rounded candidate. Otherwise fail closed.
    if curved.windows(2).any(|w| w[0][0] >= w[1][0]) {
        return None;
    }
    let cb = curve(curved, d3.to_vec())?;
    let evidence =
        validate_paired_pcurves_with_proof(plane_s, s, &ca, &cb, tol, LiftProof::Refined).ok()?;
    Some(PairedPcurveSegment {
        a: ca,
        b: cb,
        evidence,
    })
}

/// Some is a complete regular graph on the original support rectangles
/// for the admitted family. All other cases retain their original solver.
pub(super) fn complete(a: &Surface, b: &Surface, tol: f64) -> Option<Vec<PairedPcurveSegment>> {
    let (plane_s, curved, p, reverse) = match (plane(a), plane(b)) {
        (Some(p), None) => (a, b, p, false),
        (None, Some(p)) => (b, a, p, true),
        _ => return None,
    };
    let c = chart(curved, p)?;
    let mut section = candidate(plane_s, curved, p, c, tol)?;
    if reverse {
        std::mem::swap(&mut section.a, &mut section.b);
    }
    Some(vec![section])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{distance, nurbs::Axis};

    fn axis(degree: usize, domain: [f64; 2]) -> Axis {
        let [lo, hi] = domain;
        Axis::new(
            degree,
            [vec![lo; degree + 1], vec![hi; degree + 1]].concat(),
        )
        .unwrap()
    }
    fn rect(z: f64, size: f64) -> Surface {
        Surface::new(
            axis(1, [2., 5.]),
            axis(1, [-3., 4.]),
            vec![
                [-size, -size, z],
                [size, -size, z],
                [-size, size, z],
                [size, size, z],
            ],
            vec![1.; 4],
        )
        .unwrap()
    }
    fn ruled(scale: f64) -> Surface {
        let a = [[0., 0., -2.], [2., 0., -1.], [2., 2., -2.]];
        let b = a.map(|p| [scale * p[0] + 1., scale * p[1] + 0.5, scale * p[2] + 8.]);
        let w = std::f64::consts::FRAC_1_SQRT_2;
        Surface::new(
            axis(2, [-2., 3.]),
            axis(1, [5., 9.]),
            a.into_iter().chain(b).collect(),
            vec![1., w, 1., 1., w, 1.],
        )
        .unwrap()
    }
    #[test]
    fn exact_round_plane_graph_uses_quadratic_and_cubic_native_charts() {
        let p = rect(1., 6.);
        for scale in [1., 0.5] {
            let s = ruled(scale);
            let [x] = complete(&p, &s, 1e-8).unwrap().try_into().unwrap();
            assert_eq!((x.a.axis().degree(), x.b.axis().degree()), (2, 3));
            assert!(x.evidence.lift_gap_bound_mm <= 1e-8);
            assert!(x.evidence.denominator_lower_bound > 0.);
            for i in 0..=64 {
                let t = i as f64 / 64.;
                let uv = x.b.bezier_point(t).unwrap();
                let expected_u = -2. + 5. * t;
                assert!((uv[0] - expected_u).abs() < 1e-12);
                let a = s.jet_ordered(expected_u, 5., 0).unwrap()[0][0];
                let b = s.jet_ordered(expected_u, 9., 0).unwrap()[0][0];
                let expected_v = 5. + 4. * (1. - a[2]) / (b[2] - a[2]);
                assert!((uv[1] - expected_v).abs() < 1e-12);
                let point = s.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                let q = x.a.bezier_point(t).unwrap();
                let plane_point = p.jet_ordered(q[0], q[1], 0).unwrap()[0][0];
                assert!(distance(point, plane_point) < 1e-12);
            }
            let reversed = complete(&s, &p, 1e-8).unwrap();
            assert_eq!(reversed[0].a, x.b);
            assert_eq!(reversed[0].b, x.a);
        }
    }
    #[test]
    fn unsupported_or_unproved_plane_sections_leave_original_solver() {
        let s = ruled(1.);
        assert!(complete(&rect(1., 0.1), &s, 1e-8).is_none()); // partial plane clip
        assert!(complete(&rect(-2., 6.), &s, 1e-8).is_none()); // not full interior
        let mut poles = s.poles().to_vec();
        poles[4][2] = -3.; // denominator sign change
        let crossed = Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            poles,
            s.weights().to_vec(),
        )
        .unwrap();
        assert!(complete(&rect(1., 6.), &crossed, 1e-8).is_none());
        let mut weights = s.weights().to_vec();
        weights[4] *= 0.9;
        let unequal = Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            s.poles().to_vec(),
            weights,
        )
        .unwrap();
        assert!(complete(&rect(1., 6.), &unequal, 1e-8).is_none());
        let mut poles = s.poles().to_vec();
        poles[4][1] += 0.1; // no homothetic quadratic projection
        let not_round = Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            poles,
            s.weights().to_vec(),
        )
        .unwrap();
        assert!(complete(&rect(1., 6.), &not_round, 1e-8).is_none());
    }
}
