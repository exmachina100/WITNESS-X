//! Complete, strictly interior transverse plane sections of a single
//! positive rational quadratic x linear ruled chart. A compact conic is
//! admitted only when its original-root error and paired lift are both
//! proved within the unchanged physical tolerance. No source refit.
use super::{curve, plane, segment, Plane};
use crate::{
    distance,
    intersection::{PairedPcurveSegment, PcurveEvidence},
    nurbs::Surface,
    trim::UvCurve,
    Point,
};
mod partial;
pub(super) fn clipped(
    plane_s: &Surface,
    s: &Surface,
    p: Plane,
    tol: f64,
) -> Option<Vec<PairedPcurveSegment>> {
    partial::clipped(plane_s, s, p, tol)
}
pub(super) fn root_free(
    plane_s: &Surface,
    s: &Surface,
    p: Plane,
    tol: f64,
) -> Option<Vec<PairedPcurveSegment>> {
    partial::root_free(plane_s, s, p, tol)
}
#[derive(Clone, Copy)]
struct I {
    lo: f64,
    hi: f64,
}
impl I {
    fn point(x: f64) -> Option<Self> {
        x.is_finite().then_some(Self { lo: x, hi: x })
    }
    fn out(lo: f64, hi: f64) -> Option<Self> {
        let (lo, hi) = (lo.next_down(), hi.next_up());
        (lo.is_finite() && hi.is_finite() && lo <= hi).then_some(Self { lo, hi })
    }
    fn add(self, b: Self) -> Option<Self> {
        Self::out(self.lo + b.lo, self.hi + b.hi)
    }
    fn sub(self, b: Self) -> Option<Self> {
        Self::out(self.lo - b.hi, self.hi - b.lo)
    }
    fn mul(self, b: Self) -> Option<Self> {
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
    fn div(self, b: Self) -> Option<Self> {
        if b.lo <= 0. {
            return None;
        }
        self.mul(Self::out(1. / b.hi, 1. / b.lo)?)
    }
    fn abs(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
}
fn choose(n: usize, k: usize) -> f64 {
    (0..k).fold(1u64, |v, i| v * (n - i) as u64 / (i + 1) as u64) as f64
}
fn product(a: &[I], b: &[I]) -> Option<Vec<I>> {
    let (m, n) = (a.len() - 1, b.len() - 1);
    (0..=m + n)
        .map(|k| {
            let mut sum = I::point(0.)?;
            for (i, &ai) in a
                .iter()
                .enumerate()
                .take(m.min(k) + 1)
                .skip(k.saturating_sub(n))
            {
                let j = k - i;
                let f = I::point(choose(m, i) * choose(n, j))?.div(I::point(choose(m + n, k))?)?;
                sum = sum.add(ai.mul(b[j])?.mul(f)?)?;
            }
            Some(sum)
        })
        .collect()
}
fn affine(lo: f64, hi: f64, t: I) -> Option<I> {
    I::point(lo)?.add(t.mul(I::point(hi)?.sub(I::point(lo)?)?)?)
}
fn monotone(x: &[I]) -> bool {
    x.windows(2).all(|w| w[0].hi < w[1].lo) || x.windows(2).all(|w| w[0].lo > w[1].hi)
}
/// Solve the original normal equation exactly as a rational graph:
/// v=N/E, where E = weighted row displacement and N = weighted
/// plane-to-bottom displacement. The exact world section is degree 4
/// over W*E. Prove its entire control hull is strictly in the planar
/// support and strictly monotone in a fixed projected direction.
/// Construct degree-2 plane and degree-3 ruled pcurves and verify their
/// error from the actual original section, not merely from each other.
pub(super) fn complete(
    plane_s: &Surface,
    s: &Surface,
    p: Plane,
    tol: f64,
) -> Option<Vec<PairedPcurveSegment>> {
    if !tol.is_finite() || tol <= 0. {
        return None;
    }
    let (u, v) = s.axes();
    if u.degree() != 2 || u.pole_count() != 3 || v.degree() != 1 || v.pole_count() != 2 {
        return None;
    }
    let w = s.weights();
    if (0..3).any(|i| w[i] != w[i + 3] || w[i] <= 0.) {
        return None;
    }
    let pp = s.poles();
    let k = p.const_axis;
    let sign = if pp[3][k] > pp[0][k] { 1. } else { -1. };
    let (mut en, mut nn, mut wi) = (Vec::new(), Vec::new(), Vec::new());
    for i in 0..3 {
        let g = I::point(w[i])?;
        let d = I::point(pp[i + 3][k])?
            .sub(I::point(pp[i][k])?)?
            .mul(I::point(sign)?)?;
        let n = I::point(p.constant)?
            .sub(I::point(pp[i][k])?)?
            .mul(I::point(sign)?)?;
        // No tangent/parallel or endpoint/cap crossings; no clipping
        // guesses, unbounded branches or unsupported partial section.
        if d.lo <= 0. || n.lo <= 0. || d.sub(n)?.lo <= 0. {
            return None;
        }
        en.push(g.mul(d)?);
        nn.push(g.mul(n)?);
        wi.push(g);
    }
    let den = product(&wi, &en)?;
    if den.iter().any(|d| d.lo <= 0.) {
        return None;
    }
    let mut actual = [Vec::new(), Vec::new()];
    let mut cart = [Vec::new(), Vec::new()];
    for j in 0..2 {
        let ax = p.world[j];
        let origin = p.start[j].min(p.end[j]);
        let extent = I::point(p.end[j].max(p.start[j]))?.sub(I::point(origin)?)?;
        let a = (0..3)
            .map(|i| wi[i].mul(I::point(pp[i][ax])?.sub(I::point(origin)?)?))
            .collect::<Option<Vec<_>>>()?;
        let b = (0..3)
            .map(|i| wi[i].mul(I::point(pp[i + 3][ax])?.sub(I::point(pp[i][ax])?)?))
            .collect::<Option<Vec<_>>>()?;
        actual[j] = product(&a, &en)?
            .into_iter()
            .zip(product(&b, &nn)?)
            .map(|(x, y)| x.add(y))
            .collect::<Option<Vec<_>>>()?;
        cart[j] = actual[j]
            .iter()
            .zip(&den)
            .map(|(&x, &d)| x.div(d))
            .collect::<Option<Vec<_>>>()?;
        if cart[j].iter().any(|x| x.lo <= 0. || x.hi >= extent.lo) {
            return None;
        }
    }
    // The actual positive rational section is regular/injective through
    // each source patch when its Cartesian controls are strictly ordered
    // along one of these fixed planar directions.
    if ![
        [1., 0.],
        [0., 1.],
        [1., 1.],
        [1., -1.],
        [2., 1.],
        [2., -1.],
        [1., 2.],
        [1., -2.],
    ]
    .into_iter()
    .any(|[x, y]| {
        let q = cart[0]
            .iter()
            .zip(&cart[1])
            .map(|(&a, &b)| a.mul(I::point(x)?)?.add(b.mul(I::point(y)?)?))
            .collect::<Option<Vec<_>>>();
        q.is_some_and(|q| monotone(&q))
    }) {
        return None;
    }
    let mut points = Vec::new();
    let (mut ef, mut nf) = (Vec::new(), Vec::new());
    for i in 0..3 {
        let d = (pp[i + 3][k] - pp[i][k]) * sign;
        let n = (p.constant - pp[i][k]) * sign;
        let t = n / d;
        let x: Point = std::array::from_fn(|a| pp[i][a] + t * (pp[i + 3][a] - pp[i][a]));
        points.push(p.project(x));
        ef.push(w[i] * d);
        nf.push(w[i] * n);
    }
    let ca = curve(points, w[..3].to_vec())?;
    let (ud, vd) = (u.domain(), v.domain());
    let mut cp = Vec::new();
    let mut cw = Vec::new();
    for i in 0..4 {
        let a = (3 - i) as f64 / 3.;
        let b = i as f64 / 3.;
        let e0 = if i < 3 { a * ef[i] } else { 0. };
        let e1 = if i > 0 { b * ef[i - 1] } else { 0. };
        let n0 = if i < 3 { a * nf[i] } else { 0. };
        let n1 = if i > 0 { b * nf[i - 1] } else { 0. };
        let d = e0 + e1;
        let x = if i == 0 {
            ud[0]
        } else if i == 3 {
            ud[1]
        } else {
            (e0 * ud[0] + e1 * ud[1]) / d
        };
        cp.push([x, vd[0] + (vd[1] - vd[0]) * (n0 + n1) / d]);
        cw.push(d);
    }
    let cb = curve(cp, cw)?;
    // No endpoint snapping. The actual candidate curves must fit both
    // stored parameter domains; the validator checks their whole lifts.
    if ca
        .poles()
        .iter()
        .any(|q| (0..2).any(|j| q[j] < p.uv[j][0] || q[j] > p.uv[j][1]))
        || cb
            .poles()
            .iter()
            .any(|q| q[0] < ud[0] || q[0] > ud[1] || q[1] < vd[0] || q[1] > vd[1])
    {
        return None;
    }
    // Outward Bernstein comparison of degree-four true section to
    // the emitted degree-two plane conic, relative to rectangle minima.
    let pw = ca
        .weights()
        .iter()
        .map(|&w| I::point(w))
        .collect::<Option<Vec<_>>>()?;
    let dd = product(&den, &pw)?;
    let min = dd.iter().map(|x| x.lo).fold(f64::INFINITY, f64::min);
    if min <= 0. {
        return None;
    }
    let mut error = 0.;
    for j in 0..2 {
        let origin = p.start[j].min(p.end[j]);
        let cp = ca
            .poles()
            .iter()
            .zip(&pw)
            .map(|(q, &w)| {
                let [lo, hi] = p.uv[j];
                let t = I::point(q[j])?
                    .sub(I::point(lo)?)?
                    .div(I::point(hi)?.sub(I::point(lo)?)?)?;
                w.mul(affine(p.start[j], p.end[j], t)?.sub(I::point(origin)?)?)
            })
            .collect::<Option<Vec<_>>>()?;
        let e = product(&actual[j], &pw)?
            .into_iter()
            .zip(product(&cp, &den)?)
            .map(|(a, b)| a.sub(b).map(I::abs))
            .collect::<Option<Vec<_>>>()?
            .into_iter()
            .fold(0., f64::max);
        error = (error + (e / min).next_up()).next_up();
    }
    let pair = segment(plane_s, s, ca.clone(), cb.clone(), tol).or_else(|| {
        let evidence = directed_pair(plane_s, s, &ca, &cb, tol)?;
        Some(PairedPcurveSegment {
            a: ca,
            b: cb,
            evidence,
        })
    })?;
    if (error + pair.evidence.lift_gap_bound_mm).next_up() > tol {
        return None;
    }
    Some(vec![pair])
}

// Outward homogeneous pullback of the *stored* degree≤3 pcurve on the
// original ruled quadratic×linear chart. This is a small exact structural
// certificate, not a replacement for the general SSI solver.
fn pullback_ruled(s: &Surface, c: &UvCurve, origin: Point) -> Option<(Vec<I>, [Vec<I>; 3])> {
    let (u, v) = s.axes();
    if u.degree() != 2
        || u.pole_count() != 3
        || v.degree() != 1
        || v.pole_count() != 2
        || (0..3).any(|i| s.weights()[i] != s.weights()[i + 3])
        || c.axis().pole_count() != c.axis().degree() + 1
        || c.axis().degree() > 3
    {
        return None;
    }
    let wd = c
        .weights()
        .iter()
        .map(|&w| I::point(w))
        .collect::<Option<Vec<_>>>()?;
    let domain = [u.domain(), v.domain()];
    let mut uv = [Vec::new(), Vec::new()];
    for j in 0..2 {
        let [a, b] = domain[j];
        if c.poles().iter().any(|p| p[j] < a || p[j] > b) {
            return None;
        }
        uv[j] = c
            .poles()
            .iter()
            .zip(&wd)
            .map(|(p, &w)| {
                let t = I::point(p[j])?
                    .sub(I::point(a)?)?
                    .div(I::point(b)?.sub(I::point(a)?)?)?;
                w.mul(t)
            })
            .collect::<Option<Vec<_>>>()?;
    }
    let ux = wd
        .iter()
        .zip(&uv[0])
        .map(|(&w, &u)| w.sub(u))
        .collect::<Option<Vec<_>>>()?;
    let vy = wd
        .iter()
        .zip(&uv[1])
        .map(|(&w, &v)| w.sub(v))
        .collect::<Option<Vec<_>>>()?;
    let mid = product(&ux, &uv[0])?
        .into_iter()
        .map(|x| x.mul(I::point(2.)?))
        .collect::<Option<Vec<_>>>()?;
    let bu = [product(&ux, &ux)?, mid, product(&uv[0], &uv[0])?];
    let bv = [vy, uv[1].clone()];
    let zero = I::point(0.)?;
    let n = 3 * c.axis().degree() + 1;
    let mut den = vec![zero; n];
    let mut num = std::array::from_fn::<_, 3, _>(|_| vec![zero; n]);
    for (j, bj) in bv.iter().enumerate() {
        for (i, bi) in bu.iter().enumerate() {
            let k = j * 3 + i;
            let w = I::point(s.weights()[k])?;
            for (r, q) in product(bi, bj)?.into_iter().enumerate() {
                let q = q.mul(w)?;
                den[r] = den[r].add(q)?;
                for a in 0..3 {
                    num[a][r] = num[a][r]
                        .add(q.mul(I::point(s.poles()[k][a])?.sub(I::point(origin[a])?)?)?)?;
                }
            }
        }
    }
    Some((den, num))
}
fn pullback_plane(p: Plane, c: &UvCurve, origin: Point) -> Option<(Vec<I>, [Vec<I>; 3])> {
    if c.axis().degree() > 3 || c.axis().pole_count() != c.axis().degree() + 1 {
        return None;
    }
    let w = c
        .weights()
        .iter()
        .map(|&w| I::point(w))
        .collect::<Option<Vec<_>>>()?;
    let mut num = std::array::from_fn::<_, 3, _>(|_| Vec::new());
    for (uv, &w) in c.poles().iter().zip(&w) {
        let mut x = [I::point(0.)?; 3];
        x[p.const_axis] = I::point(p.constant)?
            .sub(I::point(origin[p.const_axis])?)?
            .mul(w)?;
        for j in 0..2 {
            let [a, b] = p.uv[j];
            let k = p.world[j];
            if uv[j] < a || uv[j] > b {
                return None;
            }
            let t = I::point(uv[j])?
                .sub(I::point(a)?)?
                .div(I::point(b)?.sub(I::point(a)?)?)?;
            x[k] = affine(p.start[j], p.end[j], t)?
                .sub(I::point(origin[k])?)?
                .mul(w)?;
        }
        for j in 0..3 {
            num[j].push(x[j])
        }
    }
    Some((w, num))
}
fn directed_pair(
    plane_s: &Surface,
    s: &Surface,
    ca: &UvCurve,
    cb: &UvCurve,
    tol: f64,
) -> Option<PcurveEvidence> {
    let p = plane(plane_s)?;
    let origin = plane_s.poles()[0];
    let (da, na) = pullback_plane(p, ca, origin)?;
    let (db, nb) = pullback_ruled(s, cb, origin)?;
    let den = product(&da, &db)?;
    let mut dmin = f64::INFINITY;
    for d in &den {
        if d.lo <= 0. {
            return None;
        }
        dmin = dmin.min(d.lo)
    }
    let mut hull = 0.;
    for j in 0..3 {
        let a = product(&na[j], &db)?;
        let b = product(&nb[j], &da)?;
        let e = a
            .into_iter()
            .zip(b)
            .zip(&den)
            .map(|((x, y), &d)| x.sub(y)?.div(d).map(I::abs))
            .collect::<Option<Vec<_>>>()?
            .into_iter()
            .fold(0., f64::max);
        hull = (hull + e).next_up();
    }
    let mut sample = 0.0_f64;
    for i in 0..=16 {
        let t = i as f64 / 16.;
        let uv = |c: &UvCurve| {
            let [lo, hi] = c.axis().domain();
            c.jet(if i == 16 { hi } else { lo + t * (hi - lo) })
                .ok()
                .map(|j| j[0])
        };
        let a = uv(ca)?;
        let b = uv(cb)?;
        sample = sample.max(distance(
            plane_s.jet_ordered(a[0], a[1], 0).ok()?[0][0],
            s.jet_ordered(b[0], b[1], 0).ok()?[0][0],
        ));
    }
    let bound = hull.max(sample.next_up()).next_up();
    (bound <= tol && bound.is_finite()).then_some(PcurveEvidence {
        lift_gap_bound_mm: bound,
        max_sample_gap_mm: sample,
        denominator_lower_bound: dmin,
        floating_margin_mm: hull,
        stations: 17,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::nurbs::Axis;
    fn fixture(z: f64) -> (Surface, Surface) {
        let a = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
        let b = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let plane = Surface::new(
            a.clone(),
            a.clone(),
            vec![
                [-10., -10., z],
                [10., -10., z],
                [-10., 10., z],
                [10., 10., z],
            ],
            vec![1.; 4],
        )
        .unwrap();
        let low = [[0., 1., -2.], [1., 1., -2.75], [1., 0., -2.75]];
        let high = low.map(|p| [p[0] + 3., p[1], p[2] + 4.]);
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let side = Surface::new(
            b,
            a,
            low.into_iter().chain(high).collect(),
            vec![1., w, 1., 1., w, 1.],
        )
        .unwrap();
        (plane, side)
    }
    #[test]
    fn partial_cap_crossing_preserves_source_domain_and_proves_endpoint() {
        let (a, b) = fixture(1.5);
        let p = plane(&a).unwrap();
        assert!(complete(&a, &b, p, 1e-7).is_none());
        let segments = clipped(&a, &b, p, 1e-7).unwrap();
        assert_eq!(segments.len(), 1);
        let s = &segments[0];
        assert_eq!(s.b.jet(1.).unwrap()[0][1], 1.);
        assert!(s.evidence.lift_gap_bound_mm <= 1e-7);
        for i in 0..=32 {
            let t = i as f64 / 32.;
            let pa = s.a.jet(t).unwrap()[0];
            let pb = s.b.jet(t).unwrap()[0];
            let x = a.jet_ordered(pa[0], pa[1], 0).unwrap()[0][0];
            let y = b.jet_ordered(pb[0], pb[1], 0).unwrap()[0][0];
            assert!(distance(x, y) < 1e-7);
        }
    }
    #[test]
    fn partial_lower_cap_and_planar_rectangle_have_distinct_owned_endpoints() {
        let (a, b) = fixture(-2.5);
        let p = plane(&a).unwrap();
        let s = clipped(&a, &b, p, 1e-7).unwrap();
        assert_eq!(s.len(), 1);
        assert_eq!(s[0].b.jet(0.).unwrap()[0][1], 0.);
        let (_, b) = fixture(0.);
        let lin = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
        let a = Surface::new(
            lin.clone(),
            lin,
            vec![
                [-10., -10., 0.],
                [2.5, -10., 0.],
                [-10., 10., 0.],
                [2.5, 10., 0.],
            ],
            vec![1.; 4],
        )
        .unwrap();
        let p = plane(&a).unwrap();
        assert!(complete(&a, &b, p, 1e-7).is_none());
        let s = clipped(&a, &b, p, 1e-7).unwrap();
        assert_eq!(s.len(), 1);
        assert_eq!(s[0].a.jet(1.).unwrap()[0][0], 1.);
        for pair in s {
            assert!(pair.evidence.lift_gap_bound_mm <= 1e-7);
            for i in 0..=32 {
                let t = i as f64 / 32.;
                let u = pair.a.jet(t).unwrap()[0];
                let v = pair.b.jet(t).unwrap()[0];
                assert!(
                    distance(
                        a.jet_ordered(u[0], u[1], 0).unwrap()[0][0],
                        b.jet_ordered(v[0], v[1], 0).unwrap()[0][0]
                    ) < 1e-7
                );
            }
        }
    }
    #[test]
    fn root_free_original_branch_subdivides_only_stored_pcurves() {
        let lin = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
        let quad = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let plane_for = |y: f64| {
            Surface::new(
                lin.clone(),
                lin.clone(),
                vec![[-1., 0., 0.], [4., 0., 0.], [-1., y, 0.], [4., y, 0.]],
                vec![1.; 4],
            )
            .unwrap()
        };
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let a = plane_for(1.);
        let p = plane(&a).unwrap();
        let low = [[0., 0.6, -1.], [0.8, 1.3, -1.], [1.6, 0.6, -1.]];
        let high = low.map(|q| [q[0] + 1., q[1], q[2] + 2.]);
        let b = Surface::new(
            quad.clone(),
            lin.clone(),
            low.into_iter().chain(high).collect(),
            vec![1., w, 1., 1., w, 1.],
        )
        .unwrap();
        assert!(complete(&a, &b, p, 1e-7).is_none());
        assert!(clipped(&a, &b, p, 1e-7).is_none());
        let found = root_free(&a, &b, p, 1e-7).unwrap();
        assert!((2..=16).contains(&found.len()));
        for q in found.windows(2) {
            assert_eq!(q[0].a.poles().last(), q[1].a.poles().first());
            assert_eq!(q[0].b.poles().last(), q[1].b.poles().first());
        }
        for q in &found {
            assert_eq!((q.a.axis().degree(), q.b.axis().degree()), (2, 3));
            assert!(q.evidence.lift_gap_bound_mm <= 1e-7);
            for i in 0..=32 {
                let f = i as f64 / 32.;
                let at = |c: &UvCurve| {
                    let [l, r] = c.axis().domain();
                    c.jet(if i == 32 { r } else { l + f * (r - l) }).unwrap()[0]
                };
                let u = at(&q.a);
                let v = at(&q.b);
                assert!(
                    distance(
                        a.jet_ordered(u[0], u[1], 0).unwrap()[0][0],
                        b.jet_ordered(v[0], v[1], 0).unwrap()[0][0]
                    ) < 1e-7
                );
                assert!((v[1] - 0.5).abs() < 1e-12);
            }
        }
        // Root-free but outside is not a certified empty branch; tangency
        // also remains a refusal (exact double root on the top boundary).
        let out = plane_for(0.5);
        assert!(root_free(&out, &b, plane(&out).unwrap(), 1e-7).is_none());
        let low = [[0., 0.5, -1.], [0.8, 1.5, -1.], [1.6, 0.5, -1.]];
        let high = low.map(|q| [q[0] + 1., q[1], q[2] + 2.]);
        let tangent = Surface::new(
            quad,
            lin,
            low.into_iter().chain(high).collect(),
            vec![1.; 6],
        )
        .unwrap();
        assert!(root_free(&a, &tangent, p, 1e-7).is_none());
    }
    #[test]
    fn complete_original_section_is_compact_and_partial_or_perturbed_pair_refuses() {
        let (a, b) = fixture(0.);
        let got = complete(&a, &b, plane(&a).unwrap(), 1e-7).unwrap();
        assert_eq!(got.len(), 1);
        let s = &got[0];
        assert_eq!((s.a.axis().degree(), s.b.axis().degree()), (2, 3));
        assert!(s.evidence.lift_gap_bound_mm <= 1e-7);
        for i in 0..=32 {
            let t = i as f64 / 32.;
            let p = s.a.jet(t).unwrap()[0];
            let q = s.b.jet(t).unwrap()[0];
            let x = a.jet_ordered(p[0], p[1], 0).unwrap()[0][0];
            let y = b.jet_ordered(q[0], q[1], 0).unwrap()[0][0];
            assert!(distance(x, y) < 1e-7);
            // Analytic transverse root on the original ruled chart.
            let lo = b.jet_ordered(t, 0., 0).unwrap()[0][0];
            let hi = b.jet_ordered(t, 1., 0).unwrap()[0][0];
            assert!((q[1] + lo[2] / (hi[2] - lo[2])).abs() < 1e-12);
        }
        let mut p = s.a.poles().to_vec();
        p[1][0] += 0.01;
        let wrong = UvCurve::new(s.a.axis().clone(), p, s.a.weights().to_vec()).unwrap();
        assert!(directed_pair(&a, &b, &wrong, &s.b, 1e-7).is_none());
        let (partial, b) = fixture(1.5);
        assert!(complete(&partial, &b, plane(&partial).unwrap(), 1e-7).is_none());
        let (outside, b) = fixture(5.);
        assert!(complete(&outside, &b, plane(&outside).unwrap(), 1e-7).is_none());
    }
}
