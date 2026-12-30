//! Outward true-mm paired-lift bound for the restricted axis section
//! profile. No large absolute-coordinate floating margin or new tolerance:
//! actual native plane and extrusion UV controls are lifted by exact
//! structural formulas, with every arithmetic operation rounded outward.
use super::{extrusion, plane};
use crate::{distance, intersection::PcurveEvidence, nurbs::Surface, trim::UvCurve};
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
        if b.lo <= 0. && b.hi >= 0. {
            return None;
        }
        self.mul(Self::out(1. / b.hi, 1. / b.lo)?)
    }
    fn abs(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
}
type H = [I; 4];
fn normalize(x: f64, [lo, hi]: [f64; 2]) -> Option<I> {
    if x == lo {
        return I::point(0.);
    }
    if x == hi {
        return I::point(1.);
    }
    I::point(x)?
        .sub(I::point(lo)?)?
        .div(I::point(hi)?.sub(I::point(lo)?)?)
}
fn affine(t: I, a: f64, b: f64) -> Option<I> {
    I::point(a)?.add(t.mul(I::point(b)?.sub(I::point(a)?)?)?)
}
fn lerp(a: H, b: H, t: I) -> Option<H> {
    let mut p = a;
    let r = I::point(1.)?.sub(t)?;
    for i in 0..4 {
        p[i] = a[i].mul(r)?.add(b[i].mul(t)?)?;
    }
    Some(p)
}
fn split(p: [H; 3], t: I) -> Option<([H; 3], [H; 3])> {
    let a = lerp(p[0], p[1], t)?;
    let b = lerp(p[1], p[2], t)?;
    let c = lerp(a, b, t)?;
    Some(([p[0], a, c], [c, b, p[2]]))
}
fn lift(s: &Surface, c: &UvCurve) -> Option<Vec<H>> {
    if let Some(p) = plane(s) {
        let mut h = vec![];
        for (q, &w) in c.poles().iter().zip(c.weights()) {
            let wi = I::point(w)?;
            let mut x = [wi; 4];
            x[p.const_axis] = I::point(p.constant)?.mul(wi)?;
            for i in 0..2 {
                x[p.world[i]] = affine(normalize(q[i], p.uv[i])?, p.start[i], p.end[i])?.mul(wi)?;
            }
            h.push(x);
        }
        return Some(h);
    }
    let k = extrusion(s)?;
    if c.poles().len() != 2 || c.weights() != [1.; 2] {
        return None;
    }
    let (a, b) = (c.poles()[0], c.poles()[1]);
    let p = s.poles();
    let (ud, vd) = (s.axes().0.domain(), s.axes().1.domain());
    let mut h = [[I::point(0.)?; 4]; 3];
    for i in 0..3 {
        let w = I::point(s.weights()[i])?;
        for j in 0..3 {
            h[i][j] = I::point(p[i][j])?.mul(w)?;
        }
        h[i][3] = w;
    }
    if a[1] == b[1] && a[0] != b[0] {
        let z = affine(normalize(a[1], vd)?, p[0][k], p[3][k])?;
        for x in &mut h {
            x[k] = z.mul(x[3])?;
        }
        let lo = a[0].min(b[0]);
        let hi = a[0].max(b[0]);
        let t0 = normalize(lo, ud)?;
        let t1 = normalize(hi, ud)?;
        if lo > ud[0] {
            h = split(h, t0)?.1;
        }
        if hi < ud[1] {
            let q = t1.sub(t0)?.div(I::point(1.)?.sub(t0)?)?;
            h = split(h, q)?.0;
        }
        if a[0] > b[0] {
            h.reverse();
        }
        return Some(h.to_vec());
    }
    if a[0] == b[0] && a[1] != b[1] {
        let t = normalize(a[0], ud)?;
        let mut x = split(h, t)?.0[2];
        let mut y = x;
        x[k] = affine(normalize(a[1], vd)?, p[0][k], p[3][k])?.mul(x[3])?;
        y[k] = affine(normalize(b[1], vd)?, p[0][k], p[3][k])?.mul(y[3])?;
        return Some(vec![x, y]);
    }
    None
}
fn choose(n: usize, k: usize) -> f64 {
    // Degree at most 3 here; these coefficients are small integers.
    (0..k).fold(1_u64, |x, i| x * (n - i) as u64 / (i + 1) as u64) as f64
}
pub(super) fn bound(
    a: &Surface,
    b: &Surface,
    ca: &UvCurve,
    cb: &UvCurve,
    tol: f64,
) -> Option<PcurveEvidence> {
    let h = lift(a, ca)?;
    let g = lift(b, cb)?;
    let (m, n) = (h.len() - 1, g.len() - 1);
    let zero = I::point(0.)?;
    let mut den = vec![zero; m + n + 1];
    let mut num = vec![[zero; 3]; m + n + 1];
    for (i, x) in h.iter().enumerate() {
        for (j, y) in g.iter().enumerate() {
            let c = I::point(choose(m, i))?
                .mul(I::point(choose(n, j))?)?
                .div(I::point(choose(m + n, i + j))?)?;
            den[i + j] = den[i + j].add(c.mul(x[3])?.mul(y[3])?)?;
            for k in 0..3 {
                num[i + j][k] = num[i + j][k].add(c.mul(x[k].mul(y[3])?.sub(y[k].mul(x[3])?)?)?)?;
            }
        }
    }
    let mut hull = 0.0_f64;
    let mut dmin = f64::INFINITY;
    for (p, w) in num.into_iter().zip(den) {
        if w.lo <= 0. {
            return None;
        }
        dmin = dmin.min(w.lo);
        // L1 upper-bound on Euclidean norm; no unbounded sqrt error.
        let mut sum = 0.;
        for x in p {
            sum = (sum + x.div(w)?.abs()).next_up();
        }
        hull = hull.max(sum);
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
        let p = uv(ca)?;
        let q = uv(cb)?;
        sample = sample.max(distance(
            a.jet_ordered(p[0], p[1], 0).ok()?[0][0],
            b.jet_ordered(q[0], q[1], 0).ok()?[0][0],
        ));
    }
    let bound = hull.max(sample.next_up()).next_up();
    (bound.is_finite() && bound <= tol).then_some(PcurveEvidence {
        lift_gap_bound_mm: bound,
        max_sample_gap_mm: sample,
        denominator_lower_bound: dmin,
        floating_margin_mm: hull,
        stations: 17,
    })
}
