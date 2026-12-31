//! Outward-rounded whole-lift certificate for original single-cell rational
//! Bezier supports. Used only when the existing floating-margin validator
//! refuses; no support restriction, source movement or physical tolerance
//! relaxation. Stored f64 poles/weights/knots are the exact input numbers.
//! Degrees are bounded (support <= 3 per axis, path <= 3), so all binomial
//! coefficients used below are exact integer-representable binary64 values.
use super::PcurveEvidence;
use crate::{nurbs::Surface, trim::UvCurve, Point};

#[derive(Clone, Copy)]
struct I {
    lo: f64,
    hi: f64,
}
impl I {
    const ZERO: Self = Self { lo: 0., hi: 0. };
    const ONE: Self = Self { lo: 1., hi: 1. };
    fn point(x: f64) -> Option<Self> {
        x.is_finite().then_some(Self { lo: x, hi: x })
    }
    fn out(lo: f64, hi: f64) -> Option<Self> {
        let (lo, hi) = (lo.next_down(), hi.next_up());
        (lo.is_finite() && hi.is_finite() && lo <= hi).then_some(Self { lo, hi })
    }
    fn exact(self, x: f64) -> bool {
        self.lo == x && self.hi == x
    }
    fn add(self, b: Self) -> Option<Self> {
        if self.exact(0.) {
            return Some(b);
        }
        if b.exact(0.) {
            return Some(self);
        }
        Self::out(self.lo + b.lo, self.hi + b.hi)
    }
    fn sub(self, b: Self) -> Option<Self> {
        if b.exact(0.) {
            return Some(self);
        }
        if self.lo == self.hi && b.exact(self.lo) {
            return Some(Self::ZERO);
        }
        Self::out(self.lo - b.hi, self.hi - b.lo)
    }
    fn mul(self, b: Self) -> Option<Self> {
        if self.exact(0.) || b.exact(0.) {
            return Some(Self::ZERO);
        }
        if self.exact(1.) {
            return Some(b);
        }
        if b.exact(1.) {
            return Some(self);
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
    fn div_positive(self, b: Self) -> Option<Self> {
        if b.lo <= 0. {
            return None;
        }
        self.mul(Self::out(1. / b.hi, 1. / b.lo)?)
    }
    fn abs(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
    fn width(self) -> f64 {
        (self.hi - self.lo).next_up()
    }
}

type Poly = Vec<I>;
fn choose(n: usize, k: usize) -> Option<I> {
    if n > 36 || k > n {
        return None;
    }
    let k = k.min(n - k);
    let v = (0..k).try_fold(1_u64, |x, i| {
        Some(x.checked_mul((n - i) as u64)? / (i + 1) as u64)
    })?;
    if v > (1_u64 << 53) {
        None
    } else {
        I::point(v as f64)
    }
}
fn weight(m: usize, i: usize, n: usize, j: usize) -> Option<I> {
    choose(m, i)?
        .mul(choose(n, j)?)?
        .div_positive(choose(m + n, i + j)?)
}
fn product(a: &[I], b: &[I]) -> Option<Poly> {
    let (m, n) = (a.len() - 1, b.len() - 1);
    let mut r = vec![I::ZERO; m + n + 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            r[i + j] = r[i + j].add(x.mul(*y)?.mul(weight(m, i, n, j)?)?)?;
        }
    }
    Some(r)
}
fn power(a: &[I], n: usize) -> Option<Poly> {
    let mut r = vec![I::ONE];
    for _ in 0..n {
        r = product(&r, a)?;
    }
    Some(r)
}
fn basis(n: usize, x: &[I], c: &[I]) -> Option<Vec<Poly>> {
    (0..=n)
        .map(|i| {
            let q = choose(n, i)?;
            product(&power(x, i)?, &power(c, n - i)?)?
                .into_iter()
                .map(|v| v.mul(q))
                .collect()
        })
        .collect()
}
fn normalize(x: f64, [lo, hi]: [f64; 2]) -> Option<I> {
    if x < lo || x > hi {
        return None;
    }
    if x == lo {
        return Some(I::ZERO);
    }
    if x == hi {
        return Some(I::ONE);
    }
    let t = I::point(x)?
        .sub(I::point(lo)?)?
        .div_positive(I::point(hi)?.sub(I::point(lo)?)?)?;
    // The exact stored control was independently checked inside its
    // domain; intersect the rounding enclosure with that known range.
    let r = I {
        lo: t.lo.max(0.),
        hi: t.hi.min(1.),
    };
    (r.lo <= r.hi).then_some(r)
}
type H = [I; 4];
fn lift(s: &Surface, c: &UvCurve, origin: Point) -> Option<Vec<H>> {
    let axes = [s.axes().0, s.axes().1];
    let [p, q] = axes.map(|a| a.degree());
    let d = c.axis().degree();
    // Single *original* source cells only, avoiding unproved knot
    // restriction roundoff. Clamped axes with p+1 poles are Bezier.
    if p > 3
        || q > 3
        || d > 3
        || ![axes[0], axes[1], c.axis()]
            .iter()
            .all(|a| a.pole_count() == a.degree() + 1)
    {
        return None;
    }
    let mut coords: [(Poly, Poly); 2] = std::array::from_fn(|_| (vec![], vec![]));
    for (uv, w) in c.poles().iter().zip(c.weights()) {
        let w = I::point(*w)?;
        if w.lo <= 0. {
            return None;
        }
        for k in 0..2 {
            let x = normalize(uv[k], axes[k].domain())?;
            coords[k].0.push(x.mul(w)?);
            coords[k].1.push(I::ONE.sub(x)?.mul(w)?);
        }
    }
    let ub = basis(p, &coords[0].0, &coords[0].1)?;
    let vb = basis(q, &coords[1].0, &coords[1].1)?;
    let mut h = vec![[I::ZERO; 4]; d * (p + q) + 1];
    for (j, v) in vb.iter().enumerate() {
        for (i, u) in ub.iter().enumerate() {
            let index = j * (p + 1) + i;
            let w = I::point(s.weights()[index])?;
            let mut pole = [I::ZERO; 3];
            for k in 0..3 {
                pole[k] = I::point(s.poles()[index][k])?.sub(I::point(origin[k])?)?;
            }
            for (row, c) in h.iter_mut().zip(product(u, v)?) {
                let f = c.mul(w)?;
                for k in 0..3 {
                    row[k] = row[k].add(f.mul(pole[k])?)?;
                }
                row[3] = row[3].add(f)?;
            }
        }
    }
    if h.iter().any(|a| a[3].lo <= 0.) {
        return None;
    }
    Some(h)
}

pub(super) fn bound(
    a: &Surface,
    b: &Surface,
    ca: &UvCurve,
    cb: &UvCurve,
    origin: Point,
    sample: f64,
    tol: f64,
) -> Option<PcurveEvidence> {
    let h = lift(a, ca, origin)?;
    let g = lift(b, cb, origin)?;
    let (m, n) = (h.len() - 1, g.len() - 1);
    let mut den = vec![I::ZERO; m + n + 1];
    let mut num = vec![[I::ZERO; 3]; m + n + 1];
    for (i, x) in h.iter().enumerate() {
        for (j, y) in g.iter().enumerate() {
            let w = weight(m, i, n, j)?;
            den[i + j] = den[i + j].add(w.mul(x[3])?.mul(y[3])?)?;
            for k in 0..3 {
                num[i + j][k] = num[i + j][k].add(w.mul(x[k].mul(y[3])?.sub(y[k].mul(x[3])?)?)?)?;
            }
        }
    }
    let mut hull = 0_f64;
    let mut margin = 0_f64;
    let mut dmin = f64::INFINITY;
    for (xyz, w) in num.into_iter().zip(den) {
        if w.lo <= 0. {
            return None;
        }
        dmin = dmin.min(w.lo);
        let mut l1 = 0.;
        let mut width = 0.;
        for x in xyz {
            let q = x.div_positive(w)?;
            l1 = (l1 + q.abs()).next_up();
            width = (width + q.width()).next_up();
        }
        hull = hull.max(l1);
        margin = margin.max(width);
    }
    // Positive rational Bernstein weights make all true differences convex
    // combinations of Euclidean coefficient ratios. L1 bounds the Euclidean
    // norm without requiring an unproved square-root rounding assumption.
    // Retain the independently evaluated original support station guard.
    let bound = hull.max(sample.next_up()).next_up();
    (bound.is_finite() && margin.is_finite() && sample.is_finite() && bound <= tol).then_some(
        PcurveEvidence {
            lift_gap_bound_mm: bound,
            max_sample_gap_mm: sample,
            denominator_lower_bound: dmin,
            floating_margin_mm: margin,
            stations: 17,
        },
    )
}
