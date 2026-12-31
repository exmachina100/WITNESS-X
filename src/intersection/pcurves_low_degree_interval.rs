//! Outward interval homogeneous Bernstein composition for bounded
//! single-cell low-degree rational fillet seams. This is independent of
//! the legacy floating-margin computation and does not change its API or
//! admission profile. Every operation encloses the exact real arithmetic
//! on the original binary64 controls and fixed normalized parameter.
use super::{validate_paired_pcurves, PcurveError, PcurveEvidence};
use crate::{
    distance,
    nurbs::{Axis, Surface},
    trim::UvCurve,
    Point,
};

#[derive(Clone, Copy, Debug)]
struct I {
    lo: f64,
    hi: f64,
}
impl I {
    fn exact(x: f64) -> Option<Self> {
        x.is_finite().then_some(Self { lo: x, hi: x })
    }
    fn outward(lo: f64, hi: f64) -> Option<Self> {
        let (lo, hi) = (lo.next_down(), hi.next_up());
        (lo.is_finite() && hi.is_finite() && lo <= hi).then_some(Self { lo, hi })
    }
    fn add(self, b: Self) -> Option<Self> {
        Self::outward(self.lo + b.lo, self.hi + b.hi)
    }
    fn sub(self, b: Self) -> Option<Self> {
        Self::outward(self.lo - b.hi, self.hi - b.lo)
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
        Self::outward(
            p.into_iter().fold(f64::INFINITY, f64::min),
            p.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }
    fn div(self, b: Self) -> Option<Self> {
        if b.lo <= 0. && b.hi >= 0. {
            return None;
        }
        self.mul(Self::outward(1. / b.hi, 1. / b.lo)?)
    }
    fn abs_upper(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
    /// Exact underlying quantities are known nonnegative from positive
    /// weights and a coordinate proven in [0,1].
    fn nonnegative(self) -> Option<Self> {
        (self.hi >= 0.).then_some(Self {
            lo: self.lo.max(0.),
            hi: self.hi,
        })
    }
}

type Poly = Vec<I>;
type H = [I; 4];

fn choose(n: usize, k: usize) -> Option<I> {
    if k > n || n > 24 {
        return None;
    }
    let mut x = 1_u64;
    for j in 0..k {
        x = x.checked_mul((n - j) as u64)? / (j + 1) as u64;
    }
    // Degree≤24 implies every binomial coefficient is exactly in binary64.
    I::exact(x as f64)
}
fn product(a: &[I], b: &[I]) -> Option<Poly> {
    let m = a.len().checked_sub(1)?;
    let n = b.len().checked_sub(1)?;
    if m + n > 24 {
        return None;
    }
    let mut r = vec![I::exact(0.)?; m + n + 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            let c = choose(m, i)?
                .mul(choose(n, j)?)?
                .div(choose(m + n, i + j)?)?;
            r[i + j] = r[i + j].add(x.mul(*y)?.mul(c)?)?;
        }
    }
    Some(r)
}
fn pow(a: &[I], n: usize) -> Option<Poly> {
    (0..n).try_fold(vec![I::exact(1.)?], |r, _| product(&r, a))
}
fn basis(n: usize, a: &[I], b: &[I]) -> Option<Vec<Poly>> {
    (0..=n)
        .map(|i| {
            let c = choose(n, i)?;
            product(&pow(a, i)?, &pow(b, n - i)?)?
                .into_iter()
                .map(|x| x.mul(c))
                .collect()
        })
        .collect()
}
fn bezier(axis: &Axis) -> bool {
    let p = axis.degree();
    let [lo, hi] = axis.domain();
    axis.pole_count() == p + 1
        && lo < hi
        && axis.knots().len() == 2 * (p + 1)
        && axis.knots()[..=p].iter().all(|&x| x == lo)
        && axis.knots()[p + 1..].iter().all(|&x| x == hi)
}
fn normalized(x: f64, [lo, hi]: [f64; 2]) -> Option<I> {
    if !x.is_finite() || x < lo || x > hi {
        return None;
    }
    if x == lo {
        return I::exact(0.);
    }
    if x == hi {
        return I::exact(1.);
    }
    let y = I::exact(x)?
        .sub(I::exact(lo)?)?
        .div(I::exact(hi)?.sub(I::exact(lo)?)?)?;
    // Mathematical coordinate is in [0,1]; intersect with it.
    let lo = y.lo.max(0.);
    let hi = y.hi.min(1.);
    (lo <= hi).then_some(I { lo, hi })
}
fn coordinates(c: &UvCurve, k: usize, domain: [f64; 2]) -> Option<(Poly, Poly)> {
    let mut a = vec![];
    let mut b = vec![];
    for (p, &w) in c.poles().iter().zip(c.weights()) {
        if w <= 0. {
            return None;
        }
        let x = normalized(p[k], domain)?;
        let weight = I::exact(w)?;
        a.push(x.mul(weight)?.nonnegative()?);
        b.push(I::exact(1.)?.sub(x)?.mul(weight)?.nonnegative()?);
    }
    Some((a, b))
}
/// Exact real homogeneous lift with all binary64 arithmetic enclosed.
fn lift(s: &Surface, c: &UvCurve, origin: Point) -> Option<Vec<H>> {
    let (u, v) = s.axes();
    let (p, q) = (u.degree(), v.degree());
    if p > 2
        || q > 2
        || !(1..=3).contains(&c.axis().degree())
        || !bezier(u)
        || !bezier(v)
        || !bezier(c.axis())
        || s.poles().len() != (p + 1) * (q + 1)
        || c.poles().len() != c.axis().degree() + 1
    {
        return None;
    }
    let (a, ac) = coordinates(c, 0, u.domain())?;
    let (b, bc) = coordinates(c, 1, v.domain())?;
    let ub = basis(p, &a, &ac)?;
    let vb = basis(q, &b, &bc)?;
    let mut h = vec![[I::exact(0.)?; 4]; c.axis().degree() * (p + q) + 1];
    for (j, b) in vb.iter().enumerate() {
        for (i, a) in ub.iter().enumerate() {
            let index = j * (p + 1) + i;
            let w = I::exact(s.weights()[index])?;
            if w.lo <= 0. {
                return None;
            }
            let pole = s.poles()[index];
            let local = [
                I::exact(pole[0])?.sub(I::exact(origin[0])?)?,
                I::exact(pole[1])?.sub(I::exact(origin[1])?)?,
                I::exact(pole[2])?.sub(I::exact(origin[2])?)?,
            ];
            for (h, c) in h.iter_mut().zip(product(a, b)?) {
                let factor = c.nonnegative()?.mul(w)?.nonnegative()?;
                for k in 0..3 {
                    h[k] = h[k].add(factor.mul(local[k])?)?;
                }
                h[3] = h[3].add(factor)?;
            }
        }
    }
    if h.iter().any(|h| h[3].lo <= 0.) {
        return None;
    }
    Some(h)
}
fn component(h: &[H], k: usize) -> Poly {
    h.iter().map(|p| p[k]).collect()
}

fn interval_evidence(
    a: &Surface,
    b: &Surface,
    ca: &UvCurve,
    cb: &UvCurve,
    tol: f64,
) -> Option<PcurveEvidence> {
    if !tol.is_finite() || tol <= 0. || tol > 0.01 {
        return None;
    }
    // Exact stored common origin; subtractions are rounded outwards.
    let origin = *a.poles().first()?;
    let h = lift(a, ca, origin)?;
    let g = lift(b, cb, origin)?;
    let ha = component(&h, 3);
    let gb = component(&g, 3);
    let den = product(&ha, &gb)?;
    if den.iter().any(|d| d.lo <= 0.) {
        return None;
    }
    let dmin = den.iter().map(|d| d.lo).fold(f64::INFINITY, f64::min);
    let mut nums = vec![];
    for k in 0..3 {
        let u = product(&component(&h, k), &gb)?;
        let v = product(&component(&g, k), &ha)?;
        nums.push(
            u.into_iter()
                .zip(v)
                .map(|(u, v)| u.sub(v))
                .collect::<Option<Poly>>()?,
        )
    }
    let mut hull = 0_f64;
    for (i, &w) in den.iter().enumerate() {
        // L1 norm is a conservative upper bound of the Euclidean norm,
        // avoiding assumptions about correctly rounded hypot.
        let mut sum = I::exact(0.)?;
        for n in &nums {
            sum = sum.add(I::exact(n[i].div(w)?.abs_upper())?)?;
        }
        hull = hull.max(sum.hi);
    }
    let mut sample = 0_f64;
    for i in 0..=16 {
        let f = i as f64 / 16.;
        let eval = |s: &Surface, c: &UvCurve| {
            let [lo, hi] = c.axis().domain();
            let t = if i == 16 { hi } else { lo + (hi - lo) * f };
            let p = c.jet(t).ok()?[0];
            Some(s.jet_ordered(p[0], p[1], 0).ok()?[0][0])
        };
        let gap = distance(eval(a, ca)?, eval(b, cb)?);
        if !gap.is_finite() {
            return None;
        }
        sample = sample.max(gap);
    }
    let bound = hull.max(sample.next_up()).next_up();
    (bound.is_finite() && bound <= tol).then_some(PcurveEvidence {
        lift_gap_bound_mm: bound,
        max_sample_gap_mm: sample,
        denominator_lower_bound: dmin,
        // The interval hull already includes every arithmetic enclosure.
        // Match the existing axis-section interval evidence convention.
        floating_margin_mm: hull,
        stations: 17,
    })
}

/// Whole-span outward interval evidence for the bounded exact rational
/// STEP iso-edge exchange path. The caller has already admitted the exact
/// single-cell quadratic/biquadratic profile; every operation still checks
/// the original supports, UV paths and positive denominator.
pub(crate) fn certify_low_degree_interval_pair(
    a: &Surface,
    b: &Surface,
    ca: &UvCurve,
    cb: &UvCurve,
    tol: f64,
) -> Option<PcurveEvidence> {
    interval_evidence(a, b, ca, cb, tol)
}

/// Only an old conservative tolerance refusal with a passing observed
/// original station gap can use this independently outward-bounded
/// fallback. No general support, topology or tolerance change.
pub(crate) fn validate_low_degree_interval_seam(
    a: &Surface,
    b: &Surface,
    ca: &UvCurve,
    cb: &UvCurve,
    tol: f64,
) -> Result<PcurveEvidence, PcurveError> {
    match validate_paired_pcurves(a, b, ca, cb, tol) {
        Err(
            error @ PcurveError::Tolerance {
                max_sample_gap_mm, ..
            },
        ) if max_sample_gap_mm <= tol => interval_evidence(a, b, ca, cb, tol).ok_or(error),
        other => other,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn axis() -> Axis {
        Axis::new(1, vec![0., 0., 1., 1.]).unwrap()
    }
    fn plane(shift: f64) -> Surface {
        Surface::new(
            axis(),
            axis(),
            vec![
                [100., 20., shift],
                [500., 20., shift],
                [100., 320., shift],
                [500., 320., shift],
            ],
            vec![1.; 4],
        )
        .unwrap()
    }
    fn curve() -> UvCurve {
        UvCurve::new(axis(), vec![[0., 0.], [1., 1.]], vec![1.; 2]).unwrap()
    }
    #[test]
    fn interval_proof_refuses_distinct_world_geometry_and_retains_exact_match() {
        let a = plane(0.);
        let same = plane(0.);
        let gap = plane(1.1e-7);
        let c = curve();
        let exact = interval_evidence(&a, &same, &c, &c, 1e-7).unwrap();
        assert!(exact.lift_gap_bound_mm < 1e-7);
        assert!(interval_evidence(&a, &gap, &c, &c, 1e-7).is_none());
        assert!(validate_low_degree_interval_seam(&a, &gap, &c, &c, 1e-7).is_err());

        // Narrow positive-denominator rational hump between ordinary
        // stations: the 17 station values pass, but real geometry does not.
        // The interval fallback must not merely trust those samples.
        let narrow = |height| {
            Surface::new(
                Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
                axis(),
                vec![
                    [0., 0., 0.],
                    [0.5, 0., height],
                    [1., 0., 0.],
                    [0., 1., 0.],
                    [0.5, 1., height],
                    [1., 1., 0.],
                ],
                vec![1e-6, 1e-3, 1., 1e-6, 1e-3, 1.],
            )
            .unwrap()
        };
        let p = narrow(0.);
        let q = narrow(5e-7);
        let gap_at = |t| {
            distance(
                p.jet_ordered(t, t, 0).unwrap()[0][0],
                q.jet_ordered(t, t, 0).unwrap()[0][0],
            )
        };
        assert!((0..=16).all(|i| gap_at(i as f64 / 16.) < 1e-7));
        assert!(gap_at(0.001) > 2e-7);
        assert!(interval_evidence(&p, &q, &c, &c, 1e-7).is_none());
        assert!(validate_low_degree_interval_seam(&p, &q, &c, &c, 1e-7).is_err());
    }
}
