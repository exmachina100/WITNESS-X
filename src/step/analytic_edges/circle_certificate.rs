//! Outward whole-span bounds on the stored positive rational quadratic
//! circle representation. Only fixed degree two, at most four spans.
use super::{Placement, ENDPOINT_MM};
use crate::{nurbs::IsoCurve, Error};

#[derive(Clone, Copy)]
struct I {
    lo: f64,
    hi: f64,
}
impl I {
    fn p(x: f64) -> Self {
        Self { lo: x, hi: x }
    }
    fn out(lo: f64, hi: f64) -> Self {
        if lo.is_finite() && hi.is_finite() && lo <= hi {
            Self { lo, hi }
        } else {
            Self {
                lo: f64::NAN,
                hi: f64::NAN,
            }
        }
    }
    fn valid(self) -> bool {
        self.lo.is_finite() && self.hi.is_finite() && self.lo <= self.hi
    }
    fn add(self, b: Self) -> Self {
        Self::out((self.lo + b.lo).next_down(), (self.hi + b.hi).next_up())
    }
    fn sub(self, b: Self) -> Self {
        Self::out((self.lo - b.hi).next_down(), (self.hi - b.lo).next_up())
    }
    fn mul(self, b: Self) -> Self {
        if !(self.valid() && b.valid()) {
            return Self::p(f64::NAN);
        }
        let ps = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        if ps.iter().any(|x| !x.is_finite()) {
            return Self::p(f64::NAN);
        }
        Self::out(
            ps.iter().copied().fold(f64::INFINITY, f64::min).next_down(),
            ps.iter()
                .copied()
                .fold(f64::NEG_INFINITY, f64::max)
                .next_up(),
        )
    }
    fn div_positive(self, b: Self) -> Self {
        if !b.valid() || b.lo <= 0. {
            return Self::p(f64::NAN);
        }
        self.mul(Self::out((1. / b.hi).next_down(), (1. / b.lo).next_up()))
    }
    fn abs(self) -> f64 {
        if self.valid() {
            self.lo.abs().max(self.hi.abs())
        } else {
            f64::INFINITY
        }
    }
}
type V = [I; 3];
fn dot(a: V, b: V) -> I {
    (0..3).fold(I::p(0.), |s, k| s.add(a[k].mul(b[k])))
}
fn cross(a: V, b: V) -> V {
    std::array::from_fn(|k| {
        a[(k + 1) % 3]
            .mul(b[(k + 2) % 3])
            .sub(a[(k + 2) % 3].mul(b[(k + 1) % 3]))
    })
}
/// Bound Euclidean distance from the actual stored rational control data
/// to the source circle. In each span H = sum(w_i(P_i-C) B_i^2), W =
/// sum(w_i B_i^2). The quartic Bernstein coefficients of H.H-r²W²
/// bound the radial squared error, and the quadratic plane coefficients
/// bound height. Positive W is bounded below by the smallest weight.
/// Radius error <= |radial squared error|/r, and circle distance is
/// bounded by this error plus twice the plane height. Strict signs of
/// all three pairwise angular cross coefficients guarantee monotone
/// orientation in every nondegenerate span, rather than just at samples.
pub(super) fn certify(q: &IsoCurve, p: &Placement, r: f64, positive: bool) -> Result<(), Error> {
    const C2: [f64; 3] = [1., 2., 1.];
    const C4: [f64; 5] = [1., 4., 6., 4., 1.];
    let world = q
        .poles()
        .iter()
        .flatten()
        .map(|x| x.abs())
        .fold(r, f64::max);
    // A separate conservative evaluation-conditioning limit prevents
    // near-exact stored geometry at enormous world offsets from returning
    // a poorly resolved ordinary floating-point Cartesian evaluation.
    if !world.is_finite() || (world * 64. * f64::EPSILON).next_up() > ENDPOINT_MM {
        return Err(Error::ConstraintViolation);
    }
    let n = p.z.map(I::p);
    let nz = p.z.iter().map(|x| x.abs()).fold(0., f64::max);
    if !nz.is_finite() || nz <= 0. {
        return Err(Error::Singular);
    }
    let rr = I::p(r).mul(I::p(r));
    for k in (0..q.poles().len() - 2).step_by(2) {
        let w: [I; 3] = std::array::from_fn(|i| I::p(q.weights()[k + i]));
        let h: [V; 3] = std::array::from_fn(|i| {
            std::array::from_fn(|j| I::p(q.poles()[k + i][j]).sub(I::p(p.origin[j])).mul(w[i]))
        });
        let min = q.weights()[k..k + 3]
            .iter()
            .copied()
            .fold(f64::INFINITY, f64::min);
        let plane = h.iter().map(|v| dot(*v, n).abs()).fold(0., f64::max);
        let mut radial = 0_f64;
        for (m, div) in C4.into_iter().enumerate() {
            let mut v = I::p(0.);
            for i in 0..3 {
                if m < i || m - i > 2 {
                    continue;
                }
                let j = m - i;
                let product = dot(h[i], h[j]).sub(rr.mul(w[i]).mul(w[j]));
                v = v.add(product.mul(I::p(C2[i] * C2[j])).div_positive(I::p(div)));
            }
            radial = radial.max(v.abs());
        }
        for (i, j) in [(0, 1), (0, 2), (1, 2)] {
            let sign = dot(cross(h[i], h[j]), n);
            if !sign.valid()
                || if positive {
                    sign.lo <= 0.
                } else {
                    sign.hi >= 0.
                }
            {
                return Err(Error::ConstraintViolation);
            }
        }
        let radial = I::p(radial).div_positive(I::p(min).mul(I::p(min)).mul(I::p(r)));
        let plane = I::p(plane).div_positive(I::p(min).mul(I::p(nz)));
        let bound = radial.add(plane.mul(I::p(2.))).hi;
        if !bound.is_finite() || bound > ENDPOINT_MM {
            return Err(Error::ConstraintViolation);
        }
    }
    Ok(())
}
