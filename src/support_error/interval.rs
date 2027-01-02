//! Intervals with directed ends. An end is moved only if the operation was
//! not exact, which the error-free residual decides. So exact binary64 input
//! that combines exactly stays a point, and exact zeros stay zero. Overflow
//! widens to an infinite end and never to NaN.
use std::ops::{Add, Mul, Neg, Sub};

/// Below this size a residual may itself underflow.
const TINY: f64 = 1e-290;

#[derive(Clone, Copy, Debug)]
pub(super) struct I {
    pub lo: f64,
    pub hi: f64,
}
pub(super) const ZERO: I = I { lo: 0., hi: 0. };

/// Ends around a rounded value, from the sign of (exact - rounded).
/// `None` if that sign is not known.
fn around(rounded: f64, error: Option<f64>) -> I {
    if !rounded.is_finite() {
        return I {
            lo: f64::NEG_INFINITY,
            hi: f64::INFINITY,
        };
    }
    match error.filter(|e| e.is_finite()) {
        Some(e) => I {
            lo: if e < 0. { rounded.next_down() } else { rounded },
            hi: if e > 0. { rounded.next_up() } else { rounded },
        },
        None => I {
            lo: rounded.next_down(),
            hi: rounded.next_up(),
        },
    }
}
fn sum(a: f64, b: f64) -> I {
    // Knuth's TwoSum. Sums do not underflow.
    let s = a + b;
    let z = s - a;
    around(s, Some((a - (s - z)) + (b - z)))
}
fn product(a: f64, b: f64) -> I {
    if (a == 0. && b.is_finite()) || (b == 0. && a.is_finite()) {
        return ZERO;
    }
    let p = a * b;
    around(p, (p.abs() > TINY).then(|| a.mul_add(b, -p)))
}
/// For b greater than zero.
fn quotient(a: f64, b: f64) -> I {
    if a == 0. && b.is_finite() {
        return ZERO;
    }
    let q = a / b;
    let known = q.abs() > TINY && a.abs() > TINY && b.is_finite();
    around(q, known.then(|| -q.mul_add(b, -a)))
}
/// For x not negative.
fn root(x: f64) -> I {
    if x == 0. {
        return ZERO;
    }
    let r = x.sqrt();
    let i = around(r, (x > TINY).then(|| -r.mul_add(r, -x)));
    I {
        lo: i.lo.max(0.),
        hi: i.hi,
    }
}

impl I {
    pub fn point(x: f64) -> Self {
        around(x, Some(0.))
    }
    fn is(self, x: f64) -> bool {
        self.lo == x && self.hi == x
    }
    fn hull(self, b: Self) -> Self {
        Self {
            lo: self.lo.min(b.lo),
            hi: self.hi.max(b.hi),
        }
    }
    /// For a certainly positive divisor.
    pub fn over(self, b: Self) -> Self {
        let q = |x, y| quotient(x, y);
        q(self.lo, b.lo)
            .hull(q(self.lo, b.hi))
            .hull(q(self.hi, b.lo).hull(q(self.hi, b.hi)))
    }
    /// Least and largest size.
    fn size(self) -> Self {
        let (a, b) = (self.lo.abs(), self.hi.abs());
        Self {
            lo: if self.lo <= 0. && self.hi >= 0. {
                0.
            } else {
                a.min(b)
            },
            hi: a.max(b),
        }
    }
}
impl Add for I {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self {
            lo: sum(self.lo, b.lo).lo,
            hi: sum(self.hi, b.hi).hi,
        }
    }
}
impl Neg for I {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            lo: -self.hi,
            hi: -self.lo,
        }
    }
}
impl Sub for I {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        self + -b
    }
}
impl Mul for I {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        if self.is(1.) {
            return b;
        }
        if b.is(1.) {
            return self;
        }
        // Weights are positive, so two corners decide most products.
        if b.lo > 0. {
            return Self {
                lo: product(self.lo, if self.lo < 0. { b.hi } else { b.lo }).lo,
                hi: product(self.hi, if self.hi > 0. { b.hi } else { b.lo }).hi,
            };
        }
        if self.lo > 0. {
            return b * self;
        }
        product(self.lo, b.lo)
            .hull(product(self.lo, b.hi))
            .hull(product(self.hi, b.lo).hull(product(self.hi, b.hi)))
    }
}

/// Length of a vector. Where squares leave the range of binary64, the largest
/// component and the sum of all still bound it.
pub(super) fn length(v: [I; 3]) -> I {
    let v = v.map(I::size);
    let squares = v.map(|x| I {
        lo: product(x.lo, x.lo).lo.max(0.),
        hi: product(x.hi, x.hi).hi,
    });
    let s = squares[0] + squares[1] + squares[2];
    let largest = v.iter().fold(0_f64, |m, x| m.max(x.lo));
    let all = v[0] + v[1] + v[2];
    let low = if s.lo.is_finite() { root(s.lo).lo } else { 0. };
    let high = if s.hi.is_finite() {
        root(s.hi).hi
    } else {
        f64::INFINITY
    };
    I {
        lo: low.max(largest),
        hi: high.min(all.hi),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Large integers are binary64 numbers, so i128 decides exactly.
    #[test]
    fn ends_enclose_the_exact_value_and_are_neighbors() {
        let mut state = 0x3c6e_f372_fe94_f82b_u64;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            ((state >> 11) | 1 << 52) as i128
        };
        let tight = |i: I| i.hi <= i.lo.next_up();
        let mut inexact = [0; 4];
        for round in 0..20_000 {
            let (x, y) = (next(), next());
            let sign = if round % 2 == 0 { 1 } else { -1 };
            let (a, b) = ((sign * x) as f64, y as f64);

            let i = product(a, b);
            assert!(tight(i) && i.lo as i128 <= sign * x * y && sign * x * y <= i.hi as i128);
            inexact[0] += i32::from(i.lo < i.hi);

            let far = y << (round % 50);
            let i = sum(a, far as f64);
            let exact = sign * x + far;
            assert!(tight(i) && i.lo as i128 <= exact && exact <= i.hi as i128);
            inexact[1] += i32::from(i.lo < i.hi);

            let wide = sign * (x << 60);
            let i = quotient(wide as f64, b);
            assert!(tight(i) && i.lo as i128 * y <= wide && wide <= i.hi as i128 * y);
            inexact[2] += i32::from(i.lo < i.hi);

            let square = x << 54;
            let i = root(square as f64);
            assert!(tight(i) && (i.lo as i128).pow(2) <= square);
            assert!(square <= (i.hi as i128).pow(2));
            inexact[3] += i32::from(i.lo < i.hi);
        }
        assert!(inexact.iter().all(|n| *n > 5_000), "{inexact:?}");
    }

    #[test]
    fn exact_operations_stay_points_and_products_match_all_corners() {
        for i in [
            sum(0.75, -0.5),
            product(0.75, -3.),
            quotient(-6., 8.),
            root(2.25),
            length([I::point(2.), I::point(-3.), I::point(6.)]),
        ] {
            assert_eq!(i.lo, i.hi);
        }
        let ends = [-3., -0.7, 0., 0.1, 5.];
        let intervals = || {
            (0..5).flat_map(|a| {
                (a..5).map(move |b| I {
                    lo: ends[a],
                    hi: ends[b],
                })
            })
        };
        for x in intervals() {
            for y in intervals() {
                let all = [
                    product(x.lo, y.lo),
                    product(x.lo, y.hi),
                    product(x.hi, y.lo),
                    product(x.hi, y.hi),
                ];
                let z = x * y;
                assert_eq!(z.lo, all.iter().map(|i| i.lo).fold(f64::INFINITY, f64::min));
                assert_eq!(
                    z.hi,
                    all.iter().map(|i| i.hi).fold(f64::NEG_INFINITY, f64::max)
                );
            }
        }
    }

    #[test]
    fn values_out_of_range_are_never_points() {
        let tiny = f64::from_bits(1);
        for i in [
            product(1e-200, 1e-200),
            product(-1e-200, 1e-200),
            quotient(tiny, 3.),
            product(1e200, 1e200),
            sum(f64::MAX, f64::MAX),
            sum(f64::INFINITY, f64::NEG_INFINITY),
            quotient(1e300, 1e-300),
            I::point(f64::NAN),
        ] {
            assert!(i.lo < i.hi);
        }
        let all = length([I::point(1e200), I::point(-1e200), ZERO]);
        assert!(all.lo == 1e200 && all.hi >= 2e200 && all.hi.is_finite());
        let small = length([I::point(1e-200); 3]);
        assert!(small.lo == 1e-200 && small.hi >= 1.7e-200 && small.hi < 1e-150);
    }
}
