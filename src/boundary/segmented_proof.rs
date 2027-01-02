//! Whole-segment continuity enclosure of a surface edge against ORIGINAL
//! trim arcs on their ORIGINAL support.
//!
//! The reconstructed parent, the auxiliary strip, solver residuals and
//! sampling stations play no part here. With e(t,r) = E(t,r) - T(t,r), E
//! the surface near its edge and T a local regular chart of the original
//! support along the original arc, e and its derivatives are formed as
//! homogeneous Bernstein polynomials. Cancellation therefore happens in
//! the coefficients, before any range bound. For a smooth quantity Q
//! (unit normal, world shape operator) the mean value theorem gives
//!   Q(E) - Q(T) in  hull DQ(T + [0,1] e) * e
//! which is evaluated by interval forward differentiation on adaptive
//! subintervals. T = F(t + shear(t) r, s(r)) is a reparameterization of the
//! support, so Q(T) is Q of the original support itself. A wrong chart can
//! only enlarge e and cause a refusal; it cannot make a bound too small.
//!
//! Every operation is rounded outward. Overflow and invalid operations
//! widen to the whole line, which no gate accepts.
use super::{SegmentParameterMap, SegmentedTrimMatch, TrimSideSegment};
use crate::boundary::TrimCorrespondence;
use crate::{
    network::Edge,
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, UvCurve},
    Point,
};
use std::ops::{Add, Mul, Neg, Sub};

pub(super) const POSITION_MM: f64 = 1e-8;
const ANGLE_DEG: f64 = 0.1;
const SHAPE: f64 = 1e-7;
const MAX_NODES: usize = 4096;
const MAX_DEPTH: usize = 48;
/// Largest Bernstein degree formed anywhere in the proof.
const MAX_DEGREE: usize = 52;

#[derive(Clone, Copy, Debug)]
pub(crate) struct I {
    pub(crate) lo: f64,
    pub(crate) hi: f64,
}
const WHOLE: I = I {
    lo: f64::NEG_INFINITY,
    hi: f64::INFINITY,
};
pub(crate) const ZERO: I = I { lo: 0., hi: 0. };
const ONE: I = I { lo: 1., hi: 1. };
impl I {
    pub(crate) fn point(x: f64) -> Self {
        if x.is_finite() {
            Self { lo: x, hi: x }
        } else {
            WHOLE
        }
    }
    fn out(lo: f64, hi: f64) -> Self {
        let (lo, hi) = (lo.next_down(), hi.next_up());
        if lo.is_finite() && hi.is_finite() && lo <= hi {
            Self { lo, hi }
        } else {
            WHOLE
        }
    }
    fn is_zero(self) -> bool {
        self.lo == 0. && self.hi == 0.
    }
    pub(crate) fn div(self, b: Self) -> Self {
        if b.lo <= 0. && b.hi >= 0. {
            return WHOLE;
        }
        if self.is_zero() {
            return ZERO;
        }
        let p = [
            self.lo / b.lo,
            self.lo / b.hi,
            self.hi / b.lo,
            self.hi / b.hi,
        ];
        range(p)
    }
    pub(crate) fn sqr(self) -> Self {
        let (a, b) = (self.lo.abs(), self.hi.abs());
        let low = if self.lo <= 0. && self.hi >= 0. {
            0.
        } else {
            a.min(b)
        };
        let high = a.max(b);
        let r = Self::out(low * low, high * high);
        Self {
            lo: r.lo.max(0.),
            hi: r.hi,
        }
    }
    /// For quantities known to be nonnegative: only outward rounding can
    /// have produced a negative lower end, so clamping it stays valid.
    pub(crate) fn sqrt(self) -> Self {
        if self.hi < 0. || self.hi == f64::INFINITY {
            return WHOLE;
        }
        let r = Self::out(self.lo.max(0.).sqrt(), self.hi.sqrt());
        Self {
            lo: r.lo.max(0.),
            hi: r.hi,
        }
    }
    fn magnitude(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
    fn hull(self, b: Self) -> Self {
        Self {
            lo: self.lo.min(b.lo),
            hi: self.hi.max(b.hi),
        }
    }
}
fn range(p: [f64; 4]) -> I {
    if p.iter().any(|x| !x.is_finite()) {
        return WHOLE;
    }
    I::out(
        p.into_iter().fold(f64::INFINITY, f64::min),
        p.into_iter().fold(f64::NEG_INFINITY, f64::max),
    )
}
impl Add for I {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        if self.is_zero() {
            b
        } else if b.is_zero() {
            self
        } else {
            Self::out(self.lo + b.lo, self.hi + b.hi)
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
        if (self.is_zero() && b.hi.is_finite() && b.lo.is_finite())
            || (b.is_zero() && self.hi.is_finite() && self.lo.is_finite())
        {
            return ZERO;
        }
        range([
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ])
    }
}
/// (x - a) / (b - a), exact at both ends.
fn ratio(x: f64, a: f64, b: f64) -> I {
    if x == a {
        ZERO
    } else if x == b {
        ONE
    } else {
        (I::point(x) - I::point(a)).div(I::point(b) - I::point(a))
    }
}
// Tighten exact binary64 differences and products when their residual can
// be represented. This is not a tolerance: uncertainty is enclosed using
// adjacent floats. In particular, global native offsets never enter an
// affine side-fraction calculation as a rounded absolute break.
fn exact_diff(a: f64, b: f64) -> I {
    let s = a - b;
    if !s.is_finite() {
        return WHOLE;
    }
    // Knuth TwoSum(a, -b), including cancellation.
    let z = s - a;
    let e = (a - (s - z)) + (-b - z);
    if !e.is_finite() {
        return I::out(s, s);
    }
    if e > 0. {
        I {
            lo: s,
            hi: s.next_up(),
        }
    } else if e < 0. {
        I {
            lo: s.next_down(),
            hi: s,
        }
    } else {
        I::point(s)
    }
}
fn exact_product(a: f64, b: f64) -> I {
    let p = a * b;
    if !p.is_finite() {
        return WHOLE;
    }
    if a == 0. || b == 0. {
        return ZERO;
    }
    let e = a.mul_add(b, -p);
    // An exact residual cannot underflow if every possible nonzero bit of
    // the product is at or above the smallest binary64 subnormal.
    let unit_exponent = |x: f64| {
        let bits = ((x.to_bits() >> 52) & 0x7ff) as i32;
        if bits == 0 {
            -1074
        } else {
            bits - 1023 - 52
        }
    };
    if e > 0. {
        I {
            lo: p,
            hi: p.next_up(),
        }
    } else if e < 0. {
        I {
            lo: p.next_down(),
            hi: p,
        }
    } else if unit_exponent(a) + unit_exponent(b) >= -1074 {
        I::point(p)
    } else {
        I::out(p, p)
    }
}
fn tight_ratio(x: f64, a: f64, b: f64) -> I {
    if x == a {
        return ZERO;
    }
    if x == b {
        return ONE;
    }
    let n = exact_diff(x, a);
    let d = exact_diff(b, a);
    if n.lo == n.hi && d.lo == d.hi && d.lo != 0. {
        let f = n.lo / d.lo;
        if f.is_finite() {
            let p = exact_product(f, d.lo);
            if p.lo == n.lo && p.hi == n.lo {
                return I::point(f);
            }
        }
    }
    n.div(d)
}

/// An endpoint of a candidate knot-span intersection in the original
/// normalized side fraction, not in the rounded native-break parameter.
/// When a native knot is known to be the endpoint, retain it verbatim.
#[derive(Clone, Copy)]
struct EdgeEndpoint {
    fraction: I,
    knot: Option<f64>,
}
impl EdgeEndpoint {
    fn intersection(knot: f64, domain: [f64; 2], fraction: f64, lower: bool) -> Self {
        let k = tight_ratio(knot, domain[0], domain[1]);
        let use_knot = if lower {
            k.lo >= fraction
        } else {
            k.hi <= fraction
        };
        let use_fraction = if lower {
            k.hi <= fraction
        } else {
            k.lo >= fraction
        };
        if use_knot {
            Self {
                fraction: k,
                knot: Some(knot),
            }
        } else if use_fraction {
            Self {
                fraction: I::point(fraction),
                knot: None,
            }
        } else {
            let choose = if lower { f64::max } else { f64::min };
            Self {
                fraction: I {
                    lo: choose(k.lo, fraction),
                    hi: choose(k.hi, fraction),
                },
                knot: None,
            }
        }
    }
    fn spline_ratio(self, global: [f64; 2], lo: f64, hi: f64) -> I {
        if let Some(knot) = self.knot {
            return ratio(knot, lo, hi);
        }
        // Evaluate ((global[0] - lo) + f * (global[1] - global[0]))
        // / (hi - lo) without first adding a large absolute offset.
        let w = exact_diff(global[1], global[0]);
        let delta = if w.lo == w.hi && self.fraction.lo == self.fraction.hi {
            exact_product(w.lo, self.fraction.lo)
        } else {
            w * self.fraction
        };
        (exact_diff(global[0], lo) + delta).div(exact_diff(hi, lo))
    }
    fn local(self, f: [f64; 2]) -> I {
        if self.fraction.lo == f[0] && self.fraction.hi == f[0] {
            ZERO
        } else if self.fraction.lo == f[1] && self.fraction.hi == f[1] {
            ONE
        } else {
            (self.fraction - I::point(f[0])).div(exact_diff(f[1], f[0]))
        }
    }
}
fn norm(v: impl IntoIterator<Item = I>) -> f64 {
    v.into_iter().fold(ZERO, |s, x| s + x.sqr()).sqrt().hi
}

// ---- univariate Bernstein polynomials with interval coefficients ----

type Poly = Vec<I>;
fn hull(p: &[I]) -> I {
    p.iter().copied().reduce(I::hull).unwrap_or(WHOLE)
}
fn lerp(a: I, b: I, t: I) -> I {
    if t.is_zero() {
        a
    } else {
        (ONE - t) * a + t * b
    }
}
/// Bernstein coefficients on [a, b] of a polynomial on [0, 1].
fn restrict(p: &[I], a: I, b: I) -> Poly {
    let n = p.len() - 1;
    (0..=n)
        .map(|j| {
            let mut w = p.to_vec();
            for level in 0..n {
                let t = if level < j { b } else { a };
                for i in 0..n - level {
                    w[i] = lerp(w[i], w[i + 1], t);
                }
            }
            w[0]
        })
        .collect()
}
pub(crate) fn halves(p: &[I]) -> (Poly, Poly) {
    let half = I::point(0.5);
    let mut w = p.to_vec();
    let mut left = vec![w[0]];
    let mut right = vec![w[w.len() - 1]];
    for level in 1..p.len() {
        for i in 0..p.len() - level {
            w[i] = half * (w[i] + w[i + 1]);
        }
        left.push(w[0]);
        right.push(w[p.len() - 1 - level]);
    }
    right.reverse();
    (left, right)
}
/// Exact integer binomial coefficient, or `None` on overflow. After i
/// steps the value is C(n, i), so every division is exact.
fn binomial(n: usize, k: usize) -> Option<u128> {
    let k = k.min(n.checked_sub(k)?);
    (0..k).try_fold(1_u128, |r, i| {
        Some(r.checked_mul((n - i) as u128)? / (i + 1) as u128)
    })
}
/// Outward conversion: a point only if the integer is exactly a binary64.
fn integer(x: Option<u128>) -> I {
    let Some(x) = x else {
        return WHOLE;
    };
    let f = x as f64;
    // Below 2^127 the cast back is exact, so equality decides exactness.
    if x < 1 << 127 && f as u128 == x {
        I::point(f)
    } else {
        I::out(f, f)
    }
}
/// Degree of e*w_T - t*w_E: the edge degree `edge` plus the degree
/// arc * map * (p + q) of the support composed with the mapped arc. It is
/// the largest degree the proof forms: chart rows keep the composed degree,
/// shear raises it by one only after a derivative lowered it, and later
/// steps only differentiate or restrict. `None` above the unchanged limit.
fn proof_degree(edge: usize, arc: usize, map: usize, [p, q]: [usize; 2]) -> Option<usize> {
    let composed = arc.checked_mul(map)?.checked_mul(p.checked_add(q)?)?;
    edge.checked_add(composed).filter(|d| *d <= MAX_DEGREE)
}
fn product(a: &[I], b: &[I]) -> Poly {
    let (m, n) = (a.len() - 1, b.len() - 1);
    if m == 0 {
        return b.iter().map(|x| a[0] * *x).collect();
    }
    if n == 0 {
        return a.iter().map(|x| b[0] * *x).collect();
    }
    let rows = |d: usize| -> Vec<I> { (0..=d).map(|i| integer(binomial(d, i))).collect() };
    let (x, y, z) = (rows(m), rows(n), rows(m + n));
    let mut out = vec![ZERO; m + n + 1];
    for i in 0..=m {
        for j in 0..=n {
            out[i + j] = out[i + j] + (x[i] * y[j]) * (a[i] * b[j]);
        }
    }
    out.iter().zip(z).map(|(v, d)| v.div(d)).collect()
}
fn sum(a: &[I], b: &[I]) -> Poly {
    a.iter().zip(b).map(|(x, y)| *x + *y).collect()
}
fn scale(a: &[I], s: I) -> Poly {
    a.iter().map(|x| *x * s).collect()
}
fn derivative(p: &[I]) -> Poly {
    let n = p.len() - 1;
    if n == 0 {
        return vec![ZERO];
    }
    let d = I::point(n as f64);
    p.windows(2).map(|w| d * (w[1] - w[0])).collect()
}

/// Bernstein coefficients of one homogeneous B-spline row on [a, b], which
/// must lie in the nonempty knot span starting at index `r`.
fn spline_piece<const N: usize>(
    axis: &Axis,
    row: &[[I; N]],
    r: usize,
    a: f64,
    b: f64,
) -> Vec<[I; N]> {
    spline_piece_by(axis, row, r, |end, lo, hi| {
        ratio(if end { b } else { a }, lo, hi)
    })
}
fn spline_piece_by<const N: usize>(
    axis: &Axis,
    row: &[[I; N]],
    r: usize,
    parameter: impl Fn(bool, f64, f64) -> I,
) -> Vec<[I; N]> {
    let (p, u) = (axis.degree(), axis.knots());
    (0..=p)
        .map(|j| {
            let mut w = row[r - p..=r].to_vec();
            for level in 0..p {
                let end = level < j;
                for i in 0..p - level {
                    let (lo, hi) = (u[r - p + i + 1 + level], u[r + i + 1]);
                    let x = parameter(end, lo, hi);
                    w[i] = std::array::from_fn(|k| lerp(w[i][k], w[i + 1][k], x));
                }
            }
            w[0]
        })
        .collect()
}
pub(crate) fn spans(axis: &Axis) -> Vec<(usize, f64, f64)> {
    axis.knots()
        .windows(2)
        .enumerate()
        .filter(|(_, w)| w[0] < w[1])
        .map(|(i, w)| (i, w[0], w[1]))
        .collect()
}

pub(crate) fn homogeneous(s: &Surface, origin: Point) -> Vec<[I; 4]> {
    s.poles()
        .iter()
        .zip(s.weights())
        .map(|(p, &w)| {
            std::array::from_fn(|k| {
                if k == 3 {
                    I::point(w)
                } else {
                    (I::point(p[k]) - I::point(origin[k])) * I::point(w)
                }
            })
        })
        .collect()
}

// ---- whole-domain protected rail position certificate ----
//
// Work on the exact stored homogeneous controls of the ORIGINAL surfaces.
// The overlap of every nonempty pair of native knot spans covers their
// common normalized parameter. Equal native domains use exact knot
// comparisons; for different domains the normalized endpoints are enclosed
// outward, including every possible overlap. No near knots are merged.
// The rational distance numerator is A_xyz B_w - B_xyz A_w.  Its Bernstein
// coefficients and those of the positive denominator A_w B_w are enclosed
// before division. Subdivision never changes the underlying polynomial.
pub(in crate::boundary) fn protected_rail_gap(a: &Surface, b: &Surface) -> Option<f64> {
    let origin = a.poles()[0];
    let ha = homogeneous(a, origin);
    let hb = homogeneous(b, origin);
    let mut budget = MAX_NODES;
    let mut worst: f64 = 0.;
    for (edge, x, y) in [
        (Edge::UMin, a.axes().1, b.axes().1),
        (Edge::UMax, a.axes().1, b.axes().1),
        (Edge::VMin, a.axes().0, b.axes().0),
        (Edge::VMax, a.axes().0, b.axes().0),
    ] {
        let xa = edge_rows(a, &ha, edge, 1., 0).pop()?;
        let yb = edge_rows(b, &hb, edge, 1., 0).pop()?;
        let xd = x.domain();
        let yd = y.domain();
        let same = xd == yd;
        let fractions = |domain: [f64; 2], lo, hi| {
            [
                tight_ratio(lo, domain[0], domain[1]),
                tight_ratio(hi, domain[0], domain[1]),
            ]
        };
        // Clamping to the exact spline evaluation interval is valid only
        // because any real overlap lies inside both selected native spans.
        let normalized_ratio = |f: I, domain: [f64; 2], lo, hi| {
            let r = if f.lo == 0. && f.hi == 0. {
                tight_ratio(domain[0], lo, hi)
            } else if f.lo == 1. && f.hi == 1. {
                tight_ratio(domain[1], lo, hi)
            } else {
                (exact_diff(domain[0], lo) + f * exact_diff(domain[1], domain[0]))
                    .div(exact_diff(hi, lo))
            };
            if !r.lo.is_finite() || !r.hi.is_finite() || r.lo.max(0.) > r.hi.min(1.) {
                WHOLE
            } else {
                I {
                    lo: r.lo.max(0.),
                    hi: r.hi.min(1.),
                }
            }
        };
        for (i, xl, xr) in spans(x) {
            for (j, yl, yr) in spans(y) {
                let (p, q) = if same {
                    let l = xl.max(yl);
                    let r = xr.min(yr);
                    if l >= r {
                        continue;
                    }
                    let piece = |axis, row: &[[I; 4]], span| {
                        spline_piece_by(axis, row, span, |end, lo, hi| {
                            tight_ratio(if end { r } else { l }, lo, hi)
                        })
                    };
                    (piece(x, &xa, i), piece(y, &yb, j))
                } else {
                    let [xl, xr] = fractions(xd, xl, xr);
                    let [yl, yr] = fractions(yd, yl, yr);
                    let l = I {
                        lo: xl.lo.max(yl.lo),
                        hi: xl.hi.max(yl.hi),
                    };
                    let r = I {
                        lo: xr.lo.min(yr.lo),
                        hi: xr.hi.min(yr.hi),
                    };
                    if l.lo > r.hi {
                        continue;
                    }
                    // A possibly zero-length overlap is harmless: bound the
                    // enclosing endpoint intervals rather than dropping a
                    // possibly nonempty tiny span.
                    let piece = |axis, row: &[[I; 4]], span, domain| {
                        spline_piece_by(axis, row, span, |end, lo, hi| {
                            normalized_ratio(if end { r } else { l }, domain, lo, hi)
                        })
                    };
                    (piece(x, &xa, i, xd), piece(y, &yb, j, yd))
                };
                let coord = |row: &[[I; 4]], k: usize| row.iter().map(|v| v[k]).collect::<Poly>();
                let (pw, qw) = (coord(&p, 3), coord(&q, 3));
                let cross: [Poly; 4] = std::array::from_fn(|k| {
                    if k == 3 {
                        product(&pw, &qw)
                    } else {
                        product(&coord(&p, k), &qw)
                            .into_iter()
                            .zip(product(&coord(&q, k), &pw))
                            .map(|(u, v)| u - v)
                            .collect()
                    }
                });
                // Positive original weights ensure denominator positivity
                // everywhere, but only a directed positive lower bound can
                // authorize a result. Wide or unresolved intervals refuse.
                let mut stack = vec![(cross, 0)];
                while let Some((n, depth)) = stack.pop() {
                    budget = budget.checked_sub(1)?;
                    let d = hull(&n[3]);
                    let upper = if d.lo > 0. && d.hi.is_finite() {
                        norm(n[..3].iter().map(|v| hull(v).div(d)))
                    } else {
                        f64::INFINITY
                    };
                    if upper.is_finite() && upper <= POSITION_MM {
                        worst = worst.max(upper);
                        continue;
                    }
                    if depth == MAX_DEPTH {
                        return None;
                    }
                    let [(a0, b0), (a1, b1), (a2, b2), (a3, b3)] = n.map(|p| halves(&p));
                    // A certified midpoint excursion alone is sufficient
                    // for refusal (not required for a budget refusal).
                    let m = |p: &Poly| *p.last().unwrap_or(&WHOLE);
                    let dmid = m(&a3);
                    let lower = [m(&a0), m(&a1), m(&a2)]
                        .iter()
                        .fold(ZERO, |s, v| s + v.div(dmid).sqr())
                        .sqrt()
                        .lo;
                    if dmid.lo > 0. && lower > POSITION_MM {
                        return None;
                    }
                    stack.push(([a0, a1, a2, a3], depth + 1));
                    stack.push(([b0, b1, b2, b3], depth + 1));
                }
            }
        }
    }
    Some(worst)
}

/// Homogeneous net of one native Bezier cell, U index fastest.
pub(crate) struct Cell {
    pub(crate) net: Vec<[I; 4]>,
    pub(crate) degree: [usize; 2],
    bounds: [[f64; 2]; 2],
}
pub(crate) fn cell(s: &Surface, h: &[[I; 4]], span: [(usize, f64, f64); 2]) -> Cell {
    let (u, v) = s.axes();
    let nu = u.pole_count();
    let [(ru, ua, ub), (rv, va, vb)] = span;
    let rows: Vec<Vec<[I; 4]>> = (rv - v.degree()..=rv)
        .map(|j| spline_piece(u, &h[j * nu..(j + 1) * nu], ru, ua, ub))
        .collect();
    // Column pass. Rows outside the active span are never read.
    let columns: Vec<Vec<[I; 4]>> = (0..=u.degree())
        .map(|i| {
            let mut column = vec![[ZERO; 4]; v.pole_count()];
            for (j, row) in rows.iter().enumerate() {
                column[rv - v.degree() + j] = row[i];
            }
            spline_piece(v, &column, rv, va, vb)
        })
        .collect();
    let net = (0..=v.degree())
        .flat_map(|j| columns.iter().map(move |c| c[j]))
        .collect();
    Cell {
        net,
        degree: [u.degree(), v.degree()],
        bounds: [[ua, ub], [va, vb]],
    }
}

/// Outward |dS| per unit of domain-normalized U and V over the support:
/// on a positive rational cell |S_u| <= p (max w/min w)^2 diam(poles)/du.
pub(super) fn derivative_bounds(s: &Surface) -> [f64; 2] {
    let h = homogeneous(s, s.poles()[0]);
    let (u, v) = s.axes();
    let domains = [u.domain(), v.domain()];
    let mut out = [0_f64; 2];
    for vs in spans(v) {
        for us in spans(u) {
            let c = cell(s, &h, [us, vs]);
            let w = hull(&c.net.iter().map(|p| p[3]).collect::<Vec<_>>());
            if w.lo <= 0. {
                return [f64::INFINITY; 2];
            }
            let points: Vec<[I; 3]> = c
                .net
                .iter()
                .map(|p| std::array::from_fn(|k| p[k].div(p[3])))
                .collect();
            let mut diameter = 0_f64;
            for (i, p) in points.iter().enumerate() {
                for q in &points[i + 1..] {
                    diameter = diameter.max(norm((0..3).map(|k| p[k] - q[k])));
                }
            }
            let r = I::point(w.hi).div(I::point(w.lo)).sqr() * I::point(diameter);
            for k in 0..2 {
                let [a, b] = c.bounds[k];
                let [lo, hi] = domains[k];
                let share = (I::point(hi) - I::point(lo)).div(I::point(b) - I::point(a));
                out[k] = out[k].max((I::point(c.degree[k] as f64) * r * share).hi);
            }
        }
    }
    out
}

/// Original arc restricted to its selected span, in side traversal order,
/// as [u, v, 1] times weight with [u, v] relative to `base` and divided by
/// `size`, under the segment's projective gauge.
fn arc_net(arc: &UvCurve, m: &SegmentParameterMap, base: [f64; 2], size: [f64; 2]) -> [Poly; 3] {
    let [lo, hi] = arc.axis().domain();
    let [t0, t1] = m.native;
    let mut factor = vec![ONE];
    for _ in 1..arc.poles().len() {
        factor.push(factor[factor.len() - 1] * I::point(m.factor));
    }
    std::array::from_fn(|k| {
        let p: Poly = arc
            .poles()
            .iter()
            .zip(arc.weights())
            .map(|(q, &w)| {
                if k == 2 {
                    I::point(w)
                } else {
                    ((I::point(q[k]) - I::point(base[k])) * I::point(w)).div(I::point(size[k]))
                }
            })
            .collect();
        // A decreasing native interval reverses the arc exactly.
        restrict(&p, ratio(t0, lo, hi), ratio(t1, lo, hi))
            .into_iter()
            .zip(&factor)
            .map(|(x, f)| x * *f)
            .collect()
    })
}

/// The same homogeneous arc in a nonuniform side fraction f, y = phi(f).
/// `lower` and `upper` are phi's homogeneous barycentric coordinates 1 - y
/// and y, so the composition is one outward de Casteljau scheme.
fn corresponded(net: [Poly; 3], phi: Option<&TrimCorrespondence>) -> [Poly; 3] {
    let Some(phi) = phi else {
        return net;
    };
    let pairs = || phi.ordinates().iter().zip(phi.weights());
    let upper: Poly = pairs().map(|(&y, &w)| I::point(y) * I::point(w)).collect();
    let lower: Poly = pairs()
        .map(|(&y, &w)| (ONE - I::point(y)) * I::point(w))
        .collect();
    net.map(|p| {
        let mut work: Vec<Poly> = p.into_iter().map(|x| vec![x]).collect();
        for level in (1..work.len()).rev() {
            for i in 0..level {
                work[i] = sum(&product(&lower, &work[i]), &product(&upper, &work[i + 1]));
            }
        }
        work.swap_remove(0)
    })
}

/// Outward whole-segment UV deviation between an original arc and the
/// parent on the segment's side fractions, in domain-normalized UV.
pub(super) fn parent_deviation(
    parent: &UvCurve,
    arc: &UvCurve,
    m: &SegmentParameterMap,
    domain: [[f64; 2]; 2],
) -> f64 {
    let size = domain.map(|d| d[1] - d[0]);
    let base = arc.poles()[0];
    let whole = SegmentParameterMap {
        fractions: [0., 1.],
        native: [0., 1.],
        factor: 1.,
    };
    let [f0, f1] = m.fractions.map(I::point);
    let a = arc_net(arc, m, base, size);
    let b = arc_net(parent, &whole, base, size).map(|p| restrict(&p, f0, f1));
    let weight = product(&a[2], &b[2]);
    if weight.iter().any(|w| w.lo <= 0.) {
        return f64::INFINITY;
    }
    norm((0..2).map(|k| {
        let x = product(&a[k], &b[2]);
        let y = product(&b[k], &a[2]);
        // With positive denominator coefficients the ratio is a convex
        // combination of the coefficient ratios.
        let difference = sum(&x, &scale(&y, -ONE));
        let ratios: Poly = difference
            .iter()
            .zip(&weight)
            .map(|(n, w)| n.div(*w))
            .collect();
        hull(&ratios)
    }))
}

// ---- jets through second order ----

/// (t-order, r-order), grouped by total order.
const JET: [(usize, usize); 6] = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)];
fn jet_len(order: usize) -> usize {
    [1, 3, 6][order]
}
/// t-derivatives completing the r-Taylor rows of a polynomial family.
fn complete(rows: &[Poly], order: usize) -> Vec<Poly> {
    JET[..jet_len(order)]
        .iter()
        .map(|&(a, b)| (0..a).fold(rows[b].clone(), |p, _| derivative(&p)))
        .collect()
}
/// Quotient jets n/d by the Leibniz rule.
fn quotient(n: &[I], d: &[I]) -> [I; 6] {
    let mut q = [ZERO; 6];
    for (i, value) in n.iter().enumerate() {
        q[i] = match i {
            0 => *value,
            1 | 2 => *value - q[0] * d[i],
            3 => *value - I::point(2.) * q[1] * d[1] - q[0] * d[3],
            4 => *value - q[1] * d[2] - q[2] * d[1] - q[0] * d[4],
            _ => *value - I::point(2.) * q[2] * d[2] - q[0] * d[5],
        }
        .div(d[0]);
    }
    q
}

/// Interval value with one interval directional derivative.
#[derive(Clone, Copy)]
struct D {
    v: I,
    d: I,
}
impl Add for D {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self {
            v: self.v + b.v,
            d: self.d + b.d,
        }
    }
}
impl Sub for D {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self {
            v: self.v - b.v,
            d: self.d - b.d,
        }
    }
}
impl Mul for D {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        Self {
            v: self.v * b.v,
            d: self.d * b.v + self.v * b.d,
        }
    }
}
impl D {
    fn reciprocal(self) -> Self {
        let v = ONE.div(self.v);
        Self {
            v,
            d: -(self.d * v.sqr()),
        }
    }
    fn sqrt(self) -> Self {
        let v = self.v.sqrt();
        Self {
            v,
            d: self.d.div(I::point(2.) * v),
        }
    }
}
type V3 = [D; 3];
fn dot(a: V3, b: V3) -> D {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V3, b: V3) -> V3 {
    std::array::from_fn(|k| {
        let (i, j) = ((k + 1) % 3, (k + 2) % 3);
        a[i] * b[j] - a[j] * b[i]
    })
}
fn times(a: V3, s: D) -> V3 {
    a.map(|x| x * s)
}

/// Outward whole-segment bounds between a surface edge and the original
/// arc on the original support, including one-sided jets at every support
/// knot the arc can reach. Infinite where no enclosure exists.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SegmentContinuityBound {
    pub position_mm: f64,
    pub normal_angle_deg: Option<f64>,
    /// Frobenius norm of the world shape operator difference, per mm.
    pub shape_operator_gap: Option<f64>,
}
impl SegmentContinuityBound {
    fn new(order: usize) -> Self {
        Self {
            position_mm: 0.,
            normal_angle_deg: (order > 0).then_some(0.),
            shape_operator_gap: (order > 1).then_some(0.),
        }
    }
    pub(super) fn unproved(order: usize) -> Self {
        Self {
            position_mm: f64::INFINITY,
            normal_angle_deg: (order > 0).then_some(f64::INFINITY),
            shape_operator_gap: (order > 1).then_some(f64::INFINITY),
        }
    }
    /// Within the unchanged 1e-8 mm, 0.1 degree and 1e-7 per mm gates.
    pub fn within_gates(&self) -> bool {
        self.within(1.)
    }
    fn within(&self, share: f64) -> bool {
        self.position_mm <= share * POSITION_MM
            && self.normal_angle_deg.is_none_or(|a| a <= share * ANGLE_DEG)
            && self.shape_operator_gap.is_none_or(|k| k <= share * SHAPE)
    }
    fn merge(&mut self, b: Self) {
        let join = |a: Option<f64>, b: Option<f64>| a.zip(b).map(|(x, y)| x.max(y));
        self.position_mm = self.position_mm.max(b.position_mm);
        self.normal_angle_deg = join(self.normal_angle_deg, b.normal_angle_deg);
        self.shape_operator_gap = join(self.shape_operator_gap, b.shape_operator_gap);
    }
}

/// Polynomials on one subinterval. All vanish-prone differences are kept
/// as polynomials so subdivision never reintroduces cancellation.
#[derive(Clone)]
struct Piece {
    /// Cell-side functions: positive exactly where the arc is inside.
    sides: Vec<Poly>,
    /// Chart numerators and denominator, `[component][jet]`.
    chart: [Vec<Poly>; 4],
    /// Numerators of E - T and their common denominator.
    gap: [Vec<Poly>; 4],
}
impl Piece {
    fn split(&self) -> [Self; 2] {
        let mut out = [self.clone(), self.clone()];
        let [l, r] = &mut out;
        let polys = |p: &Self| -> Vec<Poly> {
            p.sides
                .iter()
                .chain(p.chart.iter().flatten())
                .chain(p.gap.iter().flatten())
                .cloned()
                .collect()
        };
        for (i, p) in polys(self).iter().enumerate() {
            let (a, b) = halves(p);
            for (target, value) in [(&mut *l, a), (&mut *r, b)] {
                let slot = target
                    .sides
                    .iter_mut()
                    .chain(target.chart.iter_mut().flatten())
                    .chain(target.gap.iter_mut().flatten())
                    .nth(i);
                if let Some(slot) = slot {
                    *slot = value;
                }
            }
        }
        out
    }
    /// Proved strictly outside the closed cell throughout.
    fn outside(&self) -> bool {
        self.sides.iter().any(|p| p.iter().all(|c| c.hi < 0.))
    }
    fn bound(&self, order: usize) -> SegmentContinuityBound {
        let boxes = |f: &[Vec<Poly>; 4]| -> [Vec<I>; 4] {
            std::array::from_fn(|k| f[k].iter().map(|p| hull(p)).collect())
        };
        let (chart, gap) = (boxes(&self.chart), boxes(&self.gap));
        if chart[3][0].lo <= 0. || gap[3][0].lo <= 0. {
            return SegmentContinuityBound::unproved(order);
        }
        let t: [[I; 6]; 3] = std::array::from_fn(|k| quotient(&chart[k], &chart[3]));
        let e: [[I; 6]; 3] = std::array::from_fn(|k| quotient(&gap[k], &gap[3]));
        let mut out = SegmentContinuityBound::new(order);
        out.position_mm = norm((0..3).map(|k| e[k][0]));
        if order == 0 {
            return out;
        }
        let x = |j: usize| -> V3 {
            std::array::from_fn(|k| D {
                v: t[k][j] + ZERO.hull(e[k][j]),
                d: e[k][j],
            })
        };
        let (a, b) = (x(1), x(2));
        let c = cross(a, b);
        let square = dot(c, c);
        // A dependency-free range keeps the denominator sharp.
        let square = D {
            v: c[0].v.sqr() + c[1].v.sqr() + c[2].v.sqr(),
            d: square.d,
        };
        if square.v.lo <= 0. {
            return SegmentContinuityBound {
                position_mm: out.position_mm,
                ..SegmentContinuityBound::unproved(order)
            };
        }
        let normal = times(c, square.sqrt().reciprocal());
        // |n1 - n2| = 2 sin(angle/2), and asin x <= x / sqrt(1 - x^2).
        let chord = norm(normal.map(|n| n.d));
        out.normal_angle_deg = Some(if chord < 1. {
            let q = I::point(chord);
            let degrees = I::point(180.).div(I {
                lo: std::f64::consts::PI,
                hi: std::f64::consts::PI.next_up(),
            });
            (q.div((ONE - q.sqr().div(I::point(4.))).sqrt()) * degrees).hi
        } else {
            f64::INFINITY
        });
        if order > 1 {
            let inverse = square.reciprocal();
            let dual = [times(cross(b, c), inverse), times(cross(c, a), inverse)];
            let l = [dot(x(3), normal), dot(x(4), normal), dot(x(5), normal)];
            let mut entries = vec![];
            for i in 0..3 {
                for j in 0..3 {
                    let s = l[0] * dual[0][i] * dual[0][j]
                        + l[1] * (dual[0][i] * dual[1][j] + dual[1][i] * dual[0][j])
                        + l[2] * dual[1][i] * dual[1][j];
                    entries.push(s.d);
                }
            }
            out.shape_operator_gap = Some(norm(entries));
        }
        out
    }
}

/// Homogeneous composition of a (partial) cell net with the arc. `u` and
/// `v` hold the barycentric pairs (1-x, x) times the arc weight.
fn compose(net: &[[I; 4]], [p, q]: [usize; 2], u: &[Poly; 2], v: &[Poly; 2]) -> [Poly; 4] {
    std::array::from_fn(|k| {
        let mut work: Vec<Poly> = net.iter().map(|h| vec![h[k]]).collect();
        for level in 0..p {
            let width = p - level;
            work = (0..=q)
                .flat_map(|j| (0..width).map(move |i| j * (width + 1) + i))
                .map(|i| sum(&product(&u[0], &work[i]), &product(&u[1], &work[i + 1])))
                .collect();
        }
        for level in 0..q {
            work = (0..q - level)
                .map(|j| sum(&product(&v[0], &work[j]), &product(&v[1], &work[j + 1])))
                .collect();
        }
        work.swap_remove(0)
    })
}
/// Partial derivative net in cell-normalized U (0) or V (1).
fn partial(net: &[[I; 4]], [p, q]: [usize; 2], k: usize) -> Option<(Vec<[I; 4]>, [usize; 2])> {
    let degree = [p, q][k];
    if degree == 0 {
        return None;
    }
    let step = if k == 0 { 1 } else { p + 1 };
    let (nu, nv) = if k == 0 { (p, q + 1) } else { (p + 1, q) };
    let d = I::point(degree as f64);
    let out = (0..nv)
        .flat_map(|j| (0..nu).map(move |i| j * (p + 1) + i))
        .map(|i| std::array::from_fn(|c| d * (net[i + step][c] - net[i][c])))
        .collect();
    Some((out, if k == 0 { [p - 1, q] } else { [p, q - 1] }))
}

/// Inward r-derivatives of the homogeneous surface at one edge, as rows
/// over the along-edge control index.
fn edge_rows(s: &Surface, h: &[[I; 4]], edge: Edge, width: f64, order: usize) -> Vec<Vec<[I; 4]>> {
    let (u, v) = s.axes();
    let nu = u.pole_count();
    let (across, along) = match edge {
        Edge::UMin | Edge::UMax => (u, v),
        _ => (v, u),
    };
    let max = matches!(edge, Edge::UMax | Edge::VMax);
    let count = across.pole_count();
    let q = across.degree();
    let knots = across.knots();
    let knot = |i: usize| {
        if max {
            -knots[knots.len() - 1 - i]
        } else {
            knots[i]
        }
    };
    let [lo, hi] = across.domain();
    let step = (I::point(hi) - I::point(lo)).div(I::point(width));
    let mut rows = vec![vec![]; order + 1];
    for j in 0..along.pole_count() {
        let pole = |i: usize| {
            let i = if max { count - 1 - i } else { i };
            match edge {
                Edge::UMin | Edge::UMax => h[j * nu + i],
                _ => h[i * nu + j],
            }
        };
        let first = |i: usize| -> [I; 4] {
            let d = I::point(knot(i + q + 1)) - I::point(knot(i + 1));
            let (a, b) = (pole(i), pole(i + 1));
            std::array::from_fn(|k| (I::point(q as f64) * (b[k] - a[k])).div(d))
        };
        rows[0].push(pole(0));
        if order > 0 {
            rows[1].push(first(0).map(|x| x * step));
        }
        if order > 1 {
            rows[2].push(if q < 2 {
                [ZERO; 4]
            } else {
                let d = I::point(knot(q + 1)) - I::point(knot(2));
                let (a, b) = (first(0), first(1));
                std::array::from_fn(|k| {
                    (I::point((q - 1) as f64) * (b[k] - a[k])).div(d) * step.sqr()
                })
            });
        }
    }
    rows
}

struct Context<'a> {
    source: &'a Surface,
    source_net: Vec<[I; 4]>,
    m: &'a SegmentedTrimMatch<'a>,
    order: usize,
}

/// Everything needed on one block: one segment, one along-edge knot span.
struct Block<'a> {
    arc: &'a UvCurve,
    map: &'a SegmentParameterMap,
    phi: Option<&'a TrimCorrespondence>,
    /// Block ends in the segment's local parameter.
    local: [I; 2],
    global: [I; 2],
    /// `[r-order][component]`
    edge: Vec<[Poly; 4]>,
}

fn piece(c: &Context<'_>, b: &Block<'_>, cell: &Cell, cover: [f64; 2]) -> Option<Piece> {
    let size = cell.bounds.map(|[a, b]| b - a);
    let arc_from = |base: [f64; 2]| {
        corresponded(arc_net(b.arc, b.map, base, size), b.phi)
            .map(|p| restrict(&p, b.local[0], b.local[1]))
            .map(|p| restrict(&p, I::point(cover[0]), I::point(cover[1])))
    };
    // `size` is rounded, so a common positive factor of the sides may be
    // off by one ulp; correct the partition of unity explicitly.
    let low = arc_from([cell.bounds[0][0], cell.bounds[1][0]]);
    let high = arc_from([cell.bounds[0][1], cell.bounds[1][1]]);
    let exact: [I; 2] = std::array::from_fn(|k| {
        let [a, z] = cell.bounds[k];
        I::point(size[k]).div(I::point(z) - I::point(a))
    });
    let bary: [[Poly; 2]; 2] =
        std::array::from_fn(|k| [scale(&high[k], -exact[k]), scale(&low[k], exact[k])]);
    let weight = &low[2];
    let sides: Vec<Poly> = bary.iter().flatten().cloned().collect();

    // The mapped arc's denominator must be proved positive as it stands.
    if weight.iter().any(|w| w.lo <= 0.) {
        return None;
    }
    let [p, q] = cell.degree;
    let n = (weight.len() - 1) * (p + q);
    // G(t,s) = W^(p+q) S_h(C(t) + s d), with s-derivatives at s = 0.
    let direction: [I; 2] = std::array::from_fn(|k| {
        let [a, z] = cell.bounds[k];
        I::point(c.m.uv_offset[k]).div(I::point(z) - I::point(a))
    });
    let lift = |net: &[[I; 4]], degree: [usize; 2]| -> [Poly; 4] {
        let mut out = compose(net, degree, &bary[0], &bary[1]);
        for _ in degree[0] + degree[1]..p + q {
            out = out.map(|x| product(&x, weight));
        }
        out
    };
    let zero = || std::array::from_fn(|_| vec![ZERO; n + 1]);
    let add = |a: [Poly; 4], b: &[Poly; 4], f: I| -> [Poly; 4] {
        std::array::from_fn(|k| sum(&a[k], &scale(&b[k], f)))
    };
    let mut g: Vec<[Poly; 4]> = vec![lift(&cell.net, cell.degree)];
    if c.order > 0 {
        let mut first = zero();
        let mut second = zero();
        for k in 0..2 {
            let Some((net, degree)) = partial(&cell.net, cell.degree, k) else {
                continue;
            };
            if direction[k].is_zero() {
                continue;
            }
            first = add(first, &lift(&net, degree), direction[k]);
            for l in 0..2 {
                if c.order < 2 || direction[l].is_zero() {
                    continue;
                }
                if let Some((net, degree)) = partial(&net, degree, l) {
                    second = add(second, &lift(&net, degree), direction[k] * direction[l]);
                }
            }
        }
        g.push(first);
        g.push(second);
    }
    // T(t,r) = F(t + shear(t) r, s(r)), the solver's own seam chart.
    let w = I::point(c.m.widths[1]);
    let s1 = -I::point(c.m.map.scale).div(w);
    let s2 = I::point(c.m.map.acceleration).div(w);
    let block = b.global[1] - b.global[0];
    let piece_length = block * (I::point(cover[1]) - I::point(cover[0]));
    let shear: Poly = cover
        .iter()
        .map(|&x| {
            let f = b.global[0] + block * I::point(x);
            let value =
                I::point(c.m.shear[0]) + (I::point(c.m.shear[1]) - I::point(c.m.shear[0])) * f;
            value.div(piece_length)
        })
        .collect();
    let sheared = c.m.shear != [0.; 2];
    let chart: [Vec<Poly>; 4] = std::array::from_fn(|k| {
        let mut rows = vec![g[0][k].clone()];
        if c.order > 0 {
            let mut r = scale(&g[1][k], s1);
            if sheared {
                r = sum(&r, &product(&shear, &derivative(&g[0][k])));
            }
            rows.push(r);
        }
        if c.order > 1 {
            let mut r = sum(&scale(&g[2][k], s1.sqr()), &scale(&g[1][k], s2));
            if sheared {
                let cross = product(&shear, &derivative(&g[1][k]));
                let bend = product(&product(&shear, &shear), &derivative(&derivative(&g[0][k])));
                r = sum(&sum(&r, &scale(&cross, I::point(2.) * s1)), &bend);
            }
            rows.push(r);
        }
        rows
    });
    let edge: Vec<[Poly; 4]> = b
        .edge
        .iter()
        .map(|row| {
            std::array::from_fn(|k| restrict(&row[k], I::point(cover[0]), I::point(cover[1])))
        })
        .collect();
    // r-Taylor product of two families, as derivatives.
    let rows = |x: &dyn Fn(usize) -> Poly, y: &dyn Fn(usize) -> Poly| -> Vec<Poly> {
        (0..=c.order)
            .map(|k| {
                (0..=k)
                    .map(|i| scale(&product(&x(i), &y(k - i)), integer(binomial(k, i))))
                    .reduce(|a, b| sum(&a, &b))
                    .unwrap_or_default()
            })
            .collect()
    };
    let gap = std::array::from_fn(|k| {
        let forward = rows(&|i| edge[i][k].clone(), &|i| chart[3][i].clone());
        if k == 3 {
            return complete(&forward, c.order);
        }
        let backward = rows(&|i| chart[k][i].clone(), &|i| edge[i][3].clone());
        let difference: Vec<Poly> = forward
            .iter()
            .zip(&backward)
            .map(|(a, b)| sum(a, &scale(b, -ONE)))
            .collect();
        complete(&difference, c.order)
    });
    Some(Piece {
        sides,
        gap,
        chart: std::array::from_fn(|k| complete(&chart[k], c.order)),
    })
}

/// Dyadic hull of the block on which the arc may touch the closed cell.
fn cover(sides: &[Poly], range: [f64; 2], depth: usize) -> Option<[f64; 2]> {
    if sides.iter().any(|p| p.iter().all(|c| c.hi < 0.)) {
        return None;
    }
    if depth == 0 || sides.iter().all(|p| p.iter().all(|c| c.lo >= 0.)) {
        return Some(range);
    }
    let mid = 0.5 * (range[0] + range[1]);
    let (l, r): (Vec<_>, Vec<_>) = sides.iter().map(|p| halves(p)).unzip();
    let l = cover(&l, [range[0], mid], depth - 1);
    let r = cover(&r, [mid, range[1]], depth - 1);
    match (l, r) {
        (Some(a), Some(b)) => Some([a[0], b[1]]),
        (a, b) => a.or(b),
    }
}

/// Whether the material of the trimmed face lies left of ring traversal.
/// Decided by the signed area of the simple ring: chords plus an outward
/// bound on the area between every arc and its chord, refined until the
/// sign is certain. `None` if it never is. Along one arc of a simple loop
/// the retained side cannot change, so this holds for the entire arc.
fn retained_left(region: &FreeTrimRegion, ring: usize) -> Option<bool> {
    let s = region.surface();
    let domain = [s.axes().0.domain(), s.axes().1.domain()];
    let mut arcs = region.loops().get(ring)?.clone();
    let base = arcs.first()?.poles()[0];
    // Subdivided control points are rounded, by a few units in the last
    // place of the native coordinates per level. Budget that explicitly.
    let magnitude = domain.iter().fold(1_f64, |m, d| {
        m.max(d[0].abs().max(d[1].abs()) / (d[1] - d[0]))
    });
    for level in 0..8 {
        let slack = (level * arcs.len()) as f64 * 256. * f64::EPSILON * magnitude;
        let mut area = I::point(-slack).hull(I::point(slack));
        for c in &arcs {
            let p: Vec<[I; 2]> = c
                .poles()
                .iter()
                .map(|q| {
                    std::array::from_fn(|k| {
                        (I::point(q[k]) - I::point(base[k]))
                            .div(I::point(domain[k][1]) - I::point(domain[k][0]))
                    })
                })
                .collect();
            let (a, b) = (p[0], p[p.len() - 1]);
            let chord = [b[0] - a[0], b[1] - a[1]];
            area = area + a[0] * chord[1] - a[1] * chord[0];
            // A simple arc inside its control hull encloses at most the
            // hull's extent along the chord times its deviation across it.
            // Both factors carry one chord length, removed by division.
            let mut across = ZERO;
            let mut reach = ZERO;
            for q in &p {
                let d = [q[0] - a[0], q[1] - a[1]];
                across = across.hull(d[0] * chord[1] - d[1] * chord[0]);
                reach = reach.hull(d[0] * chord[0] + d[1] * chord[1]);
            }
            let square = chord[0].sqr() + chord[1].sqr();
            let extent = I::point((reach.hi - reach.lo).next_up());
            let bulge = (extent * across).div(square);
            let bulge = I::point(2. * bulge.magnitude());
            area = area + (-bulge).hull(bulge);
        }
        if area.lo > 0. || area.hi < 0. {
            // Holes keep the outside of their ring.
            return Some((area.lo > 0.) == (ring == 0));
        }
        arcs = arcs
            .iter()
            .map(|c| {
                let [lo, hi] = c.axis().domain();
                c.split_bezier(lo + (hi - lo) * 0.5)
            })
            .collect::<Result<Vec<_>, _>>()
            .ok()?
            .into_iter()
            .flat_map(|(a, b)| [a, b])
            .collect();
    }
    None
}

/// Prove that the caller's offset enters the retained face along the whole
/// selected span. A positive-weight Bezier tangent is a nonnegative
/// combination of its control legs, so testing every leg is sufficient.
fn enters_retained_side(
    segment: &TrimSideSegment<'_>,
    arc: &UvCurve,
    m: &SegmentParameterMap,
    offset: [f64; 2],
) -> bool {
    let Some(left) = retained_left(segment.neighbor, segment.ring) else {
        return false;
    };
    // Reversed traversal exchanges left and right.
    let left = left == (m.native[0] < m.native[1]);
    let [u, v, w] = arc_net(arc, m, arc.poles()[0], [1.; 2]);
    let points: Vec<[I; 2]> = (0..w.len())
        .map(|i| [u[i].div(w[i]), v[i].div(w[i])])
        .collect();
    let d = offset.map(I::point);
    points.windows(2).all(|p| {
        let leg = [p[1][0] - p[0][0], p[1][1] - p[0][1]];
        let turn = leg[0] * d[1] - leg[1] * d[0];
        if left {
            turn.lo > 0.
        } else {
            turn.hi < 0.
        }
    })
}

/// Whether one-sided jets of this knot span belong to the retained face
/// somewhere along the arc, decided on exact control coordinates.
///
/// An arc lying on a knot line belongs to its proved retained side only. A
/// span the arc merely touches, at an end or a graze, has no arc length but
/// may still hold face material at that point. It is left out only if the
/// entire face, inside its outer control hull, stays out of the span.
fn admissible(region: &FreeTrimRegion, arc: &UvCurve, k: usize, span: [f64; 2], d: f64) -> bool {
    let range = |poles: &mut dyn Iterator<Item = f64>| {
        poles.fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), p| {
            (l.min(p), h.max(p))
        })
    };
    let [a, b] = span;
    let (lo, hi) = range(&mut arc.poles().iter().map(|p| p[k]));
    if lo == hi && (lo == a || lo == b) {
        return (lo == a && d > 0.) || (lo == b && d < 0.);
    }
    if lo < b && hi > a {
        return true;
    }
    let (lo_face, hi_face) = range(
        &mut region.loops()[0]
            .iter()
            .flat_map(|c| c.poles())
            .map(|p| p[k]),
    );
    lo <= b && hi >= a && lo_face < b && hi_face > a
}

/// Why a segment was not certified.
#[derive(Clone, Copy, Debug)]
pub(in crate::boundary) enum Refusal {
    /// The supplied offset is not proved to enter the retained face.
    Side,
    Bound(SegmentContinuityBound),
}

/// Prove one segment within the gates for `order`, or return why the first
/// failing subinterval was refused. `phi` replaces the affine
/// correspondence between the segment's own side fraction and its arc. `native` must be a nonempty part of the
/// along-edge domain; it is covered without omission or the proof fails.
pub(super) fn certify_segment(
    surface: &Surface,
    m: &SegmentedTrimMatch<'_>,
    segment: &TrimSideSegment<'_>,
    map: &SegmentParameterMap,
    native: [f64; 2],
    phi: Option<&TrimCorrespondence>,
    order: usize,
) -> Result<SegmentContinuityBound, Refusal> {
    let unproved = Refusal::Bound(SegmentContinuityBound::unproved(order));
    let source = segment.neighbor.surface();
    let arc = &segment.neighbor.loops()[segment.ring][segment.arc];
    let along = match m.candidate_edge {
        Edge::UMin | Edge::UMax => surface.axes().1,
        _ => surface.axes().0,
    };
    // Decided from degrees alone, before any coefficient is formed.
    proof_degree(
        along.degree(),
        arc.axis().degree(),
        phi.map_or(1, |phi| phi.ordinates().len() - 1),
        [source.axes().0.degree(), source.axes().1.degree()],
    )
    .ok_or(unproved)?;
    let origin = surface.poles()[0];
    let net = homogeneous(surface, origin);
    let rows = edge_rows(surface, &net, m.candidate_edge, m.widths[0], order);
    let context = Context {
        source,
        source_net: homogeneous(source, origin),
        m,
        order,
    };
    let [start, end] = along.domain();
    if !(native.iter().all(|x| x.is_finite())
        && start <= native[0]
        && native[0] < native[1]
        && native[1] <= end)
    {
        return Err(unproved);
    }
    if !enters_retained_side(segment, arc, map, m.uv_offset) {
        return Err(Refusal::Side);
    }
    // Check actual intersections of the exact side-fraction interval
    // with candidate knot spans. Using rounded native breaks as if they
    // defined this map can certify a different, piecewise remapped edge.
    let fractions = map.fractions;
    if !(0. <= fractions[0] && fractions[0] < fractions[1] && fractions[1] <= 1.) {
        return Err(unproved);
    }
    let domain = along.domain();
    let mut any_block = false;
    let mut total = SegmentContinuityBound::new(order);
    let mut nodes = 0;
    let (us, vs) = (spans(source.axes().0), spans(source.axes().1));
    for (r, a, b) in spans(along) {
        let left = tight_ratio(a, domain[0], domain[1]);
        let right = tight_ratio(b, domain[0], domain[1]);
        if right.hi <= fractions[0] || left.lo >= fractions[1] {
            continue;
        }
        let ends = [
            EdgeEndpoint::intersection(a, domain, fractions[0], true),
            EdgeEndpoint::intersection(b, domain, fractions[1], false),
        ];
        // If an interval calculation cannot distinguish a knot contact
        // from a genuine positive-width block, refuse instead of skipping.
        if ends[0].fraction.hi >= ends[1].fraction.lo {
            return Err(unproved);
        }
        any_block = true;
        let block = Block {
            arc,
            map,
            phi,
            local: ends.map(|x| x.local(fractions)),
            global: ends.map(|x| x.fraction),
            edge: rows
                .iter()
                .map(|row| {
                    let p = spline_piece_by(along, row, r, |end, lo, hi| {
                        ends[usize::from(end)].spline_ratio(domain, lo, hi)
                    });
                    std::array::from_fn(|k| p.iter().map(|h| h[k]).collect())
                })
                .collect(),
        };
        let mut covered = false;
        let region = segment.neighbor;
        for &v in vs
            .iter()
            .filter(|s| admissible(region, arc, 1, [s.1, s.2], m.uv_offset[1]))
        {
            for &u in us
                .iter()
                .filter(|s| admissible(region, arc, 0, [s.1, s.2], m.uv_offset[0]))
            {
                let cell = cell(context.source, &context.source_net, [u, v]);
                let sides: Vec<Poly> = {
                    let base = |k: usize| [cell.bounds[0][k], cell.bounds[1][k]];
                    let one = [1.; 2];
                    let low = corresponded(arc_net(arc, map, base(0), one), phi);
                    let high = corresponded(arc_net(arc, map, base(1), one), phi);
                    (0..2)
                        .flat_map(|k| [low[k].clone(), scale(&high[k], -ONE)])
                        .map(|p| restrict(&p, block.local[0], block.local[1]))
                        .collect()
                };
                let Some(range) = cover(&sides, [0., 1.], 10) else {
                    continue;
                };
                covered = true;
                // Differentiating on a sliver would magnify roundoff. Use
                // the cell polynomial on a quarter block at least; parts
                // off the cell are discarded by subdivision.
                let start = range[0].min((range[1] - 0.25).max(0.));
                let range = [start, range[1].max(start + 0.25)];
                let first = piece(&context, &block, &cell, range).ok_or(unproved)?;
                let mut stack = vec![(first, 0)];
                while let Some((p, depth)) = stack.pop() {
                    if p.outside() {
                        continue;
                    }
                    nodes += 1;
                    let bound = p.bound(order);
                    // Narrower ranges sharpen the reported bound. Up to a
                    // fixed depth, ask for a clear margin first.
                    let enough = depth >= 6 || (depth >= 2 && bound.within(1e-3));
                    if enough && bound.within_gates() {
                        total.merge(bound);
                        continue;
                    }
                    if depth >= MAX_DEPTH || nodes >= MAX_NODES {
                        return Err(Refusal::Bound(bound));
                    }
                    let [left, right] = p.split();
                    stack.push((right, depth + 1));
                    stack.push((left, depth + 1));
                }
            }
        }
        if !covered {
            return Err(unproved);
        }
    }
    if !any_block {
        return Err(unproved);
    }
    Ok(total)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interval_operations_enclose_exact_values_and_poison_invalid_ones() {
        let third = ONE.div(I::point(3.));
        assert!(third.lo < third.hi && third.lo <= 1. / 3. && 1. / 3. <= third.hi);
        // 0.1 + 0.2 is not 0.3 in f64; the exact sum of the stored values
        // 0.3000000000000000166 lies strictly between neighbors.
        let s = I::point(0.1) + I::point(0.2);
        assert!(s.lo <= 0.3 && s.hi >= 0.30000000000000004);
        assert!(ONE.div(I { lo: -1., hi: 1. }).hi.is_infinite());
        assert!((I::point(1e200) * I::point(1e200)).lo.is_infinite());
        assert!((WHOLE * ZERO).hi.is_infinite());
        assert!(I::point(f64::NAN).hi.is_infinite());
        assert!((WHOLE - WHOLE).lo.is_infinite());
        let failed = SegmentContinuityBound {
            position_mm: f64::NAN,
            ..SegmentContinuityBound::new(0)
        };
        assert!(!failed.within_gates());
    }

    #[test]
    fn binomials_are_exact_integers_with_outward_conversion() {
        assert_eq!(binomial(52, 26), Some(495_918_532_948_104));
        assert_eq!(binomial(5, 6), None);
        for n in [51, 52, 53, 60] {
            for k in 1..n {
                let c = binomial(n, k).unwrap();
                // Pascal's rule, exact in integers.
                let p = binomial(n - 1, k - 1).unwrap() + binomial(n - 1, k).unwrap();
                assert_eq!(c, p);
                let i = integer(Some(c));
                if c < 1 << 53 {
                    assert!(i.lo == i.hi && i.lo as u128 == c);
                }
                assert!(i.lo as u128 <= c && c <= i.hi as u128);
            }
        }
        // A binomial that no binary64 represents is enclosed strictly.
        let c = binomial(61, 30).unwrap();
        assert!(c > 1 << 53 && c as f64 as u128 != c);
        let i = integer(Some(c));
        assert!((i.lo as u128) < c && c < i.hi as u128);
        assert_eq!(binomial(400, 200), None);
        assert!(integer(None).hi.is_infinite() && integer(Some(u128::MAX)).hi >= 2_f64.powi(128));
    }

    #[test]
    fn proof_degree_is_checked_at_its_limit_and_on_overflow() {
        // 3 + 7*7 = 52: arc 7, identity, support (3, 4).
        assert_eq!(proof_degree(2, 7, 1, [3, 4]), Some(51));
        assert_eq!(proof_degree(3, 7, 1, [3, 4]), Some(52));
        assert_eq!(proof_degree(4, 7, 1, [3, 4]), None);
        // Worst curved case that is provable: edge 12, arc 2, map 6 or 2.
        assert_eq!(proof_degree(12, 2, 2, [2, 1]), Some(24));
        assert_eq!(proof_degree(12, 2, 6, [2, 1]), Some(48));
        assert_eq!(proof_degree(12, 12, 6, [6, 6]), None);
        for huge in [
            proof_degree(1, usize::MAX, 2, [1, 1]),
            proof_degree(1, 1, 1, [usize::MAX, 1]),
            proof_degree(usize::MAX, 1, 1, [1, 1]),
        ] {
            assert_eq!(huge, None);
        }
    }

    #[test]
    fn bernstein_product_at_the_limit_encloses_a_closed_form() {
        // t^26 * (1 - t)^26 has one nonzero coefficient, 1 / C(52, 26).
        let mut a = vec![ZERO; 27];
        let mut b = vec![ZERO; 27];
        a[26] = ONE;
        b[0] = ONE;
        let p = product(&a, &b);
        let c = 1. / 495_918_532_948_104.;
        assert!(p[26].lo <= c && c <= p[26].hi && p[26].hi - p[26].lo < 1e-14 * c);
        assert!(p.iter().enumerate().all(|(i, x)| i == 26 || x.is_zero()));
    }

    #[test]
    fn bernstein_product_and_restriction_enclose_closed_forms() {
        // (1 + 2t)(3 - t) = 3 + 5t - 2t^2, Bernstein [3, 5.5, 6].
        let p = |v: &[f64]| -> Poly { v.iter().map(|x| I::point(*x)).collect() };
        let q = product(&p(&[1., 3.]), &p(&[3., 2.]));
        for (x, k) in q.iter().zip([3., 5.5, 6.]) {
            assert!(x.lo <= k && k <= x.hi && x.hi - x.lo < 1e-14);
        }
        // t^2 on [1/4, 3/4]: [1/16, 3/16, 9/16].
        let r = restrict(&p(&[0., 0., 1.]), I::point(0.25), I::point(0.75));
        for (x, k) in r.iter().zip([0.0625, 0.1875, 0.5625]) {
            assert!(x.lo <= k && k <= x.hi);
        }
    }
}
