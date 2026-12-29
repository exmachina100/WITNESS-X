//! Bounded certificate for a V-transverse polynomial bridge whose
//! projected normal is nonnegative, strictly positive in the open
//! transverse interval, but can be zero on the two selected edges.
//! This is NOT a relaxation of any existing projected-normal guard.
//! Exact signs establish interior monotonicity; outward interval
//! subdivision establishes a positive spatial Jacobian bound even at
//! both projected-degenerate boundaries.
use crate::{nurbs::Surface, Error, Point};
use std::cmp::Ordering;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BridgeRegularityCertificate {
    /// A valid nonnegative bound in the original reference direction.
    /// Unlike the strict graph certificate this can equal zero.
    pub projected_normal_lower_bound: f64,
    /// Strict lower bound on |S_u x S_v| in original native parameters.
    pub spatial_normal_lower_bound: f64,
    /// Exact projected normal identically zero on VMin/VMax.
    pub zero_projected_normal_on_v_edges: [bool; 2],
    pub projected_pairs: usize,
    pub spatial_pairs: usize,
    pub spatial_subcells: usize,
}

// A finite binary64 is a signed integer significand times a power of 2.
// Every determinant below consists of at most 24 triple products of
// original binary64 coordinates. The exponent range of those products
// is -3222..2913, with at most 159 significand bits and 5 carry bits.
// 100 u64 limbs therefore cover the exact sum, including subnormals.
const LIMBS: usize = 100;
const MIN_EXP: i32 = -3222;
type Integer = [u64; LIMBS];

fn dyadic(x: f64) -> (bool, u64, i32) {
    let bits = x.to_bits();
    let exponent = ((bits >> 52) & 0x7ff) as i32;
    let significand = bits & ((1u64 << 52) - 1);
    if exponent == 0 {
        (bits >> 63 != 0, significand, -1074)
    } else {
        (
            bits >> 63 != 0,
            significand | (1u64 << 52),
            exponent - 1023 - 52,
        )
    }
}
fn add_word(out: &mut Integer, mut i: usize, mut value: u64) {
    while value != 0 {
        let (sum, carry) = out[i].overflowing_add(value);
        out[i] = sum;
        value = u64::from(carry);
        i += 1;
    }
}
fn add_product(pos: &mut Integer, neg: &mut Integer, x: f64, y: f64, z: f64, minus: bool) {
    let (xs, a, ea) = dyadic(x);
    let (ys, b, eb) = dyadic(y);
    let (zs, c, ec) = dyadic(z);
    if a == 0 || b == 0 || c == 0 {
        return;
    }
    let ab = a as u128 * b as u128;
    let low = (ab as u64) as u128 * c as u128;
    let high = ((ab >> 64) as u64) as u128 * c as u128 + (low >> 64);
    let words = [low as u64, high as u64, (high >> 64) as u64];
    let shift = (ea + eb + ec - MIN_EXP) as usize;
    let dest = if xs ^ ys ^ zs ^ minus { neg } else { pos };
    let base = shift / 64;
    let bits = shift % 64;
    for (i, word) in words.into_iter().enumerate() {
        add_word(dest, base + i, word << bits);
        if bits != 0 {
            add_word(dest, base + i + 1, word >> (64 - bits));
        }
    }
}

/// Exact sign of ((a1-a0) x (b1-b0)) dot n, for finite binary64
/// inputs, expanding original coordinates instead of rounded differences.
/// No epsilon ever turns a genuinely negative coefficient into zero.
fn determinant(a: [Point; 2], b: [Point; 2], n: Point) -> Ordering {
    let mut pos = [0; LIMBS];
    let mut neg = [0; LIMBS];
    for (i, j, k, odd) in [
        (0, 1, 2, false),
        (1, 2, 0, false),
        (2, 0, 1, false),
        (0, 2, 1, true),
        (2, 1, 0, true),
        (1, 0, 2, true),
    ] {
        for (ia, x) in a.iter().enumerate() {
            for (ib, y) in b.iter().enumerate() {
                add_product(&mut pos, &mut neg, x[i], y[j], n[k], odd ^ (ia != ib));
            }
        }
    }
    pos.iter().rev().cmp(neg.iter().rev())
}

#[derive(Clone, Copy)]
struct Interval {
    lo: f64,
    hi: f64,
}
impl Interval {
    fn point(x: f64) -> Self {
        Self { lo: x, hi: x }
    }
    fn wide() -> Self {
        Self {
            lo: f64::NEG_INFINITY,
            hi: f64::INFINITY,
        }
    }
    fn rounded(lo: f64, hi: f64) -> Self {
        if lo.is_finite() && hi.is_finite() {
            Self {
                lo: lo.next_down(),
                hi: hi.next_up(),
            }
        } else {
            Self::wide()
        }
    }
    fn add(self, b: Self) -> Self {
        Self::rounded(self.lo + b.lo, self.hi + b.hi)
    }
    fn sub(self, b: Self) -> Self {
        Self::rounded(self.lo - b.hi, self.hi - b.lo)
    }
    fn mul(self, b: Self) -> Self {
        let x = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        if x.iter().any(|v| !v.is_finite()) {
            return Self::wide();
        }
        Self::rounded(
            x.into_iter().fold(f64::INFINITY, f64::min),
            x.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }
    fn half(self) -> Self {
        self.mul(Self::point(0.5))
    }
    fn center(self) -> f64 {
        0.5 * self.lo + 0.5 * self.hi
    }
    fn abs_max(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
}
type IPoint = [Interval; 3];
fn derivative(pair: [Point; 2], degree: usize) -> IPoint {
    std::array::from_fn(|k| {
        if pair[0][k] == pair[1][k] {
            Interval::point(0.)
        } else {
            Interval::point(pair[1][k])
                .sub(Interval::point(pair[0][k]))
                .mul(Interval::point(degree as f64))
        }
    })
}
fn cross(a: IPoint, b: IPoint) -> IPoint {
    [
        a[1].mul(b[2]).sub(a[2].mul(b[1])),
        a[2].mul(b[0]).sub(a[0].mul(b[2])),
        a[0].mul(b[1]).sub(a[1].mul(b[0])),
    ]
}
fn dot(a: IPoint, b: Point) -> Interval {
    a[0].mul(Interval::point(b[0]))
        .add(a[1].mul(Interval::point(b[1])))
        .add(a[2].mul(Interval::point(b[2])))
}
fn l1(v: IPoint) -> f64 {
    Interval::point(v[0].abs_max())
        .add(Interval::point(v[1].abs_max()))
        .add(Interval::point(v[2].abs_max()))
        .hi
}
fn split_v(net: &[IPoint], nu: usize, nv: usize) -> (Vec<IPoint>, Vec<IPoint>) {
    let zero = [Interval::point(0.); 3];
    let mut a = vec![zero; net.len()];
    let mut b = a.clone();
    for i in 0..nu {
        let mut work: Vec<_> = (0..nv).map(|j| net[j * nu + i]).collect();
        a[i] = work[0];
        b[(nv - 1) * nu + i] = work[nv - 1];
        for depth in 1..nv {
            for j in 0..nv - depth {
                work[j] = std::array::from_fn(|k| work[j][k].half().add(work[j + 1][k].half()));
            }
            a[depth * nu + i] = work[0];
            b[(nv - 1 - depth) * nu + i] = work[nv - 1 - depth];
        }
    }
    (a, b)
}

fn cone(a: &[IPoint], b: &[IPoint]) -> Option<f64> {
    let mean = |net: &[IPoint]| -> Point {
        std::array::from_fn(|k| net.iter().map(|p| p[k].center() / net.len() as f64).sum())
    };
    let mut direction = crate::cross(mean(a), mean(b));
    let scale = direction.iter().fold(0.0_f64, |s, x| s.max(x.abs()));
    if !scale.is_finite() || scale <= 0. {
        return None;
    }
    for k in &mut direction {
        *k /= scale;
    }
    let length = l1(direction.map(Interval::point));
    if !length.is_finite() || length <= 0. {
        return None;
    }
    let mut bound = f64::INFINITY;
    for &u in a {
        for &v in b {
            let projected = dot(cross(u, v), direction).lo;
            let lower = (projected / length).next_down();
            let margin = Interval::point(l1(u))
                .mul(Interval::point(l1(v)))
                .mul(Interval::point(1e-12))
                .hi;
            if !lower.is_finite() || !margin.is_finite() || lower <= margin {
                return None;
            }
            bound = bound.min(lower);
        }
    }
    Some(bound)
}
struct Cell {
    du: Vec<IPoint>,
    dv: Vec<IPoint>,
    depth: usize,
}
fn spatial(
    du: Vec<IPoint>,
    dv: Vec<IPoint>,
    p: usize,
    q: usize,
) -> Result<(f64, usize, usize), Error> {
    let pairs_per_cell = du.len() * dv.len();
    let mut stack = vec![Cell { du, dv, depth: 0 }];
    let mut pairs = 0;
    let mut cells = 0;
    let mut lower = f64::INFINITY;
    while let Some(cell) = stack.pop() {
        pairs += pairs_per_cell;
        if pairs > 262_144 {
            return Err(Error::ConstraintViolation);
        }
        if let Some(bound) = cone(&cell.du, &cell.dv) {
            lower = lower.min(bound);
            cells += 1;
        } else {
            if cell.depth >= 8 {
                return Err(Error::ConstraintViolation);
            }
            // Subdivide derivative Bernstein fields directly, retaining
            // the original derivative scaling in every child. Outward
            // intervals account for every split rounding operation.
            let (u0, u1) = split_v(&cell.du, p, q + 1);
            let (v0, v1) = split_v(&cell.dv, p + 1, q);
            stack.push(Cell {
                du: u1,
                dv: v1,
                depth: cell.depth + 1,
            });
            stack.push(Cell {
                du: u0,
                dv: v0,
                depth: cell.depth + 1,
            });
        }
    }
    if !lower.is_finite() || lower <= 0. {
        return Err(Error::ConstraintViolation);
    }
    Ok((lower, pairs, cells))
}

/// Certify a single-span positive polynomial bridge, U along the edge
/// and V across it, including projection-degenerate selected V edges.
/// All exact projected control-vector determinants must be nonnegative;
/// for every along derivative control and every U column, at least one
/// transverse derivative row must be strictly positive. Consequently
/// the projected normal is strictly positive for all 0 < normalized V
/// < 1, and the linear transverse projection defined by the first
/// along derivative and reference direction is strictly increasing in
/// that interval for each U. Separately, validate a uniform positive
/// lower bound on the spatial Jacobian via rigorous rounded intervals.
/// Does not certify arbitrary surface injectivity or rational supports.
pub fn certify_boundary_degenerate_bridge(
    surface: &Surface,
    normal_direction: Point,
) -> Result<BridgeRegularityCertificate, Error> {
    let (u, v) = surface.axes();
    let p = u.degree();
    let q = v.degree();
    if p > 6
        || q > 6
        || u.pole_count() != p + 1
        || v.pole_count() != q + 1
        || surface.weights().iter().any(|w| *w != 1.)
        || !normal_direction.iter().all(|x| x.is_finite())
        || normal_direction.iter().all(|x| *x == 0.)
    {
        return Err(Error::InvalidInput);
    }
    let poles = surface.poles();
    let mut du = vec![];
    let mut dv = vec![];
    for j in 0..=q {
        for i in 0..p {
            let k = j * (p + 1) + i;
            du.push([poles[k], poles[k + 1]]);
        }
    }
    for j in 0..q {
        for i in 0..=p {
            let k = j * (p + 1) + i;
            dv.push([poles[k], poles[k + p + 1]]);
        }
    }
    let mut zero = [true; 2];
    for (a_index, &a) in du.iter().enumerate() {
        for i in 0..=p {
            let mut positive = false;
            for j in 0..q {
                let sign = determinant(a, dv[j * (p + 1) + i], normal_direction);
                if sign == Ordering::Less {
                    return Err(Error::ConstraintViolation);
                }
                if sign == Ordering::Greater {
                    positive = true;
                    if a_index / p == 0 && j == 0 {
                        zero[0] = false;
                    }
                    if a_index / p == q && j == q - 1 {
                        zero[1] = false;
                    }
                }
            }
            if !positive {
                return Err(Error::ConstraintViolation);
            }
        }
    }
    let projected_pairs = du.len() * dv.len();
    let u_derivatives = du.into_iter().map(|d| derivative(d, p)).collect();
    let v_derivatives = dv.into_iter().map(|d| derivative(d, q)).collect();
    let (bound, spatial_pairs, spatial_subcells) = spatial(u_derivatives, v_derivatives, p, q)?;
    let extent = |axis: &crate::nurbs::Axis| {
        let [a, b] = axis.domain();
        Interval::point(b).sub(Interval::point(a))
    };
    let product = extent(u).mul(extent(v)).hi;
    let native_lower = (bound / product).next_down();
    if !native_lower.is_finite() || native_lower <= 0. {
        return Err(Error::ConstraintViolation);
    }
    Ok(BridgeRegularityCertificate {
        projected_normal_lower_bound: 0.,
        spatial_normal_lower_bound: native_lower,
        zero_projected_normal_on_v_edges: zero,
        projected_pairs,
        spatial_pairs,
        spatial_subcells,
    })
}

/// Exact parallelism of differences of finite binary64 points, including
/// a zero difference. Used by direct vertical-wall Hermite admission.
pub(super) fn parallel_differences(a: [Point; 2], b: [Point; 2]) -> bool {
    [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]
        .into_iter()
        .all(|n| determinant(a, b, n) == Ordering::Equal)
}
