//! Exact bounded conic SSI for common affine graph projections.
//! All admission, polynomial coefficients and topology predicates use checked
//! exact dyadic arithmetic on original stored poles. Outward floating interval
//! evaluation is used only for reported root/parameter/world enclosures.
use crate::{nurbs::Surface, Point};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum QuadraticUnresolved {
    UnsupportedProfile,
    UnsupportedProjection,
    NotQuadratic,
    NonElliptic,
    BoundaryOrClipped,
    ArithmeticLimit,
    InvalidSample,
}
impl std::fmt::Display for QuadraticUnresolved {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "quadratic graph SSI: {self:?}")
    }
}
impl std::error::Error for QuadraticUnresolved {}
type R<T> = Result<T, QuadraticUnresolved>;
const ARITH: QuadraticUnresolved = QuadraticUnresolved::ArithmeticLimit;

/// Exact signed integer times 2^exponent; checked bounded storage.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ExactDyadic {
    significand: i128,
    exponent: i32,
}
type D = ExactDyadic;
impl D {
    const ZERO: Self = Self {
        significand: 0,
        exponent: 0,
    };
    const ONE: Self = Self {
        significand: 1,
        exponent: 0,
    };
    fn new(n: i128, e: i32) -> R<Self> {
        if n == 0 {
            return Ok(Self::ZERO);
        }
        let k = n.trailing_zeros();
        Ok(Self {
            significand: n >> k,
            exponent: e.checked_add(k as i32).ok_or(ARITH)?,
        })
    }
    fn from_float(x: f64) -> R<Self> {
        if !x.is_finite() {
            return Err(ARITH);
        }
        let bits = x.to_bits();
        let exp = ((bits >> 52) & 2047) as i32;
        let frac = bits & ((1_u64 << 52) - 1);
        let n = if exp == 0 { frac } else { frac | (1_u64 << 52) } as i128;
        Self::new(
            if bits >> 63 != 0 { -n } else { n },
            if exp == 0 { -1074 } else { exp - 1023 - 52 },
        )
    }
    fn add(self, b: Self) -> R<Self> {
        if self.significand == 0 {
            return Ok(b);
        }
        if b.significand == 0 {
            return Ok(self);
        }
        let e = self.exponent.min(b.exponent);
        let shift = |x: Self| -> R<i128> {
            let k = x.exponent.checked_sub(e).ok_or(ARITH)?;
            if !(0..127).contains(&k) {
                return Err(ARITH);
            }
            x.significand.checked_mul(1_i128 << k).ok_or(ARITH)
        };
        Self::new(shift(self)?.checked_add(shift(b)?).ok_or(ARITH)?, e)
    }
    fn neg(self) -> R<Self> {
        Self::new(self.significand.checked_neg().ok_or(ARITH)?, self.exponent)
    }
    fn sub(self, b: Self) -> R<Self> {
        self.add(b.neg()?)
    }
    fn mul(self, b: Self) -> R<Self> {
        Self::new(
            self.significand.checked_mul(b.significand).ok_or(ARITH)?,
            self.exponent.checked_add(b.exponent).ok_or(ARITH)?,
        )
    }
    fn twice(self) -> R<Self> {
        Self::new(self.significand, self.exponent.checked_add(1).ok_or(ARITH)?)
    }
    fn half(self) -> R<Self> {
        Self::new(self.significand, self.exponent.checked_sub(1).ok_or(ARITH)?)
    }
    fn sign(self) -> i128 {
        self.significand.signum()
    }
    fn interval(self) -> R<I> {
        if self.significand == 0 {
            return Ok(I::ZERO);
        }
        if !(-1022..=1023).contains(&self.exponent) {
            return Err(ARITH);
        }
        let scale = 2_f64.powi(self.exponent);
        let n = self.significand as f64;
        let p = n * scale;
        if p.is_finite() && Self::from_float(p)? == self {
            return I::point(p);
        }
        I::out(n, n)?.mul(I::point(scale)?)
    }
    pub fn significand(self) -> i128 {
        self.significand
    }
    pub fn exponent(self) -> i32 {
        self.exponent
    }
}

/// Exact ratio of dyadic numbers with positive denominator.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ExactRatio {
    numerator: D,
    denominator: D,
}
impl ExactRatio {
    fn new(numerator: D, denominator: D) -> R<Self> {
        if denominator.sign() <= 0 {
            return Err(ARITH);
        }
        Ok(Self {
            numerator,
            denominator,
        })
    }
    fn integer(x: D) -> Self {
        Self {
            numerator: x,
            denominator: D::ONE,
        }
    }
    fn strictly_unit(self) -> R<bool> {
        Ok(self.numerator.sign() > 0 && self.denominator.sub(self.numerator)?.sign() > 0)
    }
    fn cmp(self, b: Self) -> R<i128> {
        Ok(self
            .numerator
            .mul(b.denominator)?
            .sub(b.numerator.mul(self.denominator)?)?
            .sign())
    }
    fn interval(self) -> R<I> {
        self.numerator
            .interval()?
            .div_pos(self.denominator.interval()?)
    }
    pub fn sign(self) -> i128 {
        self.numerator.sign()
    }
    pub fn numerator(self) -> ExactDyadic {
        self.numerator
    }
    pub fn denominator(self) -> ExactDyadic {
        self.denominator
    }
    pub fn enclosure(self) -> R<[f64; 2]> {
        Ok(self.interval()?.range())
    }
}
#[derive(Clone, Copy)]
struct I {
    lo: f64,
    hi: f64,
}
impl I {
    const ZERO: Self = Self { lo: 0., hi: 0. };
    fn new(lo: f64, hi: f64) -> R<Self> {
        if lo.is_finite() && hi.is_finite() && lo <= hi {
            Ok(Self { lo, hi })
        } else {
            Err(ARITH)
        }
    }
    fn point(x: f64) -> R<Self> {
        Self::new(x, x)
    }
    fn out(lo: f64, hi: f64) -> R<Self> {
        Self::new(lo.next_down(), hi.next_up())
    }
    fn zero(self) -> bool {
        self.lo == 0. && self.hi == 0.
    }
    fn add(self, b: Self) -> R<Self> {
        if self.zero() {
            Ok(b)
        } else if b.zero() {
            Ok(self)
        } else {
            Self::out(self.lo + b.lo, self.hi + b.hi)
        }
    }
    fn neg(self) -> Self {
        Self {
            lo: -self.hi,
            hi: -self.lo,
        }
    }
    fn sub(self, b: Self) -> R<Self> {
        if self.lo == self.hi && b.lo == b.hi && self.lo == b.lo {
            Ok(Self::ZERO)
        } else {
            self.add(b.neg())
        }
    }
    fn mul(self, b: Self) -> R<Self> {
        if self.zero() || b.zero() {
            return Ok(Self::ZERO);
        }
        let w = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        Self::out(
            w.into_iter().fold(f64::INFINITY, f64::min),
            w.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }
    fn div_pos(self, b: Self) -> R<Self> {
        if b.lo <= 0. {
            Err(ARITH)
        } else {
            self.mul(Self::out(1. / b.hi, 1. / b.lo)?)
        }
    }
    fn sqrt_positive(self) -> R<Self> {
        if self.hi < 0. {
            Err(ARITH)
        } else {
            Self::new(
                self.lo.max(0.).sqrt().next_down().max(0.),
                self.hi.sqrt().next_up(),
            )
        }
    }
    fn range(self) -> [f64; 2] {
        [self.lo, self.hi]
    }
    fn unit(self) -> R<Self> {
        Self::new(self.lo.max(0.), self.hi.min(1.))
    }
}

/// Center of a conic in both native charts. For an ellipse the center is
/// not a point of the intersection; no common world-point claim is made.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PairedParameterEnclosure {
    pub normalized_uv: [[f64; 2]; 2],
    pub a_uv: [[f64; 2]; 2],
    pub b_uv: [[f64; 2]; 2],
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PairedRootEnclosure {
    pub normalized_uv: [[f64; 2]; 2],
    pub a_uv: [[f64; 2]; 2],
    pub b_uv: [[f64; 2]; 2],
    pub world_xyz_mm: [[f64; 2]; 3],
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Map {
    perm: [usize; 2],
    flips: [bool; 2],
}
impl Map {
    const ID: Self = Self {
        perm: [0, 1],
        flips: [false, false],
    };
    fn index(self, ij: [usize; 2]) -> usize {
        let q: [usize; 2] = std::array::from_fn(|k| {
            if self.flips[k] {
                2 - ij[self.perm[k]]
            } else {
                ij[self.perm[k]]
            }
        });
        q[0] + 3 * q[1]
    }
    fn native(self, uv: [I; 2], domains: [[f64; 2]; 2]) -> R<[[f64; 2]; 2]> {
        let mut out = [[0.; 2]; 2];
        for k in 0..2 {
            let mut t = uv[self.perm[k]];
            if self.flips[k] {
                t = I::point(1.)?.sub(t)?.unit()?;
            }
            let [lo, hi] = domains[k];
            let q = I::point(lo)?.add(I::point(hi)?.sub(I::point(lo)?)?.mul(t)?)?;
            out[k] = [q.lo.max(lo), q.hi.min(hi)];
        }
        Ok(out)
    }
}

/// Exact oriented height polynomial A*u²+B*u*v+C*v²+D*u+E*v+F.
/// Positive-definite orientation is chosen algebraically. All coordinates
/// are normalized to the first original support's native chart.
#[derive(Clone, Debug, PartialEq)]
pub struct ExactConic {
    coeff: [D; 6],
    orientation: i8,
    projection_axes: [usize; 2],
    height_axis: usize,
    center: [ExactRatio; 2],
    domains: [[[f64; 2]; 2]; 2],
    map_b: Map,
    poles_a: [Point; 9],
}
impl ExactConic {
    pub fn coefficients(&self) -> [ExactDyadic; 6] {
        self.coeff
    }
    /// Coordinates of the common affine world projection.
    pub fn projection_axes(&self) -> [usize; 2] {
        self.projection_axes
    }
    /// Remaining coordinate along which graph height differs.
    pub fn height_axis(&self) -> usize {
        self.height_axis
    }
    /// +1 if oriented height equals A minus B along height_axis, otherwise -1.
    pub fn orientation(&self) -> i8 {
        self.orientation
    }
    pub fn exact_center(&self) -> [ExactRatio; 2] {
        self.center
    }
    fn sample(&self, uv: [I; 2]) -> R<PairedRootEnclosure> {
        let uv = [uv[0].unit()?, uv[1].unit()?];
        let lerp = |a: I, b: I, t: I| a.add(b.sub(a)?.mul(t)?);
        let bez2 = |p: [I; 3], t: I| lerp(lerp(p[0], p[1], t)?, lerp(p[1], p[2], t)?, t);
        let mut world = [[0.; 2]; 3];
        for (k, range) in world.iter_mut().enumerate() {
            let mut row = [I::ZERO; 3];
            for (j, v) in row.iter_mut().enumerate() {
                let p = [
                    I::point(self.poles_a[3 * j][k])?,
                    I::point(self.poles_a[3 * j + 1][k])?,
                    I::point(self.poles_a[3 * j + 2][k])?,
                ];
                *v = bez2(p, uv[0])?;
            }
            *range = bez2(row, uv[1])?.range();
        }
        Ok(PairedRootEnclosure {
            normalized_uv: uv.map(I::range),
            a_uv: Map::ID.native(uv, self.domains[0])?,
            b_uv: self.map_b.native(uv, self.domains[1])?,
            world_xyz_mm: world,
        })
    }
    fn center_uv(&self) -> R<[I; 2]> {
        Ok([
            self.center[0].interval()?.unit()?,
            self.center[1].interval()?.unit()?,
        ])
    }
    fn center_parameters(&self) -> R<PairedParameterEnclosure> {
        let uv = self.center_uv()?;
        Ok(PairedParameterEnclosure {
            normalized_uv: uv.map(I::range),
            a_uv: Map::ID.native(uv, self.domains[0])?,
            b_uv: self.map_b.native(uv, self.domains[1])?,
        })
    }
    /// Exact discriminant sign at the given *stored* normalized u.
    /// A closed ellipse or isolated interior tangency has all real roots
    /// in the admitted domain. Returned v and world coordinates enclose
    /// actual algebraic roots, never a tolerance-fit zero.
    pub fn roots_at_normalized_u(&self, u: f64) -> R<Vec<PairedRootEnclosure>> {
        if !u.is_finite() || !(0.0..=1.0).contains(&u) {
            return Err(QuadraticUnresolved::InvalidSample);
        }
        let x = D::from_float(u)?;
        let [a, b, c, d, e, f] = self.coeff;
        let linear = b.mul(x)?.add(e)?;
        let constant = a.mul(x)?.mul(x)?.add(d.mul(x)?)?.add(f)?;
        let disc = linear
            .mul(linear)?
            .sub(c.mul(constant)?.twice()?.twice()?)?;
        if disc.sign() < 0 {
            return Ok(vec![]);
        }
        let den = c.twice()?.interval()?;
        let l = linear.neg()?.interval()?;
        if disc.sign() == 0 {
            return Ok(vec![self.sample([I::point(u)?, l.div_pos(den)?])?]);
        }
        let root = disc.interval()?.sqrt_positive()?;
        let lower = l.sub(root)?.div_pos(den)?.unit()?;
        let upper = l.add(root)?.div_pos(den)?.unit()?;
        if lower.hi >= upper.lo {
            return Err(ARITH);
        }
        Ok(vec![
            self.sample([I::point(u)?, lower])?,
            self.sample([I::point(u)?, upper])?,
        ])
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum QuadraticGraphProof {
    /// Positive exact height at matching projection points (not world
    /// Euclidean distance). May be a global lower bound.
    Disjoint {
        minimum_oriented_height_mm: ExactRatio,
    },
    IsolatedTangency {
        conic: ExactConic,
        center: PairedRootEnclosure,
    },
    ClosedEllipse {
        conic: ExactConic,
        center: PairedParameterEnclosure,
    },
    Unresolved {
        reason: QuadraticUnresolved,
    },
}

fn profile(s: &Surface) -> R<()> {
    let [u, v] = [s.axes().0, s.axes().1];
    let w = s.weights();
    if u.degree() != 2
        || v.degree() != 2
        || u.pole_count() != 3
        || v.pole_count() != 3
        || s.poles().len() != 9
        || w.len() != 9
        || w[0] <= 0.
        || w.iter().any(|&x| x != w[0])
    {
        return Err(QuadraticUnresolved::UnsupportedProfile);
    }
    Ok(())
}
fn projection(s: &Surface, axes: [usize; 2]) -> R<()> {
    let p = s.poles();
    let mut dp = [[D::ZERO; 2]; 2];
    for (k, q) in dp.iter_mut().enumerate() {
        let idx = if k == 0 { 2 } else { 6 };
        for (j, &axis) in axes.iter().enumerate() {
            q[j] = D::from_float(p[idx][axis])?.sub(D::from_float(p[0][axis])?)?;
        }
    }
    if dp[0][0].mul(dp[1][1])?.sub(dp[0][1].mul(dp[1][0])?)?.sign() == 0 {
        return Err(QuadraticUnresolved::UnsupportedProjection);
    }
    let factors = [D::ZERO, D::ONE.half()?, D::ONE];
    for j in 0..3 {
        for i in 0..3 {
            for (k, &axis) in axes.iter().enumerate() {
                let expected = D::from_float(p[0][axis])?
                    .add(dp[0][k].mul(factors[i])?)?
                    .add(dp[1][k].mul(factors[j])?)?;
                if expected != D::from_float(p[i + 3 * j][axis])? {
                    return Err(QuadraticUnresolved::UnsupportedProjection);
                }
            }
        }
    }
    Ok(())
}
fn matching_map(a: &Surface, b: &Surface, axes: [usize; 2]) -> R<Map> {
    for perm in [[0, 1], [1, 0]] {
        for f0 in [false, true] {
            for f1 in [false, true] {
                let m = Map {
                    perm,
                    flips: [f0, f1],
                };
                if (0..3).all(|j| {
                    (0..3).all(|i| {
                        axes.iter()
                            .all(|&k| a.poles()[i + 3 * j][k] == b.poles()[m.index([i, j])][k])
                    })
                }) {
                    return Ok(m);
                }
            }
        }
    }
    Err(QuadraticUnresolved::UnsupportedProjection)
}
fn bern2(p: [D; 3]) -> R<[D; 3]> {
    Ok([
        p[0],
        p[1].sub(p[0])?.twice()?,
        p[0].sub(p[1].twice()?)?.add(p[2])?,
    ])
}
fn coefficients(a: &Surface, b: &Surface, m: Map, height: usize) -> R<[D; 6]> {
    let mut rows = [[D::ZERO; 3]; 3];
    for (j, r) in rows.iter_mut().enumerate() {
        let mut h = [D::ZERO; 3];
        for (i, v) in h.iter_mut().enumerate() {
            *v = D::from_float(a.poles()[i + 3 * j][height])?
                .sub(D::from_float(b.poles()[m.index([i, j])][height])?)?;
        }
        *r = bern2(h)?;
    }
    let mut power = [[D::ZERO; 3]; 3]; // indexed by u power, v power
    for (i, p) in power.iter_mut().enumerate() {
        *p = bern2([rows[0][i], rows[1][i], rows[2][i]])?;
    }
    if (0..3).any(|i| (0..3).any(|j| i + j > 2 && power[i][j].sign() != 0)) {
        return Err(QuadraticUnresolved::NotQuadratic);
    }
    Ok([
        power[2][0],
        power[1][1],
        power[0][2],
        power[1][0],
        power[0][1],
        power[0][0],
    ])
}
fn edge_min(a: D, b: D, c: D) -> R<ExactRatio> {
    if a.sign() <= 0 {
        return Err(QuadraticUnresolved::NonElliptic);
    }
    if b.sign() >= 0 {
        return Ok(ExactRatio::integer(c));
    }
    if b.add(a.twice()?)?.sign() <= 0 {
        return Ok(ExactRatio::integer(a.add(b)?.add(c)?));
    }
    let den = a.twice()?.twice()?;
    ExactRatio::new(den.mul(c)?.sub(b.mul(b)?)?, den)
}
fn prove(a: &Surface, b: &Surface) -> R<QuadraticGraphProof> {
    profile(a)?;
    profile(b)?;
    let mut selected = None;
    let mut proof_failure = QuadraticUnresolved::UnsupportedProjection;
    for (axes, height) in [([0, 1], 2), ([0, 2], 1), ([1, 2], 0)] {
        let trial = projection(a, axes)
            .and_then(|()| projection(b, axes))
            .and_then(|()| matching_map(a, b, axes));
        match trial {
            Ok(m) => {
                selected = Some((axes, height, m));
                break;
            }
            Err(QuadraticUnresolved::ArithmeticLimit) => proof_failure = ARITH,
            Err(_) => (),
        }
    }
    let (projection_axes, height_axis, m) = selected.ok_or(proof_failure)?;
    let mut coeff = coefficients(a, b, m, height_axis)?;
    let orientation = if coeff[0].sign() < 0 {
        for c in &mut coeff {
            *c = c.neg()?;
        }
        -1
    } else {
        1
    };
    let [a0, b0, c0, d, e, f] = coeff;
    let det = a0.mul(c0)?.twice()?.twice()?.sub(b0.mul(b0)?)?;
    if a0.sign() <= 0 || c0.sign() <= 0 || det.sign() <= 0 {
        return Err(QuadraticUnresolved::NonElliptic);
    }
    let un = b0.mul(e)?.sub(c0.mul(d)?.twice()?)?;
    let vn = b0.mul(d)?.sub(a0.mul(e)?.twice()?)?;
    let center = [ExactRatio::new(un, det)?, ExactRatio::new(vn, det)?];
    let sub = c0
        .mul(d)?
        .mul(d)?
        .sub(b0.mul(d)?.mul(e)?)?
        .add(a0.mul(e)?.mul(e)?)?;
    let min = ExactRatio::new(f.mul(det)?.sub(sub)?, det)?;
    if min.sign() > 0 {
        return Ok(QuadraticGraphProof::Disjoint {
            minimum_oriented_height_mm: min,
        });
    }
    let interior = center[0].strictly_unit()? && center[1].strictly_unit()?;
    let edge = [
        edge_min(c0, e, f)?,
        edge_min(c0, b0.add(e)?, a0.add(d)?.add(f)?)?,
        edge_min(a0, d, f)?,
        edge_min(a0, b0.add(d)?, c0.add(e)?.add(f)?)?,
    ];
    let mut edge_best = edge[0];
    for q in edge.into_iter().skip(1) {
        if q.cmp(edge_best)? < 0 {
            edge_best = q;
        }
    }
    if !interior {
        if edge_best.sign() > 0 {
            return Ok(QuadraticGraphProof::Disjoint {
                minimum_oriented_height_mm: edge_best,
            });
        }
        return Err(QuadraticUnresolved::BoundaryOrClipped);
    }
    if edge_best.sign() <= 0 {
        return Err(QuadraticUnresolved::BoundaryOrClipped);
    }
    let conic = ExactConic {
        coeff,
        orientation,
        projection_axes,
        height_axis,
        center,
        domains: [
            [a.axes().0.domain(), a.axes().1.domain()],
            [b.axes().0.domain(), b.axes().1.domain()],
        ],
        map_b: m,
        poles_a: a
            .poles()
            .try_into()
            .map_err(|_| QuadraticUnresolved::UnsupportedProfile)?,
    };
    Ok(if min.sign() == 0 {
        let p = conic.sample(conic.center_uv()?)?;
        QuadraticGraphProof::IsolatedTangency { conic, center: p }
    } else {
        let p = conic.center_parameters()?;
        QuadraticGraphProof::ClosedEllipse { conic, center: p }
    })
}

/// Certify exactly one complete conic in two *untrimmed* common-projection
/// native rectangles, or positive height separation, or typed unresolved.
/// No general nonelliptic, trimmed, multi-cell or rational-weight SSI claim.
pub fn certify_quadratic_graph_ssi(a: &Surface, b: &Surface) -> QuadraticGraphProof {
    prove(a, b).unwrap_or_else(|reason| QuadraticGraphProof::Unresolved { reason })
}

mod trimmed;
pub use trimmed::{
    certify_trimmed_quadratic_graph_ssi, AlgebraicRootSign, ConicTrimEndpoint, TrimBoundaryRef,
    TrimmedConicArc, TrimmedConicProof, TrimmedConicUnresolved,
};
