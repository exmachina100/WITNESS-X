//! Whole-native-cell differential and local focal safety screen.
//!
//! All interval operations enclose the exact real arithmetic of the stored
//! original B-spline knots, positive weights and control poles. No rounded
//! knot insertion or fitted substitute is used. Certificates cover each
//! original one-sided cell only; they do not prove offset injectivity,
//! absence of self-intersection, clearance, or smoothness across knots.
use super::{analyze_through, offset_sample};
use crate::{
    nurbs::{Axis, Surface},
    Error, Point,
};

pub const MAX_OFFSET_HEALTH_BOXES: usize = 16_384;
const MAX_ORIGINAL_CELLS: usize = 4096;
const MAX_DEPTH: usize = 20;
const MAX_DEGREE: usize = 6;
// The original pointwise differential/offset_sample gates. Do not relax.
const LOCAL_FLOOR: f64 = 1e-10;

pub type NativeUvBox = [[f64; 2]; 2];

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OffsetHealthSpec {
    /// Signed distance in the source's oriented normal gauge.
    pub distance_mm: f64,
    /// Optional strict native rectangle subset, not normalized parameters.
    /// A trimmed face may use its full support or a containing rectangle.
    pub uv: Option<NativeUvBox>,
    pub max_boxes: usize,
    pub max_depth: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OffsetHealthError {
    InvalidSpec,
    UnsupportedDegree,
    TooManyOriginalCells,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OffsetHealthState {
    /// Every requested one-sided native rectangle is certified.
    CertifiedCells,
    /// An actual original native evaluation or pointwise offset refused.
    WitnessRejected,
    /// At least one rectangle reached a refinement/precision limit.
    Unresolved,
    /// Budget ended with at least one native rectangle not checked.
    BudgetExhausted,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OffsetHealthRefusal {
    DepthLimit,
    NumericRange,
    ParameterPrecision,
    Budget,
    NativeWitness,
    NotVisitedAfterWitness,
}

/// Component-wise outward bounds on original native first and second
/// differential jets, available for downstream intersection/offset solvers.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OffsetDerivativeBounds {
    pub du: [[f64; 2]; 3],
    pub dv: [[f64; 2]; 3],
    pub duu: [[f64; 2]; 3],
    pub duv: [[f64; 2]; 3],
    pub dvv: [[f64; 2]; 3],
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OffsetHealthCell {
    pub uv: NativeUvBox,
    pub source_jets: OffsetDerivativeBounds,
    /// Lower area scale of the actual source Jacobian in native units.
    pub source_area_lower: f64,
    /// Lower/upper singular values of the source Jacobian; native units.
    pub source_sigma_lower: f64,
    pub source_sigma_upper: f64,
    pub source_condition_upper: f64,
    pub source_normal_sine_lower: f64,
    /// Enclosure of both signed principal curvatures in inverse mm.
    pub principal_bounds_per_mm: [f64; 2],
    /// Strict lower bound on both eigenvalues of I - distance * shape operator.
    pub focal_factor_lower: f64,
    /// Lower area scale of the constant normal offset differential.
    pub offset_area_lower: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OffsetHealthUnresolved {
    pub uv: NativeUvBox,
    pub reason: OffsetHealthRefusal,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OffsetHealthWitness {
    pub uv: [f64; 2],
    /// The unchanged pointwise native evaluator or offset operator error.
    /// This is a refusal witness, not a proof of exact physical singularity.
    pub error: Error,
    pub principal_per_mm: Option<[f64; 2]>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct OffsetHealthAudit {
    pub state: OffsetHealthState,
    pub uv: NativeUvBox,
    pub distance_mm: f64,
    pub original_cells: usize,
    pub checked_boxes: usize,
    /// Covers every terminal rectangle, together with unresolved rectangles.
    /// In a successful audit this is the entire requested area.
    pub certified: Vec<OffsetHealthCell>,
    pub unresolved: Vec<OffsetHealthUnresolved>,
    pub witness: Option<OffsetHealthWitness>,
    /// Minimum nominal continuity p-m at interior knots in each requested
    /// axis. None means no interior native knots. This is not a seam proof.
    pub interior_knot_continuity: [Option<usize>; 2],
}

#[derive(Clone, Copy, Debug)]
struct I {
    lo: f64,
    hi: f64,
}
type R<T> = Result<T, Error>;
impl I {
    const ZERO: Self = Self { lo: 0., hi: 0. };
    const ONE: Self = Self { lo: 1., hi: 1. };
    fn point(x: f64) -> R<Self> {
        Self::checked(x, x)
    }
    fn checked(lo: f64, hi: f64) -> R<Self> {
        if !lo.is_finite() || !hi.is_finite() || lo > hi {
            return Err(Error::Singular);
        }
        Ok(Self { lo, hi })
    }
    fn outward(lo: f64, hi: f64) -> R<Self> {
        Self::checked(lo.next_down(), hi.next_up())
    }
    fn zero(self) -> bool {
        self.lo == 0. && self.hi == 0.
    }
    fn add(self, b: Self) -> R<Self> {
        if self.zero() {
            return Ok(b);
        }
        if b.zero() {
            return Ok(self);
        }
        Self::outward(self.lo + b.lo, self.hi + b.hi)
    }
    fn sub(self, b: Self) -> R<Self> {
        if b.zero() {
            return Ok(self);
        }
        if self.lo == self.hi && b.lo == b.hi && self.lo == b.lo {
            return Ok(Self::ZERO);
        }
        Self::outward(self.lo - b.hi, self.hi - b.lo)
    }
    fn mul(self, b: Self) -> R<Self> {
        if self.zero() || b.zero() {
            return Ok(Self::ZERO);
        }
        let products = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        if products.iter().any(|x| !x.is_finite()) {
            return Err(Error::Singular);
        }
        Self::outward(
            products.into_iter().fold(f64::INFINITY, f64::min),
            products.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }
    fn scale(self, x: f64) -> R<Self> {
        self.mul(Self::point(x)?)
    }
    fn div_pos(self, b: Self) -> R<Self> {
        if b.lo <= 0. {
            return Err(Error::Singular);
        }
        if self.zero() {
            return Ok(Self::ZERO);
        }
        self.mul(Self::outward(1. / b.hi, 1. / b.lo)?)
    }
    fn intersect(self, b: Self) -> R<Self> {
        Self::checked(self.lo.max(b.lo), self.hi.min(b.hi))
    }
    fn hull(self, b: Self) -> Self {
        Self {
            lo: self.lo.min(b.lo),
            hi: self.hi.max(b.hi),
        }
    }
    fn square(self) -> R<Self> {
        if self.zero() {
            return Ok(Self::ZERO);
        }
        let min_abs = if self.lo <= 0. && self.hi >= 0. {
            0.
        } else {
            self.lo.abs().min(self.hi.abs())
        };
        let max_abs = self.lo.abs().max(self.hi.abs());
        Self::checked(
            (min_abs * min_abs).next_down().max(0.),
            (max_abs * max_abs).next_up(),
        )
    }
    fn sqrt_nonnegative(self) -> R<Self> {
        if self.hi < 0. {
            return Err(Error::Singular);
        }
        if self.zero() {
            return Ok(Self::ZERO);
        }
        Self::checked(
            self.lo.max(0.).sqrt().next_down().max(0.),
            self.hi.sqrt().next_up(),
        )
    }
}

fn add_vec(a: [I; 3], b: [I; 3]) -> R<[I; 3]> {
    Ok([a[0].add(b[0])?, a[1].add(b[1])?, a[2].add(b[2])?])
}
fn sub_vec(a: [I; 3], b: [I; 3]) -> R<[I; 3]> {
    Ok([a[0].sub(b[0])?, a[1].sub(b[1])?, a[2].sub(b[2])?])
}
fn scaled_vec(a: [I; 3], w: I) -> R<[I; 3]> {
    Ok([a[0].mul(w)?, a[1].mul(w)?, a[2].mul(w)?])
}
fn divide_vec(a: [I; 3], w: I) -> R<[I; 3]> {
    Ok([a[0].div_pos(w)?, a[1].div_pos(w)?, a[2].div_pos(w)?])
}
fn norm_square(a: [I; 3]) -> R<I> {
    a[0].square()?.add(a[1].square()?)?.add(a[2].square()?)
}
fn dot(a: [I; 3], b: [I; 3]) -> R<I> {
    a[0].mul(b[0])?.add(a[1].mul(b[1])?)?.add(a[2].mul(b[2])?)
}
fn cross(a: [I; 3], b: [I; 3]) -> R<[I; 3]> {
    Ok([
        a[1].mul(b[2])?.sub(a[2].mul(b[1])?)?,
        a[2].mul(b[0])?.sub(a[0].mul(b[2])?)?,
        a[0].mul(b[1])?.sub(a[1].mul(b[0])?)?,
    ])
}
fn xyz(a: [I; 4]) -> [I; 3] {
    [a[0], a[1], a[2]]
}

/// Direct Cox--de Boor on an original or degree-reduced knot vector,
/// retaining its fixed original one-sided span. B-spline basis values
/// are nonnegative and sum to one on that span.
fn basis_values(knots: &[f64], degree: usize, span: usize, range: [f64; 2]) -> R<Vec<I>> {
    let t = I::checked(range[0], range[1])?;
    let mut prev = vec![I::ZERO; knots.len() - 1];
    prev[span] = I::ONE;
    for d in 1..=degree {
        let mut next = vec![I::ZERO; prev.len() - 1];
        for (i, dst) in next.iter_mut().enumerate() {
            if !prev[i].zero() && knots[i + d] > knots[i] {
                let den = I::point(knots[i + d])?.sub(I::point(knots[i])?)?;
                let f = t.sub(I::point(knots[i])?)?.div_pos(den)?;
                *dst = dst.add(f.mul(prev[i])?)?;
            }
            if !prev[i + 1].zero() && knots[i + d + 1] > knots[i + 1] {
                let den = I::point(knots[i + d + 1])?.sub(I::point(knots[i + 1])?)?;
                let f = I::point(knots[i + d + 1])?.sub(t)?.div_pos(den)?;
                *dst = dst.add(f.mul(prev[i + 1])?)?;
            }
            *dst = dst.intersect(I { lo: 0., hi: 1. })?;
        }
        prev = next;
    }
    Ok(prev)
}

/// The active homogeneous derivative control net, obtained by actual
/// degree-reduction differences on the original knot vector. After a
/// derivatives in one direction, its knots are the original knots trimmed
/// a times at both ends and the same nonzero source span is indexed i-a.
/// Its active derivative controls still begin at i-p. Every active
/// denominator spans the original positive cell, even at repeated knots.
/// No global control refinement, dehomogenization or surface replacement.
#[derive(Clone)]
struct Grid {
    nu: usize,
    nv: usize,
    values: Vec<[I; 4]>,
}
impl Grid {
    fn derivative(&self, axis: usize, order: usize, original: &Axis, first: usize) -> R<Self> {
        let degree = original.degree();
        let step = if axis == 0 { 1 } else { self.nu };
        let nu = self.nu - usize::from(axis == 0);
        let nv = self.nv - usize::from(axis == 1);
        let knots = original.knots();
        let scales = (0..if axis == 0 { nu } else { nv })
            .map(|i| {
                let index = first + i;
                let den = I::point(knots[index + degree + 1])?
                    .sub(I::point(knots[index + order + 1])?)?;
                I::point((degree - order) as f64)?.div_pos(den)
            })
            .collect::<R<Vec<_>>>()?;
        let mut values = Vec::with_capacity(nu * nv);
        for j in 0..nv {
            for i in 0..nu {
                let k = j * self.nu + i;
                let a = self.values[k];
                let b = self.values[k + step];
                let s = scales[if axis == 0 { i } else { j }];
                let component = |n: usize| b[n].sub(a[n])?.mul(s);
                values.push([component(0)?, component(1)?, component(2)?, component(3)?]);
            }
        }
        Ok(Self { nu, nv, values })
    }

    /// Nonnegative degree-reduced basis combinations of derivative
    /// controls: intersect the direct interval sum with their convex hull.
    /// This cancels constant derivative directions analytically rather
    /// than accumulating dependency error from signed derivative bases.
    fn evaluate(&self, bu: &[I], bv: &[I], u0: usize, v0: usize) -> R<[I; 4]> {
        let mut sum = [I::ZERO; 4];
        let mut hull = self.values[0];
        for j in 0..self.nv {
            for i in 0..self.nu {
                let f = bu[u0 + i].mul(bv[v0 + j])?;
                let control = self.values[j * self.nu + i];
                for k in 0..4 {
                    sum[k] = sum[k].add(control[k].mul(f)?)?;
                    hull[k] = hull[k].hull(control[k]);
                }
            }
        }
        for (entry, bound) in sum.iter_mut().zip(hull) {
            *entry = entry.intersect(bound)?;
        }
        Ok(sum)
    }
}

const ORDERS: [[usize; 2]; 6] = [[0, 0], [1, 0], [0, 1], [2, 0], [1, 1], [0, 2]];
struct Jets {
    point: [I; 3],
    du: [I; 3],
    dv: [I; 3],
    duu: [I; 3],
    duv: [I; 3],
    dvv: [I; 3],
}
#[derive(Clone, Copy)]
struct Node {
    uv: NativeUvBox,
    span: [usize; 2],
    original_extents: [f64; 2],
    depth: usize,
}
fn original_jets(surface: &Surface, node: Node) -> R<Jets> {
    let (u, v) = surface.axes();
    let [i, j] = node.span;
    let u0 = i - u.degree();
    let v0 = j - v.degree();
    let nu = u.pole_count();
    let first = v0 * nu + u0;
    let origin: Point = surface.poles()[first];
    let first_weight = surface.weights()[first];
    let mut constant_weight = true;
    let mut h = [[[I::ZERO; 4]; 3]; 3];
    let mut position_hull: Option<[I; 3]> = None;
    let mut values = Vec::with_capacity((u.degree() + 1) * (v.degree() + 1));
    for row in v0..=j {
        for col in u0..=i {
            let k = row * nu + col;
            let w = surface.weights()[k];
            constant_weight &= w == first_weight;
            let p = surface.poles()[k];
            let q = [
                I::point(p[0])?.sub(I::point(origin[0])?)?,
                I::point(p[1])?.sub(I::point(origin[1])?)?,
                I::point(p[2])?.sub(I::point(origin[2])?)?,
            ];
            values.push([q[0].scale(w)?, q[1].scale(w)?, q[2].scale(w)?, I::point(w)?]);
            position_hull = Some(match position_hull {
                Some(old) => std::array::from_fn(|n| old[n].hull(q[n])),
                None => q,
            });
        }
    }
    let grid = Grid {
        nu: u.degree() + 1,
        nv: v.degree() + 1,
        values,
    };
    let reduced_basis = |axis: &Axis, span: usize, range| {
        (0..=axis.degree().min(2))
            .map(|order| {
                basis_values(
                    &axis.knots()[order..axis.knots().len() - order],
                    axis.degree() - order,
                    span - order,
                    range,
                )
            })
            .collect::<R<Vec<_>>>()
    };
    let bu = reduced_basis(u, i, node.uv[0])?;
    let bv = reduced_basis(v, j, node.uv[1])?;
    for [a, b] in ORDERS {
        // Higher-than-degree derivatives of the span polynomial are zero.
        if a > u.degree() || b > v.degree() {
            continue;
        }
        let mut reduced = grid.clone();
        for order in 0..a {
            reduced = reduced.derivative(0, order, u, u0)?;
        }
        for order in 0..b {
            reduced = reduced.derivative(1, order, v, v0)?;
        }
        h[a][b] = reduced.evaluate(&bu[a], &bv[b], u0, v0)?;
    }
    if constant_weight {
        // Constant weight on this native active support has zero derivatives.
        h[0][0][3] = I::point(first_weight)?;
        for [a, b] in ORDERS.into_iter().skip(1) {
            h[a][b][3] = I::ZERO;
        }
    }
    let w = h[0][0][3];
    let hull = position_hull.ok_or(Error::InvalidInput)?;
    let mut p = divide_vec(xyz(h[0][0]), w)?;
    for (entry, bound) in p.iter_mut().zip(hull) {
        *entry = entry.intersect(bound)?;
    }
    let wu = h[1][0][3];
    let wv = h[0][1][3];
    let du = divide_vec(sub_vec(xyz(h[1][0]), scaled_vec(p, wu)?)?, w)?;
    let dv = divide_vec(sub_vec(xyz(h[0][1]), scaled_vec(p, wv)?)?, w)?;
    let duu = divide_vec(
        sub_vec(
            sub_vec(xyz(h[2][0]), scaled_vec(p, h[2][0][3])?)?,
            scaled_vec(du, wu.scale(2.)?)?,
        )?,
        w,
    )?;
    let dvv = divide_vec(
        sub_vec(
            sub_vec(xyz(h[0][2]), scaled_vec(p, h[0][2][3])?)?,
            scaled_vec(dv, wv.scale(2.)?)?,
        )?,
        w,
    )?;
    let duv = divide_vec(
        sub_vec(
            sub_vec(xyz(h[1][1]), scaled_vec(p, h[1][1][3])?)?,
            add_vec(scaled_vec(du, wv)?, scaled_vec(dv, wu)?)?,
        )?,
        w,
    )?;
    Ok(Jets {
        point: add_vec(
            p,
            [
                I::point(origin[0])?,
                I::point(origin[1])?,
                I::point(origin[2])?,
            ],
        )?,
        du,
        dv,
        duu,
        duv,
        dvv,
    })
}

fn certify(surface: &Surface, node: Node, distance_mm: f64) -> R<Option<OffsetHealthCell>> {
    let j = original_jets(surface, node)?;
    let e = norm_square(j.du)?;
    let g = norm_square(j.dv)?;
    let n = cross(j.du, j.dv)?;
    let area2 = norm_square(n)?;
    let area = area2.sqrt_nonnegative()?;
    let du_norm = e.sqrt_nonnegative()?;
    let dv_norm = g.sqrt_nonnegative()?;
    if area.lo <= 0. || du_norm.hi <= 0. || dv_norm.hi <= 0. {
        return Ok(None);
    }
    let normal_sine_lower = I::point(area.lo)?
        .div_pos(I::point(du_norm.hi)?.mul(I::point(dv_norm.hi)?)?)?
        .lo;
    if normal_sine_lower <= LOCAL_FLOOR {
        return Ok(None);
    }

    // Product of the two singular values equals the Jacobian area;
    // Frobenius norm is a safe upper bound on the larger singular value.
    let sigma_upper = e.add(g)?.sqrt_nonnegative()?.hi;
    let sigma_lower = I::point(area.lo)?.div_pos(I::point(sigma_upper)?)?.lo;
    if sigma_lower <= 0. {
        return Ok(None);
    }
    let condition = I::point(sigma_upper)?.div_pos(I::point(sigma_lower)?)?.hi;
    let mut normal = divide_vec(n, area)?;
    for x in &mut normal {
        *x = x.intersect(I { lo: -1., hi: 1. })?;
    }

    // Exact fundamental form identities on a regular source:
    // det(I)=|Su×Sv|^2; H=(G L - 2 F M + E N)/(2 det(I)),
    // K=(L N - M^2)/det(I); k1,2=H ± sqrt(H²-K).
    let f = dot(j.du, j.dv)?;
    let l = dot(normal, j.duu)?;
    let m = dot(normal, j.duv)?;
    let n2 = dot(normal, j.dvv)?;
    let mean = g
        .mul(l)?
        .sub(f.mul(m)?.scale(2.)?)?
        .add(e.mul(n2)?)?
        .div_pos(area2.scale(2.)?)?;
    let gaussian = l.mul(n2)?.sub(m.square()?)?.div_pos(area2)?;
    let spread = mean.square()?.sub(gaussian)?.sqrt_nonnegative()?;
    let from_invariants = I::checked(mean.sub(spread)?.lo, mean.add(spread)?.hi)?;
    // Independent signed Rayleigh-quotient bound. Gershgorin encloses
    // eigenvalues of the second fundamental form, and metric lambda_min
    // is at least sigma_lower^2. Near a parabolic direction this avoids
    // unnecessary H/K cancellation that can exaggerate positive curvature.
    // Widen each signed side toward zero before dividing by the lower
    // metric eigenvalue; this protects the inequality in either sign.
    let metric_lower = I::point(sigma_lower)?.square()?.lo;
    if metric_lower <= 0. {
        return Ok(None);
    }
    let off = m.lo.abs().max(m.hi.abs());
    let second_lo = (l.lo - off)
        .next_down()
        .min((n2.lo - off).next_down())
        .min(0.);
    let second_hi = (l.hi + off).next_up().max((n2.hi + off).next_up()).max(0.);
    let from_rayleigh = I::checked(second_lo, second_hi)?.div_pos(I::point(metric_lower)?)?;
    let principal = from_invariants.intersect(from_rayleigh)?;
    let worst = if distance_mm >= 0. {
        principal.hi
    } else {
        principal.lo
    };
    let factor = I::ONE
        .sub(I::point(distance_mm)?.mul(I::point(worst)?)?)?
        .lo;
    if factor <= LOCAL_FLOOR {
        return Ok(None);
    }
    let offset_area = I::point(area.lo)?.mul(I::point(factor)?.square()?)?.lo;
    if offset_area <= 0. {
        return Ok(None);
    }
    Ok(Some(OffsetHealthCell {
        uv: node.uv,
        source_jets: OffsetDerivativeBounds {
            du: j.du.map(|x| [x.lo, x.hi]),
            dv: j.dv.map(|x| [x.lo, x.hi]),
            duu: j.duu.map(|x| [x.lo, x.hi]),
            duv: j.duv.map(|x| [x.lo, x.hi]),
            dvv: j.dvv.map(|x| [x.lo, x.hi]),
        },
        source_area_lower: area.lo,
        source_sigma_lower: sigma_lower,
        source_sigma_upper: sigma_upper,
        source_condition_upper: condition,
        source_normal_sine_lower: normal_sine_lower,
        principal_bounds_per_mm: [principal.lo, principal.hi],
        focal_factor_lower: factor,
        offset_area_lower: offset_area,
    }))
}

fn midpoint([lo, hi]: [f64; 2]) -> Option<f64> {
    let mid = lo + (hi - lo) * 0.5;
    (lo < mid && mid < hi).then_some(mid)
}
fn split(node: Node) -> Option<[Node; 2]> {
    let width = |k: usize| (node.uv[k][1] - node.uv[k][0]) / node.original_extents[k];
    let preferred = usize::from(width(1) > width(0));
    for axis in [preferred, 1 - preferred] {
        if let Some(mid) = midpoint(node.uv[axis]) {
            let mut a = node;
            let mut b = node;
            a.depth += 1;
            b.depth += 1;
            a.uv[axis][1] = mid;
            b.uv[axis][0] = mid;
            return Some([a, b]);
        }
    }
    None
}

fn witness(surface: &Surface, node: Node, distance_mm: f64) -> Option<OffsetHealthWitness> {
    let uv = [midpoint(node.uv[0])?, midpoint(node.uv[1])?];
    let jet = match surface.jet_ordered(uv[0], uv[1], 2) {
        Ok(j) => j,
        Err(error) => {
            return Some(OffsetHealthWitness {
                uv,
                error,
                principal_per_mm: None,
            })
        }
    };
    offset_sample(&jet, distance_mm)
        .err()
        .map(|error| OffsetHealthWitness {
            uv,
            error,
            principal_per_mm: analyze_through(&jet, 2).ok().map(|d| d.principal),
        })
}

fn axis_spans(a: &Axis, range: [f64; 2]) -> Vec<(usize, [f64; 2], f64)> {
    (a.degree()..a.pole_count())
        .filter_map(|i| {
            let lo = a.knots()[i].max(range[0]);
            let hi = a.knots()[i + 1].min(range[1]);
            (lo < hi).then_some((i, [lo, hi], a.knots()[i + 1] - a.knots()[i]))
        })
        .collect()
}
fn knot_continuity(a: &Axis, range: [f64; 2]) -> Option<usize> {
    let mut minimum = None;
    let mut i = a.degree() + 1;
    while i < a.pole_count() {
        let t = a.knots()[i];
        let mut j = i + 1;
        while j < a.pole_count() && a.knots()[j] == t {
            j += 1;
        }
        if range[0] < t && t < range[1] {
            let c = a.degree() - (j - i);
            minimum = Some(minimum.map_or(c, |m: usize| m.min(c)));
        }
        i = j;
    }
    minimum
}

/// Audit constant normal-offset local regularity over an exact native
/// support rectangle. Any uncertified box is subdivided within its original
/// knot cell. Coverage is explicit and bounded; exhausting the budget or
/// depth cannot produce a successful certificate.
pub fn audit_surface_offset_health(
    surface: &Surface,
    spec: OffsetHealthSpec,
) -> Result<OffsetHealthAudit, OffsetHealthError> {
    if !spec.distance_mm.is_finite()
        || spec.max_boxes == 0
        || spec.max_boxes > MAX_OFFSET_HEALTH_BOXES
        || spec.max_depth > MAX_DEPTH
    {
        return Err(OffsetHealthError::InvalidSpec);
    }
    let (u, v) = surface.axes();
    if u.degree() > MAX_DEGREE || v.degree() > MAX_DEGREE {
        return Err(OffsetHealthError::UnsupportedDegree);
    }
    let domain = [u.domain(), v.domain()];
    let uv = spec.uv.unwrap_or(domain);
    if uv.iter().zip(domain).any(|(b, d)| {
        !b[0].is_finite() || !b[1].is_finite() || !(d[0] <= b[0] && b[0] < b[1] && b[1] <= d[1])
    }) {
        return Err(OffsetHealthError::InvalidSpec);
    }
    let us = axis_spans(u, uv[0]);
    let vs = axis_spans(v, uv[1]);
    let cells = us.len() * vs.len();
    if cells == 0 || cells > MAX_ORIGINAL_CELLS {
        return Err(OffsetHealthError::TooManyOriginalCells);
    }
    let mut stack = Vec::with_capacity(cells);
    // Reverse push for deterministic V-major/U-minor traversal.
    for &(j, vr, ve) in vs.iter().rev() {
        for &(i, ur, ue) in us.iter().rev() {
            stack.push(Node {
                uv: [ur, vr],
                span: [i, j],
                original_extents: [ue, ve],
                depth: 0,
            });
        }
    }
    let mut report = OffsetHealthAudit {
        state: OffsetHealthState::CertifiedCells,
        uv,
        distance_mm: spec.distance_mm,
        original_cells: cells,
        checked_boxes: 0,
        certified: Vec::new(),
        unresolved: Vec::new(),
        witness: None,
        interior_knot_continuity: [knot_continuity(u, uv[0]), knot_continuity(v, uv[1])],
    };
    while let Some(node) = stack.pop() {
        if report.checked_boxes == spec.max_boxes {
            stack.push(node);
            report
                .unresolved
                .extend(stack.into_iter().map(|n| OffsetHealthUnresolved {
                    uv: n.uv,
                    reason: OffsetHealthRefusal::Budget,
                }));
            report.state = OffsetHealthState::BudgetExhausted;
            return Ok(report);
        }
        report.checked_boxes += 1;
        if let Some(w) = witness(surface, node, spec.distance_mm) {
            report.state = OffsetHealthState::WitnessRejected;
            report.witness = Some(w);
            report.unresolved.push(OffsetHealthUnresolved {
                uv: node.uv,
                reason: OffsetHealthRefusal::NativeWitness,
            });
            report
                .unresolved
                .extend(stack.into_iter().map(|n| OffsetHealthUnresolved {
                    uv: n.uv,
                    reason: OffsetHealthRefusal::NotVisitedAfterWitness,
                }));
            return Ok(report);
        }
        let reason = match certify(surface, node, spec.distance_mm) {
            Ok(Some(c)) => {
                report.certified.push(c);
                continue;
            }
            Ok(None) => OffsetHealthRefusal::DepthLimit,
            Err(_) => OffsetHealthRefusal::NumericRange,
        };
        if node.depth < spec.max_depth {
            if let Some([a, b]) = split(node) {
                stack.extend([b, a]);
                continue;
            }
            report.unresolved.push(OffsetHealthUnresolved {
                uv: node.uv,
                reason: OffsetHealthRefusal::ParameterPrecision,
            });
        } else {
            report.unresolved.push(OffsetHealthUnresolved {
                uv: node.uv,
                reason,
            });
        }
    }
    if !report.unresolved.is_empty() {
        report.state = OffsetHealthState::Unresolved;
    }
    Ok(report)
}

/// Bounded native bilinear refit of the true constant-normal offset field.
/// Each tile is a native polynomial surface in original UV coordinates.
/// Tile error bounds apply on its entire closed one-sided parameter box.
/// The tiles are not a sewn or globally injective B-rep.
pub struct OffsetRefitTile {
    pub uv: NativeUvBox,
    pub surface: Surface,
    pub max_deviation_mm: f64,
    pub focal_factor_lower: f64,
}

pub struct OffsetRefit {
    pub tiles: Vec<OffsetRefitTile>,
    pub checked_boxes: usize,
    pub max_deviation_mm: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum OffsetRefitError {
    InvalidSpec,
    DiscontinuousNormal,
    LocalHealth(OffsetHealthState),
    NumericRange,
    Unresolved { uv: NativeUvBox },
    BudgetExhausted,
}

fn offset_interval(j: &Jets, distance: f64) -> R<([I; 3], [I; 3], [I; 3])> {
    let cross_n = cross(j.du, j.dv)?;
    let area = norm_square(cross_n)?.sqrt_nonnegative()?;
    let normal = divide_vec(cross_n, area)?;
    let normal_derivative = |a, b| {
        let c = add_vec(cross(a, j.dv)?, cross(j.du, b)?)?;
        // Differentiating Normalize(C): (C' - N (N dot C')) / |C|.
        divide_vec(sub_vec(c, scaled_vec(normal, dot(normal, c)?)?)?, area)
    };
    let d = I::point(distance)?;
    Ok((
        add_vec(j.point, scaled_vec(normal, d)?)?,
        add_vec(j.du, scaled_vec(normal_derivative(j.duu, j.duv)?, d)?)?,
        add_vec(j.dv, scaled_vec(normal_derivative(j.duv, j.dvv)?, d)?)?,
    ))
}

fn native_tile(source: &Surface, node: Node, distance: f64) -> R<Option<OffsetRefitTile>> {
    let Some(health) = certify(source, node, distance)? else {
        return Ok(None);
    };
    let (_, target_du, target_dv) = offset_interval(&original_jets(source, node)?, distance)?;
    let mut poles = Vec::with_capacity(4);
    let mut corner_error = [0.0_f64; 3];
    for v in node.uv[1] {
        for u in node.uv[0] {
            let mut corner = node;
            corner.uv = [[u, u], [v, v]];
            let (p, _, _) = offset_interval(&original_jets(source, corner)?, distance)?;
            let mut pole = [0.; 3];
            for k in 0..3 {
                pole[k] = p[k].lo + (p[k].hi - p[k].lo) * 0.5;
                let e = p[k].sub(I::point(pole[k])?)?;
                corner_error[k] = corner_error[k].max(e.lo.abs().max(e.hi.abs()));
            }
            poles.push(pole);
        }
    }
    let widths = [
        I::point(node.uv[0][1])?.sub(I::point(node.uv[0][0])?)?,
        I::point(node.uv[1][1])?.sub(I::point(node.uv[1][0])?)?,
    ];
    let mut component_bounds = [I::ZERO; 3];
    for k in 0..3 {
        // The bilinear derivative is a convex combination of opposite
        // one-dimensional pole differences. Every true residual derivative
        // lies in the difference of these hulls and the original jet bounds.
        let slope = |a: usize, b: usize, axis: usize| {
            I::point(poles[b][k])?
                .sub(I::point(poles[a][k])?)?
                .div_pos(widths[axis])
        };
        let candidate_du = slope(0, 1, 0)?.hull(slope(2, 3, 0)?);
        let candidate_dv = slope(0, 2, 1)?.hull(slope(1, 3, 1)?);
        let ru = target_du[k].sub(candidate_du)?;
        let rv = target_dv[k].sub(candidate_dv)?;
        // Integrate from nearest corner (each coordinate distance <= half
        // width) to get a conservative componentwise residual enclosure.
        component_bounds[k] = I::point(corner_error[k])?
            .add(widths[0].scale(0.5)?.scale(ru.lo.abs().max(ru.hi.abs()))?)?
            .add(widths[1].scale(0.5)?.scale(rv.lo.abs().max(rv.hi.abs()))?)?;
    }
    let bound = norm_square(component_bounds)?.sqrt_nonnegative()?.hi;
    let axis = |r: [f64; 2]| Axis::new(1, vec![r[0], r[0], r[1], r[1]]);
    let surface = Surface::new(axis(node.uv[0])?, axis(node.uv[1])?, poles, vec![1.; 4])?;
    Ok(Some(OffsetRefitTile {
        uv: node.uv,
        surface,
        max_deviation_mm: bound,
        focal_factor_lower: health.focal_factor_lower,
    }))
}

/// Refit the true signed normal-offset field over the requested original UV
/// rectangle. Every admitted tile has both a local focal certificate and
/// an outward-rounded full-box Euclidean deviation bound. No result is
/// returned if any box exceeds the tolerance or budget. Nominal C0
/// interior knots are refused because their normals need not agree.
pub fn refit_surface_normal_offset(
    source: &Surface,
    spec: OffsetHealthSpec,
    tolerance_mm: f64,
) -> Result<OffsetRefit, OffsetRefitError> {
    if !tolerance_mm.is_finite() || tolerance_mm <= 0. {
        return Err(OffsetRefitError::InvalidSpec);
    }
    let audit =
        audit_surface_offset_health(source, spec).map_err(|_| OffsetRefitError::InvalidSpec)?;
    if audit.state != OffsetHealthState::CertifiedCells {
        return Err(OffsetRefitError::LocalHealth(audit.state));
    }
    if audit.interior_knot_continuity.contains(&Some(0)) {
        return Err(OffsetRefitError::DiscontinuousNormal);
    }
    let (u, v) = source.axes();
    let us = axis_spans(u, audit.uv[0]);
    let vs = axis_spans(v, audit.uv[1]);
    let mut stack = Vec::new();
    for &(j, vr, ve) in vs.iter().rev() {
        for &(i, ur, ue) in us.iter().rev() {
            stack.push(Node {
                uv: [ur, vr],
                span: [i, j],
                original_extents: [ue, ve],
                depth: 0,
            });
        }
    }
    let mut result = OffsetRefit {
        tiles: Vec::new(),
        checked_boxes: 0,
        max_deviation_mm: 0.,
    };
    while let Some(node) = stack.pop() {
        if result.checked_boxes == spec.max_boxes {
            return Err(OffsetRefitError::BudgetExhausted);
        }
        result.checked_boxes += 1;
        if let Ok(Some(tile)) = native_tile(source, node, spec.distance_mm) {
            if tile.max_deviation_mm <= tolerance_mm {
                result.max_deviation_mm = result.max_deviation_mm.max(tile.max_deviation_mm);
                result.tiles.push(tile);
                continue;
            }
        }
        if node.depth < spec.max_depth {
            if let Some([a, b]) = split(node) {
                stack.extend([b, a]);
                continue;
            }
        }
        return Err(OffsetRefitError::Unresolved { uv: node.uv });
    }
    Ok(result)
}
