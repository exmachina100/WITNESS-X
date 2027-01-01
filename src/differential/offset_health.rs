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
    native_tile_with_corners(source, node, distance, None)
}

fn native_tile_with_corners(
    source: &Surface,
    node: Node,
    distance: f64,
    shared: Option<[Point; 4]>,
) -> R<Option<OffsetRefitTile>> {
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
                pole[k] = shared.map_or_else(
                    || p[k].lo + (p[k].hi - p[k].lo) * 0.5,
                    |p| p[poles.len()][k],
                );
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

/// A conforming, oriented native sheet over a rectangular original UV domain.
/// Vertex IDs index `vertices`, edge IDs index `edges`, and each face
/// references its native bilinear support and four cyclic edge uses. A shared
/// edge is one exact polynomial segment (the two stored vertices), not a
/// tolerance-based sew. This is G0, not a promise of G1/G2 seam smoothness.
pub struct ConformingOffsetSheet {
    pub vertices: Vec<OffsetSheetVertex>,
    pub edges: Vec<[usize; 2]>,
    pub faces: Vec<OffsetSheetFace>,
    pub checked_boxes: usize,
    pub max_deviation_mm: f64,
    pub projected_margin_lower: f64,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OffsetSheetVertex {
    pub uv: [f64; 2],
    pub point: Point,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct OffsetSheetEdgeUse {
    pub edge: usize,
    pub reversed: bool,
}
pub struct OffsetSheetFace {
    pub tile: OffsetRefitTile,
    /// Cyclic order: bottom, right, top, left.
    pub boundary: [OffsetSheetEdgeUse; 4],
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ConformingOffsetError {
    Refit(OffsetRefitError),
    BudgetExhausted,
    NumericRange,
    TrueFieldProjectionUnresolved,
    CandidateProjectionUnresolved { uv: NativeUvBox },
    CandidateResidualUnresolved { uv: NativeUvBox },
}

/// Opt-in conforming refit. Synchronize every accepted original local cut
/// across the rectangle; refuse if the bounded Cartesian overlay cannot be
/// certified. Both the true field and the actual continuous candidate must
/// pass a fixed projection monotonicity certificate. The candidate proof uses
/// its stored corner controls, not merely the source normal field.
pub fn refit_surface_normal_offset_conforming(
    source: &Surface,
    spec: OffsetHealthSpec,
    tolerance_mm: f64,
) -> Result<ConformingOffsetSheet, ConformingOffsetError> {
    use ConformingOffsetError as E;
    let old = refit_surface_normal_offset(source, spec, tolerance_mm).map_err(E::Refit)?;
    let mut cuts = [Vec::new(), Vec::new()];
    for tile in &old.tiles {
        for (axis, cut) in cuts.iter_mut().enumerate() {
            cut.extend(tile.uv[axis]);
        }
    }
    for cut in &mut cuts {
        cut.sort_by(f64::total_cmp);
        cut.dedup_by(|a, b| *a == *b);
    }
    let [nx, ny] = cuts.each_ref().map(Vec::len);
    let count = (nx - 1).checked_mul(ny - 1).ok_or(E::BudgetExhausted)?;
    let nv = nx.checked_mul(ny).ok_or(E::BudgetExhausted)?;
    let mut checked = old.checked_boxes;
    if checked
        .checked_add(count)
        .and_then(|n| n.checked_add(nv))
        .is_none_or(|n| n > spec.max_boxes)
    {
        return Err(E::BudgetExhausted);
    }
    let uv = [[cuts[0][0], cuts[0][nx - 1]], [cuts[1][0], cuts[1][ny - 1]]];
    let p = projection_at(source, center(uv), spec.distance_mm)
        .ok_or(E::TrueFieldProjectionUnresolved)?;
    if !monotone_region(
        source,
        uv,
        OffsetGlobalSpec {
            local: spec,
            max_pair_checks: 1,
            max_pair_depth: 0,
        },
        &mut checked,
        true,
    ) {
        return Err(E::TrueFieldProjectionUnresolved);
    }
    if checked
        .checked_add(count)
        .and_then(|n| n.checked_add(nv))
        .is_none_or(|n| n > spec.max_boxes)
    {
        return Err(E::BudgetExhausted);
    }
    let mut vertices = Vec::with_capacity(nv);
    for &v in &cuts[1] {
        for &u in &cuts[0] {
            checked += 1;
            let uv = [u, v];
            let node = point_node(source, uv).ok_or(E::NumericRange)?;
            let (q, _, _) = original_jets(source, node)
                .and_then(|j| offset_interval(&j, spec.distance_mm))
                .map_err(|_| E::NumericRange)?;
            let point = q.map(|x| x.lo + (x.hi - x.lo) * 0.5);
            if point.iter().any(|x| !x.is_finite()) {
                return Err(E::NumericRange);
            }
            vertices.push(OffsetSheetVertex { uv, point });
        }
    }
    let mut edges = Vec::new();
    for j in 0..ny {
        for i in 0..nx - 1 {
            let a = j * nx + i;
            edges.push([a, a + 1]);
        }
    }
    let horizontal = edges.len();
    for j in 0..ny - 1 {
        for i in 0..nx {
            let a = j * nx + i;
            edges.push([a, a + nx]);
        }
    }
    let h = |i, j| j * (nx - 1) + i;
    let v = |i, j| horizontal + j * nx + i;
    let mut faces = Vec::with_capacity(count);
    let mut max_deviation_mm = 0.0_f64;
    let mut projected_margin_lower = f64::INFINITY;
    for j in 0..ny - 1 {
        for i in 0..nx - 1 {
            checked += 1;
            let uv = [[cuts[0][i], cuts[0][i + 1]], [cuts[1][j], cuts[1][j + 1]]];
            // Overlay contains all original knot lines, so exactly one cell owns
            // each open rectangle. Never straddle or coalesce close knots.
            let nodes = region_nodes(source, uv);
            if nodes.len() != 1 {
                return Err(E::NumericRange);
            }
            let a = j * nx + i;
            let poles = [a, a + 1, a + nx, a + nx + 1].map(|k| vertices[k].point);
            let tile = native_tile_with_corners(source, nodes[0], spec.distance_mm, Some(poles))
                .ok()
                .flatten()
                .filter(|t| t.max_deviation_mm <= tolerance_mm)
                .ok_or(E::CandidateResidualUnresolved { uv })?;
            let widths = [
                I::point(uv[0][1]).and_then(|x| x.sub(I::point(uv[0][0])?)),
                I::point(uv[1][1]).and_then(|x| x.sub(I::point(uv[1][0])?)),
            ];
            let derivatives = || -> R<([I; 3], [I; 3])> {
                let slope = |a: usize, b: usize, k: usize, axis: usize| {
                    I::point(poles[b][k])?
                        .sub(I::point(poles[a][k])?)?
                        .div_pos(widths[axis]?)
                };
                let mut du = [I::ZERO; 3];
                let mut dv = [I::ZERO; 3];
                for k in 0..3 {
                    du[k] = slope(0, 1, k, 0)?.hull(slope(2, 3, k, 0)?);
                    dv[k] = slope(0, 2, k, 1)?.hull(slope(1, 3, k, 1)?);
                }
                Ok((du, dv))
            };
            let margin = derivatives()
                .and_then(|(du, dv)| projected_margin(p, du, dv))
                .ok()
                .filter(|m| *m > 0.)
                .ok_or(E::CandidateProjectionUnresolved { uv })?;
            projected_margin_lower = projected_margin_lower.min(margin);
            max_deviation_mm = max_deviation_mm.max(tile.max_deviation_mm);
            let use_edge = |edge, reversed| OffsetSheetEdgeUse { edge, reversed };
            faces.push(OffsetSheetFace {
                tile,
                boundary: [
                    use_edge(h(i, j), false),
                    use_edge(v(i + 1, j), false),
                    use_edge(h(i, j + 1), true),
                    use_edge(v(i, j), true),
                ],
            });
        }
    }
    Ok(ConformingOffsetSheet {
        vertices,
        edges,
        faces,
        checked_boxes: checked,
        max_deviation_mm,
        projected_margin_lower,
    })
}

/// Bounded all-parameter-pair audit of the true constant-normal offset
/// field. Unlike the local screen, a positive result excludes coincident
/// images of distinct parameters throughout the closed requested rectangle.
/// Periodic seam identification and arbitrary trimmed-domain admission are
/// not supported: use a nonperiodic containing rectangle, or expect refusal.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OffsetGlobalSpec {
    pub local: OffsetHealthSpec,
    pub max_pair_checks: usize,
    pub max_pair_depth: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OffsetGlobalState {
    CertifiedRectangle,
    LocalHealth(OffsetHealthState),
    DiscontinuousNormal,
    NonlocalContactWitness,
    Unresolved,
    BudgetExhausted,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OffsetGlobalContact {
    pub uv_a: [f64; 2],
    pub uv_b: [f64; 2],
    /// Original evaluated offset points; upper gap independently enclosed
    /// with outward intervals on both original native supports.
    pub points: [Point; 2],
    pub distance_upper_mm: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct OffsetGlobalAudit {
    pub state: OffsetGlobalState,
    pub uv: NativeUvBox,
    pub local_checked_boxes: usize,
    pub checked_pairs: usize,
    pub checked_interval_boxes: usize,
    pub monotone_pairs: usize,
    pub separated_pairs: usize,
    /// Number of pair regions still pending when stopped.
    pub pending_pairs: usize,
    pub unresolved: Option<[NativeUvBox; 2]>,
    pub witness: Option<OffsetGlobalContact>,
}

const MAX_GLOBAL_PAIRS: usize = 65_536;
// Conservative refusal witness threshold, not a relaxation of any kernel
// acceptance gate. A witness is a rigorously bounded near contact, not a
// claim that an exact intersection root was analytically isolated.
const NONLOCAL_PAIR_WITNESS_MM: f64 = 1e-8;

fn region_nodes(surface: &Surface, uv: NativeUvBox) -> Vec<Node> {
    let (u, v) = surface.axes();
    let us = axis_spans(u, uv[0]);
    let vs = axis_spans(v, uv[1]);
    let mut nodes = Vec::new();
    for &(j, vr, ve) in &vs {
        for &(i, ur, ue) in &us {
            nodes.push(Node {
                uv: [ur, vr],
                span: [i, j],
                original_extents: [ue, ve],
                depth: 0,
            });
        }
    }
    nodes
}

fn center(uv: NativeUvBox) -> [f64; 2] {
    uv.map(|[lo, hi]| lo + (hi - lo) * 0.5)
}
fn uv_hull(a: NativeUvBox, b: NativeUvBox) -> NativeUvBox {
    std::array::from_fn(|i| [a[i][0].min(b[i][0]), a[i][1].max(b[i][1])])
}
// Split-order heuristic only: original offset tangent variation selects
// the more informative native direction (e.g. a curved extrusion is
// split along its bent section before subdividing straight rulings).
// No sample contributes to a positive certificate.
fn split_priority(surface: &Surface, uv: NativeUvBox, domain: NativeUvBox, d: f64) -> (usize, f64) {
    let width = |k: usize| (uv[k][1] - uv[k][0]) / (domain[k][1] - domain[k][0]);
    let sample = |p: [f64; 2]| {
        let j = surface.jet_ordered(p[0], p[1], 2).ok()?;
        offset_sample(&j, d).ok()
    };
    let score = |axis: usize| {
        let mut a = center(uv);
        let mut b = a;
        a[axis] = uv[axis][0];
        b[axis] = uv[axis][1];
        let Some((a, b)) = sample(a).zip(sample(b)) else {
            return 0.;
        };
        let changes =
            a.du.into_iter()
                .zip(b.du)
                .map(|(a, b)| (a - b).abs())
                .sum::<f64>()
                * (uv[0][1] - uv[0][0])
                + a.dv
                    .into_iter()
                    .zip(b.dv)
                    .map(|(a, b)| (a - b).abs())
                    .sum::<f64>()
                    * (uv[1][1] - uv[1][0]);
        if changes.is_finite() {
            changes
        } else {
            0.
        }
    };
    let scores = [score(0), score(1)];
    let axis = usize::from(scores[1] > scores[0]);
    if scores[axis] > 1e-12 {
        (axis, scores[axis])
    } else {
        let axis = usize::from(width(1) > width(0));
        (axis, 0.)
    }
}
fn box_split(uv: NativeUvBox, preferred: usize) -> Option<[NativeUvBox; 2]> {
    for axis in [preferred, 1 - preferred] {
        if let Some(mid) = midpoint(uv[axis]) {
            let mut a = uv;
            let mut b = uv;
            a[axis][1] = mid;
            b[axis][0] = mid;
            return Some([a, b]);
        }
    }
    None
}

fn point_node(surface: &Surface, uv: [f64; 2]) -> Option<Node> {
    let (u, v) = surface.axes();
    let span = |axis: &Axis, t| {
        (axis.degree()..axis.pole_count()).find(|&i| {
            let [lo, hi] = [axis.knots()[i], axis.knots()[i + 1]];
            lo < hi && lo <= t && t <= hi
        })
    };
    let i = span(u, uv[0])?;
    let j = span(v, uv[1])?;
    Some(Node {
        uv: uv.map(|t| [t, t]),
        span: [i, j],
        original_extents: [
            u.knots()[i + 1] - u.knots()[i],
            v.knots()[j + 1] - v.knots()[j],
        ],
        depth: 0,
    })
}
fn native_offset_point(surface: &Surface, uv: [f64; 2], d: f64) -> Option<Point> {
    offset_sample(&surface.jet_ordered(uv[0], uv[1], 2).ok()?, d)
        .ok()
        .map(|s| s.point)
}

fn certify_contact(
    surface: &Surface,
    d: f64,
    uv_a: [f64; 2],
    uv_b: [f64; 2],
    points: [Point; 2],
) -> Option<OffsetGlobalContact> {
    if uv_a == uv_b
        || (0..3).any(|i| (points[0][i] - points[1][i]).abs() > NONLOCAL_PAIR_WITNESS_MM)
    {
        return None;
    }
    let a = offset_interval(&original_jets(surface, point_node(surface, uv_a)?).ok()?, d)
        .ok()?
        .0;
    let b = offset_interval(&original_jets(surface, point_node(surface, uv_b)?).ok()?, d)
        .ok()?
        .0;
    let distance_upper_mm = norm_square(sub_vec(a, b).ok()?)
        .ok()?
        .sqrt_nonnegative()
        .ok()?
        .hi;
    (distance_upper_mm <= NONLOCAL_PAIR_WITNESS_MM).then_some(OffsetGlobalContact {
        uv_a,
        uv_b,
        points,
        distance_upper_mm,
    })
}

/// Bounded deterministic witness scan of well-separated native stations.
/// This finds exact/near contacts along selected constant-parameter lines;
/// failure to find a witness grants no certificate.
fn line_contact(surface: &Surface, uv: NativeUvBox, d: f64) -> Option<OffsetGlobalContact> {
    for axis in 0..2 {
        let fixed = 1 - axis;
        for j in 0..=2 {
            let mut p = center(uv);
            p[fixed] = uv[fixed][0] + (uv[fixed][1] - uv[fixed][0]) * f64::from(j) / 2.;
            let samples: Vec<_> = (0..=64)
                .filter_map(|i| {
                    p[axis] = uv[axis][0] + (uv[axis][1] - uv[axis][0]) * f64::from(i) / 64.;
                    native_offset_point(surface, p, d).map(|x| (i, p, x))
                })
                .collect();
            for (i, a, pa) in &samples {
                for (j, b, pb) in &samples {
                    if j - i < 4 {
                        continue;
                    }
                    if let Some(w) = certify_contact(surface, d, *a, *b, [*pa, *pb]) {
                        return Some(w);
                    }
                }
            }
        }
    }
    None
}

type Projector = [Point; 2];
fn projection_at(surface: &Surface, uv: [f64; 2], d: f64) -> Option<Projector> {
    let s = offset_sample(&surface.jet_ordered(uv[0], uv[1], 2).ok()?, d).ok()?;
    let dp = |a: Point, b: Point| a.into_iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
    let (e, f, g) = (dp(s.du, s.du), dp(s.du, s.dv), dp(s.dv, s.dv));
    let det = e * g - f * f;
    if !det.is_finite() || det <= 0. {
        return None;
    }
    let rows = [
        std::array::from_fn(|i| (g * s.du[i] - f * s.dv[i]) / det),
        std::array::from_fn(|i| (e * s.dv[i] - f * s.du[i]) / det),
    ];
    rows.iter().flatten().all(|x| x.is_finite()).then_some(rows)
}
fn projected_margin(p: Projector, du: [I; 3], dv: [I; 3]) -> R<f64> {
    let project = |r: Point, x: [I; 3]| -> R<I> {
        x[0].scale(r[0])?
            .add(x[1].scale(r[1])?)?
            .add(x[2].scale(r[2])?)
    };
    let a = project(p[0], du)?;
    let b = project(p[0], dv)?;
    let c = project(p[1], du)?;
    let e = project(p[1], dv)?;
    // Gershgorin lower bound on the symmetric part of D(P F).
    let off = b.add(c)?.scale(0.5)?;
    let upper = off.lo.abs().max(off.hi.abs());
    Ok(I::point(a.lo.min(e.lo))?.sub(I::point(upper)?)?.lo)
}

fn projected_native_positive(surface: &Surface, uv: [f64; 2], d: f64, p: Projector) -> bool {
    let Ok(jet) = surface.jet_ordered(uv[0], uv[1], 2) else {
        return false;
    };
    let Ok(s) = offset_sample(&jet, d) else {
        return false;
    };
    let du = s.du.map(|x| I { lo: x, hi: x });
    let dv = s.dv.map(|x| I { lo: x, hi: x });
    projected_margin(p, du, dv).is_ok_and(|m| m > 0.)
}

/// Strict monotonicity of a fixed linear projection over the convex UV
/// hull proves injectivity for ALL parameter pairs therein, including
/// self-pairs and neighbours sharing a corner/edge. A piecewise C1 chart
/// with continuous offset can integrate along every line crossing knots;
/// only positive symmetric derivative bounds on every one-sided cell
/// produce a certificate. No adjacency exclusion by index is used.
// An exact stored native V extrusion of a planar rational curve along
// a world coordinate admits a tighter interval reduction. Equal row
// weights make the rational denominator independent of V; equal row
// coordinates outside the extrusion axis and constant different row
// coordinates on that axis imply S=(C(u), affine(v)). The true normal
// and both offset derivative columns are therefore independent of V.
// No approximate difference or sampled identity is used.
#[derive(Clone, Copy)]
struct AxisExtrusion {
    world_axis: usize,
    endpoints: [f64; 2],
}
fn axis_extrusion(surface: &Surface) -> Option<AxisExtrusion> {
    let (u, v) = surface.axes();
    if v.degree() != 1 || v.pole_count() != 2 {
        return None;
    }
    let n = u.pole_count();
    if (0..n).any(|i| surface.weights()[i] != surface.weights()[n + i]) {
        return None;
    }
    for k in 0..3 {
        let z = [surface.poles()[0][k], surface.poles()[n][k]];
        if z[0] == z[1] {
            continue;
        }
        let exact = (0..n).all(|i| {
            let a = surface.poles()[i];
            let b = surface.poles()[n + i];
            a[k] == z[0] && b[k] == z[1] && (0..3).all(|j| j == k || a[j] == b[j])
        });
        if exact {
            return Some(AxisExtrusion {
                world_axis: k,
                endpoints: z,
            });
        }
    }
    None
}
fn extrusion_restrict(mut node: Node, profile: Option<AxisExtrusion>) -> Node {
    if profile.is_some() {
        let v = center(node.uv)[1];
        node.uv[1] = [v, v];
    }
    node
}
fn monotone_region(
    surface: &Surface,
    uv: NativeUvBox,
    spec: OffsetGlobalSpec,
    checked: &mut usize,
    primary: bool,
) -> bool {
    let Some(p) = projection_at(surface, center(uv), spec.local.distance_mm) else {
        return false;
    };
    for i in 0..=8 {
        let u = uv[0][0] + (uv[0][1] - uv[0][0]) * f64::from(i) / 8.;
        for v in [uv[1][0], center(uv)[1], uv[1][1]] {
            if !projected_native_positive(surface, [u, v], spec.local.distance_mm, p) {
                return false;
            }
        }
    }
    // Do not let one unprovable hull consume every remaining interval
    // evaluation. The caller can subdivide pair regions and try again.
    // This is a scheduling bound only; a failed attempt grants no proof.
    let limit = if primary {
        spec.local.max_boxes
    } else {
        checked.saturating_add(1024).min(spec.local.max_boxes)
    };
    let profile = axis_extrusion(surface);
    let mut stack: Vec<_> = region_nodes(surface, uv)
        .into_iter()
        .map(|n| extrusion_restrict(n, profile))
        .collect();
    while let Some(node) = stack.pop() {
        if *checked >= limit {
            return false;
        }
        *checked += 1;
        let result = original_jets(surface, node)
            .and_then(|j| global_offset_interval(&j, spec.local.distance_mm))
            .and_then(|(_, du, dv)| projected_margin(p, du, dv));
        if result.is_ok_and(|margin| margin > 0.) {
            continue;
        }
        if node.depth >= spec.local.max_depth
            || !projected_native_positive(surface, center(node.uv), spec.local.distance_mm, p)
        {
            return false;
        }
        let Some([a, b]) = split(node) else {
            return false;
        };
        stack.extend([b, a]);
    }
    true
}

// At zero offset no normal derivative is needed. For nonzero offsets
// retain the exact original normal field interval implementation.
fn global_offset_interval(j: &Jets, distance: f64) -> R<([I; 3], [I; 3], [I; 3])> {
    if distance == 0. {
        Ok((j.point, j.du, j.dv))
    } else {
        offset_interval(j, distance)
    }
}
fn offset_box(
    surface: &Surface,
    uv: NativeUvBox,
    spec: OffsetGlobalSpec,
    checked: &mut usize,
) -> Option<[I; 3]> {
    let mut result: Option<[I; 3]> = None;
    let profile = axis_extrusion(surface);
    for original in region_nodes(surface, uv) {
        let node = extrusion_restrict(original, profile);
        if *checked >= spec.local.max_boxes {
            return None;
        }
        *checked += 1;
        let j = original_jets(surface, node).ok()?;
        let d = spec.local.distance_mm;
        // Use a mean-value enclosure from the original native cell center
        // as well as the direct interval. This cancels exact straight
        // rulings instead of letting their coordinate width degrade
        // unrelated coordinates through the tensor-basis dependency.
        let mut offset = match global_offset_interval(&j, d) {
            Ok((mut point, du, dv)) => {
                if *checked < spec.local.max_boxes {
                    *checked += 1;
                    let mid = center(node.uv);
                    let mut station = node;
                    station.uv = mid.map(|t| [t, t]);
                    if let Ok((p, _, _)) =
                        original_jets(surface, station).and_then(|j| global_offset_interval(&j, d))
                    {
                        let delta = |axis: usize| -> R<I> {
                            let lo = I::point(node.uv[axis][0])?.sub(I::point(mid[axis])?)?;
                            let hi = I::point(node.uv[axis][1])?.sub(I::point(mid[axis])?)?;
                            Ok(lo.hull(hi))
                        };
                        let tighten = || -> R<[I; 3]> {
                            let m = add_vec(
                                p,
                                add_vec(scaled_vec(du, delta(0)?)?, scaled_vec(dv, delta(1)?)?)?,
                            )?;
                            Ok([
                                point[0].intersect(m[0])?,
                                point[1].intersect(m[1])?,
                                point[2].intersect(m[2])?,
                            ])
                        };
                        if let Ok(tighter) = tighten() {
                            point = tighter;
                        }
                    }
                }
                point
            }
            Err(_) => {
                let d = d.abs();
                add_vec(j.point, [I { lo: -d, hi: d }; 3]).ok()?
            }
        };
        if let Some(p) = profile {
            let domain = surface.axes().1.domain();
            let t = I::checked(original.uv[1][0], original.uv[1][1])
                .ok()?
                .sub(I::point(domain[0]).ok()?)
                .ok()?
                .div_pos(
                    I::point(domain[1])
                        .ok()?
                        .sub(I::point(domain[0]).ok()?)
                        .ok()?,
                )
                .ok()?;
            offset[p.world_axis] = I::point(p.endpoints[0])
                .ok()?
                .add(
                    I::point(p.endpoints[1])
                        .ok()?
                        .sub(I::point(p.endpoints[0]).ok()?)
                        .ok()?
                        .mul(t)
                        .ok()?,
                )
                .ok()?;
        }
        result = Some(match result {
            Some(old) => std::array::from_fn(|i| old[i].hull(offset[i])),
            None => offset,
        });
    }
    result
}

fn separated(a: [I; 3], b: [I; 3]) -> bool {
    (0..3).any(|i| a[i].hi < b[i].lo || b[i].hi < a[i].lo)
}
fn separated_parameters(a: NativeUvBox, b: NativeUvBox) -> bool {
    (0..2).any(|i| a[i][1] < b[i][0] || b[i][1] < a[i][0])
}

/// All-pair coverage is inductive: start at R×R, subdivide a diagonal
/// pair into A×A, A×B, B×B (symmetry), or an off-diagonal pair into two
/// subpairs. Terminal pairs are proved by strict projection monotonicity
/// on their convex parameter hull, or disjoint outward world boxes.
/// Any exhausted/uncertain pair prevents success. This is an immutable
/// support-rectangle diagnostic, not a trimmed B-rep or repair operator.
pub fn audit_surface_offset_global(
    surface: &Surface,
    spec: OffsetGlobalSpec,
) -> Result<OffsetGlobalAudit, OffsetHealthError> {
    if spec.max_pair_checks == 0
        || spec.max_pair_checks > MAX_GLOBAL_PAIRS
        || spec.max_pair_depth > MAX_DEPTH
    {
        return Err(OffsetHealthError::InvalidSpec);
    }
    let local = audit_surface_offset_health(surface, spec.local)?;
    let mut report = OffsetGlobalAudit {
        state: OffsetGlobalState::CertifiedRectangle,
        uv: local.uv,
        local_checked_boxes: local.checked_boxes,
        checked_pairs: 0,
        checked_interval_boxes: 0,
        monotone_pairs: 0,
        separated_pairs: 0,
        pending_pairs: 0,
        unresolved: None,
        witness: None,
    };
    if local.interior_knot_continuity.contains(&Some(0)) {
        report.state = OffsetGlobalState::DiscontinuousNormal;
        return Ok(report);
    }
    if local.state != OffsetHealthState::CertifiedCells {
        report.state = OffsetGlobalState::LocalHealth(local.state);
        return Ok(report);
    }
    if let Some(w) = line_contact(surface, local.uv, spec.local.distance_mm) {
        report.state = OffsetGlobalState::NonlocalContactWitness;
        report.witness = Some(w);
        return Ok(report);
    }
    let mut stack = vec![(local.uv, local.uv, 0)];
    while let Some((a, b, depth)) = stack.pop() {
        if report.checked_pairs >= spec.max_pair_checks
            || report.checked_interval_boxes >= spec.local.max_boxes
        {
            report.state = OffsetGlobalState::BudgetExhausted;
            report.unresolved = Some([a, b]);
            report.pending_pairs = stack.len() + 1;
            return Ok(report);
        }
        report.checked_pairs += 1;
        if a != b {
            let aa = offset_box(surface, a, spec, &mut report.checked_interval_boxes);
            let bb = offset_box(surface, b, spec, &mut report.checked_interval_boxes);
            if aa.zip(bb).is_some_and(|(a, b)| separated(a, b)) {
                report.separated_pairs += 1;
                continue;
            }
            if separated_parameters(a, b) {
                let ua = center(a);
                let ub = center(b);
                if let Some((pa, pb)) = native_offset_point(surface, ua, spec.local.distance_mm)
                    .zip(native_offset_point(surface, ub, spec.local.distance_mm))
                {
                    if let Some(w) =
                        certify_contact(surface, spec.local.distance_mm, ua, ub, [pa, pb])
                    {
                        report.state = OffsetGlobalState::NonlocalContactWitness;
                        report.witness = Some(w);
                        report.pending_pairs = stack.len() + 1;
                        return Ok(report);
                    }
                }
            }
        }
        if monotone_region(
            surface,
            uv_hull(a, b),
            spec,
            &mut report.checked_interval_boxes,
            depth == 0,
        ) {
            report.monotone_pairs += 1;
            continue;
        }
        let exhausted = report.checked_interval_boxes >= spec.local.max_boxes;
        if depth >= spec.max_pair_depth || exhausted {
            report.state = if exhausted {
                OffsetGlobalState::BudgetExhausted
            } else {
                OffsetGlobalState::Unresolved
            };
            report.unresolved = Some([a, b]);
            report.pending_pairs = stack.len() + 1;
            return Ok(report);
        }
        if a == b {
            if let Some([x, y]) = box_split(
                a,
                split_priority(surface, a, local.uv, spec.local.distance_mm).0,
            ) {
                stack.extend([(y, y, depth + 1), (x, y, depth + 1), (x, x, depth + 1)]);
                continue;
            }
        } else {
            let (axis_a, score_a) = split_priority(surface, a, local.uv, spec.local.distance_mm);
            let (axis_b, score_b) = split_priority(surface, b, local.uv, spec.local.distance_mm);
            let width =
                |r: NativeUvBox, k: usize| (r[k][1] - r[k][0]) / (local.uv[k][1] - local.uv[k][0]);
            if score_a > score_b || (score_a == score_b && width(a, axis_a) >= width(b, axis_b)) {
                if let Some([x, y]) = box_split(a, axis_a) {
                    stack.extend([(y, b, depth + 1), (x, b, depth + 1)]);
                    continue;
                }
            } else if let Some([x, y]) = box_split(b, axis_b) {
                stack.extend([(a, y, depth + 1), (a, x, depth + 1)]);
                continue;
            }
        }
        report.state = OffsetGlobalState::Unresolved;
        report.unresolved = Some([a, b]);
        report.pending_pairs = stack.len() + 1;
        return Ok(report);
    }
    Ok(report)
}

#[cfg(test)]
mod conforming_refit_tests {
    use super::*;
    fn source() -> Surface {
        let mut poles = Vec::new();
        for y in [0., 1., 3., 4.] {
            for x in [0., 1.25, 3.75, 5.] {
                poles.push([
                    17. + x,
                    -9. + y,
                    3. + 0.02 * x * x + 0.01 * y * y + 0.015 * x * y,
                ]);
            }
        }
        Surface::new(
            Axis::new(2, vec![-2., -2., -2., 0.5, 3., 3., 3.]).unwrap(),
            Axis::new(2, vec![4., 4., 4., 6., 8., 8., 8.]).unwrap(),
            poles,
            vec![
                1., 0.95, 1.1, 0.9, 1.05, 1.08, 0.94, 1., 0.96, 1.12, 1.02, 0.97, 1.09, 0.98, 1.06,
                1.03,
            ],
        )
        .unwrap()
    }
    fn spec(distance_mm: f64) -> OffsetHealthSpec {
        OffsetHealthSpec {
            distance_mm,
            uv: Some([[0.3, 0.7], [5.8, 6.2]]),
            max_boxes: 16_384,
            max_depth: 20,
        }
    }

    #[test]
    fn asymmetric_accepted_tiles_expose_curved_t_junction() {
        let s = source();
        let original = refit_surface_normal_offset(&s, spec(0.3), 0.01).unwrap();
        let mut gaps = Vec::new();
        for a in &original.tiles {
            for b in &original.tiles {
                if a.uv[0][1] != b.uv[0][0] || a.uv[1] != b.uv[1] {
                    continue;
                }
                let mid = midpoint(b.uv[1]).unwrap();
                let mut node = region_nodes(&s, b.uv)[0];
                node.uv[1][1] = mid;
                let lo = native_tile(&s, node, 0.3).unwrap().unwrap();
                node.uv[1] = [mid, b.uv[1][1]];
                let hi = native_tile(&s, node, 0.3).unwrap().unwrap();
                if lo.max_deviation_mm > 0.01 || hi.max_deviation_mm > 0.01 {
                    continue;
                }
                let x = a.surface.jet(a.uv[0][1], mid).unwrap()[0][0];
                let y = lo.surface.jet(b.uv[0][0], mid).unwrap()[0][0];
                let gap = x
                    .into_iter()
                    .zip(y)
                    .map(|(x, y)| (x - y).powi(2))
                    .sum::<f64>()
                    .sqrt();
                gaps.push(gap);
            }
        }
        let max_gap = gaps.into_iter().reduce(f64::max).unwrap();
        eprintln!("legacy accepted coarse/fine max T-junction gap {max_gap:.12e} mm");
        assert!(max_gap > 1e-8);
        for d in [-0.3, 0.3] {
            let sheet = refit_surface_normal_offset_conforming(&s, spec(d), 0.01).unwrap();
            let mut uses = vec![Vec::new(); sheet.edges.len()];
            assert!(sheet.faces.len() >= 4);
            assert!(sheet.max_deviation_mm <= 0.01 && sheet.projected_margin_lower > 0.);
            let mut area = 0.0;
            for f in &sheet.faces {
                assert!(f.tile.focal_factor_lower > 1e-10);
                let [u, v] = f.tile.uv;
                assert!(u[1] <= 0.5 || u[0] >= 0.5);
                assert!(v[1] <= 6. || v[0] >= 6.);
                area += (u[1] - u[0]) * (v[1] - v[0]);
                let p = f.tile.surface.poles();
                for (e, [a, b]) in f.boundary.iter().zip([[0, 1], [1, 3], [3, 2], [2, 0]]) {
                    let mut ends = sheet.edges[e.edge];
                    if e.reversed {
                        ends.reverse();
                    }
                    assert_eq!([p[a], p[b]], ends.map(|k| sheet.vertices[k].point));
                    uses[e.edge].push(e.reversed);
                }
            }
            assert!((area - 0.16).abs() < 1e-12);
            assert!(uses.iter().all(|u| match u.as_slice() {
                [_] => true,
                [a, b] => a != b,
                _ => false,
            }));
            assert_eq!(
                sheet.vertices.len() + sheet.faces.len(),
                sheet.edges.len() + 1
            );
            eprintln!(
                "conforming {d}: {} V {} E {} F, max residual {:.12e}, projected margin {:.12e}",
                sheet.vertices.len(),
                sheet.edges.len(),
                sheet.faces.len(),
                sheet.max_deviation_mm,
                sheet.projected_margin_lower
            );
        }
    }
    fn seam_normal_distance(a: &Surface, b: &Surface, uv: [f64; 2]) -> (f64, f64) {
        let j = a.jet_ordered(uv[0], uv[1], 1).unwrap();
        let k = b.jet_ordered(uv[0], uv[1], 1).unwrap();
        let norm = |j: &crate::Jet| {
            let a = j[1][0];
            let b = j[0][1];
            let n = [
                a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0],
            ];
            let d = n.iter().map(|x| x * x).sum::<f64>().sqrt();
            n.map(|x| x / d)
        };
        let distance = |a: Point, b: Point| {
            a.into_iter()
                .zip(b)
                .map(|(x, y)| (x - y).powi(2))
                .sum::<f64>()
                .sqrt()
        };
        (
            distance(norm(&j), norm(&k)),
            distance(j[1][0], k[1][0]).max(distance(j[0][1], k[0][1])),
        )
    }
    #[test]
    fn original_j13_conforming_g0_sheet_has_real_tangent_seam_jump() {
        let s = source();

        for d in [-0.3, 0.3] {
            let old = refit_surface_normal_offset_conforming(&s, spec(d), 0.01).unwrap();
            let mut max_normal = 0.0_f64;
            let mut max_derivative = 0.0_f64;
            let mut count = 0;
            for a in &old.faces {
                for b in &old.faces {
                    let [au, av] = a.tile.uv;
                    let [bu, bv] = b.tile.uv;
                    let station = if au[1] == bu[0] && av == bv {
                        Some([au[1], midpoint(av).unwrap()])
                    } else if av[1] == bv[0] && au == bu {
                        Some([midpoint(au).unwrap(), av[1]])
                    } else {
                        None
                    };
                    if let Some(uv) = station {
                        let (n, v) = seam_normal_distance(&a.tile.surface, &b.tile.surface, uv);
                        max_normal = max_normal.max(n);
                        max_derivative = max_derivative.max(v);
                        count += 1;
                    }
                }
            }
            assert!(count > 0);
            eprintln!("old J13 offset {d}: {count} shared edge station comparisons, max unit-normal difference {max_normal:.12e}, native first-derivative difference {max_derivative:.12e}");
            // Preserve the actual old C0 diagnostic; the new profile is
            // deliberately not substituted for the old result.
            assert!(max_normal > 1e-8 && max_derivative > 1e-8);
        }
    }
    #[test]
    fn cubic_g1_offset_has_exact_shared_edge_control_and_transverse_incidence() {
        let s = source();
        let before = s.clone();
        for d in [-0.3, 0.3] {
            let sheet = refit_surface_normal_offset_g1(&s, spec(d), 0.01).unwrap();
            assert_eq!(s, before);
            assert!(sheet.max_deviation_mm <= 0.01 && sheet.projected_margin_lower > 0.);
            assert_eq!(
                sheet.vertices.len() + sheet.faces.len(),
                sheet.edges.len() + 1
            );
            let mut uses = vec![Vec::new(); sheet.edges.len()];
            let mut area = 0.0;
            for f in &sheet.faces {
                assert!(f.focal_factor_lower > 1e-10);
                assert!(f.max_deviation_mm <= 0.01);
                let [u, v] = f.uv;
                assert!(u[1] <= 0.5 || u[0] >= 0.5);
                assert!(v[1] <= 6. || v[0] >= 6.);
                area += (u[1] - u[0]) * (v[1] - v[0]);
                let p = f.surface.poles();
                let (u, v) = f.surface.axes();
                assert_eq!([u.degree(), v.degree()], [3, 3]);
                for (e, (outer, inner)) in f.boundary.iter().zip([
                    ([0, 1, 2, 3], [4, 5, 6, 7]),
                    ([3, 7, 11, 15], [2, 6, 10, 14]),
                    ([15, 14, 13, 12], [11, 10, 9, 8]),
                    ([12, 8, 4, 0], [13, 9, 5, 1]),
                ]) {
                    let mut edge = outer.map(|k| p[k]);
                    let mut cross = std::array::from_fn::<_, 4, _>(|i| {
                        std::array::from_fn::<_, 3, _>(|k| p[inner[i]][k] - p[outer[i]][k])
                    });
                    if e.reversed {
                        edge.reverse();
                        cross.reverse();
                    }
                    assert_eq!(edge, sheet.edges[e.edge].controls);
                    uses[e.edge].push((e.reversed, cross));
                }
                for i in 0..=4 {
                    for j in 0..=4 {
                        let [u, v] = f.uv;
                        let at = |r: [f64; 2], k| {
                            if k == 4 {
                                r[1]
                            } else {
                                r[0] + (r[1] - r[0]) * f64::from(k) / 4.
                            }
                        };
                        let (u, v) = (at(u, i), at(v, j));
                        let target = offset_sample(&s.jet(u, v).unwrap(), d).unwrap().point;
                        let p = f.surface.jet(u, v).unwrap()[0][0];
                        let error = p
                            .into_iter()
                            .zip(target)
                            .map(|(a, b)| (a - b).powi(2))
                            .sum::<f64>()
                            .sqrt();
                        assert!(error <= f.max_deviation_mm + 1e-10);
                    }
                }
            }
            assert!((area - 0.16).abs() < 1e-12);
            let mut interior = 0;
            for u in &uses {
                match u.as_slice() {
                    [(_, _)] => {}
                    [(a, p), (b, q)] => {
                        interior += 1;
                        assert_ne!(a, b);
                        assert_eq!(*p, q.map(|x| x.map(|v| -v)));
                    }
                    _ => panic!("bad exact edge incidence"),
                }
            }
            assert!(interior > 0);
            let mut max_normal = 0.0_f64;
            for a in &sheet.faces {
                for b in &sheet.faces {
                    let [au, av] = a.uv;
                    let [bu, bv] = b.uv;
                    let station = if au[1] == bu[0] && av == bv {
                        Some([au[1], midpoint(av).unwrap()])
                    } else if av[1] == bv[0] && au == bu {
                        Some([midpoint(au).unwrap(), av[1]])
                    } else {
                        None
                    };
                    if let Some(uv) = station {
                        max_normal =
                            max_normal.max(seam_normal_distance(&a.surface, &b.surface, uv).0);
                    }
                }
            }
            assert!(max_normal < 1e-10);
            eprintln!("G1 {d}: {} V {} E {} F, interior exact derivative rows {interior}, diagnostic max normal {max_normal:.12e}, residual {:.12e}, projected {:.12e}",sheet.vertices.len(),sheet.edges.len(),sheet.faces.len(),sheet.max_deviation_mm,sheet.projected_margin_lower);
        }
    }
}

mod g1;
pub use g1::{
    refit_surface_normal_offset_g1, ConformingG1OffsetEdge, ConformingG1OffsetFace,
    ConformingG1OffsetSheet,
};
