//! Bounded rational multispan Genome transfer. The whole projected
//! Jacobian proof uses outward-rounded interval control hulls.
use super::{chart, dot, signature, subtract, BUBBLE_PEAK, ROUND_OFF};
use crate::{
    cross,
    differential::analyze,
    norm,
    nurbs::{Axis, Surface},
    refine::{insert_knot, Direction},
    Error, Point,
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RationalFeature {
    normalized_center_displacement: f64,
    source_length_mm: f64,
}
impl RationalFeature {
    pub fn normalized_center_displacement(&self) -> f64 {
        self.normalized_center_displacement
    }
    pub fn source_length_mm(&self) -> f64 {
        self.source_length_mm
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct RationalFeatureTransfer {
    pub surface: Surface,
    pub center_displacement_mm: f64,
    pub displacement_upper_bound_mm: f64,
    pub homogeneous_residual_mm: f64,
    /// Strictly positive full-chart lower bound of the determinant of
    /// the actual two surface derivatives projected to the chosen tangent frame.
    pub projected_jacobian_lower_bound: f64,
}

// Binary64 input values are considered exact; arithmetic operations are
// widened one representable value in each direction. Nonfinite enclosures
// are rejected before acceptance.
#[derive(Clone, Copy, Debug)]
struct I {
    lo: f64,
    hi: f64,
}
impl I {
    fn point(x: f64) -> Self {
        Self { lo: x, hi: x }
    }
    fn invalid() -> Self {
        Self::point(f64::NAN)
    }
    fn valid(self) -> bool {
        self.lo.is_finite() && self.hi.is_finite() && self.lo <= self.hi
    }
    fn outward(lo: f64, hi: f64) -> Self {
        if !lo.is_finite() || !hi.is_finite() {
            return Self::invalid();
        }
        Self {
            lo: lo.next_down(),
            hi: hi.next_up(),
        }
    }
    fn add(self, other: Self) -> Self {
        if !self.valid() || !other.valid() {
            return Self::invalid();
        }
        Self::outward(self.lo + other.lo, self.hi + other.hi)
    }
    fn sub(self, other: Self) -> Self {
        if !self.valid() || !other.valid() {
            return Self::invalid();
        }
        Self::outward(self.lo - other.hi, self.hi - other.lo)
    }
    fn mul(self, other: Self) -> Self {
        if !self.valid() || !other.valid() {
            return Self::invalid();
        }
        let vals = [
            self.lo * other.lo,
            self.lo * other.hi,
            self.hi * other.lo,
            self.hi * other.hi,
        ];
        if vals.iter().any(|x| !x.is_finite()) {
            return Self::invalid();
        }
        Self::outward(
            vals.into_iter().fold(f64::INFINITY, f64::min),
            vals.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }
    fn div_positive(self, other: Self) -> Self {
        if !other.valid() || other.lo <= 0.0 {
            return Self::invalid();
        }
        self.mul(Self::outward(1.0 / other.hi, 1.0 / other.lo))
    }
    fn union(self, other: Self) -> Self {
        if !self.valid() || !other.valid() {
            return Self::invalid();
        }
        Self {
            lo: self.lo.min(other.lo),
            hi: self.hi.max(other.hi),
        }
    }
    fn abs_upper(self) -> f64 {
        if self.valid() {
            self.lo.abs().max(self.hi.abs())
        } else {
            f64::INFINITY
        }
    }
}

fn profile(surface: &Surface, elevated: bool) -> Result<(), Error> {
    for axis in [surface.axes().0, surface.axes().1] {
        if (!elevated && axis.degree() != 8) || !(8..=12).contains(&axis.degree()) {
            return Err(Error::InvalidInput);
        }
        let [a, b] = axis.domain();
        let mut spans = 1;
        let mut previous = a;
        let mut m = 0;
        for &k in axis.knots().iter().filter(|&&k| k > a && k < b) {
            if k != previous {
                spans += 1;
                previous = k;
                m = 0;
            }
            m += 1;
            if m > 5 || spans > 4 {
                return Err(Error::InvalidInput);
            }
        }
    }
    // Dedicated conservative admission, not a change to native NURBS.
    if surface.weights().iter().any(|&w| w < 1e-6 || w > 1.0) {
        return Err(Error::InvalidInput);
    }
    Ok(())
}

fn center_frame(surface: &Surface) -> Result<(Point, [Point; 2]), Error> {
    let [u, v] = chart(surface, [0.5, 0.5]);
    let jet = surface.jet(u, v)?;
    let n = analyze(&jet)?.normal;
    let size = norm(jet[1][0]);
    if !size.is_finite() || size <= 0.0 {
        return Err(Error::Singular);
    }
    let e = jet[1][0].map(|x| x / size);
    let f = cross(n, e);
    Ok((n, [e, f]))
}

fn hull(values: &[[I; 3]]) -> Result<[I; 3], Error> {
    let first = *values.first().ok_or(Error::Singular)?;
    let bounds = values
        .iter()
        .skip(1)
        .fold(first, |a, b| std::array::from_fn(|k| a[k].union(b[k])));
    if bounds.iter().any(|x| !x.valid()) {
        return Err(Error::Singular);
    }
    Ok(bounds)
}

fn derivative_hull(surface: &Surface, controls: &[[I; 3]], axis: usize) -> Result<[I; 3], Error> {
    let (u, v) = surface.axes();
    let shape = [u.pole_count(), v.pole_count()];
    let a = [u, v][axis];
    let step = [1, shape[0]][axis];
    let mut size = shape;
    size[axis] -= 1;
    let mut diff = Vec::with_capacity(size[0] * size[1]);
    for j in 0..size[1] {
        for i in 0..size[0] {
            let index = j * shape[0] + i;
            let k = [i, j][axis];
            let extent = I::point(a.knots()[k + a.degree() + 1]).sub(I::point(a.knots()[k + 1]));
            let scale = I::point(a.degree() as f64).div_positive(extent);
            diff.push(std::array::from_fn(|q| {
                controls[index + step][q].sub(controls[index][q]).mul(scale)
            }));
        }
    }
    hull(&diff)
}

fn jacobian_bound(surface: &Surface, frame: [Point; 2]) -> Result<f64, Error> {
    let origin = surface.poles()[0];
    let controls: Vec<[I; 3]> = surface
        .poles()
        .iter()
        .zip(surface.weights())
        .map(|(p, &w)| {
            let projected = |axis: usize| {
                p.iter()
                    .zip(origin)
                    .zip(frame[axis])
                    .fold(I::point(0.0), |sum, ((&a, b), c)| {
                        sum.add(I::point(a).sub(I::point(b)).mul(I::point(c)))
                    })
                    .mul(I::point(w))
            };
            [projected(0), projected(1), I::point(w)]
        })
        .collect();
    let q = hull(&controls)?;
    let du = derivative_hull(surface, &controls, 0)?;
    let dv = derivative_hull(surface, &controls, 1)?;
    let numerator = |d: [I; 3], k: usize| q[2].mul(d[k]).sub(q[k].mul(d[2]));
    let determinant = numerator(du, 0)
        .mul(numerator(dv, 1))
        .sub(numerator(du, 1).mul(numerator(dv, 0)));
    // W <= 1, so dividing positive determinant by W^4 only increases it.
    if !determinant.valid() || determinant.lo <= 0.0 {
        return Err(Error::ConstraintViolation);
    }
    Ok(determinant.lo)
}

/// Represent the same normalized scalar Bernstein mode in the actual
/// native knot partition by exact knot insertion. Boundary zero
/// coefficients needed for the complete third-order jets are explicit.
struct Bubble {
    nominal: Vec<f64>,
    exact: Vec<I>,
}

// Exact degree elevation of B_{4,8} onto the original clamped native
// degree p: c_i = C(8,4) C(p-8,i-4) / C(p,i). All integers are small
// exact binary64 values for the admitted native degree bound (p <= 12).
// Keep analytic zeros and the original degree-eight unit coefficient
// exact so no protected control or old result is changed.
fn binomial(n: usize, k: usize) -> u32 {
    (0..k).fold(1, |a, i| a * (n - i) as u32 / (i + 1) as u32)
}

fn elevated_coefficient(p: usize, i: usize) -> (f64, I) {
    if i < 4 || i > p - 4 {
        return (0.0, I::point(0.0));
    }
    if p == 8 {
        return (1.0, I::point(1.0));
    }
    let numerator = (70 * binomial(p - 8, i - 4)) as f64;
    let denominator = binomial(p, i) as f64;
    (
        numerator / denominator,
        I::point(numerator).div_positive(I::point(denominator)),
    )
}

// Independently enclose the exact scalar Boehm coefficients in each
// axis. Tensor the intervals to account for all knot-insertion
// roundoff in the subsequent whole displacement bound.
fn exact_axis_bubble(axis: &Axis) -> Result<Vec<I>, Error> {
    let [lo, hi] = axis.domain();
    let p = axis.degree();
    let mut coeff: Vec<I> = (0..=p).map(|i| elevated_coefficient(p, i).1).collect();
    let mut knots = [vec![lo; p + 1], vec![hi; p + 1]].concat();
    let zero = |x: I| x.lo == 0.0 && x.hi == 0.0;
    for &k in axis.knots().iter().filter(|&&k| k > lo && k < hi) {
        let span = knots.partition_point(|&x| x <= k) - 1;
        let m = knots.iter().filter(|&&x| x == k).count();
        let mut next = Vec::with_capacity(coeff.len() + 1);
        for i in 0..=coeff.len() {
            let value = if i <= span - p {
                coeff[i]
            } else if i > span - m {
                coeff[i - 1]
            } else if zero(coeff[i - 1]) && zero(coeff[i]) {
                I::point(0.0)
            } else {
                let alpha = I::point(k)
                    .sub(I::point(knots[i]))
                    .div_positive(I::point(knots[i + p]).sub(I::point(knots[i])));
                I::point(1.0)
                    .sub(alpha)
                    .mul(coeff[i - 1])
                    .add(alpha.mul(coeff[i]))
            };
            if !value.valid() {
                return Err(Error::ConstraintViolation);
            }
            next.push(value);
        }
        knots.insert(span + 1, k);
        coeff = next;
    }
    if knots != axis.knots() {
        return Err(Error::ConstraintViolation);
    }
    Ok(coeff)
}

fn bubble(surface: &Surface) -> Result<Bubble, Error> {
    let bezier = |a: &Axis| {
        let [lo, hi] = a.domain();
        let p = a.degree();
        Axis::new(p, [vec![lo; p + 1], vec![hi; p + 1]].concat())
    };
    let (u, v) = surface.axes();
    let (pu, pv) = (u.degree(), v.degree());
    let poles: Vec<Point> = (0..=pv)
        .flat_map(|j| {
            let b = elevated_coefficient(pv, j).0;
            (0..=pu).map(move |i| [elevated_coefficient(pu, i).0 * b, 0.0, 0.0])
        })
        .collect();
    let count = poles.len();
    let mut mode = Surface::new(bezier(u)?, bezier(v)?, poles, vec![1.0; count])?;
    for (axis, dir) in [(u, Direction::U), (v, Direction::V)] {
        let [a, b] = axis.domain();
        for &k in axis.knots().iter().filter(|&&k| k > a && k < b) {
            mode = insert_knot(&mode, dir, k)?;
        }
    }
    if mode.axes() != surface.axes() {
        return Err(Error::ConstraintViolation);
    }
    let [nu, nv] = [u.pole_count(), v.pole_count()];
    let weights: Vec<f64> = mode.poles().iter().map(|p| p[0]).collect();
    for (index, &b) in weights.iter().enumerate() {
        let i = index % nu;
        let j = index / nu;
        if !(0.0..=1.0).contains(&b) || ((i < 4 || j < 4 || i >= nu - 4 || j >= nv - 4) && b != 0.0)
        {
            return Err(Error::ConstraintViolation);
        }
    }
    let exact_u = exact_axis_bubble(u)?;
    let exact_v = exact_axis_bubble(v)?;
    let zero = |x: I| x.lo == 0.0 && x.hi == 0.0;
    let exact: Vec<I> = exact_v
        .iter()
        .flat_map(|&b| {
            exact_u.iter().map(move |&a| {
                if zero(a) || zero(b) {
                    I::point(0.0)
                } else {
                    a.mul(b)
                }
            })
        })
        .collect();
    if exact.len() != weights.len()
        || weights
            .iter()
            .zip(&exact)
            .any(|(&nominal, &range)| !range.valid() || nominal < range.lo || nominal > range.hi)
    {
        return Err(Error::ConstraintViolation);
    }
    Ok(Bubble {
        nominal: weights,
        exact,
    })
}

fn center_weight(surface: &Surface) -> Result<f64, Error> {
    let (u, v) = surface.axes();
    let [a, b] = chart(surface, [0.5, 0.5]);
    let u = u.basis_derivatives(a, 0)?;
    let v = v.basis_derivatives(b, 0)?;
    let mut result = 0.0;
    for (j, bv) in v.iter().enumerate() {
        for (i, bu) in u.iter().enumerate() {
            result += bu[0] * bv[0] * surface.weights()[j * u.len() + i];
        }
    }
    if !result.is_finite() || result <= 0.0 {
        return Err(Error::Singular);
    }
    Ok(result)
}

// Absolute L1 enclosure (>= Euclidean norm) of actual homogeneous numerator
// residual per coefficient. Explicitly retain every zero-mode pole unchanged.
fn residual(
    before: &Surface,
    after: &Surface,
    beta: &Bubble,
    alpha: f64,
    normal: Point,
) -> Result<f64, Error> {
    if before.axes() != after.axes() || before.weights() != after.weights() {
        return Err(Error::InvalidInput);
    }
    let mut max = 0.0_f64;
    for (i, &b) in beta.exact.iter().enumerate() {
        if b.lo == 0.0 && b.hi == 0.0 {
            if before.poles()[i] != after.poles()[i] {
                return Err(Error::ConstraintViolation);
            }
            continue;
        }
        let mut bound = I::point(0.0);
        for (k, &n) in normal.iter().enumerate() {
            let actual = I::point(after.poles()[i][k])
                .sub(I::point(before.poles()[i][k]))
                .mul(I::point(before.weights()[i]));
            let target = I::point(alpha).mul(b).mul(I::point(n));
            bound = bound.add(I::point(actual.sub(target).abs_upper()));
        }
        if !bound.valid() {
            return Err(Error::ConstraintViolation);
        }
        max = max.max(bound.hi);
    }
    // Existing roundoff guard, not a geometry or benchmark tolerance.
    if max > ROUND_OFF * alpha.abs() {
        return Err(Error::ConstraintViolation);
    }
    Ok(max)
}

/// Capture a single signed rational normal bubble from actual compatible
/// multispan donor before/after surfaces. No fit, mesh, or semantic selection.
pub fn capture_rational_feature(
    before: &Surface,
    after: &Surface,
) -> Result<RationalFeature, Error> {
    capture_feature(before, after, false)
}

/// Capture the same protected signed degree-eight numerator mode in
/// an existing native degree 8..=12 rational chart. Degrees and native
/// knot partitions may differ between donor and destination; the original
/// degree-eight-only API keeps its admission profile.
pub fn capture_degree_elevated_rational_feature(
    before: &Surface,
    after: &Surface,
) -> Result<RationalFeature, Error> {
    capture_feature(before, after, true)
}

fn capture_feature(
    before: &Surface,
    after: &Surface,
    elevated: bool,
) -> Result<RationalFeature, Error> {
    profile(before, elevated)?;
    profile(after, elevated)?;
    if before.axes() != after.axes() || before.weights() != after.weights() {
        return Err(Error::InvalidInput);
    }
    let (normal, frame) = center_frame(before)?;
    jacobian_bound(before, frame)?;
    jacobian_bound(after, frame)?;
    let beta = bubble(before)?;
    let (i, &b) = beta
        .nominal
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(b.1))
        .ok_or(Error::Singular)?;
    if b <= 0.0 {
        return Err(Error::Singular);
    }
    let delta = subtract(after.poles()[i], before.poles()[i]);
    let alpha = dot(delta, normal) * before.weights()[i] / (b * dot(normal, normal));
    let length = signature(before)?.length_mm;
    let normalized_center_displacement = alpha * BUBBLE_PEAK / (center_weight(before)? * length);
    if !normalized_center_displacement.is_finite() || normalized_center_displacement.abs() <= 1e-12
    {
        return Err(Error::ConstraintViolation);
    }
    residual(before, after, &beta, alpha, normal)?;
    Ok(RationalFeature {
        normalized_center_displacement,
        source_length_mm: length,
    })
}

/// Transfer into actual destination basis, with unchanged normalized positive
/// denominator and exact boundary locks. An interior exact hard point
/// conflicts with this nonzero global bubble. Output is immutable proposal.
pub fn transplant_rational_feature(
    feature: &RationalFeature,
    destination: &Surface,
    budget_mm: f64,
    protected_uv: &[[f64; 2]],
) -> Result<RationalFeatureTransfer, Error> {
    transplant_feature(feature, destination, budget_mm, protected_uv, false)
}

/// Transplant the same normalized signed feature onto an existing
/// native degree 8..=12 rational chart, preserving its original degrees,
/// knots, weights and protected perimeter third-order jets. No fit,
/// degree-changing destination edit or additional tolerance.
pub fn transplant_degree_elevated_rational_feature(
    feature: &RationalFeature,
    destination: &Surface,
    budget_mm: f64,
    protected_uv: &[[f64; 2]],
) -> Result<RationalFeatureTransfer, Error> {
    transplant_feature(feature, destination, budget_mm, protected_uv, true)
}

fn transplant_feature(
    feature: &RationalFeature,
    destination: &Surface,
    budget_mm: f64,
    protected_uv: &[[f64; 2]],
    elevated: bool,
) -> Result<RationalFeatureTransfer, Error> {
    if !budget_mm.is_finite() || budget_mm <= 0.0 {
        return Err(Error::InvalidInput);
    }
    for &[u, v] in protected_uv {
        if !(0.0..=1.0).contains(&u) || !(0.0..=1.0).contains(&v) {
            return Err(Error::InvalidInput);
        }
        if u > 0.0 && u < 1.0 && v > 0.0 && v < 1.0 {
            return Err(Error::ConstraintViolation);
        }
    }
    profile(destination, elevated)?;
    let (normal, frame) = center_frame(destination)?;
    jacobian_bound(destination, frame)?;
    let beta = bubble(destination)?;
    let requested_center =
        feature.normalized_center_displacement * signature(destination)?.length_mm;
    let alpha = requested_center * center_weight(destination)? / BUBBLE_PEAK;
    if !alpha.is_finite() || alpha == 0.0 {
        return Err(Error::ConstraintViolation);
    }
    let mut poles = destination.poles().to_vec();
    for (i, &b) in beta.nominal.iter().enumerate() {
        if b == 0.0 {
            continue;
        }
        let edit = alpha * b / destination.weights()[i];
        for (k, &n) in normal.iter().enumerate() {
            poles[i][k] += edit * n;
        }
    }
    let surface = Surface::new(
        destination.axes().0.clone(),
        destination.axes().1.clone(),
        poles,
        destination.weights().to_vec(),
    )?;
    let homogeneous_residual_mm = residual(destination, &surface, &beta, alpha, normal)?;
    let min_w = destination
        .weights()
        .iter()
        .copied()
        .fold(1.0_f64, f64::min);
    let normal_squared = normal.iter().fold(I::point(0.0), |sum, &n| {
        sum.add(I::point(n).mul(I::point(n)))
    });
    if !normal_squared.valid() || normal_squared.lo <= 0.0 {
        return Err(Error::Singular);
    }
    let upper = I::point(alpha.abs())
        .mul(I::point(BUBBLE_PEAK))
        .mul(I::point(normal_squared.hi.sqrt().next_up()))
        .add(I::point(homogeneous_residual_mm))
        .div_positive(I::point(min_w));
    if !upper.valid() || upper.hi > budget_mm {
        return Err(Error::ConstraintViolation);
    }
    let [u, v] = chart(destination, [0.5, 0.5]);
    let actual = subtract(
        surface.jet_ordered(u, v, 0)?[0][0],
        destination.jet_ordered(u, v, 0)?[0][0],
    );
    let center_displacement_mm = dot(actual, normal);
    if !center_displacement_mm.is_finite()
        || (center_displacement_mm - requested_center).abs() > ROUND_OFF * requested_center.abs()
    {
        return Err(Error::ConstraintViolation);
    }
    let projected_jacobian_lower_bound = jacobian_bound(&surface, frame)?;
    Ok(RationalFeatureTransfer {
        surface,
        center_displacement_mm,
        displacement_upper_bound_mm: upper.hi,
        homogeneous_residual_mm,
        projected_jacobian_lower_bound,
    })
}
