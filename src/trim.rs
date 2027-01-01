//! Exact straight-segment trim loops in native surface parameter coordinates.
//! Normalized UV tolerances govern admission; no polygonal approximation of
//! curved trims or topology operations is implied.
use crate::differential::{compare, compare_ordered, NormalAlignment};
use crate::nurbs::{Axis, Surface};
use crate::{Error, Jet, Point, CHOOSE};

type Uv = [f64; 2];
const EPS: f64 = 1e-10;
pub(crate) const MAX_VERTICES: usize = 256;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TrimLocation {
    Inside,
    Boundary,
    Outside,
}

#[derive(Clone, Debug, PartialEq)]
pub struct TrimDomain {
    bounds: [[f64; 2]; 2],
    outer: Vec<Uv>,
    holes: Vec<Vec<Uv>>,
    normalized: Vec<Vec<Uv>>,
}

fn sub(a: Uv, b: Uv) -> Uv {
    [a[0] - b[0], a[1] - b[1]]
}

fn dot(a: Uv, b: Uv) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn cross(a: Uv, b: Uv) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn length(a: Uv) -> f64 {
    a[0].hypot(a[1])
}

fn segment_distance(p: Uv, a: Uv, b: Uv) -> f64 {
    let d = sub(b, a);
    let t = (dot(sub(p, a), d) / dot(d, d)).clamp(0.0, 1.0);
    length(sub(p, [a[0] + t * d[0], a[1] + t * d[1]]))
}

fn segments_touch(a: Uv, b: Uv, c: Uv, d: Uv) -> bool {
    if segment_distance(a, c, d) <= EPS
        || segment_distance(b, c, d) <= EPS
        || segment_distance(c, a, b) <= EPS
        || segment_distance(d, a, b) <= EPS
    {
        return true;
    }
    let side = |x, y, p| cross(sub(y, x), sub(p, x));
    let x = side(a, b, c);
    let y = side(a, b, d);
    let z = side(c, d, a);
    let w = side(c, d, b);
    (x > 0.0 && y < 0.0 || x < 0.0 && y > 0.0) && (z > 0.0 && w < 0.0 || z < 0.0 && w > 0.0)
}

fn locate(p: Uv, poly: &[Uv]) -> TrimLocation {
    let mut inside = false;
    for i in 0..poly.len() {
        let a = poly[i];
        let b = poly[(i + 1) % poly.len()];
        if segment_distance(p, a, b) <= EPS {
            return TrimLocation::Boundary;
        }
        if (a[1] > p[1]) != (b[1] > p[1]) {
            let x = a[0] + (p[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]);
            if p[0] < x {
                inside = !inside;
            }
        }
    }
    if inside {
        TrimLocation::Inside
    } else {
        TrimLocation::Outside
    }
}

fn validate_loop(poly: &[Uv], positive: bool) -> Result<(), Error> {
    let n = poly.len();
    if n < 3 || poly.iter().flatten().any(|v| !(0.0..=1.0).contains(v)) {
        return Err(Error::InvalidInput);
    }
    let mut area = 0.0;
    for i in 0..n {
        let a = poly[i];
        let b = poly[(i + 1) % n];
        let c = poly[(i + 2) % n];
        let d = sub(b, a);
        let e = sub(c, b);
        if length(d) <= EPS || length(e) <= EPS {
            return Err(Error::InvalidInput);
        }
        // Adjacent edges cannot overlap or reverse direction.
        if cross(d, e).abs() <= EPS * length(d) * length(e) && dot(d, e) < 0.0 {
            return Err(Error::InvalidInput);
        }
        area += cross(a, b);
        for j in i + 1..n {
            if j == i + 1 || (i == 0 && j == n - 1) {
                continue;
            }
            if segments_touch(a, b, poly[j], poly[(j + 1) % n]) {
                return Err(Error::InvalidInput);
            }
        }
    }
    if (if positive { area } else { -area }) <= EPS {
        return Err(Error::InvalidInput);
    }
    Ok(())
}

fn loops_touch(a: &[Uv], b: &[Uv]) -> bool {
    (0..a.len()).any(|i| {
        (0..b.len()).any(|j| segments_touch(a[i], a[(i + 1) % a.len()], b[j], b[(j + 1) % b.len()]))
    })
}

impl TrimDomain {
    /// Implicitly closed straight UV loops; outer CCW, holes CW.
    /// No repeated closing vertex, touching loops, self intersections or nesting.
    pub fn new(bounds: [[f64; 2]; 2], outer: Vec<Uv>, holes: Vec<Vec<Uv>>) -> Result<Self, Error> {
        if !bounds
            .iter()
            .all(|b| b.iter().all(|x| x.is_finite()) && (b[1] - b[0]).is_finite() && b[1] > b[0])
            || outer
                .len()
                .saturating_add(holes.iter().map(Vec::len).sum::<usize>())
                > MAX_VERTICES
        {
            return Err(Error::InvalidInput);
        }
        let normalize =
            |p: &Uv| std::array::from_fn(|k| (p[k] - bounds[k][0]) / (bounds[k][1] - bounds[k][0]));
        let normalized: Vec<Vec<Uv>> = std::iter::once(&outer)
            .chain(&holes)
            .map(|poly| poly.iter().map(normalize).collect())
            .collect();
        for (i, poly) in normalized.iter().enumerate() {
            validate_loop(poly, i == 0)?;
        }
        for (i, hole) in normalized.iter().enumerate().skip(1) {
            if locate(hole[0], &normalized[0]) != TrimLocation::Inside
                || loops_touch(hole, &normalized[0])
            {
                return Err(Error::InvalidInput);
            }
            for previous in &normalized[1..i] {
                if loops_touch(hole, previous)
                    || locate(hole[0], previous) != TrimLocation::Outside
                    || locate(previous[0], hole) != TrimLocation::Outside
                {
                    return Err(Error::InvalidInput);
                }
            }
        }
        Ok(Self {
            bounds,
            outer,
            holes,
            normalized,
        })
    }

    pub fn bounds(&self) -> [[f64; 2]; 2] {
        self.bounds
    }
    pub fn outer(&self) -> &[Uv] {
        &self.outer
    }
    pub fn holes(&self) -> &[Vec<Uv>] {
        &self.holes
    }

    pub fn classify(&self, p: Uv) -> Result<TrimLocation, Error> {
        if !p.iter().all(|v| v.is_finite()) {
            return Err(Error::InvalidInput);
        }
        if p.iter()
            .zip(self.bounds)
            .any(|(&x, b)| x < b[0] || x > b[1])
        {
            return Ok(TrimLocation::Outside);
        }
        let q = std::array::from_fn(|k| {
            (p[k] - self.bounds[k][0]) / (self.bounds[k][1] - self.bounds[k][0])
        });
        let outer = locate(q, &self.normalized[0]);
        if outer != TrimLocation::Inside {
            return Ok(outer);
        }
        for h in &self.normalized[1..] {
            match locate(q, h) {
                TrimLocation::Inside => return Ok(TrimLocation::Outside),
                TrimLocation::Boundary => return Ok(TrimLocation::Boundary),
                TrimLocation::Outside => {}
            }
        }
        Ok(TrimLocation::Inside)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct TrimmedSurface {
    surface: Surface,
    domain: TrimDomain,
}

impl TrimmedSurface {
    pub fn new(surface: Surface, domain: TrimDomain) -> Result<Self, Error> {
        if domain.bounds() != [surface.axes().0.domain(), surface.axes().1.domain()] {
            return Err(Error::InvalidInput);
        }
        Ok(Self { surface, domain })
    }

    pub fn surface(&self) -> &Surface {
        &self.surface
    }
    pub fn domain(&self) -> &TrimDomain {
        &self.domain
    }

    pub fn jet(&self, u: f64, v: f64) -> Result<Jet, Error> {
        self.jet_ordered(u, v, 3)
    }

    /// Evaluate the requested derivative order while retaining trim admission.
    pub fn jet_ordered(&self, u: f64, v: f64, order: usize) -> Result<Jet, Error> {
        if self.domain.classify([u, v])? == TrimLocation::Outside {
            return Err(Error::ConstraintViolation);
        }
        self.surface.jet_ordered(u, v, order)
    }
}

/// Exact positive-weight rational curve in a surface's native UV coordinates.
/// This evaluator alone does not certify a closed or simple curved trim loop.
#[derive(Clone, Debug, PartialEq)]
pub struct UvCurve {
    axis: Axis,
    poles: Vec<Uv>,
    weights: Vec<f64>,
}

/// Isolated transverse intersection with a finite UV segment.
/// Both parameter brackets are normalized to their respective domains.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CurveSegmentCrossing {
    pub curve_parameter: [f64; 2],
    pub segment_parameter: [f64; 2],
}

impl UvCurve {
    pub fn new(axis: Axis, poles: Vec<Uv>, weights: Vec<f64>) -> Result<Self, Error> {
        if poles.len() != axis.pole_count()
            || weights.len() != poles.len()
            || !poles.iter().flatten().all(|v| v.is_finite())
            || !weights.iter().all(|w| w.is_finite() && *w > 0.0)
        {
            return Err(Error::InvalidInput);
        }
        let max = weights.iter().copied().fold(0.0_f64, f64::max);
        let weights: Vec<_> = weights.into_iter().map(|w| w / max).collect();
        if weights.iter().any(|w| *w < 1e-12) {
            return Err(Error::InvalidInput);
        }
        Ok(Self {
            axis,
            poles,
            weights,
        })
    }

    pub fn axis(&self) -> &Axis {
        &self.axis
    }
    pub fn poles(&self) -> &[Uv] {
        &self.poles
    }
    pub fn weights(&self) -> &[f64] {
        &self.weights
    }

    /// Native curve derivatives of orders zero through three.
    pub fn jet(&self, t: f64) -> Result<[Uv; 4], Error> {
        let basis = self.axis.basis_jet(t)?;
        let mut h = [[0.0; 3]; 4];
        for (i, b) in basis.iter().enumerate() {
            for (k, row) in h.iter_mut().enumerate() {
                let w = b[k] * self.weights[i];
                row[0] += w * self.poles[i][0];
                row[1] += w * self.poles[i][1];
                row[2] += w;
            }
        }
        if h[0][2] <= 0.0 || !h.iter().flatten().all(|x| x.is_finite()) {
            return Err(Error::Singular);
        }
        let constant: [bool; 2] =
            std::array::from_fn(|d| self.poles.iter().all(|p| p[d] == self.poles[0][d]));
        let mut result = [[0.0; 2]; 4];
        for k in 0..4 {
            for (d, &fixed) in constant.iter().enumerate() {
                // An exactly constant control coordinate is constant for
                // every rational basis value. Preserve that identity at
                // a native domain edge rather than round outside it.
                if fixed {
                    result[k][d] = if k == 0 { self.poles[0][d] } else { 0.0 };
                    continue;
                }
                let mut v = h[k][d];
                for i in 1..=k {
                    v -= CHOOSE[k][i] * h[i][2] * result[k - i][d];
                }
                result[k][d] = v / h[0][2];
            }
        }
        if !result.iter().flatten().all(|x| x.is_finite()) {
            return Err(Error::Singular);
        }
        Ok(result)
    }

    /// Exact single-span rational position, without evaluating derivatives.
    pub fn bezier_point(&self, t: f64) -> Result<Uv, Error> {
        let [lo, hi] = self.axis.domain();
        if !(lo..=hi).contains(&t) {
            return Err(Error::InvalidInput);
        }
        self.bezier_unit_point((t - lo) / (hi - lo))
    }

    fn bezier_unit_point(&self, q: f64) -> Result<Uv, Error> {
        if self.poles.len() != self.axis.degree() + 1 || !(0.0..=1.0).contains(&q) {
            return Err(Error::InvalidInput);
        }
        let mut work: Vec<_> = self
            .poles
            .iter()
            .copied()
            .zip(self.weights.iter().copied())
            .collect();
        for level in 1..work.len() {
            for i in 0..work.len() - level {
                let (a, wa) = work[i];
                let (b, wb) = work[i + 1];
                let x = (1.0 - q) * wa;
                let y = q * wb;
                let w = x + y;
                work[i] = (std::array::from_fn(|k| x / w * a[k] + y / w * b[k]), w);
            }
        }
        let mut point = work[0].0;
        for (d, value) in point.iter_mut().enumerate() {
            if self.poles.iter().all(|p| p[d] == self.poles[0][d]) {
                *value = self.poles[0][d];
            }
        }
        if point.iter().all(|x| x.is_finite()) {
            Ok(point)
        } else {
            Err(Error::Singular)
        }
    }

    /// Isolate simple intersections with an infinite UV line, returning
    /// normalized parameter brackets. Positive rational weights preserve
    /// the roots of the homogeneous signed-distance Bernstein polynomial.
    /// Bounded floating-point isolation, not an interval-arithmetic proof.
    /// Endpoint contacts, coincidence, tangency and unresolved cases fail
    /// closed; this does not construct intersection topology.
    pub fn isolate_bezier_line_crossings(&self, a: Uv, b: Uv) -> Result<Vec<[f64; 2]>, Error> {
        if self.poles.len() != self.axis.degree() + 1
            || self.axis.degree() > 3
            || !a.iter().chain(&b).all(|x| x.is_finite())
        {
            return Err(Error::InvalidInput);
        }
        let direction = sub(b, a);
        let norm = length(direction);
        if !norm.is_finite() || norm <= 0.0 {
            return Err(Error::InvalidInput);
        }
        let direction = direction.map(|x| x / norm);
        let signed = |p: Uv| cross(direction, sub(p, a));
        let scale = self
            .poles
            .iter()
            .map(|&p| length(sub(p, a)))
            .fold(0.0, f64::max);
        let margin = 32.0 * f64::EPSILON * scale;
        let coefficients: Vec<_> = self
            .poles
            .iter()
            .zip(&self.weights)
            .map(|(&p, &w)| w * signed(p))
            .collect();
        if !margin.is_finite() || !coefficients.iter().all(|x| x.is_finite()) {
            return Err(Error::InvalidInput);
        }
        let variations = |c: &[f64]| {
            let mut prior = 0_i8;
            let mut changes = 0;
            for &x in c {
                let sign = if x > 0.0 {
                    1
                } else if x < 0.0 {
                    -1
                } else {
                    0
                };
                if sign != 0 {
                    if prior != 0 && sign != prior {
                        changes += 1;
                    }
                    prior = sign;
                }
            }
            changes
        };
        let split = |c: &[f64], t: f64| {
            let mut work = c.to_vec();
            let mut left = vec![work[0]];
            let mut right = vec![work[work.len() - 1]];
            for level in 1..c.len() {
                for i in 0..c.len() - level {
                    work[i] = (1.0 - t) * work[i] + t * work[i + 1];
                }
                left.push(work[0]);
                right.push(work[c.len() - level - 1]);
            }
            right.reverse();
            (left, right)
        };
        let mut stack = vec![(coefficients, 0.0_f64, 1.0_f64, 0_usize)];
        let mut brackets = Vec::new();
        let mut work = 0;
        while let Some((c, lo, hi, depth)) = stack.pop() {
            work += 1;
            if work > 256 || depth > 64 || c[0].abs() <= margin || c[c.len() - 1].abs() <= margin {
                return Err(Error::ConstraintViolation);
            }
            let count = variations(&c);
            if count == 0 {
                continue;
            }
            if count == 1 && hi - lo <= 1e-10 {
                let x = signed(self.bezier_unit_point(lo)?);
                let y = signed(self.bezier_unit_point(hi)?);
                if !x.is_finite()
                    || !y.is_finite()
                    || x.abs() <= margin
                    || y.abs() <= margin
                    || x.is_sign_positive() == y.is_sign_positive()
                {
                    return Err(Error::ConstraintViolation);
                }
                brackets.push([lo, hi]);
                continue;
            }
            let (mut left, mut right) = split(&c, 0.5);
            let mut t = 0.5;
            if left[left.len() - 1].abs() <= margin {
                if count != 1 {
                    return Err(Error::ConstraintViolation);
                }
                // Do not split exactly on a simple root. A different
                // interior fraction retains a strict sign bracket.
                let mut found = false;
                for ratio in [0.375, 0.625] {
                    let (l, r) = split(&c, ratio);
                    if l[l.len() - 1].abs() > margin {
                        left = l;
                        right = r;
                        t = ratio;
                        found = true;
                        break;
                    }
                }
                if !found {
                    return Err(Error::ConstraintViolation);
                }
            }
            let mid = lo + (hi - lo) * t;
            if mid <= lo || mid >= hi {
                return Err(Error::ConstraintViolation);
            }
            stack.push((right, mid, hi, depth + 1));
            stack.push((left, lo, mid, depth + 1));
        }
        Ok(brackets)
    }

    /// Intersections of two rational graphs sharing a strictly monotone
    /// coordinate, identical normalized weights and Bezier degree.
    /// Returns common normalized parameter brackets, regardless of native
    /// domains. The common coordinate makes the pairing unique. Other
    /// parameterizations, tangencies and coincidences fail closed.
    pub fn isolate_matched_graph_crossings(&self, other: &Self) -> Result<Vec<[f64; 2]>, Error> {
        let degree = self.axis.degree();
        if degree > 3
            || self.poles.len() != degree + 1
            || other.axis.degree() != degree
            || other.poles.len() != degree + 1
            || self.weights != other.weights
        {
            return Err(Error::InvalidInput);
        }
        let k = (0..2)
            .find(|&k| {
                self.poles
                    .iter()
                    .zip(&other.poles)
                    .all(|(a, b)| a[k] == b[k])
                    && (self.poles.windows(2).all(|w| w[0][k] < w[1][k])
                        || self.poles.windows(2).all(|w| w[0][k] > w[1][k]))
            })
            .ok_or(Error::InvalidInput)?;
        let d = 1 - k;
        let poles: Vec<_> = self
            .poles
            .iter()
            .zip(&other.poles)
            .map(|(a, b)| [a[k], a[d] - b[d]])
            .collect();
        let difference = Self::new(self.axis.clone(), poles, self.weights.clone())?;
        let roots = difference.isolate_bezier_line_crossings([0.0, 0.0], [1.0, 0.0])?;
        for &[lo, hi] in &roots {
            let delta = |t| -> Result<f64, Error> {
                let a = self.bezier_unit_point(t)?;
                let b = other.bezier_unit_point(t)?;
                Ok(a[d] - b[d])
            };
            let a = delta(lo)?;
            let b = delta(hi)?;
            if !a.is_finite()
                || !b.is_finite()
                || a == 0.0
                || b == 0.0
                || a.is_sign_positive() == b.is_sign_positive()
            {
                return Err(Error::ConstraintViolation);
            }
        }
        Ok(roots)
    }

    /// Restrict isolated supporting-line crossings to a finite segment.
    /// The positive-weight subarc hull bounds the segment parameter;
    /// unresolved endpoint contacts fail closed rather than being snapped.
    pub fn isolate_bezier_segment_crossings(
        &self,
        a: Uv,
        b: Uv,
    ) -> Result<Vec<CurveSegmentCrossing>, Error> {
        let roots = self.isolate_bezier_line_crossings(a, b)?;
        let d = sub(b, a);
        let norm = length(d);
        let unit = d.map(|v| v / norm);
        let project = |p: Uv| dot(sub(p, a), unit) / norm;
        let [start, end] = self.axis.domain();
        let mut hits = Vec::new();
        for [lo, hi] in roots {
            let low = start + (end - start) * lo;
            let high = start + (end - start) * hi;
            let (_, right) = self.split_bezier(low)?;
            let (cell, _) = right.split_bezier(high)?;
            let min = cell
                .poles
                .iter()
                .map(|&p| project(p))
                .fold(f64::INFINITY, f64::min);
            let max = cell
                .poles
                .iter()
                .map(|&p| project(p))
                .fold(f64::NEG_INFINITY, f64::max);
            if !min.is_finite() || !max.is_finite() {
                return Err(Error::ConstraintViolation);
            }
            // Small outward floating-point safety pad; this is not a
            // rigorous interval arithmetic enclosure.
            let pad = 64.0 * f64::EPSILON * min.abs().max(max.abs()).max(1.0);
            let bounds = [min - pad, max + pad];
            if bounds[1] < -EPS || bounds[0] > 1.0 + EPS {
                continue;
            }
            if bounds[0] <= EPS || bounds[1] >= 1.0 - EPS {
                return Err(Error::ConstraintViolation);
            }
            hits.push(CurveSegmentCrossing {
                curve_parameter: [lo, hi],
                segment_parameter: bounds,
            });
        }
        Ok(hits)
    }

    /// Evaluate the exact composed curve in XYZ without refitting.
    pub fn lifted_jet(&self, surface: &Surface, t: f64) -> Result<[Point; 4], Error> {
        let uv = self.jet(t)?;
        lift_jet(surface, &uv)
    }
}

pub(crate) fn lift_jet(surface: &Surface, uv: &[Uv; 4]) -> Result<[Point; 4], Error> {
    let j = surface.jet(uv[0][0], uv[0][1])?;
    let [a, b] = uv[1];
    let [c, d] = uv[2];
    let [e, f] = uv[3];
    let first = std::array::from_fn(|k| j[1][0][k] * a + j[0][1][k] * b);
    let second = std::array::from_fn(|k| {
        j[1][0][k] * c
            + j[0][1][k] * d
            + j[2][0][k] * a * a
            + 2.0 * j[1][1][k] * a * b
            + j[0][2][k] * b * b
    });
    let third = std::array::from_fn(|k| {
        j[1][0][k] * e
            + j[0][1][k] * f
            + 3.0 * (j[2][0][k] * a * c + j[1][1][k] * (a * d + b * c) + j[0][2][k] * b * d)
            + j[3][0][k] * a.powi(3)
            + 3.0 * j[2][1][k] * a * a * b
            + 3.0 * j[1][2][k] * a * b * b
            + j[0][3][k] * b.powi(3)
    });
    let result = [j[0][0], first, second, third];
    if !result.iter().flatten().all(|v| v.is_finite()) {
        return Err(Error::Singular);
    }
    Ok(result)
}

/// Stable segment index within the immutable trim domain. Loop zero is the
/// outer boundary; subsequent loop indices refer to holes in input order.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TrimSegment {
    pub loop_index: usize,
    pub segment_index: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TrimSeam {
    pub a: TrimSegment,
    pub b: TrimSegment,
    pub reverse: bool,
    pub alignment: NormalAlignment,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TrimSeamReport {
    pub max_position_gap_mm: f64,
    pub max_normal_angle_deg: f64,
    pub max_shape_operator_gap: f64,
    pub max_curvature_gradient_gap: f64,
    pub samples: usize,
}

impl TrimmedSurface {
    fn segment(&self, segment: TrimSegment) -> Result<[Uv; 2], Error> {
        let poly = if segment.loop_index == 0 {
            self.domain.outer()
        } else {
            self.domain
                .holes()
                .get(segment.loop_index - 1)
                .ok_or(Error::InvalidInput)?
        };
        let a = *poly.get(segment.segment_index).ok_or(Error::InvalidInput)?;
        let b = poly[(segment.segment_index + 1) % poly.len()];
        Ok([a, b])
    }

    /// Exact lift of a straight native UV boundary segment, with derivatives
    /// in its own normalized segment parameter. No surface refitting.
    pub fn boundary_jet(&self, segment: TrimSegment, t: f64) -> Result<[Point; 4], Error> {
        let endpoints = self.segment(segment)?;
        let uv = segment_jet(endpoints, t)?;
        lift_jet(&self.surface, &uv)
    }
}

fn segment_jet([a, b]: [Uv; 2], t: f64) -> Result<[Uv; 4], Error> {
    if !(0.0..=1.0).contains(&t) {
        return Err(Error::InvalidInput);
    }
    let p =
        std::array::from_fn(|k| (a[k] + t * (b[k] - a[k])).clamp(a[k].min(b[k]), a[k].max(b[k])));
    Ok([p, sub(b, a), [0.0; 2], [0.0; 2]])
}

fn add_knot_samples(
    surface: &Surface,
    [a, b]: [Uv; 2],
    reverse: bool,
    samples: &mut Vec<f64>,
) -> Result<(), Error> {
    let (u, v) = surface.axes();
    for (k, axis) in [u, v].into_iter().enumerate() {
        let knots = axis.knots();
        let [lo, hi] = axis.domain();
        let mut i = 0;
        while i < knots.len() {
            let value = knots[i];
            let mut j = i + 1;
            while j < knots.len() && knots[j] == value {
                j += 1;
            }
            if value > lo && value < hi && value >= a[k].min(b[k]) && value <= a[k].max(b[k]) {
                // Do not interpret a one-sided third derivative as a regular
                // geometric jet at a knot with insufficient continuity.
                if j - i + 3 > axis.degree() {
                    return Err(Error::ConstraintViolation);
                }
                if a[k] != b[k] {
                    let t = ((value - a[k]) / (b[k] - a[k])).clamp(0.0, 1.0);
                    samples.push(if reverse { 1.0 - t } else { t });
                }
            }
            i = j;
        }
    }
    Ok(())
}

/// Sample corresponding straight trim segments, including crossed regular
/// interior knots. Explicit reversal and normal alignment are caller-defined.
/// Reports mismatches without repairing or certifying the seam globally.
pub fn compare_trim_segments(
    a: &TrimmedSurface,
    b: &TrimmedSurface,
    seam: TrimSeam,
    subdivisions: usize,
) -> Result<TrimSeamReport, Error> {
    if !(1..=256).contains(&subdivisions) {
        return Err(Error::InvalidInput);
    }
    let ap = a.segment(seam.a)?;
    let bp = b.segment(seam.b)?;
    let mut samples: Vec<_> = (0..=subdivisions)
        .map(|i| i as f64 / subdivisions as f64)
        .collect();
    add_knot_samples(&a.surface, ap, false, &mut samples)?;
    add_knot_samples(&b.surface, bp, seam.reverse, &mut samples)?;
    samples.sort_by(f64::total_cmp);
    samples.dedup_by(|x, y| *x == *y);
    let mut result = TrimSeamReport {
        max_position_gap_mm: 0.0,
        max_normal_angle_deg: 0.0,
        max_shape_operator_gap: 0.0,
        max_curvature_gradient_gap: 0.0,
        samples: samples.len(),
    };
    for t in samples {
        let x = segment_jet(ap, t)?[0];
        let y = segment_jet(bp, if seam.reverse { 1.0 - t } else { t })?[0];
        let ja = a.surface.jet(x[0], x[1])?;
        let jb = b.surface.jet(y[0], y[1])?;
        let report = compare(&ja, &jb, seam.alignment)?;
        result.max_position_gap_mm = result.max_position_gap_mm.max(report.position_gap_mm);
        result.max_normal_angle_deg = result.max_normal_angle_deg.max(report.normal_angle_deg);
        result.max_shape_operator_gap =
            result.max_shape_operator_gap.max(report.shape_operator_gap);
        result.max_curvature_gradient_gap = result
            .max_curvature_gradient_gap
            .max(report.curvature_gradient_gap);
    }
    Ok(result)
}

impl UvCurve {
    /// Exact homogeneous de Casteljau subdivision of a single clamped span.
    /// Both child curves retain the original native parameter coordinates.
    pub fn split_bezier(&self, t: f64) -> Result<(Self, Self), Error> {
        let [lo, hi] = self.axis.domain();
        let p = self.axis.degree();
        if self.poles.len() != p + 1 || !t.is_finite() || t <= lo || t >= hi {
            return Err(Error::InvalidInput);
        }
        let s = (t - lo) / (hi - lo);
        let mut work: Vec<_> = self
            .poles
            .iter()
            .zip(&self.weights)
            .map(|(&p, &w)| (p, w))
            .collect();
        let mut left = vec![work[0]];
        let mut right = vec![work[p]];
        for level in 1..=p {
            for i in 0..=p - level {
                let (a, wa) = work[i];
                let (b, wb) = work[i + 1];
                let x = (1.0 - s) * wa;
                let y = s * wb;
                let w = x + y;
                // Form the homogeneous numerator before dividing, rather
                // than round each normalized coefficient separately.
                work[i] = (std::array::from_fn(|k| (x * a[k] + y * b[k]) / w), w);
            }
            left.push(work[0]);
            right.push(work[p - level]);
        }
        right.reverse();
        let make = |data: Vec<(Uv, f64)>, a, b| {
            let mut knots = vec![a; p + 1];
            knots.extend(vec![b; p + 1]);
            let (poles, weights) = data.into_iter().unzip();
            Self::new(Axis::new(p, knots)?, poles, weights)
        };
        Ok((make(left, lo, t)?, make(right, t, hi)?))
    }

    /// Reverse the traversal of a single-span arc while retaining its domain.
    pub fn reversed_bezier(&self) -> Result<Self, Error> {
        if self.poles.len() != self.axis.degree() + 1 {
            return Err(Error::InvalidInput);
        }
        Self::new(
            self.axis.clone(),
            self.poles.iter().rev().copied().collect(),
            self.weights.iter().rev().copied().collect(),
        )
    }

    /// Exact homogeneous degree elevation, not sampling or refitting.
    pub fn elevated_bezier(&self) -> Result<Self, Error> {
        let p = self.axis.degree();
        if self.poles.len() != p + 1 || p >= 12 {
            return Err(Error::InvalidInput);
        }
        let [lo, hi] = self.axis.domain();
        let mut poles = vec![self.poles[0]];
        let mut weights = vec![self.weights[0]];
        for i in 1..=p {
            let alpha = i as f64 / (p + 1) as f64;
            let a = alpha * self.weights[i - 1];
            let b = (1.0 - alpha) * self.weights[i];
            let w = a + b;
            poles.push(std::array::from_fn(|k| {
                a / w * self.poles[i - 1][k] + b / w * self.poles[i][k]
            }));
            weights.push(w);
        }
        poles.push(self.poles[p]);
        weights.push(self.weights[p]);
        let mut knots = vec![lo; p + 2];
        knots.extend(vec![hi; p + 2]);
        Self::new(Axis::new(p + 1, knots)?, poles, weights)
    }
}

/// Restricted exact curved outer domain: positive-weight single-span arcs
/// ordered counterclockwise around an interior center, with a single winding.
/// The control-pole angular ordering is a sufficient star-shapedness test.
/// No curved holes, general intersections or arbitrary loops are admitted.
#[derive(Clone, Debug, PartialEq)]
pub struct RadialTrimDomain {
    bounds: [[f64; 2]; 2],
    center: Uv,
    curves: Vec<UvCurve>,
    starts: Vec<f64>,
    origin_angle: f64,
}

impl RadialTrimDomain {
    pub fn new(bounds: [[f64; 2]; 2], center: Uv, curves: Vec<UvCurve>) -> Result<Self, Error> {
        if !(3..=64).contains(&curves.len())
            || !bounds.iter().all(|b| {
                b.iter().all(|x| x.is_finite()) && (b[1] - b[0]).is_finite() && b[1] > b[0]
            })
            || !center
                .iter()
                .zip(bounds)
                .all(|(&x, b)| x > b[0] && x < b[1])
        {
            return Err(Error::InvalidInput);
        }
        let radial =
            |p: Uv| std::array::from_fn(|k| (p[k] - center[k]) / (bounds[k][1] - bounds[k][0]));
        let mut starts = vec![0.0];
        for (i, c) in curves.iter().enumerate() {
            if c.poles.len() != c.axis.degree() + 1
                || *c.poles.last().ok_or(Error::InvalidInput)?
                    != curves[(i + 1) % curves.len()].poles[0]
                || !c
                    .poles
                    .iter()
                    .all(|p| p.iter().zip(bounds).all(|(&x, b)| x >= b[0] && x <= b[1]))
            {
                return Err(Error::InvalidInput);
            }
            let r: Vec<Uv> = c.poles.iter().copied().map(radial).collect();
            if r.iter().any(|p| length(*p) <= EPS) {
                return Err(Error::InvalidInput);
            }
            let a = r[0];
            let b = r[r.len() - 1];
            // All rays must lie in the same strict sector of width < pi.
            let width = cross(a, b).atan2(dot(a, b));
            if !(EPS..std::f64::consts::PI - EPS).contains(&width) {
                return Err(Error::InvalidInput);
            }
            let mut previous = 0.0;
            for (j, &v) in r.iter().enumerate().skip(1) {
                let angle = cross(a, v).atan2(dot(a, v));
                if angle <= previous + EPS
                    || angle > width + EPS
                    || (j == r.len() - 1 && (angle - width).abs() > EPS)
                {
                    return Err(Error::InvalidInput);
                }
                previous = angle;
            }
            starts.push(starts.last().copied().unwrap_or(0.0) + width);
        }
        if (starts[curves.len()] - std::f64::consts::TAU).abs() > EPS {
            return Err(Error::InvalidInput);
        }
        let a: Uv = radial(curves[0].poles[0]);
        let origin_angle = a[1].atan2(a[0]);
        Ok(Self {
            bounds,
            center,
            curves,
            starts,
            origin_angle,
        })
    }

    pub fn bounds(&self) -> [[f64; 2]; 2] {
        self.bounds
    }
    pub fn curves(&self) -> &[UvCurve] {
        &self.curves
    }

    /// Refine one arc exactly; revalidate the radial admission contract.
    pub fn subdivide_arc(&self, index: usize, t: f64) -> Result<Self, Error> {
        let arc = self.curves.get(index).ok_or(Error::InvalidInput)?;
        let (a, b) = arc.split_bezier(t)?;
        let mut curves = self.curves.clone();
        curves.splice(index..=index, [a, b]);
        Self::new(self.bounds, self.center, curves)
    }

    /// Angular bisection on the exact rational curve, not a tessellated loop.
    /// Boundary tolerance is normalized radial distance, not XYZ distance.
    pub fn classify(&self, p: Uv) -> Result<TrimLocation, Error> {
        if !p.iter().all(|x| x.is_finite()) {
            return Err(Error::InvalidInput);
        }
        if p.iter()
            .zip(self.bounds)
            .any(|(&x, b)| x < b[0] || x > b[1])
        {
            return Ok(TrimLocation::Outside);
        }
        let radial = |p: Uv| {
            std::array::from_fn(|k| {
                (p[k] - self.center[k]) / (self.bounds[k][1] - self.bounds[k][0])
            })
        };
        let r: Uv = radial(p);
        let radius = length(r);
        if radius == 0.0 {
            return Ok(TrimLocation::Inside);
        }
        let angle = (r[1].atan2(r[0]) - self.origin_angle).rem_euclid(std::f64::consts::TAU);
        let i = self
            .starts
            .partition_point(|x| *x <= angle)
            .saturating_sub(1)
            .min(self.curves.len() - 1);
        let c = &self.curves[i];
        let (mut lo, mut hi) = (0.0, 1.0);
        let unit = r.map(|x| x / radius);
        for _ in 0..64 {
            let mid = lo + 0.5 * (hi - lo);
            if cross(unit, radial(c.bezier_unit_point(mid)?)) < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let point = radial(c.bezier_unit_point(lo + 0.5 * (hi - lo))?);
        if cross(unit, point).abs() > EPS {
            return Err(Error::Singular);
        }
        let boundary = length(point);
        Ok(if (radius - boundary).abs() <= EPS {
            TrimLocation::Boundary
        } else if radius < boundary {
            TrimLocation::Inside
        } else {
            TrimLocation::Outside
        })
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct CurvedTrimmedSurface {
    surface: Surface,
    domain: RadialTrimDomain,
}

impl CurvedTrimmedSurface {
    pub fn new(surface: Surface, domain: RadialTrimDomain) -> Result<Self, Error> {
        if domain.bounds() != [surface.axes().0.domain(), surface.axes().1.domain()] {
            return Err(Error::InvalidInput);
        }
        Ok(Self { surface, domain })
    }
    pub fn surface(&self) -> &Surface {
        &self.surface
    }
    pub fn domain(&self) -> &RadialTrimDomain {
        &self.domain
    }
    pub fn jet(&self, u: f64, v: f64) -> Result<Jet, Error> {
        if self.domain.classify([u, v])? == TrimLocation::Outside {
            return Err(Error::ConstraintViolation);
        }
        self.surface.jet(u, v)
    }
    pub fn boundary_jet(&self, index: usize, t: f64) -> Result<[Point; 4], Error> {
        self.domain
            .curves
            .get(index)
            .ok_or(Error::InvalidInput)?
            .lifted_jet(&self.surface, t)
    }
}

use crate::constraints::{pivot_order, solve, Constraint};
use crate::network::{Edit, NetworkError};

/// Explicit correspondence between straight UV trim segments of two faces.
/// This experimental network enforces G0 only, not G1–G3.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TrimJoin {
    pub a: usize,
    pub b: usize,
    pub seam: TrimSeam,
}

#[derive(Clone, Debug, PartialEq)]
pub struct TrimCandidate {
    pub faces: Vec<TrimmedSurface>,
    pub max_position_gap_mm: f64,
    pub max_edit_residual: f64,
    pub rank: usize,
}

#[derive(Clone, Debug)]
pub struct TrimNetwork {
    projected_normals: Option<Vec<Point>>,
    faces: Vec<TrimmedSurface>,
    joins: Vec<TrimJoin>,
    offsets: Vec<usize>,
    rows: Vec<Constraint>,
    order: usize,
    orders: Vec<usize>,
}

const TRIM_RESIDUAL: f64 = 1e-8;

fn position_terms(
    surface: &Surface,
    uv: Uv,
    offset: usize,
    sign: f64,
) -> Result<Vec<(usize, f64)>, NetworkError> {
    let terms = surface
        .pole_sensitivities(uv[0], uv[1])
        .map_err(NetworkError::Geometry)?;
    Ok(terms
        .into_iter()
        .filter(|p| p.jet[0][0] != 0.0)
        .map(|p| (offset + p.index, sign * p.jet[0][0]))
        .collect())
}

// Native knot crossings of a straight UV segment, expressed in the
// canonical paired parameter. For positional joins only C0 is required.
fn trim_breaks(surface: &Surface, [a, b]: [Uv; 2], reverse: bool, out: &mut Vec<f64>) {
    let (u, v) = surface.axes();
    for (k, axis) in [u, v].into_iter().enumerate() {
        if a[k] == b[k] {
            continue;
        }
        for &knot in axis.knots() {
            let t = (knot - a[k]) / (b[k] - a[k]);
            if t > 0.0 && t < 1.0 {
                out.push(if reverse { 1.0 - t } else { t });
            }
        }
    }
}

fn paired_breaks(a: &Surface, ap: [Uv; 2], b: &Surface, bp: [Uv; 2], reverse: bool) -> Vec<f64> {
    let mut out = vec![0.0, 1.0];
    trim_breaks(a, ap, false, &mut out);
    trim_breaks(b, bp, reverse, &mut out);
    out.sort_by(f64::total_cmp);
    out.dedup_by(|x, y| *x == *y);
    out
}

fn trim_node(span: &[f64], i: usize, n: usize) -> f64 {
    let q = 0.5 * (1.0 - ((2 * i + 1) as f64 * std::f64::consts::PI / (2 * n) as f64).cos());
    span[0] + q * (span[1] - span[0])
}

fn require_trim_order(
    surface: &Surface,
    [a, b]: [Uv; 2],
    order: usize,
) -> Result<(), NetworkError> {
    let (u, v) = surface.axes();
    for (k, axis) in [u, v].into_iter().enumerate() {
        let knots = axis.knots();
        let [lo, hi] = axis.domain();
        let mut i = 0;
        while i < knots.len() {
            let value = knots[i];
            let mut j = i + 1;
            while j < knots.len() && knots[j] == value {
                j += 1;
            }
            if value > lo
                && value < hi
                && value >= a[k].min(b[k])
                && value <= a[k].max(b[k])
                && j - i + order > axis.degree()
            {
                return Err(NetworkError::Unsupported);
            }
            i = j;
        }
    }
    Ok(())
}

impl TrimNetwork {
    /// Bounded, fixed-weight, multi-span rational support surfaces with
    /// explicit straight trim correspondence. No topology change is allowed.
    pub fn new(faces: Vec<TrimmedSurface>, joins: Vec<TrimJoin>) -> Result<Self, NetworkError> {
        Self::new_matched_jets(faces, joins, 0)
    }

    /// For positive order, require identical axes, weights, native UV
    /// correspondence and normal orientation. Match all native mixed jets.
    /// This sufficient condition is stronger than geometric continuity.
    pub fn new_matched_jets(
        faces: Vec<TrimmedSurface>,
        joins: Vec<TrimJoin>,
        order: usize,
    ) -> Result<Self, NetworkError> {
        let orders = vec![order; joins.len()];
        Self::build_mixed(faces, joins, orders, order)
    }

    /// Assign an independent continuity order (0–3) to every join.
    pub fn new_mixed(
        faces: Vec<TrimmedSurface>,
        joins: Vec<TrimJoin>,
        orders: Vec<usize>,
    ) -> Result<Self, NetworkError> {
        let order = orders.iter().copied().min().unwrap_or(0);
        Self::build_mixed(faces, joins, orders, order)
    }

    fn build_mixed(
        faces: Vec<TrimmedSurface>,
        joins: Vec<TrimJoin>,
        orders: Vec<usize>,
        order: usize,
    ) -> Result<Self, NetworkError> {
        if order > 3 || orders.len() != joins.len() || orders.iter().any(|&x| x > 3) {
            return Err(NetworkError::InvalidInput);
        }
        if faces.is_empty() || faces.len() > 16 || joins.len() > 32 {
            return Err(NetworkError::InvalidInput);
        }
        let mut offsets = vec![0];
        for face in &faces {
            let (u, v) = face.surface.axes();
            if [u, v].iter().any(|a| a.degree() > 3) {
                return Err(NetworkError::Unsupported);
            }
            let count = offsets.last().copied().unwrap_or(0) + face.surface.poles().len();
            if count > 256 {
                return Err(NetworkError::InvalidInput);
            }
            offsets.push(count);
        }
        let mut used = std::collections::BTreeSet::new();
        let mut rows = Vec::new();
        for (join, &order) in joins.iter().zip(&orders) {
            if join.a >= faces.len()
                || join.b >= faces.len()
                || join.a == join.b
                || !used.insert((join.a, join.seam.a.loop_index, join.seam.a.segment_index))
                || !used.insert((join.b, join.seam.b.loop_index, join.seam.b.segment_index))
            {
                return Err(NetworkError::InvalidInput);
            }
            let a = &faces[join.a];
            let b = &faces[join.b];
            let ap = a.segment(join.seam.a).map_err(NetworkError::Geometry)?;
            let bp = b.segment(join.seam.b).map_err(NetworkError::Geometry)?;
            if order > 0 {
                let paired = if join.seam.reverse {
                    [bp[1], bp[0]]
                } else {
                    bp
                };
                if ap != paired
                    || a.surface.axes() != b.surface.axes()
                    || a.surface.weights() != b.surface.weights()
                    || join.seam.alignment != NormalAlignment::Same
                {
                    return Err(NetworkError::Unsupported);
                }
                require_trim_order(&a.surface, ap, order)?;
            }
            let degree = |face: &TrimmedSurface| {
                let (u, v) = face.surface.axes();
                u.degree() + v.degree()
            };
            // Cross multiplication of the two positive denominators makes
            // each rational position mismatch a polynomial of degree <= da+db.
            let nodes = if order == 0 {
                degree(a) + degree(b) + 1
            } else {
                degree(a) + 1
            };
            let breaks = paired_breaks(&a.surface, ap, &b.surface, bp, join.seam.reverse);
            for span in breaks.windows(2) {
                for i in 0..nodes {
                    if rows.len() >= 1024 {
                        return Err(NetworkError::InvalidInput);
                    }
                    let t = trim_node(span, i, nodes);
                    let x = segment_jet(ap, t).map_err(NetworkError::Geometry)?[0];
                    let y = segment_jet(bp, if join.seam.reverse { 1.0 - t } else { t })
                        .map_err(NetworkError::Geometry)?[0];
                    let sa = a
                        .surface
                        .pole_sensitivities(x[0], x[1])
                        .map_err(NetworkError::Geometry)?;
                    let sb = b
                        .surface
                        .pole_sensitivities(y[0], y[1])
                        .map_err(NetworkError::Geometry)?;
                    for du in 0..=order {
                        for dv in 0..=order - du {
                            let mut terms = Vec::new();
                            for (s, offset, sign) in
                                [(&sa, offsets[join.a], 1.0), (&sb, offsets[join.b], -1.0)]
                            {
                                terms.extend(
                                    s.iter()
                                        .filter(|p| p.jet[du][dv] != 0.0)
                                        .map(|p| (offset + p.index, sign * p.jet[du][dv])),
                                );
                            }
                            if terms.is_empty() {
                                continue;
                            }
                            if rows.len() >= 1024 {
                                return Err(NetworkError::InvalidInput);
                            }
                            rows.push(Constraint {
                                terms,
                                target: [0.0; 3],
                            });
                        }
                    }
                }
            }
        }
        // Keep every collocation equation but prioritize independent rows.
        pivot_order(&mut rows).map_err(NetworkError::Solve)?;
        Ok(Self {
            faces,
            joins,
            offsets,
            rows,
            order,
            orders,
            projected_normals: None,
        })
    }

    /// Require a conservative projected-normal bound on every support cell.
    pub fn with_projected_normals(mut self, directions: Vec<Point>) -> Result<Self, NetworkError> {
        if directions.len() != self.faces.len() {
            return Err(NetworkError::InvalidInput);
        }
        for (face, &direction) in self.faces.iter().zip(&directions) {
            crate::differential::certify_rational_surface_normal(&face.surface, direction)
                .map_err(NetworkError::Geometry)?;
        }
        self.projected_normals = Some(directions);
        Ok(self)
    }

    pub fn projected_normals(&self) -> Option<&[Point]> {
        self.projected_normals.as_deref()
    }

    pub fn faces(&self) -> &[TrimmedSurface] {
        &self.faces
    }
    /// Minimum requested order; use join_orders for mixed networks.
    pub fn matched_order(&self) -> usize {
        self.order
    }

    pub fn join_orders(&self) -> &[usize] {
        &self.orders
    }
    pub fn joins(&self) -> &[TrimJoin] {
        &self.joins
    }

    fn edit_row(&self, edit: Edit) -> Result<Constraint, NetworkError> {
        match edit {
            Edit::Pole {
                patch,
                u,
                v,
                target,
            } => {
                let f = self.faces.get(patch).ok_or(NetworkError::InvalidInput)?;
                let (a, b) = f.surface.axes();
                if u >= a.pole_count() || v >= b.pole_count() {
                    return Err(NetworkError::InvalidInput);
                }
                Ok(Constraint {
                    terms: vec![(self.offsets[patch] + v * a.pole_count() + u, 1.0)],
                    target,
                })
            }
            Edit::Point { patch, uv, target } => {
                let f = self.faces.get(patch).ok_or(NetworkError::InvalidInput)?;
                if f.domain.classify(uv).map_err(NetworkError::Geometry)? == TrimLocation::Outside {
                    return Err(NetworkError::InvalidInput);
                }
                Ok(Constraint {
                    terms: position_terms(&f.surface, uv, self.offsets[patch], 1.0)?,
                    target,
                })
            }
        }
    }

    pub fn propose(&self, edits: &[Edit]) -> Result<TrimCandidate, NetworkError> {
        if edits.len() > 1024 - self.rows.len() {
            return Err(NetworkError::InvalidInput);
        }
        let reference: Vec<_> = self
            .faces
            .iter()
            .flat_map(|f| f.surface.poles().iter().copied())
            .collect();
        let mut rows = self.rows.clone();
        for &edit in edits {
            rows.push(self.edit_row(edit)?);
        }
        let solved = solve(&reference, &rows).map_err(NetworkError::Solve)?;
        let mut faces = Vec::with_capacity(self.faces.len());
        for (i, f) in self.faces.iter().enumerate() {
            let (u, v) = f.surface.axes();
            let s = Surface::new(
                u.clone(),
                v.clone(),
                solved.points[self.offsets[i]..self.offsets[i + 1]].to_vec(),
                f.surface.weights().to_vec(),
            )
            .map_err(NetworkError::Geometry)?;
            // Conservative regularity check on the whole support, including
            // untrimmed portions. Sampling is not a global regularity proof.
            let [a, b] = u.domain();
            let [c, d] = v.domain();
            for m in 0..=10 {
                for n in 0..=10 {
                    let j = s
                        .jet(
                            (a + (b - a) * m as f64 / 10.0).clamp(a, b),
                            (c + (d - c) * n as f64 / 10.0).clamp(c, d),
                        )
                        .map_err(NetworkError::Geometry)?;
                    crate::differential::analyze(&j).map_err(NetworkError::Geometry)?;
                }
            }
            if let Some(directions) = &self.projected_normals {
                crate::differential::certify_rational_surface_normal(&s, directions[i])
                    .map_err(NetworkError::Geometry)?;
            }
            faces.push(TrimmedSurface::new(s, f.domain.clone()).map_err(NetworkError::Geometry)?);
        }
        let mut max_position_gap_mm = 0.0_f64;
        for (join, &order) in self.joins.iter().zip(&self.orders) {
            let a = &faces[join.a];
            let b = &faces[join.b];
            let ap = a.segment(join.seam.a).map_err(NetworkError::Geometry)?;
            let bp = b.segment(join.seam.b).map_err(NetworkError::Geometry)?;
            let breaks = paired_breaks(&a.surface, ap, &b.surface, bp, join.seam.reverse);
            let mut samples: Vec<_> = (0..=64).map(|i| i as f64 / 64.0).collect();
            samples.extend(breaks.iter().copied());
            samples.extend(
                breaks
                    .windows(2)
                    .flat_map(|w| (1..=8).map(move |k| w[0] + (w[1] - w[0]) * k as f64 / 9.0)),
            );
            for t in samples {
                let x = segment_jet(ap, t).map_err(NetworkError::Geometry)?[0];
                let y = segment_jet(bp, if join.seam.reverse { 1.0 - t } else { t })
                    .map_err(NetworkError::Geometry)?[0];
                let p = a
                    .jet_ordered(x[0], x[1], order)
                    .map_err(NetworkError::Geometry)?;
                let q = b
                    .jet_ordered(y[0], y[1], order)
                    .map_err(NetworkError::Geometry)?;
                if order > 0 {
                    for (du, row) in p.iter().enumerate().take(order + 1) {
                        for (dv, v) in row.iter().enumerate().take(order - du + 1) {
                            if crate::distance(*v, q[du][dv]) > TRIM_RESIDUAL {
                                return Err(NetworkError::Validation);
                            }
                        }
                    }
                    let report = compare_ordered(&p, &q, join.seam.alignment, order)
                        .map_err(NetworkError::Geometry)?;
                    if report.normal_angle_deg.is_some_and(|x| x > TRIM_RESIDUAL)
                        || report.shape_operator_gap.is_some_and(|x| x > TRIM_RESIDUAL)
                        || report
                            .curvature_gradient_gap
                            .is_some_and(|x| x > TRIM_RESIDUAL)
                    {
                        return Err(NetworkError::Validation);
                    }
                }
                let gap = crate::distance(p[0][0], q[0][0]);
                if !gap.is_finite() || gap > TRIM_RESIDUAL {
                    return Err(NetworkError::Validation);
                }
                max_position_gap_mm = max_position_gap_mm.max(gap);
            }
        }
        let mut max_edit_residual = 0.0_f64;
        for &edit in edits {
            let (p, target) = match edit {
                Edit::Pole {
                    patch,
                    u,
                    v,
                    target,
                } => {
                    let s = &faces[patch].surface;
                    (s.poles()[v * s.axes().0.pole_count() + u], target)
                }
                Edit::Point { patch, uv, target } => (
                    faces[patch]
                        .jet(uv[0], uv[1])
                        .map_err(NetworkError::Geometry)?[0][0],
                    target,
                ),
            };
            let residual = crate::distance(p, target);
            if !residual.is_finite() || residual > TRIM_RESIDUAL {
                return Err(NetworkError::Validation);
            }
            max_edit_residual = max_edit_residual.max(residual);
        }
        Ok(TrimCandidate {
            faces,
            max_position_gap_mm,
            max_edit_residual,
            rank: solved.rank,
        })
    }
}

#[derive(Debug)]
pub struct TrimProposal {
    document_id: u64,
    revision: u64,
    edits: Vec<Edit>,
    candidate: TrimCandidate,
}

impl TrimProposal {
    pub fn candidate(&self) -> &TrimCandidate {
        &self.candidate
    }
}

#[derive(Debug)]
pub struct TrimDocument {
    id: u64,
    revision: u64,
    network: TrimNetwork,
    undo: Vec<TrimNetwork>,
}

impl TrimDocument {
    pub fn new(network: TrimNetwork) -> Result<Self, NetworkError> {
        let id = crate::NEXT_DOCUMENT
            .try_update(
                std::sync::atomic::Ordering::Relaxed,
                std::sync::atomic::Ordering::Relaxed,
                |id| id.checked_add(1),
            )
            .map_err(|_| NetworkError::RevisionExhausted)?;
        Ok(Self {
            id,
            revision: 0,
            network,
            undo: Vec::new(),
        })
    }
    pub fn revision(&self) -> u64 {
        self.revision
    }
    pub fn network(&self) -> &TrimNetwork {
        &self.network
    }
    pub fn preview(&self, edits: &[Edit]) -> Result<TrimProposal, NetworkError> {
        Ok(TrimProposal {
            document_id: self.id,
            revision: self.revision,
            edits: edits.to_vec(),
            candidate: self.network.propose(edits)?,
        })
    }
    pub fn commit(&mut self, p: TrimProposal) -> Result<(), NetworkError> {
        if p.document_id != self.id || p.revision != self.revision {
            return Err(NetworkError::StaleProposal);
        }
        let revision = self
            .revision
            .checked_add(1)
            .ok_or(NetworkError::RevisionExhausted)?;
        let candidate = self.network.propose(&p.edits)?;
        if candidate != p.candidate {
            return Err(NetworkError::Validation);
        }
        let mut next = TrimNetwork::build_mixed(
            candidate.faces,
            self.network.joins.clone(),
            self.network.orders.clone(),
            self.network.order,
        )?;
        next.projected_normals = self.network.projected_normals.clone();
        let previous = std::mem::replace(&mut self.network, next);
        if self.undo.len() == 32 {
            self.undo.remove(0);
        }
        self.undo.push(previous);
        self.revision = revision;
        Ok(())
    }
    pub fn undo(&mut self) -> Result<(), NetworkError> {
        let revision = self
            .revision
            .checked_add(1)
            .ok_or(NetworkError::RevisionExhausted)?;
        let previous = self.undo.pop().ok_or(NetworkError::NoUndo)?;
        self.network = previous;
        self.revision = revision;
        Ok(())
    }
}

/// A conservatively admitted curved region. All loops are individually
/// radial and CCW; the hole role explicitly subtracts their interiors.
/// Containment uses an inscribed disk of the outer loop and disjoint
/// bounding boxes of the holes' control hulls, not sampled intersections.
#[derive(Clone, Debug, PartialEq)]
pub struct RadialTrimRegion {
    outer: RadialTrimDomain,
    holes: Vec<RadialTrimDomain>,
}

// Conservative positive-weight control hull separation with bounded exact
// subdivision. A false result includes unresolved or touching cases.
fn arc_box(c: &UvCurve, bounds: [[f64; 2]; 2]) -> [[f64; 2]; 2] {
    std::array::from_fn(|k| {
        let p = c
            .poles
            .iter()
            .map(|p| (p[k] - bounds[k][0]) / (bounds[k][1] - bounds[k][0]));
        [
            p.clone().fold(f64::INFINITY, f64::min),
            p.fold(f64::NEG_INFINITY, f64::max),
        ]
    })
}
fn boxes_separated(a: [[f64; 2]; 2], b: [[f64; 2]; 2]) -> bool {
    a.iter()
        .zip(b)
        .any(|(a, b)| a[1] + EPS < b[0] || b[1] + EPS < a[0])
}
fn refined_arc_separation(
    a: &UvCurve,
    b: &UvCurve,
    bounds: [[f64; 2]; 2],
    budget: &mut usize,
) -> Result<(), Error> {
    let mut stack = vec![(a.clone(), b.clone(), 0usize)];
    while let Some((a, b, depth)) = stack.pop() {
        *budget = budget.checked_sub(1).ok_or(Error::ConstraintViolation)?;
        let aa = arc_box(&a, bounds);
        let bb = arc_box(&b, bounds);
        if boxes_separated(aa, bb) {
            continue;
        }
        if depth >= 32 {
            return Err(Error::ConstraintViolation);
        }
        let size = |c: [[f64; 2]; 2]| c.iter().map(|x| x[1] - x[0]).fold(0.0, f64::max);
        if size(aa) >= size(bb) {
            let [lo, hi] = a.axis.domain();
            let (l, r) = a.split_bezier(lo + (hi - lo) * 0.5)?;
            stack.push((l, b.clone(), depth + 1));
            stack.push((r, b, depth + 1));
        } else {
            let [lo, hi] = b.axis.domain();
            let (l, r) = b.split_bezier(lo + (hi - lo) * 0.5)?;
            stack.push((a.clone(), l, depth + 1));
            stack.push((a, r, depth + 1));
        }
    }
    Ok(())
}

/// Simple, possibly non-star-shaped loop of positive-weight rational
/// Bezier arcs. The public constructor requires monotonic Y arcs or
/// horizontal monotonic X arcs; the internal alternate-ray constructor
/// applies the identical proof with swapped coordinates. Adjacent hulls must separate at their common endpoint;
/// all other arc pairs must pass bounded hull subdivision.
#[derive(Clone, Debug, PartialEq)]
pub struct MonotoneTrimLoop {
    bounds: [[f64; 2]; 2],
    curves: Vec<UvCurve>,
    ray_axis: usize,
}

fn adjacent_hulls_separate(a: &UvCurve, b: &UvCurve, bounds: [[f64; 2]; 2]) -> bool {
    let end = a.poles[a.poles.len() - 1];
    let relative = |p: Uv| std::array::from_fn(|k| (p[k] - end[k]) / (bounds[k][1] - bounds[k][0]));
    let left: Vec<_> = a.poles[..a.poles.len() - 1]
        .iter()
        .copied()
        .map(relative)
        .collect();
    let right: Vec<_> = b.poles[1..].iter().copied().map(relative).collect();
    let Some(&x) = left.last() else { return false };
    let Some(&y) = right.first() else {
        return false;
    };
    if length(x) <= EPS || length(y) <= EPS {
        return false;
    }
    let axis = sub(x.map(|v| v / length(x)), y.map(|v| v / length(y)));
    if length(axis) <= EPS {
        return false;
    }
    let axis = axis.map(|v| v / length(axis));
    [axis, [1.0, 0.0], [-1.0, 0.0], [0.0, 1.0], [0.0, -1.0]]
        .into_iter()
        .any(|n| left.iter().all(|&v| dot(n, v) > EPS) && right.iter().all(|&v| dot(n, v) < -EPS))
}

impl MonotoneTrimLoop {
    pub fn new(bounds: [[f64; 2]; 2], curves: Vec<UvCurve>) -> Result<Self, Error> {
        Self::new_with_ray_axis(bounds, curves, 1)
    }
    // Internal alternate native ray axis, identical monotone/hull guards.
    pub(crate) fn new_with_ray_axis(
        bounds: [[f64; 2]; 2],
        curves: Vec<UvCurve>,
        ray_axis: usize,
    ) -> Result<Self, Error> {
        if ray_axis > 1
            || !(3..=64).contains(&curves.len())
            || !bounds.iter().all(|b| {
                b.iter().all(|x| x.is_finite()) && (b[1] - b[0]).is_finite() && b[1] > b[0]
            })
        {
            return Err(Error::InvalidInput);
        }
        for (i, arc) in curves.iter().enumerate() {
            if arc.poles.len() != arc.axis.degree() + 1
                || arc.poles.last() != curves[(i + 1) % curves.len()].poles.first()
                || !arc
                    .poles
                    .iter()
                    .all(|p| p.iter().zip(bounds).all(|(&x, b)| x >= b[0] && x <= b[1]))
            {
                return Err(Error::InvalidInput);
            }
            let first = arc.poles[0];
            let last = arc.poles[arc.poles.len() - 1];
            let k = if first[ray_axis] != last[ray_axis] {
                ray_axis
            } else {
                1 - ray_axis
            };
            let monotone = arc.poles.windows(2).all(|w| w[0][k] <= w[1][k])
                || arc.poles.windows(2).all(|w| w[0][k] >= w[1][k]);
            if !monotone
                || (first[k] - last[k]).abs() / (bounds[k][1] - bounds[k][0]) <= EPS
                || (k != ray_axis && arc.poles.iter().any(|p| p[ray_axis] != first[ray_axis]))
            {
                return Err(Error::InvalidInput);
            }
        }
        let mut budget = 65_536;
        for i in 0..curves.len() {
            if !adjacent_hulls_separate(&curves[i], &curves[(i + 1) % curves.len()], bounds) {
                return Err(Error::ConstraintViolation);
            }
            for j in i + 1..curves.len() {
                if j == i + 1 || (i == 0 && j == curves.len() - 1) {
                    continue;
                }
                refined_arc_separation(&curves[i], &curves[j], bounds, &mut budget)?;
            }
        }
        Ok(Self {
            bounds,
            curves,
            ray_axis,
        })
    }

    pub(crate) fn ray_axis(&self) -> usize {
        self.ray_axis
    }
    pub fn bounds(&self) -> [[f64; 2]; 2] {
        self.bounds
    }

    pub fn curves(&self) -> &[UvCurve] {
        &self.curves
    }

    /// Half-open ray parity on monotone rational arcs; no polygon sampling.
    /// Loop traversal orientation is immaterial to classification.
    pub fn classify(&self, p: Uv) -> Result<TrimLocation, Error> {
        if !p.iter().all(|x| x.is_finite()) {
            return Err(Error::InvalidInput);
        }
        if p.iter()
            .zip(self.bounds)
            .any(|(&x, b)| x < b[0] || x > b[1])
        {
            return Ok(TrimLocation::Outside);
        }
        let normalize = |q: Uv| -> Uv {
            let unit: Uv = std::array::from_fn(|k| {
                (q[k] - self.bounds[k][0]) / (self.bounds[k][1] - self.bounds[k][0])
            });
            [unit[1 - self.ray_axis], unit[self.ray_axis]]
        };
        let p = normalize(p);
        let mut inside = false;
        for arc in &self.curves {
            let a = normalize(arc.poles[0]);
            let b = normalize(arc.poles[arc.poles.len() - 1]);
            if length(sub(a, p)) <= EPS || length(sub(b, p)) <= EPS {
                return Ok(TrimLocation::Boundary);
            }
            if a[1] == b[1] {
                if (p[1] - a[1]).abs() <= EPS && p[0] >= a[0].min(b[0]) && p[0] <= a[0].max(b[0]) {
                    return Ok(TrimLocation::Boundary);
                }
                continue;
            }
            if p[1] < a[1].min(b[1]) || p[1] > a[1].max(b[1]) {
                continue;
            }
            let increasing = b[1] > a[1];
            let (mut lo, mut hi) = (0.0, 1.0);
            for _ in 0..64 {
                let mid = lo + (hi - lo) * 0.5;
                let q = normalize(arc.bezier_unit_point(mid)?);
                if (q[1] < p[1]) == increasing {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let q = normalize(arc.bezier_unit_point(lo + (hi - lo) * 0.5)?);
            if (q[1] - p[1]).abs() > EPS {
                return Err(Error::Singular);
            }
            if (q[0] - p[0]).abs() <= EPS {
                return Ok(TrimLocation::Boundary);
            }
            if (a[1] > p[1]) != (b[1] > p[1]) && p[0] < q[0] {
                inside = !inside;
            }
        }
        Ok(if inside {
            TrimLocation::Inside
        } else {
            TrimLocation::Outside
        })
    }
}

/// Explicit outer/hole roles for admitted monotone rational loops.
#[derive(Clone, Debug, PartialEq)]
pub struct MonotoneTrimRegion {
    outer: MonotoneTrimLoop,
    holes: Vec<MonotoneTrimLoop>,
}

impl MonotoneTrimRegion {
    pub fn new(outer: MonotoneTrimLoop, holes: Vec<MonotoneTrimLoop>) -> Result<Self, Error> {
        if holes.len() > 16 || holes.iter().any(|h| h.bounds != outer.bounds) {
            return Err(Error::InvalidInput);
        }
        let mut budget = 65_536;
        for (i, hole) in holes.iter().enumerate() {
            if outer.classify(hole.curves[0].poles[0])? != TrimLocation::Inside {
                return Err(Error::InvalidInput);
            }
            for a in &outer.curves {
                for b in &hole.curves {
                    refined_arc_separation(a, b, outer.bounds, &mut budget)?;
                }
            }
            for prior in &holes[..i] {
                if prior.classify(hole.curves[0].poles[0])? != TrimLocation::Outside
                    || hole.classify(prior.curves[0].poles[0])? != TrimLocation::Outside
                {
                    return Err(Error::InvalidInput);
                }
                for a in &prior.curves {
                    for b in &hole.curves {
                        refined_arc_separation(a, b, outer.bounds, &mut budget)?;
                    }
                }
            }
        }
        Ok(Self { outer, holes })
    }

    pub fn outer(&self) -> &MonotoneTrimLoop {
        &self.outer
    }

    pub fn holes(&self) -> &[MonotoneTrimLoop] {
        &self.holes
    }

    pub fn classify(&self, p: Uv) -> Result<TrimLocation, Error> {
        let location = self.outer.classify(p)?;
        if location != TrimLocation::Inside {
            return Ok(location);
        }
        for hole in &self.holes {
            match hole.classify(p)? {
                TrimLocation::Inside => return Ok(TrimLocation::Outside),
                TrimLocation::Boundary => return Ok(TrimLocation::Boundary),
                TrimLocation::Outside => {}
            }
        }
        Ok(TrimLocation::Inside)
    }
}

/// Exact NURBS support evaluation on the admitted non-radial region.
#[derive(Clone, Debug, PartialEq)]
pub struct MonotoneTrimmedSurface {
    surface: Surface,
    domain: MonotoneTrimRegion,
}

impl MonotoneTrimmedSurface {
    pub fn new(surface: Surface, domain: MonotoneTrimRegion) -> Result<Self, Error> {
        if domain.outer.bounds != [surface.axes().0.domain(), surface.axes().1.domain()] {
            return Err(Error::InvalidInput);
        }
        Ok(Self { surface, domain })
    }

    pub fn surface(&self) -> &Surface {
        &self.surface
    }

    pub fn domain(&self) -> &MonotoneTrimRegion {
        &self.domain
    }

    pub fn jet(&self, u: f64, v: f64) -> Result<Jet, Error> {
        if self.domain.classify([u, v])? == TrimLocation::Outside {
            return Err(Error::ConstraintViolation);
        }
        self.surface.jet(u, v)
    }

    pub fn boundary_jet(&self, loop_index: usize, arc: usize, t: f64) -> Result<[Point; 4], Error> {
        let domain = if loop_index == 0 {
            &self.domain.outer
        } else {
            self.domain
                .holes
                .get(loop_index - 1)
                .ok_or(Error::InvalidInput)?
        };
        domain
            .curves
            .get(arc)
            .ok_or(Error::InvalidInput)?
            .lifted_jet(&self.surface, t)
    }
}

impl RadialTrimRegion {
    pub fn new(outer: RadialTrimDomain, holes: Vec<RadialTrimDomain>) -> Result<Self, Error> {
        Self::build(outer, holes, false)
    }

    /// Admit additional disjoint radial holes using bounded subdivision
    /// when the original coarse bounding boxes overlap. Unresolved or
    /// touching boundaries and nested holes fail closed.
    pub fn new_refined(
        outer: RadialTrimDomain,
        holes: Vec<RadialTrimDomain>,
    ) -> Result<Self, Error> {
        Self::build(outer, holes, true)
    }

    /// Admit radial holes throughout the interior of a radial outer loop.
    /// Prove boundary separation by bounded positive-weight hull subdivision,
    /// then use an interior boundary witness to select the nested component.
    /// Touching, crossing, unresolved and nested-hole cases fail closed.
    pub fn new_topological(
        outer: RadialTrimDomain,
        holes: Vec<RadialTrimDomain>,
    ) -> Result<Self, Error> {
        if holes.len() > 16 || holes.iter().any(|h| h.bounds != outer.bounds) {
            return Err(Error::InvalidInput);
        }
        let mut budget = 65_536usize;
        for (i, hole) in holes.iter().enumerate() {
            if outer.classify(hole.curves[0].poles[0])? != TrimLocation::Inside {
                return Err(Error::InvalidInput);
            }
            for a in &outer.curves {
                for b in &hole.curves {
                    refined_arc_separation(a, b, outer.bounds, &mut budget)?;
                }
            }
            for previous in &holes[..i] {
                if previous.classify(hole.curves[0].poles[0])? != TrimLocation::Outside
                    || hole.classify(previous.curves[0].poles[0])? != TrimLocation::Outside
                {
                    return Err(Error::InvalidInput);
                }
                for a in &previous.curves {
                    for b in &hole.curves {
                        refined_arc_separation(a, b, outer.bounds, &mut budget)?;
                    }
                }
            }
        }
        Ok(Self { outer, holes })
    }

    fn build(
        outer: RadialTrimDomain,
        holes: Vec<RadialTrimDomain>,
        refined: bool,
    ) -> Result<Self, Error> {
        if holes.len() > 16 || holes.iter().any(|h| h.bounds != outer.bounds) {
            return Err(Error::InvalidInput);
        }
        let scale = |p: Uv| {
            std::array::from_fn(|k| {
                (p[k] - outer.center[k]) / (outer.bounds[k][1] - outer.bounds[k][0])
            })
        };
        let mut inner_radius = f64::INFINITY;
        for c in &outer.curves {
            let a: Uv = scale(c.poles[0]);
            let b: Uv = scale(*c.poles.last().ok_or(Error::InvalidInput)?);
            let a = a.map(|x| x / length(a));
            let b = b.map(|x| x / length(b));
            let m = [a[0] + b[0], a[1] + b[1]];
            let unit = m.map(|x| x / length(m));
            for &p in &c.poles {
                inner_radius = inner_radius.min(dot(unit, scale(p)));
            }
        }
        if !inner_radius.is_finite() || inner_radius <= EPS {
            return Err(Error::InvalidInput);
        }
        let mut boxes: Vec<[[f64; 2]; 2]> = Vec::new();
        let mut budget = 65_536usize;
        for (index, h) in holes.iter().enumerate() {
            let mut bbox = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
            for p in h.curves.iter().flat_map(|c| c.poles.iter().copied()) {
                let q: Uv = scale(p);
                if length(q) >= inner_radius - EPS {
                    return Err(Error::InvalidInput);
                }
                for (axis, value) in bbox.iter_mut().zip(q) {
                    axis[0] = axis[0].min(value);
                    axis[1] = axis[1].max(value);
                }
            }
            for (k, previous) in boxes.iter().enumerate() {
                if boxes_separated(bbox, *previous) {
                    continue;
                }
                if !refined
                    || holes[k].classify(h.center)? != TrimLocation::Outside
                    || h.classify(holes[k].center)? != TrimLocation::Outside
                {
                    return Err(Error::InvalidInput);
                }
                for a in &h.curves {
                    for b in &holes[k].curves {
                        refined_arc_separation(a, b, outer.bounds, &mut budget)?;
                    }
                }
            }
            debug_assert_eq!(boxes.len(), index);
            boxes.push(bbox);
        }
        Ok(Self { outer, holes })
    }

    pub fn outer(&self) -> &RadialTrimDomain {
        &self.outer
    }
    pub fn holes(&self) -> &[RadialTrimDomain] {
        &self.holes
    }

    pub fn classify(&self, p: Uv) -> Result<TrimLocation, Error> {
        let location = self.outer.classify(p)?;
        if location != TrimLocation::Inside {
            return Ok(location);
        }
        for hole in &self.holes {
            match hole.classify(p)? {
                TrimLocation::Inside => return Ok(TrimLocation::Outside),
                TrimLocation::Boundary => return Ok(TrimLocation::Boundary),
                TrimLocation::Outside => {}
            }
        }
        Ok(TrimLocation::Inside)
    }
}

// Sealed: only topology-validated native domain types may enter a network.
mod sealed_trim_domain {
    pub trait Sealed {}
}

/// Immutable admitted rational trim topology used by connected editing.
pub trait CurvedTrimDomain:
    sealed_trim_domain::Sealed + Clone + std::fmt::Debug + PartialEq
{
    fn bounds(&self) -> [[f64; 2]; 2];
    fn classify(&self, p: [f64; 2]) -> Result<TrimLocation, Error>;
    fn arc(&self, loop_index: usize, segment_index: usize) -> Result<&UvCurve, Error>;
}

impl sealed_trim_domain::Sealed for RadialTrimRegion {}
impl CurvedTrimDomain for RadialTrimRegion {
    fn bounds(&self) -> [[f64; 2]; 2] {
        self.outer.bounds()
    }
    fn classify(&self, p: Uv) -> Result<TrimLocation, Error> {
        RadialTrimRegion::classify(self, p)
    }
    fn arc(&self, loop_index: usize, segment_index: usize) -> Result<&UvCurve, Error> {
        let domain = if loop_index == 0 {
            &self.outer
        } else {
            self.holes.get(loop_index - 1).ok_or(Error::InvalidInput)?
        };
        domain.curves.get(segment_index).ok_or(Error::InvalidInput)
    }
}

impl sealed_trim_domain::Sealed for MonotoneTrimRegion {}
impl CurvedTrimDomain for MonotoneTrimRegion {
    fn bounds(&self) -> [[f64; 2]; 2] {
        self.outer.bounds()
    }
    fn classify(&self, p: Uv) -> Result<TrimLocation, Error> {
        MonotoneTrimRegion::classify(self, p)
    }
    fn arc(&self, loop_index: usize, segment_index: usize) -> Result<&UvCurve, Error> {
        let domain = if loop_index == 0 {
            &self.outer
        } else {
            self.holes.get(loop_index - 1).ok_or(Error::InvalidInput)?
        };
        domain.curves.get(segment_index).ok_or(Error::InvalidInput)
    }
}

/// A validated radial or monotone region in a single connected network.
/// Each variant retains its original topology admission and classification.
#[derive(Clone, Debug, PartialEq)]
pub enum MixedTrimRegion {
    Radial(RadialTrimRegion),
    Monotone(MonotoneTrimRegion),
}

impl From<RadialTrimRegion> for MixedTrimRegion {
    fn from(region: RadialTrimRegion) -> Self {
        Self::Radial(region)
    }
}

impl From<MonotoneTrimRegion> for MixedTrimRegion {
    fn from(region: MonotoneTrimRegion) -> Self {
        Self::Monotone(region)
    }
}

impl sealed_trim_domain::Sealed for MixedTrimRegion {}
impl CurvedTrimDomain for MixedTrimRegion {
    fn bounds(&self) -> [[f64; 2]; 2] {
        match self {
            Self::Radial(d) => d.bounds(),
            Self::Monotone(d) => d.bounds(),
        }
    }

    fn classify(&self, p: Uv) -> Result<TrimLocation, Error> {
        match self {
            Self::Radial(d) => d.classify(p),
            Self::Monotone(d) => d.classify(p),
        }
    }

    fn arc(&self, loop_index: usize, segment_index: usize) -> Result<&UvCurve, Error> {
        match self {
            Self::Radial(d) => d.arc(loop_index, segment_index),
            Self::Monotone(d) => d.arc(loop_index, segment_index),
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct CurvedTrimmedRegion<D: CurvedTrimDomain = RadialTrimRegion> {
    surface: Surface,
    domain: D,
}

impl<D: CurvedTrimDomain> CurvedTrimmedRegion<D> {
    pub fn new(surface: Surface, domain: D) -> Result<Self, Error> {
        if domain.bounds() != [surface.axes().0.domain(), surface.axes().1.domain()] {
            return Err(Error::InvalidInput);
        }
        Ok(Self { surface, domain })
    }
    pub fn surface(&self) -> &Surface {
        &self.surface
    }
    pub fn domain(&self) -> &D {
        &self.domain
    }
    pub fn jet(&self, u: f64, v: f64) -> Result<Jet, Error> {
        if self.domain.classify([u, v])? == TrimLocation::Outside {
            return Err(Error::ConstraintViolation);
        }
        self.surface.jet(u, v)
    }
    pub fn boundary_jet(&self, loop_index: usize, arc: usize, t: f64) -> Result<[Point; 4], Error> {
        self.domain
            .arc(loop_index, arc)?
            .lifted_jet(&self.surface, t)
    }
}

/// Curved joins on fixed-weight rational supports with each arc inside one knot cell.
/// Higher orders require matching normalized affine correspondence and denominators.
#[derive(Clone, Debug)]
pub struct CurvedTrimNetwork<D: CurvedTrimDomain = RadialTrimRegion> {
    projected_normals: Option<Vec<Point>>,
    faces: Vec<CurvedTrimmedRegion<D>>,
    joins: Vec<TrimJoin>,
    offsets: Vec<usize>,
    rows: Vec<Constraint>,
    order: usize,
    orders: Vec<usize>,
    partitions: Vec<Vec<f64>>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct CurvedTrimCandidate<D: CurvedTrimDomain = RadialTrimRegion> {
    pub faces: Vec<CurvedTrimmedRegion<D>>,
    pub max_position_gap_mm: f64,
    pub max_edit_residual: f64,
    pub rank: usize,
}

fn trim_arc<D: CurvedTrimDomain>(
    face: &CurvedTrimmedRegion<D>,
    index: TrimSegment,
) -> Result<&UvCurve, NetworkError> {
    face.domain
        .arc(index.loop_index, index.segment_index)
        .map_err(NetworkError::Geometry)
}

fn arc_uv(curve: &UvCurve, t: f64) -> Result<Uv, NetworkError> {
    curve.bezier_unit_point(t).map_err(NetworkError::Geometry)
}

// A positive-weight Bezier curve is inside its control hull. Restrict
// each paired arc to a single positive knot cell on each support axis.
fn require_arc_cell(surface: &Surface, curve: &UvCurve, order: usize) -> Result<(), NetworkError> {
    let (u, v) = surface.axes();
    for (k, axis) in [u, v].into_iter().enumerate() {
        let lo = curve
            .poles
            .iter()
            .map(|p| p[k])
            .fold(f64::INFINITY, f64::min);
        let hi = curve
            .poles
            .iter()
            .map(|p| p[k])
            .fold(f64::NEG_INFINITY, f64::max);
        if !axis
            .knots()
            .windows(2)
            .any(|w| w[0] < w[1] && lo >= w[0] && hi <= w[1])
        {
            return Err(NetworkError::Unsupported);
        }
        if order > 0 {
            let [a, b] = axis.domain();
            for &t in axis.knots() {
                if t > a
                    && t < b
                    && t >= lo
                    && t <= hi
                    && axis.knots().iter().filter(|&&x| x == t).count() + order > axis.degree()
                {
                    return Err(NetworkError::Unsupported);
                }
            }
        }
    }
    Ok(())
}

fn axis_map(a: &Axis, b: &Axis, flip: bool) -> Option<f64> {
    if a.degree() != b.degree() || a.knots().len() != b.knots().len() {
        return None;
    }
    let [al, ah] = a.domain();
    let [bl, bh] = b.domain();
    let scale = (bh - bl) / (ah - al);
    if !(1e-3..=1e3).contains(&scale) {
        return None;
    }
    let n = b.knots().len();
    if !a.knots().iter().enumerate().all(|(i, &x)| {
        let y = b.knots()[if flip { n - 1 - i } else { i }];
        let t = if flip {
            (bh - y) / (bh - bl)
        } else {
            (y - bl) / (bh - bl)
        };
        (x - al) / (ah - al) == t
    }) {
        return None;
    }
    Some(if flip { -scale } else { scale })
}

#[derive(Clone, Copy)]
struct ArcMap {
    swap: bool,
    scale: Uv,
}

impl ArcMap {
    fn orders(self, du: usize, dv: usize) -> (usize, usize) {
        if self.swap {
            (dv, du)
        } else {
            (du, dv)
        }
    }
    fn factor(self, du: usize, dv: usize) -> f64 {
        self.scale[0].powi(du as i32) * self.scale[1].powi(dv as i32)
    }
}

// Match normalized knot vectors, control weights and rational arc data
// under signed axis permutations. Exact comparisons fail closed.
fn matched_arc_map(
    a: &Surface,
    ca: &UvCurve,
    b: &Surface,
    cb: &UvCurve,
    seam: TrimSeam,
) -> Option<ArcMap> {
    let mut ca = ca.clone();
    let mut cb = cb.clone();
    while ca.axis.degree() < cb.axis.degree() {
        ca = ca.elevated_bezier().ok()?;
    }
    while cb.axis.degree() < ca.axis.degree() {
        cb = cb.elevated_bezier().ok()?;
    }
    if ca.poles.len() != cb.poles.len() {
        return None;
    }
    let (au, av) = a.axes();
    let (bu, bv) = b.axes();
    let aa = [au, av];
    let ba = [bu, bv];
    let ad = [au.domain(), av.domain()];
    let bd = [bu.domain(), bv.domain()];
    for swap in [false, true] {
        for flips in [[false, false], [true, false], [false, true], [true, true]] {
            let opposite = swap ^ flips[0] ^ flips[1];
            if opposite != (seam.alignment == NormalAlignment::Opposite) {
                continue;
            }
            let k = [usize::from(swap), usize::from(!swap)];
            let (Some(su), Some(sv)) = (
                axis_map(aa[0], ba[k[0]], flips[0]),
                axis_map(aa[1], ba[k[1]], flips[1]),
            ) else {
                continue;
            };
            let mut weights_match = true;
            for v in 0..av.pole_count() {
                for u in 0..au.pole_count() {
                    let mut q = [0; 2];
                    for (i, p) in [u, v].into_iter().enumerate() {
                        q[k[i]] = if flips[i] {
                            aa[i].pole_count() - 1 - p
                        } else {
                            p
                        };
                    }
                    if a.weights()[v * au.pole_count() + u]
                        != b.weights()[q[1] * bu.pole_count() + q[0]]
                    {
                        weights_match = false;
                    }
                }
            }
            if !weights_match {
                continue;
            }
            let matches = ca.poles.iter().enumerate().all(|(i, p)| {
                let j = if seam.reverse {
                    cb.poles.len() - 1 - i
                } else {
                    i
                };
                ca.weights[i] == cb.weights[j]
                    && (0..2).all(|d| {
                        let [lo, hi] = bd[k[d]];
                        let y = cb.poles[j][k[d]];
                        let t = if flips[d] {
                            (hi - y) / (hi - lo)
                        } else {
                            (y - lo) / (hi - lo)
                        };
                        (p[d] - ad[d][0]) / (ad[d][1] - ad[d][0]) == t
                    })
            });
            if matches {
                return Some(ArcMap {
                    swap,
                    scale: [su, sv],
                });
            }
        }
    }
    None
}

// Every supplied normalized break is checked by exact homogeneous
// subdivision of both arcs. No snapping of a knot crossing is permitted.
fn validate_partition(
    surface: &Surface,
    curve: &UvCurve,
    order: usize,
    breaks: &[f64],
    reverse: bool,
) -> Result<(), NetworkError> {
    let mut remaining = curve.clone();
    let [lo, hi] = curve.axis.domain();
    let iter = if reverse {
        breaks.iter().rev().map(|x| 1.0 - x).collect::<Vec<_>>()
    } else {
        breaks.to_vec()
    };
    for x in iter {
        let (left, right) = remaining
            .split_bezier(lo + (hi - lo) * x)
            .map_err(NetworkError::Geometry)?;
        require_arc_cell(surface, &left, order)?;
        remaining = right;
    }
    require_arc_cell(surface, &remaining, order)
}

// Generate candidate native-knot crossings for a rational line exactly in
// algebra, then require the original homogeneous partition validation.
// Monotone coordinate control poles and positive weights imply a
// monotone rational coordinate. Search only representable split parameters;
// never substitute a rounded knot coordinate for the evaluated endpoint.
fn monotone_arc_breaks(
    surface: &Surface,
    curve: &UvCurve,
    order: usize,
) -> Result<Vec<f64>, NetworkError> {
    let mut out = Vec::new();
    let (u, v) = surface.axes();
    let [lo, hi] = curve.axis.domain();
    for (k, axis) in [u, v].into_iter().enumerate() {
        let min = curve
            .poles
            .iter()
            .map(|p| p[k])
            .fold(f64::INFINITY, f64::min);
        let max = curve
            .poles
            .iter()
            .map(|p| p[k])
            .fold(f64::NEG_INFINITY, f64::max);
        let increasing = curve.poles.windows(2).all(|w| w[0][k] <= w[1][k]);
        let decreasing = curve.poles.windows(2).all(|w| w[0][k] >= w[1][k]);
        let mut previous = None;
        for &knot in axis.knots() {
            if knot <= min || knot >= max || previous == Some(knot) {
                continue;
            }
            previous = Some(knot);
            if (!increasing && !decreasing) || out.len() >= 32 {
                return Err(NetworkError::Unsupported);
            }
            let mut a = 0.0;
            let mut b = 1.0;
            let mut root = None;
            for _ in 0..64 {
                let t = (a + b) * 0.5;
                if t <= a || t >= b {
                    break;
                }
                let (left, _) = curve
                    .split_bezier(lo + (hi - lo) * t)
                    .map_err(NetworkError::Geometry)?;
                let value = left.poles.last().ok_or(NetworkError::InvalidInput)?[k];
                if value == knot {
                    root = Some(t);
                    break;
                }
                if (value < knot) == increasing {
                    a = t;
                } else {
                    b = t;
                }
            }
            out.push(root.ok_or(NetworkError::Unsupported)?);
        }
    }
    out.sort_by(f64::total_cmp);
    out.dedup();
    if out.windows(2).any(|w| w[1] - w[0] <= 1e-12) {
        return Err(NetworkError::Unsupported);
    }
    validate_partition(surface, curve, order, &out, false)?;
    Ok(out)
}

fn automatic_arc_breaks(
    surface: &Surface,
    curve: &UvCurve,
    order: usize,
) -> Result<Vec<f64>, NetworkError> {
    if order > 3 || curve.axis.degree() > 3 {
        return Err(NetworkError::Unsupported);
    }
    if require_arc_cell(surface, curve, order).is_ok() {
        return Ok(Vec::new());
    }
    let mut out = Vec::new();
    if curve.axis.degree() == 1 {
        let (u, v) = surface.axes();
        for (k, axis) in [u, v].into_iter().enumerate() {
            let a = curve.poles[0][k];
            let b = curve.poles[1][k];
            for &knot in axis.knots() {
                if knot > a.min(b) && knot < a.max(b) {
                    let x = (knot - a).abs() * curve.weights[0];
                    let y = (b - knot).abs() * curve.weights[1];
                    let t = x / (x + y);
                    if !t.is_finite() || t <= 0.0 || t >= 1.0 {
                        return Err(NetworkError::Unsupported);
                    }
                    out.push(t);
                }
            }
        }
    } else {
        if let Ok(breaks) = monotone_arc_breaks(surface, curve, order) {
            return Ok(breaks);
        }
        // Only accept subdivision that can prove complete knot-cell hull
        // containment. Do not snap a near crossing to a knot.
        let mut stack = vec![(curve.clone(), 0.0, 1.0, 0usize)];
        let mut work = 0;
        while let Some((arc, a, b, depth)) = stack.pop() {
            work += 1;
            if work > 256 {
                return Err(NetworkError::Unsupported);
            }
            if require_arc_cell(surface, &arc, order).is_ok() {
                continue;
            }
            if depth >= 16 || out.len() >= 32 {
                return Err(NetworkError::Unsupported);
            }
            let mid = (a + b) * 0.5;
            let [lo, hi] = arc.axis.domain();
            let (left, right) = arc
                .split_bezier(lo + (hi - lo) * 0.5)
                .map_err(NetworkError::Geometry)?;
            out.push(mid);
            stack.push((right, mid, b, depth + 1));
            stack.push((left, a, mid, depth + 1));
        }
    }
    out.sort_by(f64::total_cmp);
    out.dedup();
    if out.len() > 32 {
        return Err(NetworkError::Unsupported);
    }
    validate_partition(surface, curve, order, &out, false)?;
    Ok(out)
}

/// Find a shared normalized partition when both rational arcs can be
/// admitted without snapping, fitting or approximate knot intersections.
pub fn curved_trim_partition<D: CurvedTrimDomain>(
    a: &CurvedTrimmedRegion<D>,
    b: &CurvedTrimmedRegion<D>,
    seam: TrimSeam,
    order: usize,
) -> Result<Vec<f64>, NetworkError> {
    if order > 3 {
        return Err(NetworkError::InvalidInput);
    }
    let ca = trim_arc(a, seam.a)?;
    let cb = trim_arc(b, seam.b)?;
    let mut out = automatic_arc_breaks(&a.surface, ca, order)?;
    out.extend(
        automatic_arc_breaks(&b.surface, cb, order)?
            .into_iter()
            .map(|t| if seam.reverse { 1.0 - t } else { t }),
    );
    out.sort_by(f64::total_cmp);
    out.dedup();
    if out.len() > 32 || out.windows(2).any(|w| w[1] - w[0] <= 1e-12) {
        return Err(NetworkError::Unsupported);
    }
    validate_partition(&a.surface, ca, order, &out, false)?;
    validate_partition(&b.surface, cb, order, &out, seam.reverse)?;
    Ok(out)
}

impl<D: CurvedTrimDomain> CurvedTrimNetwork<D> {
    /// Construct a mixed network using conservative automatic partitions.
    pub fn new_auto_partitioned(
        faces: Vec<CurvedTrimmedRegion<D>>,
        joins: Vec<TrimJoin>,
        orders: Vec<usize>,
    ) -> Result<Self, NetworkError> {
        if orders.len() != joins.len() || joins.len() > 32 || faces.len() > 16 {
            return Err(NetworkError::InvalidInput);
        }
        let mut partitions = Vec::with_capacity(joins.len());
        for (join, &order) in joins.iter().zip(&orders) {
            let a = faces.get(join.a).ok_or(NetworkError::InvalidInput)?;
            let b = faces.get(join.b).ok_or(NetworkError::InvalidInput)?;
            partitions.push(curved_trim_partition(a, b, join.seam, order)?);
        }
        Self::new_mixed(faces, joins, orders, partitions)
    }

    pub fn new(
        faces: Vec<CurvedTrimmedRegion<D>>,
        joins: Vec<TrimJoin>,
        order: usize,
    ) -> Result<Self, NetworkError> {
        let partitions = vec![Vec::new(); joins.len()];
        Self::new_partitioned(faces, joins, order, partitions)
    }

    /// Caller-supplied, strictly ordered normalized breaks for each join.
    /// Each exact subarc must fit a knot cell, and touched knots must
    /// support the requested derivative order. Original trim IDs persist.
    pub fn new_partitioned(
        faces: Vec<CurvedTrimmedRegion<D>>,
        joins: Vec<TrimJoin>,
        order: usize,
        partitions: Vec<Vec<f64>>,
    ) -> Result<Self, NetworkError> {
        let orders = vec![order; joins.len()];
        Self::build_mixed(faces, joins, orders, order, partitions)
    }

    /// Assign independent matched-jet orders and explicit partitions.
    pub fn new_mixed(
        faces: Vec<CurvedTrimmedRegion<D>>,
        joins: Vec<TrimJoin>,
        orders: Vec<usize>,
        partitions: Vec<Vec<f64>>,
    ) -> Result<Self, NetworkError> {
        let order = orders.iter().copied().min().unwrap_or(0);
        Self::build_mixed(faces, joins, orders, order, partitions)
    }

    fn build_mixed(
        faces: Vec<CurvedTrimmedRegion<D>>,
        joins: Vec<TrimJoin>,
        orders: Vec<usize>,
        order: usize,
        partitions: Vec<Vec<f64>>,
    ) -> Result<Self, NetworkError> {
        if orders.len() != joins.len()
            || orders.iter().any(|&x| x > 3)
            || partitions.len() != joins.len()
            || partitions.iter().any(|p| {
                p.len() > 32
                    || p.iter().any(|x| !x.is_finite() || *x <= 0.0 || *x >= 1.0)
                    || p.windows(2).any(|w| w[1] - w[0] <= 1e-12)
            })
        {
            return Err(NetworkError::InvalidInput);
        }
        if order > 3 || faces.is_empty() || faces.len() > 16 || joins.len() > 32 {
            return Err(NetworkError::InvalidInput);
        }
        let mut offsets = vec![0];
        for f in &faces {
            let (u, v) = f.surface.axes();
            if [u, v].iter().any(|a| a.degree() > 3) {
                return Err(NetworkError::Unsupported);
            }
            let count = offsets.last().copied().unwrap_or(0) + f.surface.poles().len();
            if count > 256 {
                return Err(NetworkError::InvalidInput);
            }
            offsets.push(count);
        }
        let mut rows = Vec::new();
        let mut used = std::collections::BTreeSet::new();
        for ((j, breaks), &order) in joins.iter().zip(&partitions).zip(&orders) {
            if j.a >= faces.len()
                || j.b >= faces.len()
                || j.a == j.b
                || !used.insert((j.a, j.seam.a.loop_index, j.seam.a.segment_index))
                || !used.insert((j.b, j.seam.b.loop_index, j.seam.b.segment_index))
            {
                return Err(NetworkError::InvalidInput);
            }
            let a = &faces[j.a];
            let b = &faces[j.b];
            let ca = trim_arc(a, j.seam.a)?;
            let cb = trim_arc(b, j.seam.b)?;
            if ca.axis.degree() > 3 || cb.axis.degree() > 3 {
                return Err(NetworkError::Unsupported);
            }
            validate_partition(&a.surface, ca, order, breaks, false)?;
            validate_partition(&b.surface, cb, order, breaks, j.seam.reverse)?;
            let map = if order == 0 {
                ArcMap {
                    swap: false,
                    scale: [1.0, 1.0],
                }
            } else {
                matched_arc_map(&a.surface, ca, &b.surface, cb, j.seam)
                    .ok_or(NetworkError::Unsupported)?
            };
            // A polynomial tensor-product numerator pulled back along a
            // rational degree-r UV curve has degree <= r*(p+q), after clearing
            // the curve denominator. For G0 clear both surface denominators.
            // For matched jets use induction on the common denominator.
            let degree = |s: &Surface, c: &UvCurve| {
                c.axis.degree() * (s.axes().0.degree() + s.axes().1.degree())
            };
            let nodes = if order == 0 {
                degree(&a.surface, ca) + degree(&b.surface, cb)
            } else {
                degree(&a.surface, ca).max(degree(&b.surface, cb))
            } + 1;
            let bounds: Vec<_> = std::iter::once(0.0)
                .chain(breaks.iter().copied())
                .chain(std::iter::once(1.0))
                .collect();
            for span in bounds.windows(2) {
                for i in 0..nodes {
                    let t = trim_node(span, i, nodes);
                    let x = arc_uv(ca, t)?;
                    let y = arc_uv(cb, if j.seam.reverse { 1.0 - t } else { t })?;
                    let sa = a
                        .surface
                        .pole_sensitivities(x[0], x[1])
                        .map_err(NetworkError::Geometry)?;
                    let sb = b
                        .surface
                        .pole_sensitivities(y[0], y[1])
                        .map_err(NetworkError::Geometry)?;
                    for du in 0..=order {
                        for dv in 0..=order - du {
                            let mut terms = Vec::new();
                            let (mu, mv) = map.orders(du, dv);
                            for (s, offset, sign, u, v) in [
                                (&sa, offsets[j.a], 1.0, du, dv),
                                (&sb, offsets[j.b], -map.factor(du, dv), mu, mv),
                            ] {
                                terms.extend(
                                    s.iter()
                                        .filter(|p| p.jet[u][v] != 0.0)
                                        .map(|p| (offset + p.index, sign * p.jet[u][v])),
                                );
                            }
                            if terms.is_empty() {
                                continue;
                            }
                            if rows.len() >= 1024 {
                                return Err(NetworkError::InvalidInput);
                            }
                            rows.push(Constraint {
                                terms,
                                target: [0.0; 3],
                            });
                        }
                    }
                }
            }
        }
        pivot_order(&mut rows).map_err(NetworkError::Solve)?;
        Ok(Self {
            faces,
            joins,
            offsets,
            rows,
            order,
            orders,
            partitions,
            projected_normals: None,
        })
    }

    pub fn partitions(&self) -> &[Vec<f64>] {
        &self.partitions
    }

    /// Require a conservative projected-normal bound on every support cell.
    pub fn with_projected_normals(mut self, directions: Vec<Point>) -> Result<Self, NetworkError> {
        if directions.len() != self.faces.len() {
            return Err(NetworkError::InvalidInput);
        }
        for (face, &direction) in self.faces.iter().zip(&directions) {
            crate::differential::certify_rational_surface_normal(&face.surface, direction)
                .map_err(NetworkError::Geometry)?;
        }
        self.projected_normals = Some(directions);
        Ok(self)
    }

    pub fn projected_normals(&self) -> Option<&[Point]> {
        self.projected_normals.as_deref()
    }

    pub fn faces(&self) -> &[CurvedTrimmedRegion<D>] {
        &self.faces
    }
    pub fn joins(&self) -> &[TrimJoin] {
        &self.joins
    }
    /// Minimum requested order; use join_orders for mixed networks.
    pub fn matched_order(&self) -> usize {
        self.order
    }

    pub fn join_orders(&self) -> &[usize] {
        &self.orders
    }

    fn edit_row(&self, edit: Edit) -> Result<Constraint, NetworkError> {
        match edit {
            Edit::Pole {
                patch,
                u,
                v,
                target,
            } => {
                let f = self.faces.get(patch).ok_or(NetworkError::InvalidInput)?;
                let (a, b) = f.surface.axes();
                if u >= a.pole_count() || v >= b.pole_count() {
                    return Err(NetworkError::InvalidInput);
                }
                Ok(Constraint {
                    terms: vec![(self.offsets[patch] + v * a.pole_count() + u, 1.0)],
                    target,
                })
            }
            Edit::Point { patch, uv, target } => {
                let f = self.faces.get(patch).ok_or(NetworkError::InvalidInput)?;
                if f.domain.classify(uv).map_err(NetworkError::Geometry)? == TrimLocation::Outside {
                    return Err(NetworkError::InvalidInput);
                }
                Ok(Constraint {
                    terms: position_terms(&f.surface, uv, self.offsets[patch], 1.0)?,
                    target,
                })
            }
        }
    }

    pub fn propose(&self, edits: &[Edit]) -> Result<CurvedTrimCandidate<D>, NetworkError> {
        if edits.len() > 1024 - self.rows.len() {
            return Err(NetworkError::InvalidInput);
        }
        let reference: Vec<_> = self
            .faces
            .iter()
            .flat_map(|f| f.surface.poles().iter().copied())
            .collect();
        let mut rows = self.rows.clone();
        for &edit in edits {
            rows.push(self.edit_row(edit)?);
        }
        let solved = solve(&reference, &rows).map_err(NetworkError::Solve)?;
        let mut faces = Vec::new();
        for (i, f) in self.faces.iter().enumerate() {
            let (u, v) = f.surface.axes();
            let s = Surface::new(
                u.clone(),
                v.clone(),
                solved.points[self.offsets[i]..self.offsets[i + 1]].to_vec(),
                f.surface.weights().to_vec(),
            )
            .map_err(NetworkError::Geometry)?;
            let [a, b] = u.domain();
            let [c, d] = v.domain();
            for m in 0..=10 {
                for n in 0..=10 {
                    crate::differential::analyze(
                        &s.jet(
                            (a + (b - a) * m as f64 / 10.0).clamp(a, b),
                            (c + (d - c) * n as f64 / 10.0).clamp(c, d),
                        )
                        .map_err(NetworkError::Geometry)?,
                    )
                    .map_err(NetworkError::Geometry)?;
                }
            }
            if let Some(directions) = &self.projected_normals {
                crate::differential::certify_rational_surface_normal(&s, directions[i])
                    .map_err(NetworkError::Geometry)?;
            }
            faces.push(
                CurvedTrimmedRegion::new(s, f.domain.clone()).map_err(NetworkError::Geometry)?,
            );
        }
        let mut max_position_gap_mm = 0.0_f64;
        for ((j, breaks), &order) in self.joins.iter().zip(&self.partitions).zip(&self.orders) {
            let a = &faces[j.a];
            let b = &faces[j.b];
            let ca = trim_arc(a, j.seam.a)?;
            let cb = trim_arc(b, j.seam.b)?;
            let map = if order == 0 {
                ArcMap {
                    swap: false,
                    scale: [1.0, 1.0],
                }
            } else {
                matched_arc_map(&a.surface, ca, &b.surface, cb, j.seam)
                    .ok_or(NetworkError::Unsupported)?
            };
            let bounds: Vec<_> = std::iter::once(0.0)
                .chain(breaks.iter().copied())
                .chain(std::iter::once(1.0))
                .collect();
            for t in (0..=128).map(|i| i as f64 / 128.0).chain(
                bounds
                    .windows(2)
                    .flat_map(|w| (0..=16).map(move |i| w[0] + (w[1] - w[0]) * i as f64 / 16.0)),
            ) {
                let x = arc_uv(ca, t)?;
                let y = arc_uv(cb, if j.seam.reverse { 1.0 - t } else { t })?;
                let p = a
                    .surface
                    .jet_ordered(x[0], x[1], order)
                    .map_err(NetworkError::Geometry)?;
                let q = b
                    .surface
                    .jet_ordered(y[0], y[1], order)
                    .map_err(NetworkError::Geometry)?;
                let gap = crate::distance(p[0][0], q[0][0]);
                if !gap.is_finite() || gap > TRIM_RESIDUAL {
                    return Err(NetworkError::Validation);
                }
                max_position_gap_mm = max_position_gap_mm.max(gap);
                if order > 0 {
                    for (du, row) in p.iter().enumerate().take(order + 1) {
                        for (dv, v) in row.iter().enumerate().take(order - du + 1) {
                            let (mu, mv) = map.orders(du, dv);
                            if crate::distance(*v, q[mu][mv].map(|x| x * map.factor(du, dv)))
                                > TRIM_RESIDUAL
                            {
                                return Err(NetworkError::Validation);
                            }
                        }
                    }
                    let report = compare_ordered(&p, &q, j.seam.alignment, order)
                        .map_err(NetworkError::Geometry)?;
                    if report.normal_angle_deg.is_some_and(|x| x > TRIM_RESIDUAL)
                        || report.shape_operator_gap.is_some_and(|x| x > TRIM_RESIDUAL)
                        || report
                            .curvature_gradient_gap
                            .is_some_and(|x| x > TRIM_RESIDUAL)
                    {
                        return Err(NetworkError::Validation);
                    }
                }
            }
        }
        let mut max_edit_residual = 0.0_f64;
        for &edit in edits {
            let (p, target) = match edit {
                Edit::Pole {
                    patch,
                    u,
                    v,
                    target,
                } => {
                    let s = &faces[patch].surface;
                    (s.poles()[v * s.axes().0.pole_count() + u], target)
                }
                Edit::Point { patch, uv, target } => (
                    faces[patch]
                        .jet(uv[0], uv[1])
                        .map_err(NetworkError::Geometry)?[0][0],
                    target,
                ),
            };
            let r = crate::distance(p, target);
            if !r.is_finite() || r > TRIM_RESIDUAL {
                return Err(NetworkError::Validation);
            }
            max_edit_residual = max_edit_residual.max(r);
        }
        Ok(CurvedTrimCandidate {
            faces,
            max_position_gap_mm,
            max_edit_residual,
            rank: solved.rank,
        })
    }
}

#[derive(Debug)]
pub struct CurvedTrimProposal<D: CurvedTrimDomain = RadialTrimRegion> {
    document_id: u64,
    revision: u64,
    edits: Vec<Edit>,
    candidate: CurvedTrimCandidate<D>,
}

impl<D: CurvedTrimDomain> CurvedTrimProposal<D> {
    pub fn candidate(&self) -> &CurvedTrimCandidate<D> {
        &self.candidate
    }
}

#[derive(Debug)]
pub struct CurvedTrimDocument<D: CurvedTrimDomain = RadialTrimRegion> {
    id: u64,
    revision: u64,
    network: CurvedTrimNetwork<D>,
    undo: Vec<CurvedTrimNetwork<D>>,
}

impl<D: CurvedTrimDomain> CurvedTrimDocument<D> {
    pub fn new(network: CurvedTrimNetwork<D>) -> Result<Self, NetworkError> {
        let id = crate::NEXT_DOCUMENT
            .try_update(
                std::sync::atomic::Ordering::Relaxed,
                std::sync::atomic::Ordering::Relaxed,
                |id| id.checked_add(1),
            )
            .map_err(|_| NetworkError::RevisionExhausted)?;
        Ok(Self {
            id,
            revision: 0,
            network,
            undo: Vec::new(),
        })
    }
    pub fn revision(&self) -> u64 {
        self.revision
    }
    pub fn network(&self) -> &CurvedTrimNetwork<D> {
        &self.network
    }
    pub fn preview(&self, edits: &[Edit]) -> Result<CurvedTrimProposal<D>, NetworkError> {
        Ok(CurvedTrimProposal {
            document_id: self.id,
            revision: self.revision,
            edits: edits.to_vec(),
            candidate: self.network.propose(edits)?,
        })
    }
    pub fn commit(&mut self, p: CurvedTrimProposal<D>) -> Result<(), NetworkError> {
        if p.document_id != self.id || p.revision != self.revision {
            return Err(NetworkError::StaleProposal);
        }
        let revision = self
            .revision
            .checked_add(1)
            .ok_or(NetworkError::RevisionExhausted)?;
        let candidate = self.network.propose(&p.edits)?;
        if candidate != p.candidate {
            return Err(NetworkError::Validation);
        }
        let mut next = CurvedTrimNetwork::build_mixed(
            candidate.faces,
            self.network.joins.clone(),
            self.network.orders.clone(),
            self.network.order,
            self.network.partitions.clone(),
        )?;
        next.projected_normals = self.network.projected_normals.clone();
        let previous = std::mem::replace(&mut self.network, next);
        if self.undo.len() == 32 {
            self.undo.remove(0);
        }
        self.undo.push(previous);
        self.revision = revision;
        Ok(())
    }
    pub fn undo(&mut self) -> Result<(), NetworkError> {
        let revision = self
            .revision
            .checked_add(1)
            .ok_or(NetworkError::RevisionExhausted)?;
        let previous = self.undo.pop().ok_or(NetworkError::NoUndo)?;
        self.network = previous;
        self.revision = revision;
        Ok(())
    }
}

/// Independent sampled world-space G0-G3 diagnostics for explicitly paired
/// rational curved trim arcs. Fail closed at unsupported knot crossings.
pub fn compare_curved_trim_segments<D: CurvedTrimDomain>(
    a: &CurvedTrimmedRegion<D>,
    b: &CurvedTrimmedRegion<D>,
    seam: TrimSeam,
    subdivisions: usize,
) -> Result<TrimSeamReport, NetworkError> {
    compare_curved_trim_segments_partitioned(a, b, seam, &[], subdivisions)
}

/// Independent G0-G3 diagnostics on explicitly partitioned rational arcs.
/// Each subarc must be admitted to a native knot cell, with C3 at touched knots.
pub fn compare_curved_trim_segments_partitioned<D: CurvedTrimDomain>(
    a: &CurvedTrimmedRegion<D>,
    b: &CurvedTrimmedRegion<D>,
    seam: TrimSeam,
    breaks: &[f64],
    subdivisions: usize,
) -> Result<TrimSeamReport, NetworkError> {
    let result = compare_curved_trim_segments_ordered(a, b, seam, breaks, 3, subdivisions)?;
    Ok(TrimSeamReport {
        max_position_gap_mm: result.max_position_gap_mm,
        max_normal_angle_deg: result
            .max_normal_angle_deg
            .ok_or(NetworkError::Validation)?,
        max_shape_operator_gap: result
            .max_shape_operator_gap
            .ok_or(NetworkError::Validation)?,
        max_curvature_gradient_gap: result
            .max_curvature_gradient_gap
            .ok_or(NetworkError::Validation)?,
        samples: result.samples,
    })
}

/// Sampled diagnostics for a requested order; unmeasured higher orders
/// are explicitly absent rather than represented by a misleading zero.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OrderedTrimSeamReport {
    pub max_position_gap_mm: f64,
    pub max_normal_angle_deg: Option<f64>,
    pub max_shape_operator_gap: Option<f64>,
    pub max_curvature_gradient_gap: Option<f64>,
    pub samples: usize,
}

pub fn compare_curved_trim_segments_ordered<D: CurvedTrimDomain>(
    a: &CurvedTrimmedRegion<D>,
    b: &CurvedTrimmedRegion<D>,
    seam: TrimSeam,
    breaks: &[f64],
    order: usize,
    subdivisions: usize,
) -> Result<OrderedTrimSeamReport, NetworkError> {
    if order > 3
        || !(1..=256).contains(&subdivisions)
        || breaks.len() > 32
        || breaks
            .iter()
            .any(|x| !x.is_finite() || *x <= 0.0 || *x >= 1.0)
        || breaks.windows(2).any(|w| w[1] - w[0] <= 1e-12)
    {
        return Err(NetworkError::InvalidInput);
    }
    let ca = trim_arc(a, seam.a)?;
    let cb = trim_arc(b, seam.b)?;
    validate_partition(&a.surface, ca, order, breaks, false)?;
    validate_partition(&b.surface, cb, order, breaks, seam.reverse)?;
    let bounds: Vec<_> = std::iter::once(0.0)
        .chain(breaks.iter().copied())
        .chain(std::iter::once(1.0))
        .collect();
    let mut out = OrderedTrimSeamReport {
        max_position_gap_mm: 0.0,
        max_normal_angle_deg: (order >= 1).then_some(0.0),
        max_shape_operator_gap: (order >= 2).then_some(0.0),
        max_curvature_gradient_gap: (order >= 3).then_some(0.0),
        samples: (subdivisions + 1) * (breaks.len() + 1),
    };
    for t in bounds.windows(2).flat_map(|w| {
        (0..=subdivisions).map(move |i| w[0] + (w[1] - w[0]) * i as f64 / subdivisions as f64)
    }) {
        let x = arc_uv(ca, t)?;
        let y = arc_uv(cb, if seam.reverse { 1.0 - t } else { t })?;
        let p = a
            .surface
            .jet_ordered(x[0], x[1], order)
            .map_err(NetworkError::Geometry)?;
        let q = b
            .surface
            .jet_ordered(y[0], y[1], order)
            .map_err(NetworkError::Geometry)?;
        let gap = crate::distance(p[0][0], q[0][0]);
        if !gap.is_finite() {
            return Err(NetworkError::Validation);
        }
        out.max_position_gap_mm = out.max_position_gap_mm.max(gap);
        if order > 0 {
            let r =
                compare_ordered(&p, &q, seam.alignment, order).map_err(NetworkError::Geometry)?;
            if let (Some(value), Some(x)) = (&mut out.max_normal_angle_deg, r.normal_angle_deg) {
                *value = value.max(x);
            }
            if let (Some(value), Some(x)) = (&mut out.max_shape_operator_gap, r.shape_operator_gap)
            {
                *value = value.max(x);
            }
            if let (Some(value), Some(x)) = (
                &mut out.max_curvature_gradient_gap,
                r.curvature_gradient_gap,
            ) {
                *value = value.max(x);
            }
        }
    }
    Ok(out)
}

/// Sampled diagnostics in world mm and native parameter units.
#[derive(Debug)]
pub struct BoundaryAudit {
    pub samples: usize,
    pub min_speed: f64,
    pub max_gap_mm: f64,
}
impl CurvedTrimmedRegion {
    /// Check closure, regularity and nonzero lifted tangents on every loop.
    /// Sampling cannot exclude singularities between stations.
    pub fn audit_boundaries(&self) -> Result<BoundaryAudit, Error> {
        let mut out = BoundaryAudit {
            samples: 0,
            min_speed: f64::INFINITY,
            max_gap_mm: 0.,
        };
        for ring in std::iter::once(self.domain.outer()).chain(self.domain.holes()) {
            let arcs = ring.curves();
            for (i, arc) in arcs.iter().enumerate() {
                let [lo, hi] = arc.axis().domain();
                let next = &arcs[(i + 1) % arcs.len()];
                let end = next.lifted_jet(&self.surface, next.axis().domain()[0])?[0];
                for k in 0..=20 {
                    let t = if k == 20 {
                        hi
                    } else {
                        lo + (hi - lo) * (k as f64 / 20.)
                    };
                    let uv = arc.jet(t)?;
                    let s = self.surface.jet(uv[0][0], uv[0][1])?;
                    let m = crate::norm(crate::cross(s[1][0], s[0][1]));
                    let j = lift_jet(&self.surface, &uv)?;
                    let speed = crate::norm(j[1]);
                    if !m.is_finite() || m < 1e-8 || !speed.is_finite() || speed < 1e-12 {
                        return Err(Error::Singular);
                    }
                    out.min_speed = out.min_speed.min(speed);
                    out.samples += 1;
                    if k == 20 {
                        let gap = crate::distance(j[0], end);
                        if !gap.is_finite() || gap > 1e-8 {
                            return Err(Error::ConstraintViolation);
                        }
                        out.max_gap_mm = out.max_gap_mm.max(gap);
                    }
                }
            }
        }
        Ok(out)
    }
}
mod free;
pub use free::ArcHit;
pub use free::{FreeTrimDocument, FreeTrimProposal};
pub use free::{FreeTrimRegion, SegmentHit};
mod arrangement;
pub(crate) use arrangement::{
    arrange_edges, arrange_refined, ArrangementCapState, ArrangementDiagnostics, Refinement,
    MAX_REFINEMENT,
};
pub use arrangement::{
    arrange_free_region, ArrangementCut, ArrangementError, CutEnd, FaceArrangement, OutlineContact,
};
mod clip;
pub(crate) use clip::crossings;
pub use clip::{
    clip_paired_branch, imprint_trimmed_faces, ClipError, ClippedBranch, ClippedEnd, SideImprint,
    TrimmedImprint, TrimmedImprintError,
};
mod imprint;
pub use imprint::{
    imprint_paired_branches, ImprintArcOrigin, ImprintArcUse, ImprintError, ImprintFace,
    PairedBranchImprint,
};
mod partition;
pub use partition::{
    partition_free_region_between_domain_edges, partition_free_region_by_closed_pcurves,
    partition_free_region_by_open_pcurves, partition_paired_free_regions_by_open_pcurves,
    FreeTrimPartition, FreeTrimPartitionChild, FreeTrimPartitionError, PairedFreeTrimPartition,
    PairedFreeTrimPartitionError, PartitionSide, TrimArcOrigin, TrimBoundaryPoint,
    TrimHoleOwnership, TrimPartitionArcUse,
};

mod shared_support_edit;
pub use shared_support_edit::{
    SharedFreeTrimDocument, SharedFreeTrimEdit, SharedFreeTrimError, SharedFreeTrimProposal,
    SharedFreeTrimRegionView, SharedRegionId, SharedSupportId,
};
