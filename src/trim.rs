//! Exact straight-segment trim loops in native surface parameter coordinates.
//! Normalized UV tolerances govern admission; no polygonal approximation of
//! curved trims or topology operations is implied.
use crate::differential::{compare, NormalAlignment};
use crate::nurbs::{Axis, Surface};
use crate::{Error, Jet, Point, CHOOSE};

type Uv = [f64; 2];
const EPS: f64 = 1e-10;
const MAX_VERTICES: usize = 256;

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
        if self.domain.classify([u, v])? == TrimLocation::Outside {
            return Err(Error::ConstraintViolation);
        }
        self.surface.jet(u, v)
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
        let mut result = [[0.0; 2]; 4];
        for k in 0..4 {
            for d in 0..2 {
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

    /// Evaluate the exact composed curve in XYZ without refitting.
    pub fn lifted_jet(&self, surface: &Surface, t: f64) -> Result<[Point; 4], Error> {
        let uv = self.jet(t)?;
        lift_jet(surface, &uv)
    }
}

fn lift_jet(surface: &Surface, uv: &[Uv; 4]) -> Result<[Point; 4], Error> {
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
                work[i] = (std::array::from_fn(|k| (x / w) * a[k] + (y / w) * b[k]), w);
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
        let [mut lo, mut hi] = c.axis.domain();
        let unit = r.map(|x| x / radius);
        for _ in 0..64 {
            let mid = lo + 0.5 * (hi - lo);
            if cross(unit, radial(c.jet(mid)?[0])) < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let boundary = length(radial(c.jet(lo + 0.5 * (hi - lo))?[0]));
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
