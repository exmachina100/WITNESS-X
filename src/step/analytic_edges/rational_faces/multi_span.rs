//! Exact bounded knot-span decomposition for rational STEP boundaries.
use super::*;
use crate::nurbs::Axis;
use crate::refine::{bezier_cells, restrict_surface, split_surface, Direction};

const MAX_SPANS: usize = 32;
const MAX_PARTS: usize = 64;
const MIN_PART: f64 = 1e-12;

pub(super) fn span_count(a: &Axis) -> usize {
    a.knots().windows(2).filter(|w| w[0] < w[1]).count()
}

fn patch(axis: Axis, poles: &[Point], weights: &[f64]) -> Result<Surface, Error> {
    // Use the existing exact homogeneous tensor refinement on two
    // identical rows. This is a representation trick, not a surface fit.
    Surface::new(
        axis,
        Axis::new(1, vec![0., 0., 1., 1.])?,
        [poles, poles].concat(),
        [weights, weights].concat(),
    )
}
fn uv_patch(c: &UvCurve, axis: Axis) -> Result<Surface, Error> {
    patch(
        axis,
        &c.poles()
            .iter()
            .map(|p| [p[0], p[1], 0.])
            .collect::<Vec<_>>(),
        c.weights(),
    )
}
fn uv_from_patch(p: &Surface) -> Result<UvCurve, Error> {
    let a = p.axes().0.clone();
    let n = a.pole_count();
    UvCurve::new(
        a,
        p.poles()[..n].iter().map(|p| [p[0], p[1]]).collect(),
        p.weights()[..n].to_vec(),
    )
}
impl UvCurve {
    /// Reverse the full clamped spline, retaining the native parameter
    /// domain. Reject an inexact reflected knot instead of merging it.
    pub fn reversed(&self) -> Result<Self, Error> {
        let [lo, hi] = self.axis().domain();
        let reflect = |k: f64| {
            if k == lo {
                hi
            } else if k == hi {
                lo
            } else {
                lo + (hi - k)
            }
        };
        let mut knots = Vec::new();
        for &k in self.axis().knots().iter().rev() {
            let q = reflect(k);
            if reflect(q) != k {
                return Err(Error::ConstraintViolation);
            }
            knots.push(q);
        }
        Self::new(
            Axis::new(self.axis().degree(), knots)?,
            self.poles().iter().rev().copied().collect(),
            self.weights().iter().rev().copied().collect(),
        )
    }

    /// Extract native-domain Bezier arcs by sequential knot insertion.
    /// Neighboring arcs share the exact extracted endpoint, not a snap.
    pub fn bezier_spans(&self) -> Result<Vec<Self>, Error> {
        if span_count(self.axis()) > MAX_SPANS {
            return Err(Error::InvalidInput);
        }
        if self.axis().pole_count() == self.axis().degree() + 1 {
            return Ok(vec![self.clone()]);
        }
        let mut p = uv_patch(self, self.axis().clone())?;
        let [lo, hi] = self.axis().domain();
        let mut knots: Vec<_> = self
            .axis()
            .knots()
            .iter()
            .copied()
            .filter(|&x| lo < x && x < hi)
            .collect();
        knots.dedup();
        let mut out = Vec::new();
        for k in knots {
            let (left, right) = split_surface(&p, Direction::U, k)?;
            out.push(uv_from_patch(&left)?);
            p = right;
        }
        out.push(uv_from_patch(&p)?);
        if out
            .iter()
            .any(|c| c.axis().pole_count() != c.axis().degree() + 1)
            || out
                .windows(2)
                .any(|w| w[0].poles().last() != w[1].poles().first())
        {
            return Err(Error::ConstraintViolation);
        }
        Ok(out)
    }
}

/// Normalize the domain with an exact roundtrip for every distinct
/// native knot. Reversal changes pole order as well as the knot map.
fn normalized_axis(a: &Axis, reverse: bool) -> Result<Axis, Error> {
    if span_count(a) > MAX_SPANS {
        return Err(Error::InvalidInput);
    }
    let [lo, hi] = a.domain();
    let (start, end) = if reverse { (hi, lo) } else { (lo, hi) };
    let dt = end - start;
    let mut knots = Vec::new();
    for &k in a.knots() {
        let q = if k == start {
            0.
        } else if k == end {
            1.
        } else {
            (k - start) / dt
        };
        if !q.is_finite()
            || !(0.0..=1.0).contains(&q)
            || (k != start && k != end && (start + q * dt != k || q == 0. || q == 1.))
        {
            return Err(Error::ConstraintViolation);
        }
        knots.push(q);
    }
    if reverse {
        knots.reverse();
    }
    let result = Axis::new(a.degree(), knots)?;
    if span_count(&result) != span_count(a) {
        return Err(Error::ConstraintViolation);
    }
    Ok(result)
}

fn target_patch(e: &StepEdge) -> Result<Surface, StepError> {
    match &e.curve {
        EdgeGeometry::Line(_) => Ok(patch(
            Axis::new(1, vec![0., 0., 1., 1.])?,
            &[e.jet(0., 0)?[0], e.jet(1., 0)?[0]],
            &[1., 1.],
        )?),
        EdgeGeometry::Circle { .. } => Err(StepError::UnsupportedEntity(e.curve_id)),
        EdgeGeometry::Spline(c) => {
            let reverse = e.params[0] > e.params[1];
            let a = normalized_axis(c.axis(), reverse)?;
            let mut p = c.poles().to_vec();
            let mut w = c.weights().to_vec();
            if reverse {
                p.reverse();
                w.reverse();
            }
            Ok(patch(a, &p, &w)?)
        }
    }
}

fn target_h(p: &Surface, origin: Point) -> Result<Homogeneous, StepError> {
    let a = p.axes().0;
    if a.pole_count() != a.degree() + 1 {
        return Err(Error::InvalidInput.into());
    }
    let n = a.pole_count();
    let h = std::array::from_fn(|k| {
        p.poles()[..n]
            .iter()
            .zip(&p.weights()[..n])
            .map(|(p, &w)| if k == 3 { w } else { w * (p[k] - origin[k]) })
            .collect()
    });
    validate_homogeneous(&h)?;
    Ok(h)
}

fn hull_in_cell(c: &UvCurve, s: &Surface) -> bool {
    let bounds = [s.axes().0.domain(), s.axes().1.domain()];
    c.poles()
        .iter()
        .all(|p| (0..2).all(|k| (bounds[k][0]..=bounds[k][1]).contains(&p[k])))
}

/// Split only at an exactly represented support-knot crossing.
/// Monotonicity of the control coordinates is a sufficient condition.
fn split_crossing(c: &UvCurve, k: usize, knot: f64) -> Result<(UvCurve, UvCurve), StepError> {
    let p = c.poles();
    let a = p[0][k];
    let b = p[p.len() - 1][k];
    let increasing = a < b;
    if !(a.min(b) < knot && knot < a.max(b))
        || !p.windows(2).all(|w| {
            if increasing {
                w[0][k] <= w[1][k]
            } else {
                w[0][k] >= w[1][k]
            }
        })
    {
        return Err(Error::ConstraintViolation.into());
    }
    let [lo, hi] = c.axis().domain();
    // Prefer the exact dyadic midpoint when it already satisfies
    // the native knot. The analytic quotient can round one ULP
    // away even when the midpoint is an exact representable split.
    let mid = lo + (hi - lo) * 0.5;
    if lo < mid && mid < hi {
        let (left, right) = c.split_bezier(mid)?;
        if left.poles().last().ok_or(Error::InvalidInput)?[k] == knot {
            return Ok((left, right));
        }
    }
    if p.len() == 2 {
        let x = (knot - a).abs() * c.weights()[0];
        let y = (b - knot).abs() * c.weights()[1];
        let t = lo + (hi - lo) * (x / (x + y));
        if lo < t && t < hi {
            let (l, r) = c.split_bezier(t)?;
            if l.poles().last().ok_or(Error::InvalidInput)?[k] == knot {
                return Ok((l, r));
            }
        }
    }
    let (mut l, mut h) = (lo, hi);
    for _ in 0..64 {
        let t = l + (h - l) * 0.5;
        if t <= l || t >= h {
            break;
        }
        let (left, right) = c.split_bezier(t)?;
        let x = left.poles().last().ok_or(Error::InvalidInput)?[k];
        if x == knot {
            return Ok((left, right));
        }
        if (x < knot) == increasing {
            l = t;
        } else {
            h = t;
        }
    }
    Err(Error::ConstraintViolation.into())
}

fn split_for_support(
    c: UvCurve,
    s: &Surface,
    cells: &[Surface],
    out: &mut Vec<UvCurve>,
) -> Result<(), StepError> {
    let mut work = vec![c];
    while let Some(arc) = work.pop() {
        if work.len() + out.len() >= MAX_PARTS {
            return Err(StepError::Limit);
        }
        let [lo, hi] = arc.axis().domain();
        if hi - lo <= MIN_PART {
            return Err(Error::ConstraintViolation.into());
        }
        if cells.iter().any(|cell| hull_in_cell(&arc, cell)) {
            out.push(arc);
            continue;
        }
        let mut split = None;
        for (k, axis) in [s.axes().0, s.axes().1].into_iter().enumerate() {
            let min = arc
                .poles()
                .iter()
                .map(|p| p[k])
                .fold(f64::INFINITY, f64::min);
            let max = arc
                .poles()
                .iter()
                .map(|p| p[k])
                .fold(f64::NEG_INFINITY, f64::max);
            let [a, b] = axis.domain();
            if min < a || max > b {
                return Err(Error::ConstraintViolation.into());
            }
            if let Some(&knot) = axis
                .knots()
                .iter()
                .find(|&&v| min < v && v < max && a < v && v < b)
            {
                split = Some(split_crossing(&arc, k, knot)?);
                break;
            }
        }
        let (left, right) = split.ok_or(Error::ConstraintViolation)?;
        work.push(right);
        work.push(left);
    }
    Ok(())
}

pub(super) struct PiecewiseBound {
    pub degree: usize,
    pub bound: f64,
    pub parts: Vec<[f64; 2]>,
}

/// Common normalized UV/XYZ knot partition refined at crossed support
/// knots. Each interval is compared by the existing positive-weight
/// homogeneous Bernstein bound; no sampled fit or proximity snapping.
pub(super) fn piecewise_bound(
    s: &Surface,
    uv: &UvCurve,
    e: &StepEdge,
) -> Result<PiecewiseBound, StepError> {
    let source = uv_patch(uv, normalized_axis(uv.axis(), false)?)?;
    let target = target_patch(e)?;
    let mut cuts = source.axes().0.knots().to_vec();
    cuts.extend_from_slice(target.axes().0.knots());
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    if cuts.len() > MAX_PARTS + 1 || cuts.windows(2).any(|w| w[1] - w[0] <= MIN_PART) {
        return Err(StepError::Limit);
    }
    let cells = bezier_cells(s)?;
    let mut arcs = Vec::new();
    for w in cuts.windows(2) {
        let p = restrict_surface(&source, [[w[0], w[1]], [0., 1.]])?;
        let c = uv_from_patch(&p)?;
        if c.axis().pole_count() != c.axis().degree() + 1 {
            return Err(Error::ConstraintViolation.into());
        }
        split_for_support(c, s, &cells, &mut arcs)?;
    }
    let mut result = PiecewiseBound {
        degree: 0,
        bound: 0.,
        parts: Vec::new(),
    };
    let origin = e.vertices[0].point;
    for arc in arcs {
        let interval = arc.axis().domain();
        let cell = cells
            .iter()
            .find(|s| hull_in_cell(&arc, s))
            .ok_or(Error::ConstraintViolation)?;
        let h = compose_homogeneous(cell, &arc, origin)?;
        let t = restrict_surface(&target, [interval, [0., 1.]])?;
        result.bound = result
            .bound
            .max(position_bound(&h, &target_h(&t, origin)?)?);
        result.degree = result.degree.max(h[3].len() - 1);
        result.parts.push(interval);
    }
    if result.parts.first().map(|p| p[0]) != Some(0.)
        || result.parts.last().map(|p| p[1]) != Some(1.)
        || result.parts.windows(2).any(|w| w[0][1] != w[1][0])
    {
        return Err(Error::ConstraintViolation.into());
    }
    Ok(result)
}
