//! Canonical reversal of an explicitly uniform original native knot grid.
//! It is only a floating-point reflection reconciliation, not a general
//! knot snap or curve refit. Bound the continuous original boundary
//! deviation before admitting the canonical opposite grid.
use super::{reverse, Failure};
use witness_x::{
    nurbs::{Axis, IsoCurve},
    Point,
};

fn norm(p: Point) -> f64 {
    p[0].hypot(p[1]).hypot(p[2])
}
fn spans(a: &Axis) -> Vec<[f64; 2]> {
    a.knots()
        .windows(2)
        .filter(|w| w[0] < w[1])
        .map(|w| [w[0], w[1]])
        .collect()
}
fn explicitly_uniform(a: &Axis) -> bool {
    let intervals = spans(a);
    let n = intervals.len();
    if !(2..=32).contains(&n) {
        return false;
    }
    let [lo, hi] = a.domain();
    intervals.iter().enumerate().skip(1).all(|(i, span)| {
        let x = span[0];
        let p = lo + (hi - lo) * (i as f64 / n as f64);
        let q = lo + (hi - lo) * i as f64 / n as f64;
        (x == p || x == q) && a.knots().iter().filter(|&&k| k == x).count() == 1
    })
}
/// If mirroring a declared uniform grid yields only binary arithmetic
/// residue, prove a bound from the exact stored control polygon and the
/// actual knot perturbation. For corresponding spans, piecewise-affine
/// parameter alignment moves t by <=delta. In the de Boor recursion every
/// active interpolation fraction changes by <=4*delta/h, where h bounds
/// the smallest positive span. The degree-p recursion accumulates at
/// most p times that fraction times homogeneous polygon diameter. The
/// additional original parameter shift is bounded by the rational
/// derivative control hull. Positive weights convert the homogeneous
/// bound to world position. Include a dedicated roundoff guard; never
/// lower an existing geometric acceptance tolerance.
pub(super) fn reverse_for_uniform_coons(
    c: &IsoCurve,
    target: &Axis,
) -> Result<(IsoCurve, Option<f64>), Failure> {
    let reversed = reverse(c)?;
    if reversed.axis() == target {
        return Ok((reversed, None));
    }
    if c.axis() != target || !explicitly_uniform(target) {
        return Err(Failure::unsupported("opposite native knot grids differ; only explicit identical uniform grids permit reflection roundoff reconciliation"));
    }
    let [a, b] = target.domain();
    let scale = a.abs().max(b.abs()).max((b - a).abs()).max(1.);
    let mirror_guard = 8. * f64::EPSILON * scale;
    let measured = target
        .knots()
        .iter()
        .zip(reversed.axis().knots())
        .map(|(x, y)| (x - y).abs())
        .fold(0., f64::max);
    // No general tolerance snapping: only one small representational
    // residual consistent with the two native mirror operations.
    if measured > mirror_guard {
        return Err(Failure::unsupported(format!("uniform knot reflection residual {measured:.12e} exceeds arithmetic guard {mirror_guard:.12e}")));
    }
    let delta = (measured + mirror_guard).next_up();
    let h = (spans(target)
        .into_iter()
        .chain(spans(reversed.axis()))
        .map(|p| p[1] - p[0])
        .fold(f64::INFINITY, f64::min)
        - 2. * delta)
        .next_down();
    let origin = c.poles()[0];
    let radius = c
        .poles()
        .iter()
        .map(|p| norm(std::array::from_fn(|k| p[k] - origin[k])))
        .fold(0., f64::max);
    let minw = c.weights().iter().copied().fold(f64::INFINITY, f64::min);
    let maxw = c.weights().iter().copied().fold(0., f64::max);
    if !h.is_finite() || h <= 0. || !minw.is_finite() || minw <= 0. || !radius.is_finite() {
        return Err(Failure::unsupported(
            "ill-conditioned uniform reflection certificate",
        ));
    }
    let p = target.degree() as f64;
    let polygon = 2. * maxw * radius + radius * (maxw - minw);
    let world_scale = c
        .poles()
        .iter()
        .flatten()
        .map(|x| x.abs())
        .fold(1., f64::max);
    let guard = 128. * f64::EPSILON * (p + 1.) * world_scale / minw;
    let bound = (5. * p * delta * polygon / (h * minw) + guard).next_up();
    if !bound.is_finite() || bound > 1e-9 {
        return Err(Failure::unsupported(format!("uniform reflection whole original deviation bound {bound:.12e} mm exceeds fixed 1e-9 mm budget")));
    }
    let canonical = IsoCurve::new(
        target.clone(),
        reversed.poles().to_vec(),
        reversed.weights().to_vec(),
    )
    .map_err(Failure::kernel)?;
    Ok((canonical, Some(bound)))
}
