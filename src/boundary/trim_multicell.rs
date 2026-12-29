//! Native multi-knot-cell collar construction.
//!
//! A monotone rational pcurve crosses a native knot line in one parameter
//! axis, while its constant transverse offset has zero component in that
//! axis. The preimage of each crossed line is therefore a complete
//! constant-t boundary of the collar. Split the original pcurve by knot
//! crossings, compose each restricted arc in its own rational source
//! cell, and stitch homogeneous Bezier nets. Inverse exact knot
//! insertion recovers the proved continuity of the assembled spline.
//! General slanted/curved knot preimages inside the collar, unresolved
//! crossings and nonmatching homogeneous joins fail closed.
use super::{compose_cell, TrimMatchError, TrimStripIssue};
use crate::{
    nurbs::{Axis, Surface},
    refine::{remove_knot, remove_knots, Direction},
    trim::UvCurve,
    Error, Point,
};

const MAX_PIECES: usize = 8;
const ROOT_TOL: f64 = 32. * f64::EPSILON;

fn unsupported() -> TrimMatchError {
    TrimMatchError::Unsupported(TrimStripIssue::OutsideSingleKnotCell)
}
fn hull(curve: &UvCurve, offset: f64, k: usize) -> [f64; 2] {
    curve
        .poles()
        .iter()
        .fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], p| {
            [
                a.min(p[k]).min(p[k] + offset),
                b.max(p[k]).max(p[k] + offset),
            ]
        })
}
fn containing_span(axis: &Axis, [a, b]: [f64; 2]) -> Option<[f64; 2]> {
    axis.knots()
        .windows(2)
        .find(|w| w[0] < w[1] && w[0] <= a && b <= w[1])
        .map(|w| [w[0], w[1]])
}
fn crossing(
    curve: &UvCurve,
    k: usize,
    knot: f64,
    source_extent: f64,
    forward: bool,
) -> Result<f64, TrimMatchError> {
    let [start, end] = curve.axis().domain();
    let mut a = start;
    let mut b = end;
    // The signed control-edge cone proves strict monotonicity for the
    // rational curve; each bracket has exactly one knot-line root.
    for _ in 0..80 {
        let m = a + (b - a) * 0.5;
        if m == a || m == b {
            break;
        }
        let c = curve.bezier_point(m)?[k];
        if c == knot {
            a = m;
            b = m;
            break;
        }
        if (c < knot) == forward {
            a = m;
        } else {
            b = m;
        }
    }
    let va = curve.bezier_point(a)?[k];
    let vb = curve.bezier_point(b)?[k];
    let t = if (va - knot).abs() <= (vb - knot).abs() {
        a
    } else {
        b
    };
    let residual = (curve.bezier_point(t)?[k] - knot).abs();
    if !(start < t && t < end) || residual > ROOT_TOL * source_extent {
        return Err(unsupported());
    }
    Ok(t)
}
/// Subdivide an original positive-weight Bezier only when the entire
/// coordinate hull is not yet in a native cell and its derivative
/// control cone is not one-directional. Cell-contained leaves prove
/// no missed knot roots. One-directional leaves have at most one root
/// per interior native knot. Exact split timestamps are preserved as
/// native breaks; no curve poles or knot events are snapped.
fn subdivided_crossings(
    axis: &Axis,
    curve: &UvCurve,
    k: usize,
    depth: usize,
    allow_c2_contact: bool,
    cuts: &mut Vec<f64>,
) -> Result<(), TrimMatchError> {
    let [lo, hi] = axis.domain();
    let extent = hi - lo;
    let [min, max] = hull(curve, 0., k);
    if min < lo || max > hi || cuts.len() >= MAX_PIECES - 1 {
        return Err(unsupported());
    }
    if containing_span(axis, [min, max]).is_some() {
        return Ok(());
    }
    let p = curve.poles();
    let first = p[0][k];
    let last = p[p.len() - 1][k];
    let forward = last > first;
    let monotone = first != last
        && p.windows(2).all(|w| {
            if forward {
                w[1][k] >= w[0][k]
            } else {
                w[1][k] <= w[0][k]
            }
        });
    if monotone {
        let mut knots: Vec<_> = axis
            .knots()
            .iter()
            .copied()
            .filter(|x| first.min(last) < *x && *x < first.max(last))
            .collect();
        knots.dedup();
        if knots.is_empty() || cuts.len() + knots.len() >= MAX_PIECES {
            return Err(unsupported());
        }
        for knot in knots {
            cuts.push(crossing(curve, k, knot, extent, forward)?);
        }
        return Ok(());
    }
    if depth >= 6 {
        return Err(unsupported());
    }
    let [a, b] = curve.axis().domain();
    let mid = a + (b - a) * 0.5;
    if !(a < mid && mid < b) {
        return Err(unsupported());
    }
    let c = curve.jet(mid)?;
    let contact = axis
        .knots()
        .iter()
        .copied()
        .find(|&x| lo < x && x < hi && (c[0][k] - x).abs() <= ROOT_TOL * extent);
    let (left, right) = curve.split_bezier(mid)?;
    if let Some(knot) = contact.filter(|_| c[1][k].abs() * (b - a) <= ROOT_TOL * extent) {
        // A G2 auxiliary boundary jet may include an exactly proved
        // same-cell touch if the original support itself has C2 at
        // that knot. Both original restricted control hulls must lie
        // in the same native cell. No near contact is snapped, no
        // source side is inferred from sampling, no false crossing.
        let multiplicity = axis.knots().iter().filter(|&&x| x == knot).count();
        let l = containing_span(axis, hull(&left, 0., k));
        let r = containing_span(axis, hull(&right, 0., k));
        if !allow_c2_contact
            || c[0][k] != knot
            || c[1][k] != 0.
            || axis.degree() - multiplicity < 2
            || l.is_none()
            || l != r
        {
            return Err(unsupported());
        }
        cuts.push(mid);
        return Ok(());
    }
    subdivided_crossings(axis, &left, k, depth + 1, allow_c2_contact, cuts)?;
    cuts.push(mid);
    subdivided_crossings(axis, &right, k, depth + 1, allow_c2_contact, cuts)?;
    Ok(())
}

pub(super) fn split_axis(
    source: &Surface,
    curve: &UvCurve,
    k: usize,
) -> Result<Vec<f64>, TrimMatchError> {
    split_axis_impl(source, curve, k, false)
}
pub(super) fn split_axis_g2_contacts(
    source: &Surface,
    curve: &UvCurve,
    k: usize,
) -> Result<Vec<f64>, TrimMatchError> {
    split_axis_impl(source, curve, k, true)
}
fn split_axis_impl(
    source: &Surface,
    curve: &UvCurve,
    k: usize,
    allow_c2_contact: bool,
) -> Result<Vec<f64>, TrimMatchError> {
    let axis = [source.axes().0, source.axes().1][k];
    let domain = axis.domain();
    let extent = domain[1] - domain[0];
    let p = curve.poles();
    let delta = p[p.len() - 1][k] - p[0][k];
    let forward = delta > 0.;
    if delta.abs() <= ROOT_TOL * extent
        || p.windows(2).any(|w| {
            let d = w[1][k] - w[0][k];
            d.abs() <= ROOT_TOL * extent || (d > 0.) != forward
        })
    {
        let mut cuts = vec![];
        subdivided_crossings(axis, curve, k, 0, allow_c2_contact, &mut cuts)?;
        cuts.sort_by(f64::total_cmp);
        let [a, b] = curve.axis().domain();
        if cuts.is_empty()
            || cuts.len() >= MAX_PIECES
            || cuts.windows(2).any(|w| w[1] - w[0] <= 1e-8 * (b - a))
            || cuts[0] - a <= 1e-8 * (b - a)
            || b - cuts[cuts.len() - 1] <= 1e-8 * (b - a)
        {
            return Err(unsupported());
        }
        return Ok(cuts);
    }
    let min = p[0][k].min(p[p.len() - 1][k]);
    let max = p[0][k].max(p[p.len() - 1][k]);
    if min < domain[0] || max > domain[1] {
        return Err(unsupported());
    }
    let mut knots: Vec<_> = axis
        .knots()
        .iter()
        .copied()
        .filter(|v| min < *v && *v < max)
        .collect();
    knots.dedup();
    if knots.is_empty() || knots.len() >= MAX_PIECES {
        return Err(unsupported());
    }
    let mut cuts = knots
        .into_iter()
        .map(|knot| crossing(curve, k, knot, extent, forward))
        .collect::<Result<Vec<_>, _>>()?;
    cuts.sort_by(f64::total_cmp);
    let [a, b] = curve.axis().domain();
    if cuts.windows(2).any(|w| w[1] - w[0] <= 1e-8 * (b - a))
        || cuts[0] - a <= 1e-8 * (b - a)
        || b - cuts[cuts.len() - 1] <= 1e-8 * (b - a)
    {
        return Err(unsupported());
    }
    Ok(cuts)
}

pub(super) fn stitch(parts: &[Surface], cuts: &[f64]) -> Result<Surface, TrimMatchError> {
    let first = parts.first().ok_or_else(unsupported)?;
    let p = first.axes().0.degree();
    let q = first.axes().1.degree();
    let mut rows = vec![Vec::<(Point, f64)>::new(); q + 1];
    let [a, _] = first.axes().0.domain();
    let [_, b] = parts[parts.len() - 1].axes().0.domain();
    let mut knots = vec![a; p + 1];
    for t in cuts {
        knots.extend(vec![*t; p]);
    }
    knots.extend(vec![b; p + 1]);
    for (part_idx, part) in parts.iter().enumerate() {
        if part.axes().0.pole_count() != p + 1 || part.axes().1 != first.axes().1 {
            return Err(unsupported());
        }
        let scale = if part_idx == 0 {
            1.
        } else {
            rows[0].last().ok_or_else(unsupported)?.1 / part.weights()[0]
        };
        if !scale.is_finite() || scale <= 0. {
            return Err(Error::ConstraintViolation.into());
        }
        for (j, row) in rows.iter_mut().enumerate() {
            let start = j * (p + 1);
            if part_idx > 0 {
                let (prev, w) = *row.last().ok_or_else(unsupported)?;
                let next = part.poles()[start];
                let next_weight = part.weights()[start] * scale;
                let gap = crate::norm(std::array::from_fn(|k| prev[k] - next[k]));
                // Adjacent algebraic restrictions represent the same
                // full homogeneous seam; scale is shared across every
                // transverse pole, not independently normalized rows.
                if gap > 1e-9
                    || !gap.is_finite()
                    || (w - next_weight).abs() > 1e-12 * w.abs().max(next_weight.abs())
                {
                    return Err(Error::ConstraintViolation.into());
                }
            }
            for i in usize::from(part_idx > 0)..=p {
                row.push((part.poles()[start + i], part.weights()[start + i] * scale));
            }
        }
    }
    let (poles, weights) = rows.into_iter().flatten().unzip();
    let full = Surface::new(Axis::new(p, knots)?, first.axes().1.clone(), poles, weights)?;
    // Full multiplicity gives a C0 representation. Remove up to two
    // occurrences only when exact homogeneous inverse insertion
    // reconstructs all coefficients; never invent seam smoothness.
    let mut current = full.clone();
    let mut steps = vec![];
    for &t in cuts {
        for _ in 0..2 {
            match remove_knot(&current, Direction::U, t) {
                Ok(s) => {
                    current = s;
                    steps.push((Direction::U, t));
                }
                Err(_) => break,
            }
        }
    }
    // Atomic reconstruction provides accumulated world error bound,
    // rather than accepting individually bounded removal drift.
    Ok(remove_knots(&full, &steps)?)
}

pub(super) fn prepare_multicell(
    source: &Surface,
    curve: &UvCurve,
    offset: [f64; 2],
) -> Result<(Surface, Surface), TrimMatchError> {
    // At least one transverse component must be nonzero. Hence only
    // one source coordinate may have a knot line crossing independent
    // of transverse s. General interior knot preimages are not tensor
    // product knot lines and are explicitly unsupported.
    let k = match offset {
        [x, y] if x == 0. && y != 0. => 0,
        [x, y] if y == 0. && x != 0. => 1,
        _ => return Err(unsupported()),
    };
    let axes = [source.axes().0, source.axes().1];
    let other = 1 - k;
    let fixed =
        containing_span(axes[other], hull(curve, offset[other], other)).ok_or_else(unsupported)?;
    let cuts = split_axis(source, curve, k)?;
    let mut remainder = curve.clone();
    let mut pieces = Vec::with_capacity(cuts.len() + 1);
    for &t in &cuts {
        let (left, right) = remainder.split_bezier(t)?;
        pieces.push(left);
        remainder = right;
    }
    pieces.push(remainder);
    let mut strips = Vec::with_capacity(pieces.len());
    for piece in &pieces {
        let [a, b] = piece.axis().domain();
        let mid = piece.bezier_point(a + (b - a) * 0.5)?[k];
        let span = axes[k]
            .knots()
            .windows(2)
            .find(|w| w[0] < mid && mid < w[1])
            .map(|w| [w[0], w[1]])
            .ok_or_else(unsupported)?;
        // The pcurve itself is not snapped. At an algebraic crossing
        // the root is represented by the nearest bracket endpoint;
        // allow only endpoint roundoff (a few ulps) in the crossing
        // coordinate, never out-of-cell interior control points.
        let n = piece.poles().len();
        let source_extent = axes[k].domain()[1] - axes[k].domain()[0];
        if piece.poles().iter().enumerate().any(|(i, p)| {
            let tol = if i == 0 || i + 1 == n {
                ROOT_TOL * source_extent
            } else {
                0.
            };
            p[k] < span[0] - tol
                || p[k] > span[1] + tol
                || p[other].min(p[other] + offset[other]) < fixed[0]
                || p[other].max(p[other] + offset[other]) > fixed[1]
        }) {
            return Err(unsupported());
        }
        let mut bounds = [fixed; 2];
        bounds[k] = span;
        strips.push(compose_cell(source, piece, bounds, offset)?.0);
    }
    let result = stitch(&strips, &cuts)?;
    // Independent source-space verification for every actual source
    // cell crossing, including both sides of each break; whole-arc
    // uniform sampling alone could miss a short native span. The
    // algebraic coefficient identities, not this sampling, establish
    // the piecewise composition.
    validate_pullback(source, curve, offset, &result, &cuts)?;
    Ok((result, source.clone()))
}

fn validate_pullback(
    source: &Surface,
    curve: &UvCurve,
    offset: [f64; 2],
    strip: &Surface,
    cuts: &[f64],
) -> Result<(), TrimMatchError> {
    let [a, b] = curve.axis().domain();
    let mut breaks = vec![a];
    breaks.extend(cuts);
    breaks.push(b);
    let extent = b - a;
    for span in breaks.windows(2) {
        for f in [0.00001, 0.125, 0.5, 0.875, 0.99999] {
            let t = span[0] + (span[1] - span[0]) * f;
            let c = curve.jet(t)?;
            for s in [0., 0.5, 1.] {
                let uv = [c[0][0] + s * offset[0], c[0][1] + s * offset[1]];
                let x = strip.jet_ordered(t, s, 2)?;
                let y = source.jet_ordered(uv[0], uv[1], 2)?;
                let linear = |d: [f64; 2]| -> Point {
                    std::array::from_fn(|k| y[1][0][k] * d[0] + y[0][1][k] * d[1])
                };
                let second = |d: [f64; 2], e: [f64; 2]| -> Point {
                    std::array::from_fn(|k| {
                        y[2][0][k] * d[0] * e[0]
                            + y[1][1][k] * (d[0] * e[1] + d[1] * e[0])
                            + y[0][2][k] * d[1] * e[1]
                    })
                };
                let tt = second(c[1], c[1]);
                let acc = linear(c[2]);
                let ref_tt = std::array::from_fn(|k| tt[k] + acc[k]);
                for (v, w, scale, tol) in [
                    (x[0][0], y[0][0], 1., 1e-8),
                    (x[1][0], linear(c[1]), extent, 1e-7),
                    (x[0][1], linear(offset), 1., 1e-7),
                    (x[2][0], ref_tt, extent * extent, 1e-7),
                    (x[1][1], second(c[1], offset), extent, 1e-7),
                    (x[0][2], second(offset, offset), 1., 1e-7),
                ] {
                    let err = scale * crate::norm(std::array::from_fn(|k| v[k] - w[k]));
                    if !err.is_finite() || err > tol {
                        return Err(Error::ConstraintViolation.into());
                    }
                }
            }
        }
    }
    Ok(())
}

pub(super) fn validation_fractions(strip: &Surface, reverse: bool) -> Vec<f64> {
    let mut f: Vec<_> = (0..=32).map(|i| i as f64 / 32.).collect();
    let axis = strip.axes().0;
    let [a, b] = axis.domain();
    if axis.pole_count() > axis.degree() + 1 {
        for span in axis.knots().windows(2).filter(|w| w[0] < w[1]) {
            for c in [0.00001, 0.25, 0.5, 0.75, 0.99999] {
                let t = span[0] + c * (span[1] - span[0]);
                let q = (t - a) / (b - a);
                f.push(if reverse { 1. - q } else { q });
            }
        }
    }
    f.sort_by(f64::total_cmp);
    f.dedup();
    f
}

/// Exact inverse insertion establishes a conservative continuity order
/// at each interior collar knot. Zero-shear matching constrains seam
/// jets span-wise, so enforce this along-edge regularity independently
/// before claiming requested G1/G2 globally across the source break.
pub(super) fn require_continuity(strip: &Surface, order: usize) -> Result<(), TrimMatchError> {
    require_axis_continuity(strip.axes().0, order)
}

pub(super) fn require_axis_continuity(axis: &Axis, order: usize) -> Result<(), TrimMatchError> {
    let [lo, hi] = axis.domain();
    let knots = axis.knots();
    let mut i = 0;
    while i < knots.len() {
        let t = knots[i];
        let mut j = i + 1;
        while j < knots.len() && knots[j] == t {
            j += 1;
        }
        if lo < t && t < hi {
            let available = axis.degree() - (j - i);
            if available < order {
                return Err(TrimMatchError::Unsupported(
                    TrimStripIssue::KnotContinuity {
                        required: order,
                        available,
                    },
                ));
            }
        }
        i = j;
    }
    Ok(())
}
