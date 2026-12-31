//! Exact auxiliary boundary-jet extensions across multiple native cells.
//!
//! A slanted knot preimage inside a transverse strip is not a
//! tensor-product knot line. Never reinterpret an extrapolated cell
//! as original off-trim support. Instead split the actual pcurve at
//! verified knot preimages, compose each native homogeneous cell
//! algebraically, and retain only its Taylor polynomial in transverse
//! parameter through the requested boundary derivative order. Full
//! coefficient joins and exact inverse knot insertion must recover that
//! order across the auxiliary strip; otherwise the method refuses.
//! Original-source boundary jets are separately verified on every piece.
use super::{trim_multicell, TrimMatchError, TrimStripIssue};
use crate::{
    bernstein_pullback::compose_bezier_homogeneous,
    nurbs::{Axis, Surface},
    refine::restrict_surface,
    trim::{FreeTrimRegion, UvCurve},
    Error, Point,
};

const ROOT_TOL: f64 = 32. * f64::EPSILON;
const MAX_PIECES: usize = 8;
fn unsupported() -> TrimMatchError {
    TrimMatchError::Unsupported(TrimStripIssue::OutsideSingleKnotCell)
}
fn hull(curve: &UvCurve, k: usize) -> [f64; 2] {
    curve
        .poles()
        .iter()
        .fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], p| {
            [a.min(p[k]), b.max(p[k])]
        })
}
fn containing(axis: &Axis, [a, b]: [f64; 2]) -> Option<[f64; 2]> {
    axis.knots()
        .windows(2)
        .find(|w| w[0] < w[1] && w[0] <= a && b <= w[1])
        .map(|w| [w[0], w[1]])
}
fn all_cuts(source: &Surface, curve: &UvCurve, order: usize) -> Result<Vec<f64>, TrimMatchError> {
    let axes = [source.axes().0, source.axes().1];
    let mut cuts = vec![];
    for (k, axis) in axes.into_iter().enumerate() {
        let [min, max] = hull(curve, k);
        let [lo, hi] = axis.domain();
        if min < lo || max > hi {
            return Err(unsupported());
        }
        if containing(axis, [min, max]).is_some() {
            // An arc coincident with an interior native knot is
            // ambiguous if one-sided derivatives can differ. Refuse
            // rather than silently selecting an artificial side.
            if min == max && lo < min && min < hi {
                let multiplicity = axis.knots().iter().filter(|&&t| t == min).count();
                if multiplicity > 0 && axis.degree() - multiplicity < order {
                    return Err(unsupported());
                }
            }
        } else {
            // This proves a strict rational derivative sign cone in
            // the crossing coordinate and isolates each unique root.
            if order == 2 {
                cuts.extend(trim_multicell::split_axis_g2_contacts(source, curve, k)?);
            } else {
                cuts.extend(trim_multicell::split_axis(source, curve, k)?);
            }
        }
    }
    cuts.sort_by(f64::total_cmp);
    // Exactly coincident native U/V roots share one break. Numerically
    // near but distinct roots are not silently identified.
    cuts.dedup();
    let [a, b] = curve.axis().domain();
    if cuts.len() >= MAX_PIECES || cuts.windows(2).any(|w| w[1] - w[0] <= 1e-8 * (b - a)) {
        return Err(unsupported());
    }
    Ok(cuts)
}
fn cell_bounds(
    source: &Surface,
    piece: &UvCurve,
    offset: [f64; 2],
) -> Result<[[f64; 2]; 2], TrimMatchError> {
    let axes = [source.axes().0, source.axes().1];
    let [a, b] = piece.axis().domain();
    let mid = piece.bezier_point(a + (b - a) * 0.5)?;
    let mut bounds = [[0.; 2]; 2];
    for k in 0..2 {
        let axis = axes[k];
        let [min, max] = hull(piece, k);
        // Midpoint picks the cell even when a crossing endpoint lands
        // within a few representable ulps of an interior knot.
        let span = axis
            .knots()
            .windows(2)
            .find(|w| w[0] < mid[k] && mid[k] < w[1])
            .map(|w| [w[0], w[1]])
            .or_else(|| containing(axis, [min, max]))
            .ok_or_else(unsupported)?;
        let extent = axis.domain()[1] - axis.domain()[0];
        let n = piece.poles().len();
        if piece.poles().iter().enumerate().any(|(i, p)| {
            let tol = if i == 0 || i + 1 == n {
                ROOT_TOL * extent
            } else {
                0.
            };
            p[k] < span[0] - tol || p[k] > span[1] + tol
        }) {
            return Err(unsupported());
        }
        bounds[k] = span;
    }
    // The map must be regular on the actual trim (positive rational
    // tangent cone, strictly transverse constant offset). Preserve
    // the same transversality gate as the actual collar.
    let ranges = bounds.map(|r| r[1] - r[0]);
    let d: [f64; 2] = std::array::from_fn(|k| offset[k] / ranges[k]);
    if d[0].hypot(d[1]) <= 1e-12 {
        return Err(TrimMatchError::Unsupported(
            TrimStripIssue::DegenerateTransverse,
        ));
    }
    let mut sign = 0.;
    for e in piece.poles().windows(2) {
        let u: [f64; 2] = std::array::from_fn(|k| (e[1][k] - e[0][k]) / ranges[k]);
        let cross = u[0] * d[1] - u[1] * d[0];
        if !cross.is_finite()
            || cross.abs() <= 1e-10 * u[0].hypot(u[1]) * d[0].hypot(d[1])
            || sign != 0. && sign != cross.signum()
        {
            return Err(TrimMatchError::Unsupported(
                TrimStripIssue::DegenerateTransverse,
            ));
        }
        sign = cross.signum();
    }
    Ok(bounds)
}

fn jet_patch(
    source: &Surface,
    piece: &UvCurve,
    bounds: [[f64; 2]; 2],
    offset: [f64; 2],
    order: usize,
) -> Result<Surface, TrimMatchError> {
    let ranges = bounds.map(|r| r[1] - r[0]);
    let uv: Vec<[f64; 2]> = piece
        .poles()
        .iter()
        .map(|p| std::array::from_fn(|k| (p[k] - bounds[k][0]) / ranges[k]))
        .collect();
    let offset: [f64; 2] = std::array::from_fn(|k| offset[k] / ranges[k]);
    let cell = restrict_surface(source, bounds)?;
    let p = cell.axes().0.degree();
    let q = cell.axes().1.degree();
    let du = piece.axis().degree() * (p + q);
    let dv = usize::from(offset[0] != 0.) * p + usize::from(offset[1] != 0.) * q;
    if du > 12 || dv > 12 || dv == 0 {
        return Err(TrimMatchError::Unsupported(TrimStripIssue::DegreeLimit));
    }
    let origin = source.poles()[0];
    // Exact cell extension in homogeneous coordinates. Off-trim
    // values are used ONLY algebraically to obtain derivatives at s=0.
    // The full extension is never represented as original geometry.
    let h = compose_bezier_homogeneous(&cell, &uv, piece.weights(), offset, origin)?;
    let polynomial =
        cell.weights().iter().all(|w| *w == 1.) && piece.weights().iter().all(|w| *w == 1.);
    if polynomial && h.iter().any(|x| (x[3] - 1.).abs() > 1e-12) {
        return Err(Error::ConstraintViolation.into());
    }
    let n = du + 1;
    let mut poles = vec![];
    let mut weights = vec![];
    for j in 0..=order {
        for i in 0..n {
            let a = h[i];
            let b = h[n + i];
            let first: [f64; 4] = std::array::from_fn(|k| dv as f64 * (b[k] - a[k]));
            let second: [f64; 4] = if dv >= 2 {
                let c = h[2 * n + i];
                std::array::from_fn(|k| (dv * (dv - 1)) as f64 * (c[k] - 2. * b[k] + a[k]))
            } else {
                [0.; 4]
            };
            // Bernstein coefficients of the exact Taylor polynomial
            // H0(s) + H1*s + H2*s^2/2, in degree order.
            let mut z: [f64; 4] = match j {
                0 => a,
                1 => std::array::from_fn(|k| a[k] + first[k] / order as f64),
                2 => std::array::from_fn(|k| a[k] + first[k] + second[k] * 0.5),
                _ => return Err(Error::InvalidInput.into()),
            };
            // With polynomial coefficients and polynomial pcurve,
            // the homogeneous denominator is analytically constant;
            // retain that exact identity rather than introduce
            // spurious floating-point denominator variation.
            if polynomial {
                z[3] = 1.;
            }
            if z.iter().any(|v| !v.is_finite()) || z[3] <= 0. {
                return Err(Error::ConstraintViolation.into());
            }
            poles.push(std::array::from_fn(|k| origin[k] + z[k] / z[3]));
            weights.push(z[3]);
        }
    }
    let [a, b] = piece.axis().domain();
    Ok(Surface::new(
        Axis::new(du, [vec![a; du + 1], vec![b; du + 1]].concat())?,
        Axis::new(order, [vec![0.; order + 1], vec![1.; order + 1]].concat())?,
        poles,
        weights,
    )?)
}

/// Restrict the immutable source to the uniquely selected native knot slab
/// for an exactly coincident trim coordinate. At a discontinuous derivative
/// knot, the sign of the transverse UV offset selects the one-sided cell.
/// Returning that actual slab also makes the independent original-source
/// audit evaluate the retained side rather than the default right-hand jet.
fn retained_knot_slab(
    source: &Surface,
    curve: &UvCurve,
    offset: [f64; 2],
) -> Result<Surface, TrimMatchError> {
    let axes = [source.axes().0, source.axes().1];
    let mut bounds = [axes[0].domain(), axes[1].domain()];
    let mut restricted = false;
    for (k, axis) in axes.into_iter().enumerate() {
        let [min, max] = hull(curve, k);
        let [lo, hi] = axis.domain();
        if min != max || !(lo < min && min < hi) || !axis.knots().contains(&min) {
            continue;
        }
        let extent = hi - lo;
        let d = offset[k];
        if d.abs() <= ROOT_TOL * extent {
            return Err(TrimMatchError::Unsupported(
                TrimStripIssue::DegenerateTransverse,
            ));
        }
        let adjacent = axis
            .knots()
            .windows(2)
            .find(|w| w[0] < w[1] && if d < 0. { w[1] == min } else { w[0] == min })
            .ok_or_else(unsupported)?;
        // A selected one-sided Taylor field is only claimed on a unique
        // adjacent native slab. Do not jump another knot with this offset.
        let end = min + d;
        if end < adjacent[0] || end > adjacent[1] {
            return Err(unsupported());
        }
        bounds[k] = [adjacent[0], adjacent[1]];
        restricted = true;
    }
    if restricted {
        Ok(restrict_surface(source, bounds)?)
    } else {
        Ok(source.clone())
    }
}

pub(super) fn prepare(
    neighbor: &FreeTrimRegion,
    ring: usize,
    arc: usize,
    span: [f64; 2],
    offset: [f64; 2],
    order: usize,
) -> Result<(Surface, Surface), TrimMatchError> {
    if !matches!(order, 1 | 2) || offset.iter().any(|x| !x.is_finite()) {
        return Err(TrimMatchError::Unsupported(
            TrimStripIssue::InvalidArcOrInterval,
        ));
    }
    let original =
        neighbor
            .loops()
            .get(ring)
            .and_then(|r| r.get(arc))
            .ok_or(TrimMatchError::Unsupported(
                TrimStripIssue::InvalidArcOrInterval,
            ))?;
    let [lo, hi] = original.axis().domain();
    if !(lo <= span[0] && span[0] < span[1] && span[1] <= hi) {
        return Err(TrimMatchError::Unsupported(
            TrimStripIssue::InvalidArcOrInterval,
        ));
    }
    let mut curve = original.clone();
    if span[0] > lo {
        curve = curve.split_bezier(span[0])?.1;
    }
    if span[1] < hi {
        curve = curve.split_bezier(span[1])?.0;
    }
    prepare_curve(neighbor.surface(), &curve, offset, order)
}

/// Same construction for an already restricted single-span pcurve.
pub(super) fn prepare_curve(
    support: &Surface,
    curve: &UvCurve,
    offset: [f64; 2],
    order: usize,
) -> Result<(Surface, Surface), TrimMatchError> {
    let retained = retained_knot_slab(support, curve, offset)?;
    let source = &retained;
    let cuts = all_cuts(source, curve, order)?;
    let mut pieces = vec![];
    let mut remaining = curve.clone();
    for &t in &cuts {
        let (left, right) = remaining.split_bezier(t)?;
        pieces.push(left);
        remaining = right;
    }
    pieces.push(remaining);
    let mut strips = vec![];
    for piece in &pieces {
        let bounds = cell_bounds(source, piece, offset)?;
        strips.push(jet_patch(source, piece, bounds, offset, order)?);
    }
    let strip = trim_multicell::stitch(&strips, &cuts)?;
    // A source that is only C^order may not permit a full tensor
    // auxiliary strip of that continuity: mixed higher derivatives
    // can limit the Taylor fields' along smoothness. Reject instead
    // of weakening the existing homogeneous knot continuity gate.
    trim_multicell::require_continuity(&strip, order)?;
    verify_boundary(source, curve, offset, &strip, &cuts, order)?;
    Ok((strip, source.clone()))
}

fn verify_boundary(
    source: &Surface,
    curve: &UvCurve,
    offset: [f64; 2],
    strip: &Surface,
    cuts: &[f64],
    order: usize,
) -> Result<(), TrimMatchError> {
    let [a, b] = curve.axis().domain();
    let extent = b - a;
    let mut breaks = vec![a];
    breaks.extend(cuts);
    breaks.push(b);
    for w in breaks.windows(2) {
        for f in [0., 0.00001, 0.125, 0.5, 0.875, 0.99999, 1.] {
            let t = if f == 1. {
                w[1]
            } else {
                w[0] + (w[1] - w[0]) * f
            };
            let c = curve.jet(t)?;
            let x = strip.jet_ordered(t, 0., order)?;
            let y = source.jet_ordered(c[0][0], c[0][1], order)?;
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
            let mut checks = vec![
                (x[0][0], y[0][0], 1., 1e-8),
                (x[1][0], linear(c[1]), extent, 1e-7),
                (x[0][1], linear(offset), 1., 1e-7),
            ];
            if order == 2 {
                let tt = second(c[1], c[1]);
                let acc = linear(c[2]);
                checks.extend([
                    (
                        x[2][0],
                        std::array::from_fn(|k| tt[k] + acc[k]),
                        extent * extent,
                        1e-7,
                    ),
                    (x[1][1], second(c[1], offset), extent, 1e-7),
                    (x[0][2], second(offset, offset), 1., 1e-7),
                ]);
            }
            for (v, w, scale, tol) in checks {
                let residual = scale * crate::norm(std::array::from_fn(|k| v[k] - w[k]));
                if !residual.is_finite() || residual > tol {
                    return Err(Error::ConstraintViolation.into());
                }
            }
        }
    }
    Ok(())
}
