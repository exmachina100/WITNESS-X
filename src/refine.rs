//! Shape-preserving, single-knot insertion in homogeneous coordinates.
use crate::network::{Edge, NetworkError};
use crate::nurbs::{Axis, Surface};
use crate::{Error, Point};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Direction {
    U,
    V,
}

fn axis(s: &Surface, direction: Direction) -> &Axis {
    let (u, v) = s.axes();
    match direction {
        Direction::U => u,
        Direction::V => v,
    }
}

fn along(edge: Edge) -> Direction {
    match edge {
        Edge::UMin | Edge::UMax => Direction::V,
        Edge::VMin | Edge::VMax => Direction::U,
    }
}

/// Insert one interior knot without changing the represented rational surface.
/// The control net grows by one row/column; pole indices are not persistent IDs.
pub fn insert_knot(surface: &Surface, direction: Direction, t: f64) -> Result<Surface, Error> {
    let a = axis(surface, direction);
    let [start, end] = a.domain();
    let p = a.degree();
    let count = a.pole_count();
    if !t.is_finite() || t <= start || t >= end || count >= 256 {
        return Err(Error::InvalidInput);
    }
    let knots = a.knots();
    let multiplicity = knots.iter().filter(|&&k| k == t).count();
    if multiplicity >= p {
        return Err(Error::InvalidInput);
    }
    let span = knots.partition_point(|k| *k <= t) - 1;
    let mut refined = knots.to_vec();
    refined.insert(span + 1, t);
    let new_axis = Axis::new(p, refined)?;
    let (u, v) = surface.axes();
    let (nu, nv) = (u.pole_count(), v.pole_count());
    let (new_u, new_v) = match direction {
        Direction::U => (new_axis, v.clone()),
        Direction::V => (u.clone(), new_axis),
    };
    let mut poles: Vec<Point> = Vec::with_capacity(new_u.pole_count() * new_v.pole_count());
    let mut weights = Vec::with_capacity(poles.capacity());
    let old = |i: usize, j: usize| {
        let index = match direction {
            Direction::U => j * nu + i,
            Direction::V => i * nu + j,
        };
        (surface.poles()[index], surface.weights()[index])
    };
    for row in 0..new_v.pole_count() {
        for col in 0..new_u.pole_count() {
            let (i, j) = match direction {
                Direction::U => (col, row),
                Direction::V => (row, col),
            };
            let (point, weight) = if i <= span - p {
                old(i, j)
            } else if i > span - multiplicity {
                old(i - 1, j)
            } else {
                let alpha = (t - knots[i]) / (knots[i + p] - knots[i]);
                if !(0.0..=1.0).contains(&alpha) {
                    return Err(Error::Singular);
                }
                let (a, wa) = old(i - 1, j);
                let (b, wb) = old(i, j);
                let weight = (1.0 - alpha) * wa + alpha * wb;
                let f = (1.0 - alpha) * wa / weight;
                let g = alpha * wb / weight;
                (std::array::from_fn(|k| f * a[k] + g * b[k]), weight)
            };
            poles.push(point);
            weights.push(weight);
        }
    }
    debug_assert_eq!(surface.poles().len(), nu * nv);
    Surface::new(new_u, new_v, poles, weights)
}

const KNOT_TOL: f64 = 1e-12;

#[derive(Clone, Copy)]
struct Group {
    normalized: f64,
    native: f64,
    count: usize,
}

fn groups(a: &Axis, reverse: bool) -> Result<Vec<Group>, NetworkError> {
    let [start, end] = a.domain();
    let mut result: Vec<Group> = Vec::new();
    for &k in a.knots().iter().filter(|&&k| k > start && k < end) {
        if let Some(last) = result.last_mut() {
            if k == last.native {
                last.count += 1;
                continue;
            }
        }
        let mut normalized = (k - start) / (end - start);
        if reverse {
            normalized = 1.0 - normalized;
        }
        if !(KNOT_TOL..=1.0 - KNOT_TOL).contains(&normalized)
            || result
                .iter()
                .any(|g| (g.normalized - normalized).abs() <= KNOT_TOL)
        {
            return Err(NetworkError::Unsupported);
        }
        result.push(Group {
            normalized,
            native: k,
            count: 1,
        });
    }
    Ok(result)
}

fn refine_to(
    surface: &Surface,
    direction: Direction,
    reverse: bool,
    own: &[Group],
    desired: &[Group],
) -> Result<Surface, NetworkError> {
    let [start, end] = axis(surface, direction).domain();
    let mut result = surface.clone();
    for goal in desired {
        let existing = own
            .iter()
            .find(|g| (g.normalized - goal.normalized).abs() <= KNOT_TOL);
        let (native, count) = if let Some(g) = existing {
            (g.native, g.count)
        } else {
            let t = if reverse {
                1.0 - goal.normalized
            } else {
                goal.normalized
            };
            (start + (end - start) * t, 0)
        };
        for _ in count..goal.count {
            result = insert_knot(&result, direction, native).map_err(NetworkError::Geometry)?;
        }
    }
    Ok(result)
}

/// Refine two complete, equal-degree boundary bases to their knot union.
/// Reversal is in normalized along-edge coordinates. Never refits geometry.
/// Call before assigning pole-index constraints. Does not propagate across other seams.
pub fn align_pair(
    a: &Surface,
    edge_a: Edge,
    b: &Surface,
    edge_b: Edge,
    reverse: bool,
) -> Result<(Surface, Surface), NetworkError> {
    let da = along(edge_a);
    let db = along(edge_b);
    if axis(a, da).degree() != axis(b, db).degree() {
        return Err(NetworkError::Unsupported);
    }
    let ga = groups(axis(a, da), false)?;
    let gb = groups(axis(b, db), reverse)?;
    let mut desired = ga.clone();
    for g in &gb {
        let mut matching = desired
            .iter_mut()
            .filter(|x| (x.normalized - g.normalized).abs() <= KNOT_TOL);
        if let Some(first) = matching.next() {
            first.count = first.count.max(g.count);
            if matching.next().is_some() {
                return Err(NetworkError::Unsupported);
            }
        } else {
            desired.push(*g);
        }
    }
    desired.sort_by(|a, b| a.normalized.total_cmp(&b.normalized));
    if desired
        .windows(2)
        .any(|w| w[1].normalized - w[0].normalized <= KNOT_TOL)
    {
        return Err(NetworkError::Unsupported);
    }
    Ok((
        refine_to(a, da, false, &ga, &desired)?,
        refine_to(b, db, reverse, &gb, &desired)?,
    ))
}

/// Elevate a single-span rational Bezier axis by one degree exactly in homogeneous coordinates.
/// The other axis and both native parameter domains are preserved. Multi-span elevation
/// is intentionally unsupported until the continuity-preserving algorithm is implemented.
pub fn elevate_bezier(surface: &Surface, direction: Direction) -> Result<Surface, Error> {
    let old_axis = axis(surface, direction);
    let degree = old_axis.degree();
    if degree >= 12 || old_axis.pole_count() != degree + 1 {
        return Err(Error::InvalidInput);
    }
    let [start, end] = old_axis.domain();
    let mut knots = vec![start; degree + 2];
    knots.extend(vec![end; degree + 2]);
    let elevated = Axis::new(degree + 1, knots)?;
    let (u, v) = surface.axes();
    let nu = u.pole_count();
    let (new_u, new_v) = match direction {
        Direction::U => (elevated, v.clone()),
        Direction::V => (u.clone(), elevated),
    };
    let mut poles = Vec::with_capacity(new_u.pole_count() * new_v.pole_count());
    let mut weights = Vec::with_capacity(poles.capacity());
    let old = |i: usize, j: usize| {
        let index = match direction {
            Direction::U => j * nu + i,
            Direction::V => i * nu + j,
        };
        (surface.poles()[index], surface.weights()[index])
    };
    for row in 0..new_v.pole_count() {
        for col in 0..new_u.pole_count() {
            let (i, j) = match direction {
                Direction::U => (col, row),
                Direction::V => (row, col),
            };
            let (point, weight) = if i == 0 {
                old(0, j)
            } else if i == degree + 1 {
                old(degree, j)
            } else {
                let alpha = i as f64 / (degree + 1) as f64;
                let (a, wa) = old(i - 1, j);
                let (b, wb) = old(i, j);
                let weight = alpha * wa + (1.0 - alpha) * wb;
                let f = alpha * wa / weight;
                let g = (1.0 - alpha) * wb / weight;
                (std::array::from_fn(|k| f * a[k] + g * b[k]), weight)
            };
            poles.push(point);
            weights.push(weight);
        }
    }
    Surface::new(new_u, new_v, poles, weights)
}

/// Propagate equal-degree knot unions across the entire declared graph.
/// Each changed pass adds control points; termination is bounded by the solver budget.
/// Returns a new set of surfaces; the input is unchanged, and pole locks must be
/// assigned after refinement. Does not repair incompatible denominator jets.
pub fn align_network(
    original: &[Surface],
    seams: &[crate::network::Seam],
) -> Result<Vec<Surface>, NetworkError> {
    use std::collections::BTreeSet;
    const MAX_POLES: usize = 256;
    if original.is_empty() || original.len() > 16 || seams.len() > 2 * original.len() {
        return Err(NetworkError::InvalidInput);
    }
    let mut used = BTreeSet::new();
    for seam in seams {
        if seam.a.patch >= original.len()
            || seam.b.patch >= original.len()
            || seam.a.patch == seam.b.patch
            || seam.order > 3
            || !seam.widths.iter().all(|w| (1e-3..=1e3).contains(w))
            || !used.insert(seam.a)
            || !used.insert(seam.b)
        {
            return Err(NetworkError::InvalidInput);
        }
    }
    let count = |surfaces: &[Surface]| -> usize { surfaces.iter().map(|s| s.poles().len()).sum() };
    let mut result = original.to_vec();
    let mut total = count(&result);
    if total > MAX_POLES {
        return Err(NetworkError::InvalidInput);
    }
    for _ in 0..=MAX_POLES {
        let previous = total;
        for seam in seams {
            let (a, b) = align_pair(
                &result[seam.a.patch],
                seam.a.edge,
                &result[seam.b.patch],
                seam.b.edge,
                seam.reverse,
            )?;
            total = total - result[seam.a.patch].poles().len() - result[seam.b.patch].poles().len()
                + a.poles().len()
                + b.poles().len();
            if total > MAX_POLES {
                return Err(NetworkError::InvalidInput);
            }
            result[seam.a.patch] = a;
            result[seam.b.patch] = b;
        }
        if total == previous {
            crate::spline_network::SplineNetwork::new(result.clone(), seams.to_vec())?;
            return Ok(result);
        }
    }
    Err(NetworkError::Validation)
}

// Homogeneous curve operations for exact coefficient-space degree elevation.
type HPoint = [f64; 4];

fn insert_h(knots: &[f64], degree: usize, points: &[HPoint], t: f64) -> Result<Vec<HPoint>, Error> {
    let span = knots.partition_point(|k| *k <= t) - 1;
    let multiplicity = knots.iter().filter(|&&k| k == t).count();
    if multiplicity >= degree || span < degree {
        return Err(Error::InvalidInput);
    }
    let mut out = Vec::with_capacity(points.len() + 1);
    for i in 0..=points.len() {
        let point = if i <= span - degree {
            points[i]
        } else if i > span - multiplicity {
            points[i - 1]
        } else {
            let a = (t - knots[i]) / (knots[i + degree] - knots[i]);
            if !(0.0..=1.0).contains(&a) {
                return Err(Error::Singular);
            }
            std::array::from_fn(|k| (1.0 - a) * points[i - 1][k] + a * points[i][k])
        };
        out.push(point);
    }
    Ok(out)
}

fn remove_h(
    knots: &[f64],
    degree: usize,
    points: &[HPoint],
    t: f64,
) -> Result<(Vec<f64>, Vec<HPoint>), Error> {
    // Invert one insertion into the reduced knot vector. Check every reconstructed
    // coefficient by inserting it again; this is not approximate knot removal.
    let mut reduced = knots.to_vec();
    let location = reduced
        .iter()
        .position(|&k| k == t)
        .ok_or(Error::InvalidInput)?;
    reduced.remove(location);
    let span = reduced.partition_point(|k| *k <= t) - 1;
    let multiplicity = reduced.iter().filter(|&&k| k == t).count();
    let mut out: Vec<HPoint> = Vec::with_capacity(points.len() - 1);
    for i in 0..points.len() - 1 {
        let point = if i <= span - degree {
            points[i]
        } else if i >= span - multiplicity {
            points[i + 1]
        } else {
            let alpha = (t - reduced[i]) / (reduced[i + degree] - reduced[i]);
            if !(1e-8..=1.0).contains(&alpha) {
                return Err(Error::Singular);
            }
            std::array::from_fn(|k| (points[i][k] - (1.0 - alpha) * out[i - 1][k]) / alpha)
        };
        if !point.iter().all(|v| v.is_finite()) {
            return Err(Error::Singular);
        }
        out.push(point);
    }
    let check = insert_h(&reduced, degree, &out, t)?;
    for (a, b) in points.iter().zip(check) {
        for (x, y) in a.iter().zip(b) {
            if !y.is_finite() || (x - y).abs() > 1e-12 * x.abs().max(y.abs()).max(1.0) {
                return Err(Error::ConstraintViolation);
            }
        }
    }
    Ok((reduced, out))
}

fn elevate_line(axis: &Axis, points: &[HPoint]) -> Result<Vec<HPoint>, Error> {
    let p = axis.degree();
    let q = p + 1;
    let [start, end] = axis.domain();
    let mut interior: Vec<(f64, usize)> = Vec::new();
    for &t in axis.knots().iter().filter(|&&t| t > start && t < end) {
        if let Some(last) = interior.last_mut() {
            if last.0 == t {
                last.1 += 1;
                continue;
            }
        }
        interior.push((t, 1));
    }
    let mut knots = axis.knots().to_vec();
    let mut split = points.to_vec();
    for &(t, m) in &interior {
        for _ in m..p {
            split = insert_h(&knots, p, &split, t)?;
            let span = knots.partition_point(|k| *k <= t);
            knots.insert(span, t);
        }
    }
    let mut elevated = Vec::with_capacity((interior.len() + 1) * q + 1);
    elevated.push(split[0]);
    for segment in 0..=interior.len() {
        let offset = segment * p;
        for i in 1..=p {
            let alpha = i as f64 / q as f64;
            elevated.push(std::array::from_fn(|k| {
                alpha * split[offset + i - 1][k] + (1.0 - alpha) * split[offset + i][k]
            }));
        }
        elevated.push(split[offset + p]);
    }
    let mut elevated_knots = vec![start; q + 1];
    for &(t, _) in &interior {
        elevated_knots.extend(std::iter::repeat_n(t, q));
    }
    elevated_knots.extend(std::iter::repeat_n(end, q + 1));
    for &(t, m) in &interior {
        for _ in m + 1..q {
            (elevated_knots, elevated) = remove_h(&elevated_knots, q, &elevated, t)?;
        }
    }
    Ok(elevated)
}

/// Elevate an arbitrary supported clamped axis by one degree. The multiplicity
/// of every distinct knot grows by one, retaining the original spline continuity.
/// Decompose into homogeneous Bezier coefficients, elevate, and invert excess
/// knot insertions with coefficient residual checks. Reject ill-conditioned cases.
pub fn elevate_degree(surface: &Surface, direction: Direction) -> Result<Surface, Error> {
    let a = axis(surface, direction);
    if a.degree() >= 12 {
        return Err(Error::InvalidInput);
    }
    if a.pole_count() == a.degree() + 1 {
        return elevate_bezier(surface, direction);
    }
    let mut knots = Vec::new();
    let mut previous = None;
    for &t in a.knots() {
        if previous != Some(t) {
            knots.push(t);
            previous = Some(t);
        }
        knots.push(t);
    }
    let elevated = Axis::new(a.degree() + 1, knots)?;
    let (u, v) = surface.axes();
    let nu = u.pole_count();
    let lines = match direction {
        Direction::U => v.pole_count(),
        Direction::V => nu,
    };
    let count = elevated.pole_count();
    let (new_u, new_v) = match direction {
        Direction::U => (elevated, v.clone()),
        Direction::V => (u.clone(), elevated),
    };
    let mut poles = vec![[0.0; 3]; new_u.pole_count() * new_v.pole_count()];
    let mut weights = vec![0.0; poles.len()];
    for j in 0..lines {
        let points: Vec<HPoint> = (0..a.pole_count())
            .map(|i| {
                let index = match direction {
                    Direction::U => j * nu + i,
                    Direction::V => i * nu + j,
                };
                let w = surface.weights()[index];
                let p = surface.poles()[index];
                [w * p[0], w * p[1], w * p[2], w]
            })
            .collect();
        let result = elevate_line(a, &points)?;
        if result.len() != count {
            return Err(Error::ConstraintViolation);
        }
        for (i, h) in result.into_iter().enumerate() {
            if !h.iter().all(|x| x.is_finite()) || h[3] <= 0.0 {
                return Err(Error::Singular);
            }
            let index = match direction {
                Direction::U => j * count + i,
                Direction::V => i * nu + j,
            };
            poles[index] = [h[0] / h[3], h[1] / h[3], h[2] / h[3]];
            weights[index] = h[3];
        }
    }
    Surface::new(new_u, new_v, poles, weights)
}

/// Reconcile mixed along-edge degrees and knot bases before assigning pole locks.
/// Propagate degrees first, then knot multiplicities. All transformations retain
/// the represented shape, subject to the elevation algorithm's numerical checks.
/// Existing equal-degree alignment remains unchanged.
pub fn align_mixed_network(
    original: &[Surface],
    seams: &[crate::network::Seam],
) -> Result<Vec<Surface>, NetworkError> {
    use std::collections::BTreeSet;
    const MAX_POLES: usize = 256;
    if original.is_empty() || original.len() > 16 || seams.len() > 2 * original.len() {
        return Err(NetworkError::InvalidInput);
    }
    let mut used = BTreeSet::new();
    for seam in seams {
        if seam.a.patch >= original.len()
            || seam.b.patch >= original.len()
            || seam.a.patch == seam.b.patch
            || seam.order > 3
            || !seam.widths.iter().all(|w| (1e-3..=1e3).contains(w))
            || !used.insert(seam.a)
            || !used.insert(seam.b)
        {
            return Err(NetworkError::InvalidInput);
        }
    }
    let count = |surfaces: &[Surface]| -> usize { surfaces.iter().map(|s| s.poles().len()).sum() };
    let mut result = original.to_vec();
    let mut total = count(&result);
    if total > MAX_POLES {
        return Err(NetworkError::InvalidInput);
    }
    for _ in 0..=MAX_POLES {
        let previous = total;
        for seam in seams {
            let a = seam.a.patch;
            let b = seam.b.patch;
            let da = along(seam.a.edge);
            let db = along(seam.b.edge);
            let target = axis(&result[a], da)
                .degree()
                .max(axis(&result[b], db).degree());
            for (index, direction) in [(a, da), (b, db)] {
                while axis(&result[index], direction).degree() < target {
                    let next = elevate_degree(&result[index], direction)
                        .map_err(NetworkError::Geometry)?;
                    total = total - result[index].poles().len() + next.poles().len();
                    if total > MAX_POLES {
                        return Err(NetworkError::InvalidInput);
                    }
                    result[index] = next;
                }
            }
        }
        if total == previous {
            return align_network(&result, seams);
        }
    }
    Err(NetworkError::Validation)
}
