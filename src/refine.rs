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
    let count = |surfaces: &[Surface]| -> usize {
        surfaces.iter().map(|s| s.poles().len()).sum()
    };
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
            total = total - result[seam.a.patch].poles().len()
                - result[seam.b.patch].poles().len()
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
