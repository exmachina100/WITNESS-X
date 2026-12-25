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
