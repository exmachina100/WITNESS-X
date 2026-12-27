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

/// Exact rational surface subdivision along a native interior knot.
/// Refine to full interior multiplicity and partition the control net.
/// At the shared edge each child evaluates its own one-sided derivatives.
pub fn split_surface(
    surface: &Surface,
    direction: Direction,
    t: f64,
) -> Result<(Surface, Surface), Error> {
    let a = axis(surface, direction);
    let [lo, hi] = a.domain();
    if !t.is_finite() || t <= lo || t >= hi {
        return Err(Error::InvalidInput);
    }
    let p = a.degree();
    let m = a.knots().iter().filter(|&&k| k == t).count();
    let mut refined = surface.clone();
    for _ in m..p {
        refined = insert_knot(&refined, direction, t)?;
    }
    let a = axis(&refined, direction);
    let first = a.knots().partition_point(|&x| x < t);
    let last = a.knots().partition_point(|&x| x <= t);
    let mut lk = a.knots()[..last].to_vec();
    lk.push(t);
    let mut rk = vec![t];
    rk.extend_from_slice(&a.knots()[first..]);
    let left = Axis::new(p, lk)?;
    let right = Axis::new(p, rk)?;
    let offset = left.pole_count() - 1;
    if offset + right.pole_count() != a.pole_count() {
        return Err(Error::ConstraintViolation);
    }
    let (u, v) = refined.axes();
    let make = |part: Axis, start: usize| -> Result<Surface, Error> {
        let (nu, nv) = match direction {
            Direction::U => (part, v.clone()),
            Direction::V => (u.clone(), part),
        };
        let mut poles = Vec::with_capacity(nu.pole_count() * nv.pole_count());
        let mut weights = Vec::with_capacity(poles.capacity());
        for j in 0..nv.pole_count() {
            for i in 0..nu.pole_count() {
                let k = match direction {
                    Direction::U => j * u.pole_count() + i + start,
                    Direction::V => (j + start) * u.pole_count() + i,
                };
                poles.push(refined.poles()[k]);
                weights.push(refined.weights()[k]);
            }
        }
        Surface::new(nu, nv, poles, weights)
    };
    Ok((make(left, 0)?, make(right, offset)?))
}

/// Restrict the original rational support to a native UV rectangle by
/// exact knot insertion and subdivision, not by sampled surface fitting.
pub fn restrict_surface(surface: &Surface, bounds: [[f64; 2]; 2]) -> Result<Surface, Error> {
    let (u, v) = surface.axes();
    for (axis, [lo, hi]) in [u, v].into_iter().zip(bounds) {
        let [a, b] = axis.domain();
        if !(a <= lo && lo < hi && hi <= b) {
            return Err(Error::InvalidInput);
        }
    }
    let mut result = surface.clone();
    for (direction, [lo, hi]) in [Direction::U, Direction::V].into_iter().zip(bounds) {
        let [a, b] = axis(&result, direction).domain();
        if lo > a {
            result = split_surface(&result, direction, lo)?.1;
        }
        if hi < b {
            result = split_surface(&result, direction, hi)?.0;
        }
    }
    Ok(result)
}

/// Extract native-domain rational Bezier knot rectangles in V-major
/// then U-major order. Bound output before any allocation of cells.
pub fn bezier_cells(surface: &Surface) -> Result<Vec<Surface>, Error> {
    let (u, v) = surface.axes();
    let spans = |a: &Axis| -> Vec<[f64; 2]> {
        a.knots()
            .windows(2)
            .filter(|w| w[0] < w[1])
            .map(|w| [w[0], w[1]])
            .collect()
    };
    let us = spans(u);
    let vs = spans(v);
    let n = us.len() * vs.len();
    if n > 128 || n * (u.degree() + 1) * (v.degree() + 1) > 65536 {
        return Err(Error::InvalidInput);
    }
    let mut cells = Vec::with_capacity(n);
    for vr in vs {
        for &ur in &us {
            let cell = restrict_surface(surface, [ur, vr])?;
            if cell.axes().0.pole_count() != u.degree() + 1
                || cell.axes().1.pole_count() != v.degree() + 1
            {
                return Err(Error::ConstraintViolation);
            }
            cells.push(cell);
        }
    }
    Ok(cells)
}

/// Explicit signed affine permutation of two native parameter rectangles.
/// Reverse flags are in target-axis order. Scale is bounded for conditioning.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct UvAffineMap {
    source: [[f64; 2]; 2],
    target: [[f64; 2]; 2],
    swap: bool,
    reverse: [bool; 2],
    scales: [f64; 2],
}

impl UvAffineMap {
    pub fn new(
        source: [[f64; 2]; 2],
        target: [[f64; 2]; 2],
        swap: bool,
        reverse: [bool; 2],
    ) -> Result<Self, Error> {
        if !source
            .iter()
            .chain(&target)
            .all(|r| r.iter().all(|x| x.is_finite()) && r[0] < r[1] && (r[1] - r[0]).is_finite())
        {
            return Err(Error::InvalidInput);
        }
        let scales = std::array::from_fn(|k| {
            let j = if swap { 1 - k } else { k };
            let scale = (target[k][1] - target[k][0]) / (source[j][1] - source[j][0]);
            if reverse[k] {
                -scale
            } else {
                scale
            }
        });
        if !scales.iter().all(|s| (1e-3..=1e3).contains(&s.abs())) {
            return Err(Error::InvalidInput);
        }
        Ok(Self {
            source,
            target,
            swap,
            reverse,
            scales,
        })
    }

    pub fn source(&self) -> [[f64; 2]; 2] {
        self.source
    }
    pub fn target(&self) -> [[f64; 2]; 2] {
        self.target
    }
    pub fn reverses_orientation(&self) -> bool {
        self.swap ^ self.reverse[0] ^ self.reverse[1]
    }

    fn source_axis(&self, k: usize) -> usize {
        if self.swap {
            1 - k
        } else {
            k
        }
    }

    fn coordinate(&self, k: usize, t: f64) -> Result<f64, Error> {
        let [a, b] = self.source[self.source_axis(k)];
        let [c, d] = self.target[k];
        if !(a..=b).contains(&t) {
            return Err(Error::InvalidInput);
        }
        let value = if t == a {
            if self.reverse[k] {
                d
            } else {
                c
            }
        } else if t == b {
            if self.reverse[k] {
                c
            } else {
                d
            }
        } else if [a, b] == [c, d] && !self.reverse[k] {
            t
        } else {
            let q = (t - a) / (b - a);
            if self.reverse[k] {
                d - (d - c) * q
            } else {
                c + (d - c) * q
            }
        };
        if !value.is_finite() || !(c..=d).contains(&value) {
            return Err(Error::Singular);
        }
        Ok(value)
    }

    pub fn map_point(&self, uv: [f64; 2]) -> Result<[f64; 2], Error> {
        Ok([
            self.coordinate(0, uv[self.source_axis(0)])?,
            self.coordinate(1, uv[self.source_axis(1)])?,
        ])
    }

    pub fn inverse(&self) -> Result<Self, Error> {
        let reverse = if self.swap {
            [self.reverse[1], self.reverse[0]]
        } else {
            self.reverse
        };
        Self::new(self.target, self.source, self.swap, reverse)
    }

    /// Convert target-native derivatives to source-native derivatives
    /// of the composed map, with no requirements on unused entries.
    pub fn pullback_jet(&self, target: &crate::Jet, order: usize) -> Result<crate::Jet, Error> {
        if order > 3 {
            return Err(Error::InvalidInput);
        }
        let mut out = [[[0.0; 3]; 4]; 4];
        for (a, row) in out.iter_mut().enumerate().take(order + 1) {
            for (b, value) in row.iter_mut().enumerate().take(order + 1 - a) {
                let (i, j) = if self.swap { (b, a) } else { (a, b) };
                let factor = self.scales[0].powi(i as i32) * self.scales[1].powi(j as i32);
                *value = target[i][j].map(|x| x * factor);
                if !value.iter().all(|x| x.is_finite()) {
                    return Err(Error::Singular);
                }
            }
        }
        Ok(out)
    }
}

/// Reparameterize a rational tensor-product support without refitting.
/// Interior knot multiplicities and control lattice weights are preserved.
/// Reject collapsed distinct knots. Reversal reverses the one-sided limit
/// at interior derivative discontinuities.
pub fn reparameterize(surface: &Surface, map: &UvAffineMap) -> Result<Surface, Error> {
    let aa = [surface.axes().0, surface.axes().1];
    if [aa[0].domain(), aa[1].domain()] != map.source {
        return Err(Error::InvalidInput);
    }
    let mapped = |k: usize| -> Result<Axis, Error> {
        let a = aa[map.source_axis(k)];
        let mut knots = a
            .knots()
            .iter()
            .map(|&t| map.coordinate(k, t))
            .collect::<Result<Vec<_>, _>>()?;
        for (x, y) in a.knots().windows(2).zip(knots.windows(2)) {
            if x[0] != x[1] && y[0] == y[1] {
                return Err(Error::ConstraintViolation);
            }
        }
        if map.reverse[k] {
            knots.reverse();
        }
        Axis::new(a.degree(), knots)
    };
    let u = mapped(0)?;
    let v = mapped(1)?;
    let mut poles = Vec::with_capacity(surface.poles().len());
    let mut weights = Vec::with_capacity(poles.capacity());
    for j in 0..v.pole_count() {
        for i in 0..u.pole_count() {
            let mut native = [0; 2];
            for (k, t) in [i, j].into_iter().enumerate() {
                let s = map.source_axis(k);
                native[s] = if map.reverse[k] {
                    aa[s].pole_count() - 1 - t
                } else {
                    t
                };
            }
            let index = native[1] * aa[0].pole_count() + native[0];
            poles.push(surface.poles()[index]);
            weights.push(surface.weights()[index]);
        }
    }
    Surface::new(u, v, poles, weights)
}

/// Positive-weight NURBS support lies in its control hull. Bounds in mm.
pub fn control_hull_bounds(surface: &Surface) -> [[f64; 2]; 3] {
    std::array::from_fn(|k| {
        surface
            .poles()
            .iter()
            .fold([f64::INFINITY, f64::NEG_INFINITY], |r, p| {
                [r[0].min(p[k]), r[1].max(p[k])]
            })
    })
}

/// World projection bounds in mm along a normalized supplied direction.
pub fn projected_hull_range(surface: &Surface, direction: Point) -> Result<[f64; 2], Error> {
    let n = crate::norm(direction);
    if !n.is_finite() || n <= 0.0 {
        return Err(Error::InvalidInput);
    }
    let unit = direction.map(|x| x / n);
    let mut range = [f64::INFINITY, f64::NEG_INFINITY];
    for p in surface.poles() {
        let x: f64 = p.iter().zip(unit).map(|(a, b)| a * b).sum();
        if !x.is_finite() {
            return Err(Error::Singular);
        }
        range = [range[0].min(x), range[1].max(x)];
    }
    Ok(range)
}

/// Sufficient pointwise world-position deviation bound for two supports
/// sharing exactly the same basis. The positive rational denominators
/// are bounded by their minimum weights. Use a common local origin to
/// avoid scaling the bound with absolute world coordinates.
/// Floating-point coefficient arithmetic, not a rigorous interval enclosure.
pub fn surface_deviation_bound(a: &Surface, b: &Surface) -> Result<f64, Error> {
    if a.axes() != b.axes() {
        return Err(Error::InvalidInput);
    }
    let origin = a.poles()[0];
    let mut pole_gap = 0.0_f64;
    let mut h_gap = 0.0_f64;
    let mut w_gap = 0.0_f64;
    let mut radius_a = 0.0_f64;
    let mut radius_b = 0.0_f64;
    let mut min_a = 1.0_f64;
    let mut min_b = 1.0_f64;
    for ((p, q), (&wa, &wb)) in a
        .poles()
        .iter()
        .zip(b.poles())
        .zip(a.weights().iter().zip(b.weights()))
    {
        let x: Point = std::array::from_fn(|k| p[k] - origin[k]);
        let y: Point = std::array::from_fn(|k| q[k] - origin[k]);
        let h: Point = std::array::from_fn(|k| wa * x[k] - wb * y[k]);
        let gap = crate::distance(*p, *q);
        let hx = crate::norm(h);
        let rx = crate::norm(x);
        let ry = crate::norm(y);
        if ![gap, hx, rx, ry].iter().all(|v| v.is_finite()) {
            return Err(Error::Singular);
        }
        pole_gap = pole_gap.max(gap);
        h_gap = h_gap.max(hx);
        w_gap = w_gap.max((wa - wb).abs());
        radius_a = radius_a.max(rx);
        radius_b = radius_b.max(ry);
        min_a = min_a.min(wa);
        min_b = min_b.min(wb);
    }
    let bound = if a.weights() == b.weights() {
        pole_gap
    } else {
        ((h_gap + w_gap * radius_b) / min_a).min((h_gap + w_gap * radius_a) / min_b)
    };
    if !bound.is_finite() {
        return Err(Error::Singular);
    }
    Ok(bound)
}

const REMOVAL_WORLD_BOUND: f64 = 1e-8;

/// Remove one occurrence of a reconstructible interior knot. Invert
/// homogeneous insertion row-by-row in local coordinates; reconstruct
/// the *returned* normalized candidate and require a fixed world bound.
/// No approximate least-squares fitting or scale-dependent tolerance.
pub fn remove_knot(surface: &Surface, direction: Direction, t: f64) -> Result<Surface, Error> {
    let a = axis(surface, direction);
    let [lo, hi] = a.domain();
    if !t.is_finite()
        || t <= lo
        || t >= hi
        || !a.knots().contains(&t)
        || a.pole_count() <= a.degree() + 1
    {
        return Err(Error::InvalidInput);
    }
    let mut knots = a.knots().to_vec();
    let position = knots
        .iter()
        .position(|&x| x == t)
        .ok_or(Error::InvalidInput)?;
    knots.remove(position);
    let reduced = Axis::new(a.degree(), knots)?;
    let (u, v) = surface.axes();
    let nu = u.pole_count();
    let lines = match direction {
        Direction::U => v.pole_count(),
        Direction::V => nu,
    };
    let count = reduced.pole_count();
    let (new_u, new_v) = match direction {
        Direction::U => (reduced, v.clone()),
        Direction::V => (u.clone(), reduced),
    };
    let mut poles = vec![[0.0; 3]; new_u.pole_count() * new_v.pole_count()];
    let mut weights = vec![0.0; poles.len()];
    let origin = surface.poles()[0];
    for j in 0..lines {
        let points: Vec<HPoint> = (0..a.pole_count())
            .map(|i| {
                let k = match direction {
                    Direction::U => j * nu + i,
                    Direction::V => i * nu + j,
                };
                let p = surface.poles()[k];
                let w = surface.weights()[k];
                [
                    (p[0] - origin[0]) * w,
                    (p[1] - origin[1]) * w,
                    (p[2] - origin[2]) * w,
                    w,
                ]
            })
            .collect();
        if !points.iter().flatten().all(|x| x.is_finite()) {
            return Err(Error::Singular);
        }
        let (_, out) = remove_h(a.knots(), a.degree(), &points, t)?;
        if out.len() != count {
            return Err(Error::ConstraintViolation);
        }
        for (i, h) in out.into_iter().enumerate() {
            if !h.iter().all(|x| x.is_finite()) || h[3] <= 0.0 {
                return Err(Error::Singular);
            }
            let k = match direction {
                Direction::U => j * count + i,
                Direction::V => i * nu + j,
            };
            poles[k] = std::array::from_fn(|d| origin[d] + h[d] / h[3]);
            weights[k] = h[3];
        }
    }
    let candidate = Surface::new(new_u, new_v, poles, weights)?;
    let restored = insert_knot(&candidate, direction, t)?;
    if surface_deviation_bound(surface, &restored)? > REMOVAL_WORLD_BOUND {
        return Err(Error::ConstraintViolation);
    }
    Ok(candidate)
}

/// Atomic sequence of at most 32 removals. Reinsert in reverse order
/// and check the complete cumulative world-position bound, not just
/// per-operation residuals.
pub fn remove_knots(surface: &Surface, steps: &[(Direction, f64)]) -> Result<Surface, Error> {
    if steps.len() > 32 {
        return Err(Error::InvalidInput);
    }
    let mut candidate = surface.clone();
    for &(direction, t) in steps {
        candidate = remove_knot(&candidate, direction, t)?;
    }
    let mut restored = candidate.clone();
    for &(direction, t) in steps.iter().rev() {
        restored = insert_knot(&restored, direction, t)?;
    }
    if surface_deviation_bound(surface, &restored)? > REMOVAL_WORLD_BOUND {
        return Err(Error::ConstraintViolation);
    }
    Ok(candidate)
}
