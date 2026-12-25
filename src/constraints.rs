//! X0.4a: bounded equality-constrained minimum-displacement solver.
//! Sparse input rows, dense orthonormal row-space factorization for small networks.
use crate::Point;

const MAX_POINTS: usize = 256;
const MAX_ROWS: usize = 1024;
const RESIDUAL: f64 = 1e-8;
const DEPENDENT: f64 = 1e-13;
const AMBIGUOUS: f64 = 1e-9;

#[derive(Clone, Debug, PartialEq)]
pub struct Constraint {
    /// (Control-point index, dimensionless coefficient); repeats are summed.
    pub terms: Vec<(usize, f64)>,
    pub target: Point,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolveError {
    InvalidInput,
    Infeasible,
    IllConditioned,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Solution {
    pub points: Vec<Point>,
    pub rank: usize,
    /// Largest Euclidean residual of a unit-normalized constraint row.
    pub max_residual: f64,
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn norm(values: &[f64]) -> f64 {
    values.iter().fold(0.0_f64, |a, b| a.hypot(*b))
}

fn residual(row: &[f64], target: Point, points: &[Point]) -> Point {
    let mut result = target;
    for (coefficient, point) in row.iter().zip(points) {
        for (value, coordinate) in result.iter_mut().zip(point) {
            *value -= coefficient * coordinate;
        }
    }
    result
}

fn normalize(c: &Constraint, count: usize) -> Result<(Vec<f64>, Point), SolveError> {
    if c.terms.is_empty()
        || c.terms.len() > 4 * MAX_POINTS
        || !c.target.iter().all(|x| x.is_finite())
    {
        return Err(SolveError::InvalidInput);
    }
    let mut row = vec![0.0; count];
    for &(i, coefficient) in &c.terms {
        if i >= count || !coefficient.is_finite() {
            return Err(SolveError::InvalidInput);
        }
        row[i] += coefficient;
    }
    let scale = norm(&row);
    if !scale.is_finite() || scale == 0.0 {
        return Err(SolveError::InvalidInput);
    }
    for value in &mut row {
        *value /= scale;
    }
    let target = c.target.map(|x| x / scale);
    if !target.iter().all(|x| x.is_finite()) {
        return Err(SolveError::InvalidInput);
    }
    Ok((row, target))
}

/// Minimize sum of squared Euclidean pole displacement subject to A*P=B.
/// Independent constraints add orthogonal directions to the row space. Each step
/// satisfies the new constraint while leaving previous rows unchanged, in exact
/// arithmetic. Redundant constraints are checked; ambiguous rank is rejected.
/// Never changes the reference. This is not a sparse large-scale or nonlinear solver.
pub fn solve(reference: &[Point], rows: &[Constraint]) -> Result<Solution, SolveError> {
    let count = reference.len();
    if count == 0
        || count > MAX_POINTS
        || rows.len() > MAX_ROWS
        || !reference.iter().flatten().all(|x| x.is_finite())
    {
        return Err(SolveError::InvalidInput);
    }
    let normalized: Vec<_> = rows
        .iter()
        .map(|c| normalize(c, count))
        .collect::<Result<_, _>>()?;
    let mut points = reference.to_vec();
    let mut basis: Vec<Vec<f64>> = Vec::new();
    for (row, target) in &normalized {
        let mut q = row.clone();
        // Twice modified Gram-Schmidt reduces loss of orthogonality.
        for _ in 0..2 {
            for b in &basis {
                let projection = dot(&q, b);
                for (value, direction) in q.iter_mut().zip(b) {
                    *value -= projection * direction;
                }
            }
        }
        let length = norm(&q);
        let error = residual(row, *target, &points);
        if !length.is_finite() || !error.iter().all(|x| x.is_finite()) {
            return Err(SolveError::IllConditioned);
        }
        if length <= DEPENDENT {
            if norm(&error) > RESIDUAL {
                return Err(SolveError::Infeasible);
            }
            continue;
        }
        if length < AMBIGUOUS || basis.len() == count {
            return Err(SolveError::IllConditioned);
        }
        for x in &mut q {
            *x /= length;
        }
        let pivot = dot(row, &q);
        if !pivot.is_finite() || pivot < AMBIGUOUS {
            return Err(SolveError::IllConditioned);
        }
        let step = error.map(|x| x / pivot);
        for (point, direction) in points.iter_mut().zip(&q) {
            for (coordinate, displacement) in point.iter_mut().zip(step) {
                *coordinate += direction * displacement;
            }
        }
        if !points.iter().flatten().all(|x| x.is_finite()) {
            return Err(SolveError::IllConditioned);
        }
        basis.push(q);
    }
    let mut max_residual = 0.0_f64;
    for (row, target) in &normalized {
        let value = norm(&residual(row, *target, &points));
        if !value.is_finite() || value > RESIDUAL {
            return Err(SolveError::IllConditioned);
        }
        max_residual = max_residual.max(value);
    }
    Ok(Solution {
        points,
        rank: basis.len(),
        max_residual,
    })
}

/// Quadratic soft objective: weight times squared residual of a unit-normalized row.
#[derive(Clone, Debug, PartialEq)]
pub struct Objective {
    pub row: Constraint,
    pub weight: f64,
}

/// Minimize sum of stiffness-weighted pole displacement squared plus the weighted
/// normalized soft-row residuals, subject to unchanged hard equalities.
/// A positive slack variable penalty makes each soft row an exact equality in
/// augmented coordinates. The original hard residuals are checked again.
/// The 256-variable limit includes one auxiliary point per objective.
pub fn solve_quality(
    reference: &[Point],
    hard: &[Constraint],
    stiffness: &[f64],
    soft: &[Objective],
) -> Result<Solution, SolveError> {
    let count = reference.len();
    let valid_weight = |w: &f64| (1e-6..=1e6).contains(w);
    if count == 0
        || count > MAX_POINTS
        || soft.len() > MAX_POINTS - count
        || hard.len() > MAX_ROWS
        || soft.len() > MAX_ROWS - hard.len()
        || stiffness.len() != count
        || !stiffness.iter().all(valid_weight)
        || !soft.iter().all(|o| valid_weight(&o.weight))
        || !reference.iter().flatten().all(|x| x.is_finite())
    {
        return Err(SolveError::InvalidInput);
    }
    let scales: Vec<f64> = stiffness.iter().map(|x| x.sqrt()).collect();
    let transform = |row: &[f64], target: Point| Constraint {
        terms: row
            .iter()
            .zip(&scales)
            .enumerate()
            .filter(|(_, (a, _))| **a != 0.0)
            .map(|(i, (a, s))| (i, a / s))
            .collect(),
        target: residual(row, target, reference),
    };
    let original_hard: Vec<_> = hard
        .iter()
        .map(|r| normalize(r, count))
        .collect::<Result<_, _>>()?;
    let mut augmented: Vec<_> = original_hard
        .iter()
        .map(|(row, target)| transform(row, *target))
        .collect();
    for (i, objective) in soft.iter().enumerate() {
        let (row, target) = normalize(&objective.row, count)?;
        let mut transformed = transform(&row, target);
        transformed
            .terms
            .push((count + i, -1.0 / objective.weight.sqrt()));
        augmented.push(transformed);
    }
    let zero = vec![[0.0; 3]; count + soft.len()];
    let solved = solve(&zero, &augmented)?;
    let points: Vec<Point> = reference
        .iter()
        .zip(&scales)
        .zip(&solved.points)
        .map(|((p, s), d)| std::array::from_fn(|i| p[i] + d[i] / s))
        .collect();
    if !points.iter().flatten().all(|x| x.is_finite()) {
        return Err(SolveError::IllConditioned);
    }
    let mut max_residual = 0.0_f64;
    for (row, target) in &original_hard {
        let value = norm(&residual(row, *target, &points));
        if !value.is_finite() || value > RESIDUAL {
            return Err(SolveError::IllConditioned);
        }
        max_residual = max_residual.max(value);
    }
    Ok(Solution {
        points,
        rank: solved
            .rank
            .checked_sub(soft.len())
            .ok_or(SolveError::IllConditioned)?,
        max_residual,
    })
}
