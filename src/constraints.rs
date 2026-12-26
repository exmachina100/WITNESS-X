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

fn normalize_terms(terms: &[(usize, f64)], count: usize) -> Result<(Vec<f64>, f64), SolveError> {
    if terms.is_empty() || terms.len() > 4 * MAX_POINTS {
        return Err(SolveError::InvalidInput);
    }
    let mut row = vec![0.0; count];
    for &(i, coefficient) in terms {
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
    Ok((row, scale))
}

fn normalize(c: &Constraint, count: usize) -> Result<(Vec<f64>, Point), SolveError> {
    let (row, scale) = normalize_terms(&c.terms, count)?;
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

const COMPONENT_POINTS: usize = 8192;
const COMPONENT_ROWS: usize = 16384;
const COMPONENT_TERMS: usize = 262144;

fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

/// Partition sparse constraint rows by their actual nonzero column connectivity.
/// Independent components have independent minimum-displacement objectives.
/// Preserve the verified dense solver's rank and residual checks inside each block.
/// Unconstrained points are copied exactly. Large connected blocks remain unsupported.
pub fn solve_components(reference: &[Point], rows: &[Constraint]) -> Result<Solution, SolveError> {
    component_projection(reference, rows, false)
}

/// Project independent blocks, retaining the dense path for small blocks
/// and using rank-aware sparse projection beyond its size limits.
pub fn solve_hybrid_components(
    reference: &[Point],
    rows: &[Constraint],
) -> Result<Solution, SolveError> {
    component_projection(reference, rows, true)
}
fn component_projection(
    reference: &[Point],
    rows: &[Constraint],
    hybrid: bool,
) -> Result<Solution, SolveError> {
    use std::collections::BTreeMap;

    let count = reference.len();
    if count == 0
        || count > COMPONENT_POINTS
        || rows.len() > COMPONENT_ROWS
        || !reference.iter().flatten().all(|x| x.is_finite())
    {
        return Err(SolveError::InvalidInput);
    }
    let mut parent: Vec<usize> = (0..count).collect();
    let mut size = vec![1; count];
    let mut canonical = Vec::with_capacity(rows.len());
    let mut term_count = 0_usize;
    for row in rows {
        term_count = term_count
            .checked_add(row.terms.len())
            .ok_or(SolveError::InvalidInput)?;
        if term_count > COMPONENT_TERMS
            || row.terms.is_empty()
            || row.terms.len() > 4 * MAX_POINTS
            || !row.target.iter().all(|v| v.is_finite())
        {
            return Err(SolveError::InvalidInput);
        }
        let mut terms = BTreeMap::<usize, f64>::new();
        for &(i, coefficient) in &row.terms {
            if i >= count || !coefficient.is_finite() {
                return Err(SolveError::InvalidInput);
            }
            let value = terms.entry(i).or_default();
            *value += coefficient;
            if !value.is_finite() {
                return Err(SolveError::InvalidInput);
            }
        }
        let terms: Vec<_> = terms.into_iter().filter(|(_, c)| *c != 0.0).collect();
        let first = terms.first().ok_or(SolveError::InvalidInput)?.0;
        for &(i, _) in &terms {
            let mut a = root(&mut parent, first);
            let mut b = root(&mut parent, i);
            if a != b {
                if size[a] < size[b] {
                    std::mem::swap(&mut a, &mut b);
                }
                parent[b] = a;
                size[a] += size[b];
                if !hybrid && size[a] > MAX_POINTS {
                    return Err(SolveError::InvalidInput);
                }
            }
        }
        canonical.push(Constraint {
            terms,
            target: row.target,
        });
    }

    let mut blocks = BTreeMap::<usize, Vec<usize>>::new();
    for (i, row) in canonical.iter().enumerate() {
        blocks
            .entry(root(&mut parent, row.terms[0].0))
            .or_default()
            .push(i);
    }
    let mut members = BTreeMap::<usize, Vec<usize>>::new();
    for i in 0..count {
        let r = root(&mut parent, i);
        if blocks.contains_key(&r) {
            members.entry(r).or_default().push(i);
        }
    }
    let mut points = reference.to_vec();
    let mut rank = 0;
    let mut max_residual = 0.0_f64;
    for (r, row_indices) in blocks {
        let indices = &members[&r];
        let local_reference: Vec<_> = indices.iter().map(|&i| reference[i]).collect();
        let local_rows: Vec<_> = row_indices
            .iter()
            .map(|&i| {
                let row = &canonical[i];
                Constraint {
                    terms: row
                        .terms
                        .iter()
                        .map(|&(i, c)| {
                            (
                                indices
                                    .binary_search(&i)
                                    .expect("component membership invariant"),
                                c,
                            )
                        })
                        .collect(),
                    target: row.target,
                }
            })
            .collect();
        let solved = if hybrid && (indices.len() > MAX_POINTS || local_rows.len() > MAX_ROWS) {
            let (terms, targets): (Vec<_>, Vec<_>) =
                local_rows.into_iter().map(|r| (r.terms, r.target)).unzip();
            SparseFactorization::new_rank_aware(indices.len(), &terms)?
                .project(&local_reference, &targets)?
        } else {
            solve(&local_reference, &local_rows)?
        };
        rank += solved.rank;
        max_residual = max_residual.max(solved.max_residual);
        for (&i, point) in indices.iter().zip(solved.points) {
            points[i] = point;
        }
    }
    Ok(Solution {
        points,
        rank,
        max_residual,
    })
}

#[derive(Clone, Debug)]
struct FactoredRow {
    coefficients: Vec<f64>,
    scale: f64,
    direction: Option<usize>,
    pivot: f64,
}

/// Reusable dense row-space factors for fixed hard-row coefficients.
/// References and right-hand sides may change without recomputing the basis.
/// Bounds and numerical rejection match the original dense solver.
#[derive(Clone, Debug)]
pub struct Factorization {
    count: usize,
    rows: Vec<FactoredRow>,
    basis: Vec<Vec<f64>>,
}

impl Factorization {
    pub fn new(count: usize, terms: &[Vec<(usize, f64)>]) -> Result<Self, SolveError> {
        if count == 0 || count > MAX_POINTS || terms.len() > MAX_ROWS {
            return Err(SolveError::InvalidInput);
        }
        let mut result = Self {
            count,
            rows: Vec::new(),
            basis: Vec::new(),
        };
        for terms in terms {
            let (coefficients, scale) = normalize_terms(terms, count)?;
            let mut q = coefficients.clone();
            for _ in 0..2 {
                for b in &result.basis {
                    let projection = dot(&q, b);
                    for (value, direction) in q.iter_mut().zip(b) {
                        *value -= projection * direction;
                    }
                }
            }
            let length = norm(&q);
            if !length.is_finite() {
                return Err(SolveError::IllConditioned);
            }
            let mut direction = None;
            let mut pivot = 0.0;
            if length > DEPENDENT {
                if length < AMBIGUOUS || result.basis.len() == count {
                    return Err(SolveError::IllConditioned);
                }
                for x in &mut q {
                    *x /= length;
                }
                pivot = dot(&coefficients, &q);
                if !pivot.is_finite() || pivot < AMBIGUOUS {
                    return Err(SolveError::IllConditioned);
                }
                direction = Some(result.basis.len());
                result.basis.push(q);
            }
            result.rows.push(FactoredRow {
                coefficients,
                scale,
                direction,
                pivot,
            });
        }
        Ok(result)
    }

    pub fn rank(&self) -> usize {
        self.basis.len()
    }

    pub fn project(&self, reference: &[Point], targets: &[Point]) -> Result<Solution, SolveError> {
        if reference.len() != self.count
            || targets.len() != self.rows.len()
            || !reference.iter().flatten().all(|x| x.is_finite())
            || !targets.iter().flatten().all(|x| x.is_finite())
        {
            return Err(SolveError::InvalidInput);
        }
        let normalized: Vec<Point> = self
            .rows
            .iter()
            .zip(targets)
            .map(|(r, target)| target.map(|x| x / r.scale))
            .collect();
        if !normalized.iter().flatten().all(|x| x.is_finite()) {
            return Err(SolveError::InvalidInput);
        }
        let mut points = reference.to_vec();
        for (row, target) in self.rows.iter().zip(&normalized) {
            let error = residual(&row.coefficients, *target, &points);
            if !error.iter().all(|x| x.is_finite()) {
                return Err(SolveError::IllConditioned);
            }
            if let Some(i) = row.direction {
                let step = error.map(|x| x / row.pivot);
                for (point, direction) in points.iter_mut().zip(&self.basis[i]) {
                    for (coordinate, displacement) in point.iter_mut().zip(step) {
                        *coordinate += direction * displacement;
                    }
                }
                if !points.iter().flatten().all(|x| x.is_finite()) {
                    return Err(SolveError::IllConditioned);
                }
            } else if norm(&error) > RESIDUAL {
                return Err(SolveError::Infeasible);
            }
        }
        let mut max_residual = 0.0_f64;
        for (row, target) in self.rows.iter().zip(normalized) {
            let value = norm(&residual(&row.coefficients, target, &points));
            if !value.is_finite() || value > RESIDUAL {
                return Err(SolveError::IllConditioned);
            }
            max_residual = max_residual.max(value);
        }
        Ok(Solution {
            points,
            rank: self.rank(),
            max_residual,
        })
    }
}

const SPARSE_WORK: usize = 2_000_000;
const SPARSE_PIVOT: f64 = 1e-12;

#[derive(Clone, Debug)]
struct SparseRow {
    terms: Vec<(usize, f64)>,
    scale: f64,
}

/// Sparse LDL-transpose factors of normalized hard rows.
/// The strict constructor requires independent rows; the rank-aware constructor
/// verifies dependent rows in the original coefficient space.
/// Natural row ordering; bounded fill and assembly work. No dense matrix allocated.
#[derive(Clone, Debug)]
pub struct SparseFactorization {
    count: usize,
    rows: Vec<SparseRow>,
    diagonal: Vec<f64>,
    upper: Vec<Vec<(usize, f64)>>,
}

impl SparseFactorization {
    pub fn new(count: usize, terms: &[Vec<(usize, f64)>]) -> Result<Self, SolveError> {
        Self::build(count, terms, false)
    }

    /// Allow only dependencies verified against the original normalized rows.
    /// Near dependence without a coefficient-space certificate is rejected.
    pub fn new_rank_aware(count: usize, terms: &[Vec<(usize, f64)>]) -> Result<Self, SolveError> {
        Self::build(count, terms, true)
    }

    fn build(
        count: usize,
        terms: &[Vec<(usize, f64)>],
        allow_redundancy: bool,
    ) -> Result<Self, SolveError> {
        use std::collections::BTreeMap;
        if count == 0 || count > COMPONENT_POINTS || terms.len() > COMPONENT_ROWS {
            return Err(SolveError::InvalidInput);
        }
        let mut rows = Vec::with_capacity(terms.len());
        let mut columns = vec![Vec::<(usize, f64)>::new(); count];
        let mut input_terms = 0_usize;
        for (r, row) in terms.iter().enumerate() {
            input_terms = input_terms
                .checked_add(row.len())
                .ok_or(SolveError::InvalidInput)?;
            if row.is_empty() || row.len() > 4 * MAX_POINTS || input_terms > COMPONENT_TERMS {
                return Err(SolveError::InvalidInput);
            }
            let mut canonical = BTreeMap::<usize, f64>::new();
            for &(i, c) in row {
                if i >= count || !c.is_finite() {
                    return Err(SolveError::InvalidInput);
                }
                let entry = canonical.entry(i).or_default();
                *entry += c;
                if !entry.is_finite() {
                    return Err(SolveError::InvalidInput);
                }
            }
            let scale = canonical.values().fold(0.0_f64, |a, b| a.hypot(*b));
            if !scale.is_finite() || scale <= 0.0 {
                return Err(SolveError::InvalidInput);
            }
            let normalized: Vec<_> = canonical
                .into_iter()
                .filter(|(_, c)| *c != 0.0)
                .map(|(i, c)| (i, c / scale))
                .collect();
            for &(i, c) in &normalized {
                if c == 0.0 {
                    return Err(SolveError::IllConditioned);
                }
                columns[i].push((r, c));
            }
            rows.push(SparseRow {
                terms: normalized,
                scale,
            });
        }
        if !allow_redundancy && rows.len() > count {
            return Err(SolveError::IllConditioned);
        }
        let mut gram = vec![BTreeMap::<usize, f64>::new(); rows.len()];
        let mut work = 0_usize;
        for col in &columns {
            for (k, &(i, a)) in col.iter().enumerate() {
                for &(j, b) in &col[k..] {
                    work += 1;
                    if work > SPARSE_WORK {
                        return Err(SolveError::InvalidInput);
                    }
                    *gram[i].entry(j).or_default() += a * b;
                }
            }
        }
        let mut diagonal = Vec::with_capacity(rows.len());
        let mut upper: Vec<Vec<(usize, f64)>> = Vec::with_capacity(rows.len());
        for i in 0..rows.len() {
            let mut row = std::mem::take(&mut gram[i]);
            let d = row.remove(&i).unwrap_or(0.0);
            if !d.is_finite() {
                return Err(SolveError::IllConditioned);
            }
            if d < SPARSE_PIVOT {
                if !allow_redundancy
                    || d < -SPARSE_PIVOT
                    || row
                        .values()
                        .any(|v| !v.is_finite() || v.abs() > SPARSE_PIVOT)
                {
                    return Err(SolveError::IllConditioned);
                }
                // U*z=0 for all earlier independent rows, with z[i]=1.
                // Verify A^T*z directly rather than trusting a tiny Gram pivot.
                let mut z = vec![0.0; i + 1];
                z[i] = 1.0;
                for (j, prev) in upper.iter().enumerate().rev() {
                    work = work
                        .checked_add(prev.len() + 1)
                        .ok_or(SolveError::InvalidInput)?;
                    if work > SPARSE_WORK {
                        return Err(SolveError::InvalidInput);
                    }
                    if diagonal[j] != 0.0 {
                        z[j] = -prev
                            .iter()
                            .filter_map(|&(k, a)| z.get(k).map(|v| a * v))
                            .sum::<f64>();
                    }
                }
                // Refine the dependency in original coefficient space. The
                // Gram solve can lose digits even for a genuine dependency.
                // Keep the same strict certificate and bounded work budget.
                for attempt in 0..=3 {
                    if !z.iter().all(|x| x.is_finite()) || norm(&z) > 1e4 {
                        return Err(SolveError::IllConditioned);
                    }
                    let mut certificate = vec![0.0; count];
                    work = work.checked_add(count).ok_or(SolveError::InvalidInput)?;
                    for (source, &weight) in rows.iter().zip(&z) {
                        if weight == 0.0 {
                            continue;
                        }
                        work = work
                            .checked_add(source.terms.len())
                            .ok_or(SolveError::InvalidInput)?;
                        if work > SPARSE_WORK {
                            return Err(SolveError::InvalidInput);
                        }
                        for &(col, a) in &source.terms {
                            certificate[col] += weight * a;
                        }
                    }
                    if work > SPARSE_WORK {
                        return Err(SolveError::InvalidInput);
                    }
                    if !certificate.iter().all(|x| x.is_finite()) {
                        return Err(SolveError::IllConditioned);
                    }
                    if norm(&certificate) <= DEPENDENT {
                        break;
                    }
                    if attempt == 3 {
                        return Err(SolveError::IllConditioned);
                    }
                    // Project A^T z onto the previous independent row space.
                    // Only earlier rows participate; z[i] remains exactly one.
                    let mut delta = Vec::with_capacity(i);
                    for source in &rows[..i] {
                        work = work
                            .checked_add(source.terms.len())
                            .ok_or(SolveError::InvalidInput)?;
                        if work > SPARSE_WORK {
                            return Err(SolveError::InvalidInput);
                        }
                        delta.push(
                            source
                                .terms
                                .iter()
                                .map(|&(k, a)| a * certificate[k])
                                .sum::<f64>(),
                        );
                    }
                    for (j, prev) in upper.iter().enumerate() {
                        work = work
                            .checked_add(prev.len() + 1)
                            .ok_or(SolveError::InvalidInput)?;
                        if work > SPARSE_WORK {
                            return Err(SolveError::InvalidInput);
                        }
                        let value = delta[j];
                        for &(k, a) in prev {
                            if k < i {
                                delta[k] -= a * value;
                            }
                        }
                    }
                    for (value, &d) in delta.iter_mut().zip(&diagonal) {
                        *value = if d == 0.0 { 0.0 } else { *value / d };
                    }
                    for (j, prev) in upper.iter().enumerate().rev() {
                        work = work
                            .checked_add(prev.len() + 1)
                            .ok_or(SolveError::InvalidInput)?;
                        if work > SPARSE_WORK {
                            return Err(SolveError::InvalidInput);
                        }
                        if diagonal[j] != 0.0 {
                            let correction = prev
                                .iter()
                                .filter_map(|&(k, a)| delta.get(k).map(|v| a * v))
                                .sum::<f64>();
                            delta[j] -= correction;
                        }
                    }
                    for (weight, correction) in z.iter_mut().zip(delta) {
                        *weight -= correction;
                    }
                }
                diagonal.push(0.0);
                upper.push(Vec::new());
                continue;
            }
            let neighbors: Vec<_> = row
                .into_iter()
                .filter(|(_, v)| *v != 0.0)
                .map(|(j, v)| (j, v / d))
                .collect();
            if !neighbors.iter().all(|(_, v)| v.is_finite()) {
                return Err(SolveError::IllConditioned);
            }
            for (k, &(j, a)) in neighbors.iter().enumerate() {
                for &(l, b) in &neighbors[k..] {
                    work += 1;
                    if work > SPARSE_WORK {
                        return Err(SolveError::InvalidInput);
                    }
                    let value = gram[j].entry(l).or_default();
                    *value -= a * d * b;
                    if !value.is_finite() {
                        return Err(SolveError::IllConditioned);
                    }
                }
            }
            diagonal.push(d);
            upper.push(neighbors);
        }
        Ok(Self {
            count,
            rows,
            diagonal,
            upper,
        })
    }

    pub fn rank(&self) -> usize {
        self.diagonal.iter().filter(|&&d| d != 0.0).count()
    }

    /// Stored diagonal and nonzero off-diagonal factor entries.
    pub fn factor_entries(&self) -> usize {
        self.diagonal.len() + self.upper.iter().map(Vec::len).sum::<usize>()
    }

    fn gram_solve(&self, mut y: Vec<Point>) -> Result<Vec<Point>, SolveError> {
        for (i, row) in self.upper.iter().enumerate() {
            let p = y[i];
            for &(j, a) in row {
                for (x, b) in y[j].iter_mut().zip(p) {
                    *x -= a * b;
                }
            }
        }
        for (p, d) in y.iter_mut().zip(&self.diagonal) {
            if *d == 0.0 {
                if !p.iter().all(|x| x.is_finite()) {
                    return Err(SolveError::IllConditioned);
                }
                if norm(p) > RESIDUAL {
                    return Err(SolveError::Infeasible);
                }
                *p = [0.0; 3];
            } else {
                for x in p {
                    *x /= d;
                }
            }
        }
        for (i, row) in self.upper.iter().enumerate().rev() {
            let mut p = y[i];
            for &(j, a) in row {
                for (x, b) in p.iter_mut().zip(y[j]) {
                    *x -= a * b;
                }
            }
            y[i] = p;
        }
        if !y.iter().flatten().all(|x| x.is_finite()) {
            return Err(SolveError::IllConditioned);
        }
        Ok(y)
    }

    fn errors(&self, points: &[Point], targets: &[Point]) -> Vec<Point> {
        self.rows
            .iter()
            .zip(targets)
            .map(|(r, t)| {
                let mut error = *t;
                for &(i, c) in &r.terms {
                    for (x, y) in error.iter_mut().zip(points[i]) {
                        *x -= c * y;
                    }
                }
                error
            })
            .collect()
    }

    /// Minimum displacement projection for the supported independent row space.
    /// Every correction is A-transpose times a multiplier; check all original
    /// normalized constraints after iterative refinement.
    pub fn project(&self, reference: &[Point], targets: &[Point]) -> Result<Solution, SolveError> {
        if reference.len() != self.count
            || targets.len() != self.rows.len()
            || !reference.iter().flatten().all(|x| x.is_finite())
            || !targets.iter().flatten().all(|x| x.is_finite())
        {
            return Err(SolveError::InvalidInput);
        }
        let targets: Vec<Point> = self
            .rows
            .iter()
            .zip(targets)
            .map(|(r, t)| t.map(|x| x / r.scale))
            .collect();
        if !targets.iter().flatten().all(|x| x.is_finite()) {
            return Err(SolveError::InvalidInput);
        }
        let mut points = reference.to_vec();
        for pass in 0..=4 {
            let errors = self.errors(&points, &targets);
            if !errors.iter().flatten().all(|x| x.is_finite()) {
                return Err(SolveError::IllConditioned);
            }
            let max_residual = errors.iter().map(|p| norm(p)).fold(0.0_f64, f64::max);
            if (pass > 0 && max_residual <= 1e-10) || (pass == 4 && max_residual <= RESIDUAL) {
                return Ok(Solution {
                    points,
                    rank: self.rank(),
                    max_residual,
                });
            }
            if pass == 4 {
                return Err(SolveError::IllConditioned);
            }
            let multipliers = self.gram_solve(errors)?;
            for (r, p) in self.rows.iter().zip(multipliers) {
                for &(i, c) in &r.terms {
                    for (x, y) in points[i].iter_mut().zip(p) {
                        *x += c * y;
                    }
                }
            }
            if !points.iter().flatten().all(|x| x.is_finite()) {
                return Err(SolveError::IllConditioned);
            }
        }
        Err(SolveError::IllConditioned)
    }
}

/// Reorder a small collocation block to expose independent rows before
/// redundant combinations. No coefficients, targets or tolerances change.
/// The actual solver still checks every original row.
pub(crate) fn pivot_order(rows: &mut [Constraint]) -> Result<(), SolveError> {
    if rows.is_empty() {
        return Ok(());
    }
    let count = rows
        .iter()
        .flat_map(|r| r.terms.iter().map(|(i, _)| *i))
        .max()
        .and_then(|i| i.checked_add(1))
        .ok_or(SolveError::InvalidInput)?;
    if count > COMPONENT_POINTS
        || rows.len().saturating_mul(rows.len()).saturating_mul(count) > 32_000_000
    {
        return Err(SolveError::InvalidInput);
    }
    let mut remaining = rows
        .iter()
        .map(|row| normalize_terms(&row.terms, count).map(|(v, _)| v))
        .collect::<Result<Vec<_>, _>>()?;
    for i in 0..rows.len() {
        let (index, length) = remaining
            .iter()
            .enumerate()
            .skip(i)
            .map(|(j, row)| (j, norm(row)))
            .max_by(|a, b| a.1.total_cmp(&b.1))
            .ok_or(SolveError::InvalidInput)?;
        if !length.is_finite() {
            return Err(SolveError::IllConditioned);
        }
        if length <= DEPENDENT {
            break;
        }
        if length < AMBIGUOUS {
            return Err(SolveError::IllConditioned);
        }
        rows.swap(i, index);
        remaining.swap(i, index);
        let q: Vec<_> = remaining[i].iter().map(|v| v / length).collect();
        for row in &mut remaining[i + 1..] {
            for _ in 0..2 {
                let projection = dot(row, &q);
                for (value, direction) in row.iter_mut().zip(&q) {
                    *value -= projection * direction;
                }
            }
        }
    }
    Ok(())
}

/// Bounded direct rank-revealing orthogonal projection for moderately
/// sized, redundant systems where the sparse Gram matrix is unreliable.
/// The original normalized rows and target order are retained; no equation
/// is discarded and the same rank/residual tolerances apply.
#[derive(Clone, Debug)]
pub struct PivotedFactorization {
    factors: Factorization,
    permutation: Vec<usize>,
}

impl PivotedFactorization {
    pub fn new(count: usize, terms: &[Vec<(usize, f64)>]) -> Result<Self, SolveError> {
        if count == 0
            || count > 512
            || terms.len() > MAX_ROWS
            || count
                .saturating_mul(terms.len())
                .saturating_mul(count.min(terms.len()))
                > 80_000_000
        {
            return Err(SolveError::InvalidInput);
        }
        let mut original = terms
            .iter()
            .map(|r| normalize_terms(r, count))
            .collect::<Result<Vec<_>, _>>()?;
        let mut remaining: Vec<_> = original.iter().map(|(r, _)| r.clone()).collect();
        let mut permutation: Vec<_> = (0..terms.len()).collect();
        let mut factors = Factorization {
            count,
            rows: Vec::with_capacity(terms.len()),
            basis: Vec::new(),
        };
        for i in 0..terms.len() {
            // All residual rows start at unit norm. Squared norms are safe
            // for selecting pivots; the rank decision uses the stable norm
            // on a freshly reorthogonalized original row.
            let index = (i..remaining.len())
                .max_by(|&a, &b| {
                    dot(&remaining[a], &remaining[a]).total_cmp(&dot(&remaining[b], &remaining[b]))
                })
                .ok_or(SolveError::InvalidInput)?;
            remaining.swap(i, index);
            original.swap(i, index);
            permutation.swap(i, index);
            let (coefficients, scale) = &original[i];
            let mut q = coefficients.clone();
            for _ in 0..2 {
                for b in &factors.basis {
                    let projection = dot(&q, b);
                    for (x, y) in q.iter_mut().zip(b) {
                        *x -= projection * y;
                    }
                }
            }
            let length = norm(&q);
            if !length.is_finite() {
                return Err(SolveError::IllConditioned);
            }
            let (direction, pivot) = if length <= DEPENDENT {
                (None, 0.0)
            } else {
                if length < AMBIGUOUS || factors.basis.len() == count {
                    return Err(SolveError::IllConditioned);
                }
                for x in &mut q {
                    *x /= length;
                }
                let pivot = dot(coefficients, &q);
                if !pivot.is_finite() || pivot < AMBIGUOUS {
                    return Err(SolveError::IllConditioned);
                }
                for row in &mut remaining[i + 1..] {
                    for _ in 0..2 {
                        let projection = dot(row, &q);
                        for (x, y) in row.iter_mut().zip(&q) {
                            *x -= projection * y;
                        }
                    }
                }
                let index = factors.basis.len();
                factors.basis.push(q);
                (Some(index), pivot)
            };
            factors.rows.push(FactoredRow {
                coefficients: coefficients.clone(),
                scale: *scale,
                direction,
                pivot,
            });
        }
        Ok(Self {
            factors,
            permutation,
        })
    }

    pub fn rank(&self) -> usize {
        self.factors.rank()
    }

    pub fn project(&self, reference: &[Point], targets: &[Point]) -> Result<Solution, SolveError> {
        if targets.len() != self.permutation.len() {
            return Err(SolveError::InvalidInput);
        }
        let ordered: Vec<_> = self.permutation.iter().map(|&i| targets[i]).collect();
        self.factors.project(reference, &ordered)
    }
}
