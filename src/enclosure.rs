//! Conservative broad-phase geometry for the embedded curved-enclosure gate.
//!
//! A positive-weight rational B-spline surface is contained in the convex
//! hull of its control points. Its axis-aligned hull is sufficient to reject
//! disjoint pairs, but overlap does not establish an actual intersection,
//! enclosure, or a valid solid.
use crate::{
    nurbs::{Axis, Surface},
    refine::restrict_surface,
    Error, Point,
};

const MAX_SHELL_FACES: usize = 128;

/// Axis-aligned enclosing box in native world-space millimetres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SurfaceBounds {
    min: Point,
    max: Point,
}

/// Broad-phase result. Candidate includes contact, possible interference
/// and unresolved near pairs; it is never proof of an intersection.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BoundsRelation {
    Separated,
    Candidate,
}

fn validate_tolerance(tolerance_mm: f64) -> Result<(), Error> {
    if !tolerance_mm.is_finite() || tolerance_mm < 0.0 {
        return Err(Error::InvalidInput);
    }
    Ok(())
}

impl SurfaceBounds {
    /// Use the full native support, not the sampled or trimmed subset.
    /// The control hull is an exact geometric bound in real arithmetic.
    /// A small outward floating-point margin also protects ordinary
    /// finite-precision evaluations at the box boundary.
    pub fn from_surface(surface: &Surface) -> Result<Self, Error> {
        if surface.poles().is_empty()
            || !surface.poles().iter().flatten().all(|x| x.is_finite())
            || !surface.weights().iter().all(|w| w.is_finite() && *w > 0.0)
        {
            return Err(Error::InvalidInput);
        }
        Self::from_points(surface.poles().iter().copied())
    }

    /// Apply the same outward rounding to a local active support.
    fn from_points(points: impl IntoIterator<Item = Point>) -> Result<Self, Error> {
        let mut min = [f64::INFINITY; 3];
        let mut max = [f64::NEG_INFINITY; 3];
        for p in points {
            for (axis, value) in p.iter().enumerate() {
                min[axis] = min[axis].min(*value);
                max[axis] = max[axis].max(*value);
            }
        }
        for (lo, hi) in min.iter_mut().zip(&mut max) {
            let margin = lo.abs().max(hi.abs()) * (64.0 * f64::EPSILON);
            *lo = (*lo - margin).next_down();
            *hi = (*hi + margin).next_up();
        }
        if !min.iter().chain(&max).all(|x| x.is_finite()) {
            // Reject overflow rather than claim a finite enclosing box.
            return Err(Error::InvalidInput);
        }
        Ok(Self { min, max })
    }

    /// Grow outward by a finite nonnegative millimetre pad on each axis.
    pub(crate) fn padded(&self, pad: Point) -> Result<Self, Error> {
        let min = std::array::from_fn(|i| (self.min[i] - pad[i]).next_down());
        let max = std::array::from_fn(|i| (self.max[i] + pad[i]).next_up());
        if pad.iter().any(|x| !x.is_finite() || *x < 0.)
            || !min.iter().chain(&max).all(|x: &f64| x.is_finite())
        {
            return Err(Error::InvalidInput);
        }
        Ok(Self { min, max })
    }

    pub fn min(&self) -> Point {
        self.min
    }

    pub fn max(&self) -> Point {
        self.max
    }

    pub fn contains(&self, p: Point) -> bool {
        p.iter()
            .enumerate()
            .all(|(i, x)| x.is_finite() && *x >= self.min[i] && *x <= self.max[i])
    }

    /// An axis gap strictly greater than tolerance proves separation.
    /// Round the gap downward before testing; touching and ambiguous
    /// near pairs must remain candidates for narrow-phase validation.
    pub fn relation(&self, other: &Self, tolerance_mm: f64) -> Result<BoundsRelation, Error> {
        validate_tolerance(tolerance_mm)?;
        let separated = (0..3).any(|i| {
            let gap = (other.min[i] - self.max[i]).max(self.min[i] - other.max[i]);
            gap.next_down() > tolerance_mm
        });
        Ok(if separated {
            BoundsRelation::Separated
        } else {
            BoundsRelation::Candidate
        })
    }
}

/// Deterministic pair indices in lexicographic order, with the same face
/// limit as the admitted STEP shell profile. No pairs are silently dropped.
pub fn candidate_pairs(
    bounds: &[SurfaceBounds],
    tolerance_mm: f64,
) -> Result<Vec<(usize, usize)>, Error> {
    validate_tolerance(tolerance_mm)?;
    if bounds.len() > MAX_SHELL_FACES {
        return Err(Error::InvalidInput);
    }
    let mut pairs = Vec::new();
    for (i, a) in bounds.iter().enumerate() {
        for (j, b) in bounds.iter().enumerate().skip(i + 1) {
            if a.relation(b, tolerance_mm)? == BoundsRelation::Candidate {
                pairs.push((i, j));
            }
        }
    }
    Ok(pairs)
}

/// Closed native parameter cell, U then V. Adjacent cells share their
/// knot-boundary points; repeated knots do not create zero-area cells.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SpanBounds {
    pub uv: [[f64; 2]; 2],
    pub bounds: SurfaceBounds,
}

/// A pair not proven separate by local control hulls. Parameter regions
/// are in the original native knot domains, not normalized or sampled.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SpanCandidate {
    pub a_uv: [[f64; 2]; 2],
    pub b_uv: [[f64; 2]; 2],
    /// Indices in the V-major/U-minor nonzero knot-cell inventories.
    pub a_cell: usize,
    pub b_cell: usize,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum SpanScreenState {
    /// Every possible point pair is separated beyond tolerance.
    Separated,
    /// All local pairs were checked, but at least one remains possible.
    Unresolved,
    /// The search ended before all pairs were checked. No conclusion.
    BudgetExhausted,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SpanScreening {
    pub state: SpanScreenState,
    /// Number of local pairs actually tested; zero for global separation.
    pub checked_pairs: usize,
    pub total_pairs: usize,
    /// Only tested, unresolved pairs. Not exhaustive if budget exhausted.
    pub candidates: Vec<SpanCandidate>,
}

/// Maximum number of local pair checks and retained candidates in one call.
pub const MAX_SPAN_PAIR_CHECKS: usize = 65_536;

fn active_spans(axis: &Axis) -> Vec<usize> {
    (axis.degree()..axis.pole_count())
        .filter(|&i| axis.knots()[i] < axis.knots()[i + 1])
        .collect()
}

/// Local rational convex-hull bounds over every nonempty native knot
/// rectangle. On open spans only poles i-degree..=i are active. Clamping
/// and continuity at knots extend the bound to the cell closure. Positive
/// weights preserve the convex combination; no approximate knot insertion
/// or tessellation is performed. The native 256-pole cap bounds allocation.
pub fn surface_span_bounds(surface: &Surface) -> Result<Vec<SpanBounds>, Error> {
    let (u, v) = surface.axes();
    let us = active_spans(u);
    let vs = active_spans(v);
    let mut cells = Vec::with_capacity(us.len() * vs.len());
    for j in vs {
        for &i in &us {
            let points = (j - v.degree()..=j).flat_map(|row| {
                (i - u.degree()..=i).map(move |col| surface.poles()[row * u.pole_count() + col])
            });
            cells.push(SpanBounds {
                uv: [
                    [u.knots()[i], u.knots()[i + 1]],
                    [v.knots()[j], v.knots()[j + 1]],
                ],
                bounds: SurfaceBounds::from_points(points)?,
            });
        }
    }
    Ok(cells)
}

/// Conservative bounded localization of potentially interfering support
/// regions. A global disjoint hull is a cheap early exit. Otherwise
/// all local cell pairs are tested in V-major/U-minor order, retaining
/// contact and near pairs. Trimmed subregions are contained in their
/// supports. Unresolved is NOT an intersection or an enclosure proof.
pub fn screen_surface_pair(
    a: &Surface,
    b: &Surface,
    tolerance_mm: f64,
    pair_budget: usize,
) -> Result<SpanScreening, Error> {
    validate_tolerance(tolerance_mm)?;
    if !(1..=MAX_SPAN_PAIR_CHECKS).contains(&pair_budget) {
        return Err(Error::InvalidInput);
    }
    let count = |surface: &Surface| {
        let (u, v) = surface.axes();
        active_spans(u).len() * active_spans(v).len()
    };
    let total_pairs = count(a).checked_mul(count(b)).ok_or(Error::InvalidInput)?;
    let mut result = SpanScreening {
        state: SpanScreenState::Separated,
        checked_pairs: 0,
        total_pairs,
        candidates: Vec::new(),
    };
    if SurfaceBounds::from_surface(a)?.relation(&SurfaceBounds::from_surface(b)?, tolerance_mm)?
        == BoundsRelation::Separated
    {
        return Ok(result);
    }
    let a_cells = surface_span_bounds(a)?;
    let b_cells = surface_span_bounds(b)?;
    for (a_index, a_cell) in a_cells.iter().enumerate() {
        for (b_index, b_cell) in b_cells.iter().enumerate() {
            if result.checked_pairs == pair_budget {
                result.state = SpanScreenState::BudgetExhausted;
                return Ok(result);
            }
            result.checked_pairs += 1;
            if a_cell.bounds.relation(&b_cell.bounds, tolerance_mm)? == BoundsRelation::Candidate {
                result.candidates.push(SpanCandidate {
                    a_uv: a_cell.uv,
                    b_uv: b_cell.uv,
                    a_cell: a_index,
                    b_cell: b_index,
                });
            }
        }
    }
    if !result.candidates.is_empty() {
        result.state = SpanScreenState::Unresolved;
    }
    Ok(result)
}

/// One unordered pair in original input order. The result retains the
/// pair's native parameter regions and its own checked/total work counts.
#[derive(Clone, Debug, PartialEq)]
pub struct SetPairScreening {
    pub a: usize,
    pub b: usize,
    pub screening: SpanScreening,
}

/// An exhaustive inventory of unordered input pairs. The shared work count
/// never exceeds the caller's aggregate budget. An exhausted pair cannot
/// be interpreted as separated.
#[derive(Clone, Debug, PartialEq)]
pub struct SetScreening {
    pub pairs: Vec<SetPairScreening>,
    pub checked_pairs: usize,
}

impl SetScreening {
    pub fn all_separated(&self) -> bool {
        self.pairs
            .iter()
            .all(|p| p.screening.state == SpanScreenState::Separated)
    }
}

/// Screen a bounded set of independent positive-weight supports without
/// changing geometry. Global hull separation consumes no local pair budget.
/// Every other pair receives the remaining shared budget or an explicit
/// BudgetExhausted result. This is a conservative broad phase only.
pub fn screen_surface_set(
    surfaces: &[Surface],
    tolerance_mm: f64,
    pair_budget: usize,
) -> Result<SetScreening, Error> {
    screen_surface_set_inner(surfaces, tolerance_mm, pair_budget, screen_surface_pair)
}

fn screen_surface_set_inner(
    surfaces: &[Surface],
    tolerance_mm: f64,
    pair_budget: usize,
    screen: impl Fn(&Surface, &Surface, f64, usize) -> Result<SpanScreening, Error>,
) -> Result<SetScreening, Error> {
    validate_tolerance(tolerance_mm)?;
    if surfaces.len() > MAX_SHELL_FACES || !(1..=MAX_SPAN_PAIR_CHECKS).contains(&pair_budget) {
        return Err(Error::InvalidInput);
    }
    let bounds = surfaces
        .iter()
        .map(SurfaceBounds::from_surface)
        .collect::<Result<Vec<_>, _>>()?;
    let counts = surfaces
        .iter()
        .map(|s| {
            let (u, v) = s.axes();
            active_spans(u).len() * active_spans(v).len()
        })
        .collect::<Vec<_>>();
    let mut result = SetScreening {
        pairs: Vec::with_capacity(surfaces.len() * surfaces.len().saturating_sub(1) / 2),
        checked_pairs: 0,
    };
    for i in 0..surfaces.len() {
        for j in i + 1..surfaces.len() {
            let total_pairs = counts[i]
                .checked_mul(counts[j])
                .ok_or(Error::InvalidInput)?;
            let screening =
                if bounds[i].relation(&bounds[j], tolerance_mm)? == BoundsRelation::Separated {
                    SpanScreening {
                        state: SpanScreenState::Separated,
                        checked_pairs: 0,
                        total_pairs,
                        candidates: Vec::new(),
                    }
                } else if result.checked_pairs == pair_budget {
                    SpanScreening {
                        state: SpanScreenState::BudgetExhausted,
                        checked_pairs: 0,
                        total_pairs,
                        candidates: Vec::new(),
                    }
                } else {
                    screen(
                        &surfaces[i],
                        &surfaces[j],
                        tolerance_mm,
                        pair_budget - result.checked_pairs,
                    )?
                };
            result.checked_pairs += screening.checked_pairs;
            result.pairs.push(SetPairScreening {
                a: i,
                b: j,
                screening,
            });
        }
    }
    Ok(result)
}

/// Outward-rounded projection of a positive-weight control hull on a
/// validated unit direction. The interval is measured in native mm.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ProjectedBounds {
    pub min: f64,
    pub max: f64,
}

fn unit_direction(direction: Point) -> Result<Point, Error> {
    if !direction.iter().all(|x| x.is_finite()) {
        return Err(Error::InvalidInput);
    }
    let scale = direction.iter().fold(0.0_f64, |a, x| a.max(x.abs()));
    if scale == 0.0 {
        return Err(Error::InvalidInput);
    }
    let scaled = direction.map(|x| x / scale);
    let length = scaled.iter().map(|x| x * x).sum::<f64>().sqrt();
    Ok(scaled.map(|x| x / length))
}

impl ProjectedBounds {
    pub fn from_surface(surface: &Surface, direction: Point) -> Result<Self, Error> {
        let unit = unit_direction(direction)?;
        Self::from_points(surface.poles().iter().copied(), unit)
    }

    fn from_points(points: impl IntoIterator<Item = Point>, unit: Point) -> Result<Self, Error> {
        let mut min = f64::INFINITY;
        let mut max = f64::NEG_INFINITY;
        let mut magnitude = 0.0_f64;
        for p in points {
            let terms = [p[0] * unit[0], p[1] * unit[1], p[2] * unit[2]];
            let sum = terms[0] + terms[1] + terms[2];
            let absolute = terms[0].abs() + terms[1].abs() + terms[2].abs();
            if !sum.is_finite() || !absolute.is_finite() {
                return Err(Error::InvalidInput);
            }
            min = min.min(sum);
            max = max.max(sum);
            magnitude = magnitude.max(absolute);
        }
        let margin = magnitude * (64.0 * f64::EPSILON);
        min = (min - margin).next_down();
        max = (max + margin).next_up();
        if !min.is_finite() || !max.is_finite() {
            return Err(Error::InvalidInput);
        }
        Ok(Self { min, max })
    }

    pub fn relation(&self, other: &Self, tolerance_mm: f64) -> Result<BoundsRelation, Error> {
        validate_tolerance(tolerance_mm)?;
        let gap = (other.min - self.max).max(self.min - other.max);
        Ok(if gap.next_down() > tolerance_mm {
            BoundsRelation::Separated
        } else {
            BoundsRelation::Candidate
        })
    }
}

fn span_projections(surface: &Surface, unit: Point) -> Result<Vec<ProjectedBounds>, Error> {
    let (u, v) = surface.axes();
    let mut projected = Vec::new();
    for j in active_spans(v) {
        for i in active_spans(u) {
            let points = (j - v.degree()..=j).flat_map(|row| {
                (i - u.degree()..=i).map(move |col| surface.poles()[row * u.pole_count() + col])
            });
            projected.push(ProjectedBounds::from_points(points, unit)?);
        }
    }
    Ok(projected)
}

/// Further reject fully checked AABB candidates by caller-specified
/// separating directions. Unknown/contact pairs remain candidates.
/// An exhausted AABB search stays exhausted regardless of filtered
/// candidates because untested cells may still intersect.
pub fn screen_surface_pair_directions(
    a: &Surface,
    b: &Surface,
    directions: &[Point],
    tolerance_mm: f64,
    pair_budget: usize,
) -> Result<SpanScreening, Error> {
    if directions.is_empty() || directions.len() > 16 {
        return Err(Error::InvalidInput);
    }
    let units = directions
        .iter()
        .copied()
        .map(unit_direction)
        .collect::<Result<Vec<_>, _>>()?;
    let mut result = screen_surface_pair(a, b, tolerance_mm, pair_budget)?;
    for unit in units {
        if result.candidates.is_empty() {
            break;
        }
        let a_spans = span_projections(a, unit)?;
        let b_spans = span_projections(b, unit)?;
        let mut retained = Vec::with_capacity(result.candidates.len());
        for candidate in result.candidates.drain(..) {
            if a_spans[candidate.a_cell].relation(&b_spans[candidate.b_cell], tolerance_mm)?
                == BoundsRelation::Candidate
            {
                retained.push(candidate);
            }
        }
        result.candidates = retained;
    }
    if result.state == SpanScreenState::Unresolved && result.candidates.is_empty() {
        result.state = SpanScreenState::Separated;
    }
    Ok(result)
}

/// Apply directional knot-span screening to every unordered surface pair
/// under one shared local-pair budget. All returned pairs preserve the
/// original input indices. A separated global AABB consumes no budget;
/// an unvisited overlapping pair is explicitly BudgetExhausted.
pub fn screen_surface_set_directions(
    surfaces: &[Surface],
    directions: &[Point],
    tolerance_mm: f64,
    pair_budget: usize,
) -> Result<SetScreening, Error> {
    if directions.is_empty() || directions.len() > 16 {
        return Err(Error::InvalidInput);
    }
    for &direction in directions {
        unit_direction(direction)?;
    }
    screen_surface_set_inner(
        surfaces,
        tolerance_mm,
        pair_budget,
        |a, b, tolerance, budget| {
            screen_surface_pair_directions(a, b, directions, tolerance, budget)
        },
    )
}

/// An original native parameter rectangle still requiring geometric work.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RefinedCandidate {
    pub a_uv: [[f64; 2]; 2],
    pub b_uv: [[f64; 2]; 2],
    pub depth: usize,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum RefinedScreenState {
    Separated,
    Unresolved,
    BudgetExhausted,
}

#[derive(Clone, Debug, PartialEq)]
pub struct RefinementScreening {
    pub state: RefinedScreenState,
    pub initial_checked_pairs: usize,
    pub initial_total_pairs: usize,
    pub checked_nodes: usize,
    /// Unresolved leaf rectangles, or the remaining unvisited work when
    /// the node budget is exhausted. The initial-stage exhaustion may
    /// omit untested knot pairs and is never a separation certificate.
    pub candidates: Vec<RefinedCandidate>,
}

/// Try exact rational subdivision on the existing conservative span
/// candidates. A completed search with no remaining candidate proves
/// separation of the untrimmed supports beyond the given mm tolerance.
/// It never establishes contact, intersection, or enclosed volume.
pub fn refine_surface_pair(
    a: &Surface,
    b: &Surface,
    tolerance_mm: f64,
    pair_budget: usize,
    node_budget: usize,
    max_depth: usize,
) -> Result<RefinementScreening, Error> {
    validate_tolerance(tolerance_mm)?;
    if !(1..=4096).contains(&node_budget) || max_depth > 12 {
        return Err(Error::InvalidInput);
    }
    let initial = screen_surface_pair(a, b, tolerance_mm, pair_budget)?;
    let mut result = RefinementScreening {
        state: RefinedScreenState::Separated,
        initial_checked_pairs: initial.checked_pairs,
        initial_total_pairs: initial.total_pairs,
        checked_nodes: 0,
        candidates: Vec::new(),
    };
    if initial.state == SpanScreenState::Separated {
        return Ok(result);
    }
    let mut pending = initial
        .candidates
        .into_iter()
        .rev()
        .map(|c| RefinedCandidate {
            a_uv: c.a_uv,
            b_uv: c.b_uv,
            depth: 0,
        })
        .collect::<Vec<_>>();
    if initial.state == SpanScreenState::BudgetExhausted {
        result.state = RefinedScreenState::BudgetExhausted;
        result.candidates = pending.into_iter().rev().collect();
        return Ok(result);
    }
    while let Some(work) = pending.pop() {
        if result.checked_nodes == node_budget {
            result.state = RefinedScreenState::BudgetExhausted;
            result.candidates.push(work);
            result.candidates.extend(pending.into_iter().rev());
            return Ok(result);
        }
        result.checked_nodes += 1;
        let a_child = restrict_surface(a, work.a_uv)?;
        let b_child = restrict_surface(b, work.b_uv)?;
        if SurfaceBounds::from_surface(&a_child)?
            .relation(&SurfaceBounds::from_surface(&b_child)?, tolerance_mm)?
            == BoundsRelation::Separated
        {
            continue;
        }
        if work.depth == max_depth {
            result.candidates.push(work);
            continue;
        }
        let widths = [
            work.a_uv[0][1] - work.a_uv[0][0],
            work.b_uv[0][1] - work.b_uv[0][0],
            work.a_uv[1][1] - work.a_uv[1][0],
            work.b_uv[1][1] - work.b_uv[1][0],
        ];
        let axis = (0..4)
            .max_by(|&i, &j| widths[i].total_cmp(&widths[j]).then_with(|| j.cmp(&i)))
            .ok_or(Error::InvalidInput)?;
        let side = axis % 2;
        let direction = axis / 2;
        let interval = if side == 0 {
            work.a_uv[direction]
        } else {
            work.b_uv[direction]
        };
        let midpoint = interval[0] + (interval[1] - interval[0]) * 0.5;
        if midpoint <= interval[0] || midpoint >= interval[1] {
            result.candidates.push(work);
            continue;
        }
        let mut left = work;
        let mut right = work;
        left.depth += 1;
        right.depth += 1;
        if side == 0 {
            left.a_uv[direction][1] = midpoint;
            right.a_uv[direction][0] = midpoint;
        } else {
            left.b_uv[direction][1] = midpoint;
            right.b_uv[direction][0] = midpoint;
        }
        pending.push(right);
        pending.push(left);
    }
    if !result.candidates.is_empty() {
        result.state = RefinedScreenState::Unresolved;
    }
    Ok(result)
}

#[derive(Clone, Debug, PartialEq)]
pub struct RefinedSetPair {
    pub a: usize,
    pub b: usize,
    pub screening: RefinementScreening,
}

#[derive(Clone, Debug, PartialEq)]
pub struct RefinedSetScreening {
    pub pairs: Vec<RefinedSetPair>,
    pub checked_pairs: usize,
    pub checked_nodes: usize,
}

impl RefinedSetScreening {
    pub fn all_separated(&self) -> bool {
        self.pairs
            .iter()
            .all(|pair| pair.screening.state == RefinedScreenState::Separated)
    }
}

/// Apply exact restriction screening to all unordered surface pairs with
/// separate shared budgets for initial knot pairs and refinement nodes.
/// Exhaustion never certifies separation, including for later unvisited
/// pairs. Globally disjoint hulls still need no budget.
pub fn refine_surface_set(
    surfaces: &[Surface],
    tolerance_mm: f64,
    pair_budget: usize,
    node_budget: usize,
    max_depth: usize,
) -> Result<RefinedSetScreening, Error> {
    validate_tolerance(tolerance_mm)?;
    if surfaces.len() > MAX_SHELL_FACES
        || !(1..=MAX_SPAN_PAIR_CHECKS).contains(&pair_budget)
        || !(1..=4096).contains(&node_budget)
        || max_depth > 12
    {
        return Err(Error::InvalidInput);
    }
    let bounds = surfaces
        .iter()
        .map(SurfaceBounds::from_surface)
        .collect::<Result<Vec<_>, _>>()?;
    let counts = surfaces
        .iter()
        .map(|s| {
            let (u, v) = s.axes();
            active_spans(u).len() * active_spans(v).len()
        })
        .collect::<Vec<_>>();
    let mut result = RefinedSetScreening {
        pairs: Vec::with_capacity(surfaces.len() * surfaces.len().saturating_sub(1) / 2),
        checked_pairs: 0,
        checked_nodes: 0,
    };
    for i in 0..surfaces.len() {
        for j in i + 1..surfaces.len() {
            let total = counts[i]
                .checked_mul(counts[j])
                .ok_or(Error::InvalidInput)?;
            let screening = if bounds[i].relation(&bounds[j], tolerance_mm)?
                == BoundsRelation::Separated
            {
                RefinementScreening {
                    state: RefinedScreenState::Separated,
                    initial_checked_pairs: 0,
                    initial_total_pairs: total,
                    checked_nodes: 0,
                    candidates: Vec::new(),
                }
            } else if result.checked_pairs == pair_budget || result.checked_nodes == node_budget {
                RefinementScreening {
                    state: RefinedScreenState::BudgetExhausted,
                    initial_checked_pairs: 0,
                    initial_total_pairs: total,
                    checked_nodes: 0,
                    candidates: Vec::new(),
                }
            } else {
                refine_surface_pair(
                    &surfaces[i],
                    &surfaces[j],
                    tolerance_mm,
                    pair_budget - result.checked_pairs,
                    node_budget - result.checked_nodes,
                    max_depth,
                )?
            };
            result.checked_pairs += screening.initial_checked_pairs;
            result.checked_nodes += screening.checked_nodes;
            result.pairs.push(RefinedSetPair {
                a: i,
                b: j,
                screening,
            });
        }
    }
    Ok(result)
}
