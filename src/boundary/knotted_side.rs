//! Neighboring faces with independent inner knots, solved in bounded parts.
//!
//! The joint network of the parent module copies every knot of every face
//! into every strip and into the patch, so a few independent knots exceed its
//! pole limit although the finished patch is small. This route first removes
//! knots that carry no geometry, by checked inverse insertion only. At each
//! remaining knot and junction the patch is cut. The cells are solved one
//! after another, each in its own network of the existing kind and limit.
//! The finished previous cell fixes the first pole columns of the next one
//! by exact extension. The cells are rejoined exactly, so interior continuity
//! is a property of the final knot vector. Every original segment is then
//! proved on its original face.
//!
//! Where an edge order rises from one cell to the next, the next cell
//! prescribes rows that the current one would leave free. The two are then
//! solved together and only the first is kept. Degree 5 or more keeps the
//! columns at both ends of a cell apart, so the next solve stays possible.
//!
//! Knotted sides may lie on both V edges or on both U edges. The second
//! profile is the first one with the patch parameters exchanged, which only
//! permutes stored numbers. All proofs run on the patch as the caller states
//! it. Knotted sides in both directions at once are refused.
//!
//! The result is one solution of the stated constraints, not the joint
//! least change solution over all cells.
use super::*;
use crate::refine::{insert_knot, remove_knot, surface_deviation_bound};

/// The unchanged pole limit of one aligned network.
pub const NETWORK_POLES: usize = 256;
/// The unchanged total of the final normal guard.
const NORMAL_PAIRS: usize = 262_144;
/// The exact join can restore C2 at this many cuts within its own limit of
/// 32 knot removals.
const MAX_CELLS: usize = 17;
/// Cuts closer than this fraction of the edge are one event, as in the
/// continuity check of the parent module. Every surface is cut at its own
/// stored knot, no knot is moved.
const SAME_CUT: f64 = 1e-12;
/// Cumulative world bound for removed knots, far below the position gate.
const ELIMINATION_MM: f64 = 1e-10;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum KnottedSideError {
    Neighbor(NeighborSideError),
    /// One cell with its strips, and the next one if an order rises there,
    /// needs too many poles.
    NetworkBudget {
        cell: usize,
        poles: usize,
        limit: usize,
    },
    /// The final normal guard of the whole patch would exceed its unchanged
    /// total of coefficient pairs.
    NormalBudget {
        pairs: usize,
        limit: usize,
    },
    CellLimit {
        cells: usize,
        limit: usize,
    },
    /// Knots in both directions, from the candidate (`None`) or a side.
    TransverseKnots {
        side: Option<usize>,
    },
    /// The data fixed at one patch corner contradict each other, found after
    /// the solver refused. `derivative` counts inward derivatives in U and V
    /// per unit edge fraction. The first one that differs is measured.
    CornerIncompatible {
        /// The U edge and the V edge that meet there.
        corner: [Edge; 2],
        side: usize,
        /// The other side, or `None` for the locked candidate boundary.
        against: Option<usize>,
        derivative: [usize; 2],
        gap_mm: f64,
        /// Between both faces, or between the boundary and the face.
        angle_deg: f64,
    },
    /// The candidate or a face allows fewer continuous derivatives across
    /// the interior line at this edge fraction than the patch needs there.
    InteriorContinuity {
        fraction: f64,
        required: usize,
        available: usize,
    },
}
impl<T: Into<NeighborSideError>> From<T> for KnottedSideError {
    fn from(value: T) -> Self {
        Self::Neighbor(value.into())
    }
}

/// Knots removed from the candidate (`side` is `None`) or from one strip.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EliminatedKnots {
    pub side: Option<usize>,
    pub count: usize,
    /// Bound on the world distance after inserting them again.
    pub deviation_mm: f64,
}
/// One interior line of the patch at a constant fraction of the cut direction.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct InteriorLine {
    pub fraction: f64,
    /// Continuous parametric derivatives across the line, from the knots.
    pub continuity: usize,
}
#[derive(Clone, Debug, PartialEq)]
pub struct CertifiedKnottedSides {
    pub boundary: TrimMatchedBoundary,
    pub sides: Vec<NeighborSideReport>,
    pub eliminated: Vec<EliminatedKnots>,
    /// The direction that is cut: `U` for knotted V edges, `V` for U edges.
    pub cut: Direction,
    pub lines: Vec<InteriorLine>,
    /// Pole count of every network solved, each at most `NETWORK_POLES`.
    pub network_poles: Vec<usize>,
}

fn inner_knots(axis: &Axis) -> Vec<f64> {
    let [lo, hi] = axis.domain();
    let mut k: Vec<f64> = axis
        .knots()
        .iter()
        .copied()
        .filter(|k| lo < *k && *k < hi)
        .collect();
    k.dedup();
    k
}

/// Remove knots in U whose inverse insertion reproduces every homogeneous
/// coefficient. If the cumulative bound fails, nothing is removed.
fn eliminate(surface: &Surface) -> Result<(Surface, usize, f64), Error> {
    let mut reduced = surface.clone();
    let mut steps = vec![];
    for t in inner_knots(surface.axes().0) {
        while let Ok(next) = remove_knot(&reduced, Direction::U, t) {
            reduced = next;
            steps.push(t);
        }
    }
    if steps.is_empty() {
        return Ok((reduced, 0, 0.));
    }
    let mut restored = reduced.clone();
    for t in steps.iter().rev() {
        restored = insert_knot(&restored, Direction::U, *t)?;
    }
    let deviation = surface_deviation_bound(surface, &restored)?;
    if deviation.is_finite() && deviation <= ELIMINATION_MM {
        Ok((reduced, steps.len(), deviation))
    } else {
        Ok((surface.clone(), 0, 0.))
    }
}

/// Consecutive segments of one order on a V edge, as one exact strip.
struct Run {
    side: usize,
    order: usize,
    strip: Surface,
}

/// The native value of an edge fraction, at the surface's own stored knot if
/// that is the same event. `ends` is the fraction range the surface covers.
fn native(axis: &Axis, ends: [f64; 2], f: f64) -> f64 {
    let [lo, hi] = axis.domain();
    if (f - ends[0]).abs() <= SAME_CUT {
        return lo;
    }
    if (f - ends[1]).abs() <= SAME_CUT {
        return hi;
    }
    let t = lo + (hi - lo) * ((f - ends[0]) / (ends[1] - ends[0]));
    let near = SAME_CUT * (hi - lo) / (ends[1] - ends[0]);
    inner_knots(axis)
        .into_iter()
        .filter(|k| (k - t).abs() <= near)
        .min_by(|a, b| (a - t).abs().total_cmp(&(b - t).abs()))
        .unwrap_or(t)
}
fn continuity_at(axis: &Axis, ends: [f64; 2], f: f64) -> usize {
    let t = native(axis, ends, f);
    let multiplicity = axis.knots().iter().filter(|k| **k == t).count();
    axis.degree().saturating_sub(multiplicity)
}

/// One Bezier cell of the patch with its (side, order, strip) data.
struct Cell {
    part: Surface,
    sides: Vec<(usize, usize, Surface)>,
}
impl Cell {
    fn poles(&self) -> usize {
        self.part.poles().len() + self.sides.iter().map(|s| s.2.poles().len()).sum::<usize>()
    }
}

/// The first `order + 1` pole columns, as `[u][v]`, of a Bezier cell that
/// continues `previous` with that many derivatives. `ratio` is the width of
/// the new cell over the previous one. The candidate weights must continue
/// in the same way, because the solve moves poles only.
fn extend(
    previous: &Surface,
    next: &Surface,
    ratio: f64,
    order: usize,
) -> Result<Vec<Vec<Point>>, KnottedSideError> {
    let (nu, nv) = (
        previous.axes().0.pole_count(),
        previous.axes().1.pole_count(),
    );
    let width = next.axes().0.pole_count();
    let mut unit = None;
    let mut columns = vec![vec![[0.; 3]; nv]; order + 1];
    for (i, column) in columns.iter_mut().enumerate() {
        for (v, target) in column.iter_mut().enumerate() {
            // De Casteljau at 1 + ratio on the last i + 1 homogeneous poles,
            // relative to the end pole.
            let row = (v + 1) * nu;
            let origin = previous.poles()[row - 1];
            let mut h: Vec<[f64; 4]> = (row - 1 - i..row)
                .map(|k| {
                    let (p, w) = (previous.poles()[k], previous.weights()[k]);
                    [
                        (p[0] - origin[0]) * w,
                        (p[1] - origin[1]) * w,
                        (p[2] - origin[2]) * w,
                        w,
                    ]
                })
                .collect();
            while h.len() > 1 {
                h = h
                    .windows(2)
                    .map(|w| std::array::from_fn(|k| w[1][k] + ratio * (w[1][k] - w[0][k])))
                    .collect();
            }
            let h = h[0];
            let factor = next.weights()[v * width + i] / h[3];
            let unit = *unit.get_or_insert(factor);
            if !factor.is_finite() || factor <= 0. || (factor / unit - 1.).abs() > 1e-10 {
                return Err(NetworkError::Unsupported.into());
            }
            *target = std::array::from_fn(|k| origin[k] + h[k] / h[3]);
        }
    }
    Ok(columns)
}

fn joint_at(m: &NeighborSideMatch<'_>, f: f64) -> Option<usize> {
    (0..m.segments.len() - 1).find(|j| (m.segments[*j].side_interval[1] - f).abs() <= SAME_CUT)
}

/// Derivatives to carry across the interior line at `f`: C2 where candidate
/// and faces have it, and what the junction rule needs where orders change.
fn line_order(
    candidate: &Surface,
    matches: &[NeighborSideMatch<'_>],
    prepared: &[Prepared],
    runs: &[Run],
    f: f64,
) -> Result<usize, KnottedSideError> {
    let own = continuity_at(candidate.axes().0, [0., 1.], f).min(2);
    let (mut available, mut required) = (own, None);
    let mut changes = false;
    for (side, m) in matches.iter().enumerate() {
        if !matches!(m.candidate_edge, Edge::VMin | Edge::VMax) {
            continue;
        }
        let joint = joint_at(m, f);
        if let Some(joint) = joint {
            required = required.max(Some(m.required(joint)));
        }
        let change =
            joint.filter(|j| m.segments[*j].segment.order != m.segments[j + 1].segment.order);
        available = available.min(if let Some(joint) = change {
            changes = true;
            prepared[side].available[joint].unwrap_or(0)
        } else {
            runs.iter()
                .filter(|r| r.side == side)
                .find(|r| {
                    let [a, b] = r.strip.axes().0.domain();
                    a < f && f < b
                })
                .map_or(2, |r| {
                    let axis = r.strip.axes().0;
                    continuity_at(axis, axis.domain(), f)
                })
        });
    }
    // One smooth face may not leave a crease in the patch.
    let required = required.unwrap_or(1);
    if available < required {
        return Err(KnottedSideError::InteriorContinuity {
            fraction: f,
            required,
            available,
        });
    }
    Ok(if changes { required } else { available })
}

/// The patch before its proofs.
struct Solved {
    surface: Surface,
    eliminated: Vec<EliminatedKnots>,
    lines: Vec<InteriorLine>,
    network_poles: Vec<usize>,
}

/// Cut in U and solve. Knotted sides are on V edges.
fn solve_cells(
    candidate: &Surface,
    matches: &[NeighborSideMatch<'_>],
    prepared: &[Prepared],
) -> Result<Solved, KnottedSideError> {
    let mut eliminated = vec![];
    let mut reduce = |side: Option<usize>, s: &Surface| -> Result<Surface, KnottedSideError> {
        let (reduced, count, deviation_mm) = eliminate(s)?;
        if count > 0 {
            eliminated.push(EliminatedKnots {
                side,
                count,
                deviation_mm,
            });
        }
        Ok(reduced)
    };
    let mut base = reduce(None, candidate)?;
    if !inner_knots(base.axes().1).is_empty() {
        return Err(KnottedSideError::TransverseKnots { side: None });
    }
    let (mut runs, mut ends) = (vec![], vec![]);
    for (side, (m, p)) in matches.iter().zip(prepared).enumerate() {
        let on_v = matches!(m.candidate_edge, Edge::VMin | Edge::VMax);
        if !on_v && !m.changes().is_empty() {
            return Err(NeighborSideError::MixedOrderLayout { side }.into());
        }
        let mut start = 0;
        for end in m
            .changes()
            .into_iter()
            .map(|j| j + 1)
            .chain([m.segments.len()])
        {
            let run = Run {
                side,
                order: m.segments[start].segment.order,
                strip: reduce(Some(side), &joined(m, p, start..end, side)?)?,
            };
            if on_v {
                runs.push(run);
            } else if inner_knots(run.strip.axes().0).is_empty() {
                ends.push(run);
            } else {
                return Err(KnottedSideError::TransverseKnots { side: Some(side) });
            }
            start = end;
        }
    }

    // Common degrees first, so that aligning a cell changes nothing and its
    // pole count is known before any solve.
    let along = |r: &[Run]| r.iter().map(|r| r.strip.axes().0.degree()).max();
    let degrees = [along(&runs), along(&ends)].map(|d| d.unwrap_or(0).max(5));
    for (d, target) in [Direction::U, Direction::V].into_iter().zip(degrees) {
        while [base.axes().0, base.axes().1][usize::from(d == Direction::V)].degree() < target {
            base = elevate_degree(&base, d)?;
        }
    }
    for (group, target) in [
        (&mut runs, base.axes().0.degree()),
        (&mut ends, base.axes().1.degree()),
    ] {
        for r in group {
            while r.strip.axes().0.degree() < target {
                r.strip = elevate_degree(&r.strip, Direction::U)?;
            }
        }
    }

    // Candidate knots and exact junctions name an event before the computed
    // knot crossings of the strips do.
    let mut cuts: Vec<f64> = vec![];
    let [lo, hi] = base.axes().0.domain();
    let own = inner_knots(base.axes().0)
        .into_iter()
        .map(|k| (k - lo) / (hi - lo));
    let changes = matches.iter().flat_map(|m| {
        m.changes()
            .into_iter()
            .map(|j| m.segments[j].side_interval[1])
    });
    let faces = runs.iter().flat_map(|r| inner_knots(r.strip.axes().0));
    for f in changes.chain(own).chain(faces) {
        if cuts.iter().all(|c| (c - f).abs() > SAME_CUT) {
            cuts.push(f);
        }
    }
    cuts.sort_by(f64::total_cmp);
    if cuts.len() + 1 > MAX_CELLS {
        return Err(KnottedSideError::CellLimit {
            cells: cuts.len() + 1,
            limit: MAX_CELLS,
        });
    }
    let orders = cuts
        .iter()
        .map(|f| line_order(&base, matches, prepared, &runs, *f))
        .collect::<Result<Vec<_>, _>>()?;
    let breaks: Vec<f64> = std::iter::once(0.)
        .chain(cuts.iter().copied())
        .chain([1.])
        .collect();
    let last = breaks.len() - 2;

    // Original data of every cell, and all pole counts before any solve.
    let mut cells = vec![];
    for (cell, w) in breaks.windows(2).enumerate() {
        let u = base.axes().0;
        let part = restrict_surface(
            &base,
            [
                [native(u, [0., 1.], w[0]), native(u, [0., 1.], w[1])],
                base.axes().1.domain(),
            ],
        )?;
        let mut sides = vec![];
        for r in &runs {
            let axis = r.strip.axes().0;
            let [a, b] = axis.domain();
            if w[0] < a - SAME_CUT || w[1] > b + SAME_CUT {
                continue;
            }
            let own = [native(axis, [a, b], w[0]), native(axis, [a, b], w[1])];
            let strip = restrict_surface(&r.strip, [own, r.strip.axes().1.domain()])?;
            sides.push((r.side, r.order, strip));
        }
        for r in &ends {
            let first = matches[r.side].candidate_edge == Edge::UMin;
            if cell == if first { 0 } else { last } {
                sides.push((r.side, r.order, r.strip.clone()));
            }
        }
        cells.push(Cell { part, sides });
    }
    let rises = |cell: usize| {
        cell < last
            && cells[cell].sides.iter().any(|(side, order, _)| {
                cells[cell + 1]
                    .sides
                    .iter()
                    .any(|(s, next, _)| s == side && next > order)
            })
    };
    let windows: Vec<usize> = (0..=last).map(|c| 1 + usize::from(rises(c))).collect();
    let mut network_poles = vec![];
    for (cell, n) in windows.iter().enumerate() {
        let poles = cells[cell..cell + n].iter().map(Cell::poles).sum();
        if poles > NETWORK_POLES {
            return Err(KnottedSideError::NetworkBudget {
                cell,
                poles,
                limit: NETWORK_POLES,
            });
        }
        network_poles.push(poles);
    }
    let [p, q] = [base.axes().0.degree(), base.axes().1.degree()];
    let pairs = crate::differential::composed_normal_pairs(p, q)
        .ok_or(NetworkError::Geometry(Error::InvalidInput))?
        * (last + 1);
    if pairs > NORMAL_PAIRS {
        return Err(KnottedSideError::NormalBudget {
            pairs,
            limit: NORMAL_PAIRS,
        });
    }

    let mut solved: Vec<Surface> = vec![];
    for (cell, n) in windows.iter().enumerate() {
        let widths = |k: usize| breaks[k + 1] - breaks[k];
        let start = match solved.last() {
            Some(previous) => Some(extend(
                previous,
                &cells[cell].part,
                widths(cell) / widths(cell - 1),
                orders[cell - 1],
            )?),
            None => None,
        };
        let window = &cells[cell..cell + n];
        let mut surfaces: Vec<Surface> = window.iter().map(|c| c.part.clone()).collect();
        let (mut seams, mut maps) = (vec![], vec![]);
        let at = |patch, edge| EdgeRef { patch, edge };
        for (patch, c) in window.iter().enumerate() {
            for (side, order, strip) in &c.sides {
                surfaces.push(strip.clone());
                seams.push(Seam {
                    a: at(patch, matches[*side].candidate_edge),
                    b: at(surfaces.len() - 1, Edge::VMin),
                    reverse: false,
                    order: *order,
                    // A cell is only a part of the edge fraction in U.
                    widths: match matches[*side].candidate_edge {
                        Edge::UMin | Edge::UMax => [widths(cell + patch), 1.],
                        _ => [1.; 2],
                    },
                });
                maps.push(seam_map(matches[*side].greatest()));
            }
        }
        if *n == 2 {
            seams.push(Seam {
                a: at(0, Edge::UMax),
                b: at(1, Edge::UMin),
                reverse: false,
                order: orders[cell],
                // Equal native speed, so that order means C^order in U.
                widths: [widths(cell), widths(cell + 1)],
            });
            maps.push(seam_map(1.));
        }
        // Aligning needs only which edges meet. Its own final check knows no
        // seam scale, so the derivative rows are left to the network below,
        // which checks all of them with their maps.
        let edges: Vec<Seam> = seams.iter().map(|s| Seam { order: 0, ..*s }).collect();
        let aligned = align_mixed_network(&surfaces, &edges)?;
        if aligned.iter().map(|s| s.poles().len()).sum::<usize>() != network_poles[cell] {
            return Err(NetworkError::Validation.into());
        }
        let mut locks = vec![];
        for (patch, s) in aligned.iter().enumerate() {
            let (nu, nv) = (s.axes().0.pole_count(), s.axes().1.pole_count());
            for (i, own) in s.poles().iter().enumerate() {
                let (u, v) = (i % nu, i / nu);
                let rail = v == 0
                    || v + 1 == nv
                    || (u == 0 && cell + patch == 0)
                    || (u + 1 == nu && cell + patch == last);
                let target = if patch >= *n || rail {
                    Some(*own)
                } else if patch == 0 {
                    start.as_ref().and_then(|c| c.get(u)).map(|c| c[v])
                } else {
                    None
                };
                if let Some(target) = target {
                    locks.push(Edit::Pole {
                        patch,
                        u,
                        v,
                        target,
                    });
                }
            }
        }
        let shears = vec![[0.; 2]; seams.len()];
        let network = SplineNetwork::new_variable_shear(aligned, seams, maps, shears, true)?;
        let mut result = network.propose(&locks)?.surfaces;
        solved.push(result.swap_remove(0));
    }

    // Name each cell by its exact edge fractions before the exact join.
    let cells = solved
        .into_iter()
        .zip(breaks.windows(2))
        .map(|(s, w)| {
            let n = s.axes().0.degree();
            Surface::new(
                Axis::new(n, [vec![w[0]; n + 1], vec![w[1]; n + 1]].concat())?,
                s.axes().1.clone(),
                s.poles().to_vec(),
                s.weights().to_vec(),
            )
        })
        .collect::<Result<Vec<_>, Error>>()?;
    let surface = join_strips(cells)?;
    let mut lines = vec![];
    for (f, required) in cuts.iter().zip(orders) {
        let continuity = guaranteed(surface.axes().0, *f);
        if continuity < required {
            return Err(KnottedSideError::InteriorContinuity {
                fraction: *f,
                required,
                available: continuity,
            });
        }
        lines.push(InteriorLine {
            fraction: *f,
            continuity,
        });
    }
    Ok(Solved {
        surface,
        eliminated,
        lines,
        network_poles,
    })
}

/// Exchange U and V. Permutes knots, poles and weights, without arithmetic.
fn exchange(s: &Surface) -> Result<Surface, Error> {
    let (u, v) = s.axes();
    let (nu, nv) = (u.pole_count(), v.pole_count());
    let (mut poles, mut weights) = (vec![], vec![]);
    for k in (0..nu).flat_map(|i| (0..nv).map(move |j| j * nu + i)) {
        poles.push(s.poles()[k]);
        weights.push(s.weights()[k]);
    }
    Surface::new(v.clone(), u.clone(), poles, weights)
}
fn exchange_edge(edge: Edge) -> Edge {
    match edge {
        Edge::UMin => Edge::VMin,
        Edge::UMax => Edge::VMax,
        Edge::VMin => Edge::UMin,
        Edge::VMax => Edge::UMax,
    }
}

/// Solve one patch whose edges cross faces with independent inner knots.
/// Conditions, orders and proofs are those of
/// `match_certified_neighbor_sides`. No order is lowered and no limit raised.
/// Sides with inner knots or several orders lie on V edges or on U edges.
pub fn match_certified_knotted_sides(
    candidate: &Surface,
    matches: &[NeighborSideMatch<'_>],
    normal_direction: Point,
) -> Result<CertifiedKnottedSides, KnottedSideError> {
    let mut used = std::collections::BTreeSet::new();
    if matches.is_empty() || !matches.iter().all(|m| used.insert(m.candidate_edge)) {
        return Err(NetworkError::InvalidInput.into());
    }
    let prepared = matches
        .iter()
        .enumerate()
        .map(|(side, m)| prepare(candidate, m, normal_direction, side))
        .collect::<Result<Vec<_>, _>>()?;

    // These two refusals state that the data need cuts in V.
    let needs_v = |e: &KnottedSideError| {
        matches!(
            e,
            KnottedSideError::TransverseKnots { .. }
                | KnottedSideError::Neighbor(NeighborSideError::MixedOrderLayout { .. })
        )
    };
    let (cut, solved) = match solve_cells(candidate, matches, &prepared) {
        Err(e) if needs_v(&e) => {
            let turned: Vec<_> = matches
                .iter()
                .map(|m| NeighborSideMatch {
                    candidate_edge: exchange_edge(m.candidate_edge),
                    ..*m
                })
                .collect();
            // The exact strips belong to edge fractions, which do not change.
            match solve_cells(&exchange(candidate)?, &turned, &prepared) {
                Err(other) if needs_v(&other) => return Err(e),
                Ok(mut solved) => {
                    solved.surface = exchange(&solved.surface)?;
                    (Direction::V, Ok(solved))
                }
                Err(other) => (Direction::V, Err(other)),
            }
        }
        other => (Direction::U, other),
    };
    let solved = match solved {
        Err(KnottedSideError::Neighbor(NeighborSideError::Match(TrimMatchError::Network(
            NetworkError::Solve(reason),
        )))) => {
            return Err(corner_conflict(candidate, matches, &prepared)?
                .unwrap_or_else(|| NetworkError::Solve(reason).into()))
        }
        other => other?,
    };
    let surface = solved.surface;
    let bound = certify_composed_trim_normal(&surface, normal_direction)?.lower_bound;
    let protected = protected_gap(candidate, &surface)?;
    let sides = matches
        .iter()
        .zip(prepared)
        .enumerate()
        .map(|(side, (m, p))| prove(&surface, m, p.measures, side))
        .collect::<Result<_, _>>()?;
    Ok(CertifiedKnottedSides {
        boundary: TrimMatchedBoundary {
            patch: BoundaryPatch {
                surface,
                projected_normal_lower_bound: bound,
            },
            native_edges: vec![],
            edges: vec![],
            max_protected_edge_gap_mm: protected,
            bridge_regularity: None,
        },
        sides,
        eliminated: solved.eliminated,
        cut,
        lines: solved.lines,
        network_poles: solved.network_poles,
    })
}

/// Derivatives at one corner as `[inward in U][inward in V]`, per unit edge
/// fraction, through total order three.
type CornerJet = [[Point; 4]; 4];

/// The first prescribed corner derivative on which the candidate boundaries
/// and the faces differ. Only called after the solver refused, so it cannot
/// change what is admitted. Total order four, where two G2 sides also meet,
/// is not measured.
fn corner_conflict(
    candidate: &Surface,
    matches: &[NeighborSideMatch<'_>],
    prepared: &[Prepared],
) -> Result<Option<KnottedSideError>, KnottedSideError> {
    let scaled = |j: &crate::Jet, x: f64, y: f64| -> CornerJet {
        std::array::from_fn(|a| {
            std::array::from_fn(|b| {
                if a + b > 3 {
                    return [0.; 3];
                }
                let f = x.powi(a as i32) * y.powi(b as i32);
                j[a][b].map(|c| c * f)
            })
        })
    };
    let (u, v) = candidate.axes();
    for corner in [
        [Edge::UMin, Edge::VMin],
        [Edge::UMax, Edge::VMin],
        [Edge::UMin, Edge::VMax],
        [Edge::UMax, Edge::VMax],
    ] {
        let last = [corner[0] == Edge::UMax, corner[1] == Edge::VMax];
        let inward = last.map(|l| if l { -1. } else { 1. });
        let ([u0, u1], [v0, v1]) = (u.domain(), v.domain());
        let at = candidate.jet(if last[0] { u1 } else { u0 }, if last[1] { v1 } else { v0 })?;
        let rail = scaled(&at, inward[0] * (u1 - u0), inward[1] * (v1 - v0));

        // What each side prescribes here: its order and its inward jet.
        let mut faces = [None, None];
        for (side, (m, p)) in matches.iter().zip(prepared).enumerate() {
            let Some(across) = corner.iter().position(|e| *e == m.candidate_edge) else {
                continue;
            };
            let along = 1 - across;
            let k = if last[along] { m.segments.len() - 1 } else { 0 };
            let axis = p.strips[k].axes().0;
            let j = p.strips[k].jet(axis.domain()[usize::from(last[along])], 0.)?;
            // The strip runs along the edge and away from the patch.
            let own = scaled(&j, inward[along], -m.greatest());
            let jet: CornerJet = if across == 1 {
                own
            } else {
                std::array::from_fn(|a| std::array::from_fn(|b| own[b][a]))
            };
            faces[across] = Some((side, m.segments[k].segment.order, jet));
        }
        for total in 1..=3 {
            for a in 0..=total {
                let b = total - a;
                // A U side prescribes [1..=order][any], a V side [any][1..=order].
                let given = |across: usize| {
                    faces[across]
                        .as_ref()
                        .filter(|f| (1..=f.1).contains(&[a, b][across]))
                };
                let (side, x, against, y) = match (given(0), given(1)) {
                    (Some(f), Some(g)) => (f.0, &f.2, Some(g.0), &g.2),
                    (Some(f), None) if b == 0 => (f.0, &f.2, None, &rail),
                    (None, Some(g)) if a == 0 => (g.0, &g.2, None, &rail),
                    _ => continue,
                };
                let gap_mm = crate::distance(x[a][b], y[a][b]);
                let size = crate::norm(x[a][b]).max(crate::norm(y[a][b])).max(1.);
                if gap_mm <= ROW_JUMP * size {
                    continue;
                }
                let n = crate::cross(x[1][0], x[0][1]);
                let angle = if against.is_some() {
                    let m = crate::cross(y[1][0], y[0][1]);
                    crate::norm(crate::cross(n, m)).atan2(dot(n, m))
                } else {
                    let t = if a > 0 { rail[1][0] } else { rail[0][1] };
                    dot(n, t).abs().atan2(crate::norm(crate::cross(n, t)))
                };
                return Ok(Some(KnottedSideError::CornerIncompatible {
                    corner,
                    side,
                    against,
                    derivative: [a, b],
                    gap_mm,
                    angle_deg: angle.to_degrees(),
                }));
            }
        }
    }
    Ok(None)
}

/// Whole-domain directed position bound of the four original rails.
fn protected_gap(a: &Surface, b: &Surface) -> Result<f64, KnottedSideError> {
    segmented_trim::protected_rail_gap(a, b).ok_or_else(|| NetworkError::Validation.into())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn protected_rational_rail_cannot_hide_between_stations() {
        let axis = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
        let make = |w| {
            Surface::new(
                axis.clone(),
                axis.clone(),
                vec![[0., 0., 0.], [1e-6, 0., 0.], [0., 1., 0.], [1e-6, 1., 0.]],
                vec![w, 1., w, 1.],
            )
            .unwrap()
        };
        let (a, b) = (make(1e-8), make(2e-8));
        let p = a.jet_ordered(1e-8, 0., 0).unwrap()[0][0];
        let q = b.jet_ordered(1e-8, 0., 0).unwrap()[0][0];
        assert!(crate::distance(p, q) > 1.6e-7);
        assert!(protected_gap(&a, &b).is_err());
    }

    #[test]
    fn protected_rails_preserve_near_knots_and_distinct_native_domains() {
        let v = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
        let make = |domain: [f64; 2], knot: f64, z: f64| {
            let [l, r] = domain;
            let u = Axis::new(1, vec![l, l, knot, r, r]).unwrap();
            let x = (knot - l) / (r - l);
            Surface::new(
                u,
                v.clone(),
                vec![
                    [0., 0., 0.],
                    [x, 0., z],
                    [1., 0., 0.],
                    [0., 1., 0.],
                    [x, 1., z],
                    [1., 1., 0.],
                ],
                vec![1.; 6],
            )
            .unwrap()
        };
        let a = make([0., 1.], 0.5, 0.);
        let b = make([0., 1.], 0.5_f64.next_up(), 0.);
        let c = make([2., 6.], 4.0_f64.next_up(), 0.);
        assert!(protected_gap(&a, &b).unwrap() < 1e-10);
        assert!(protected_gap(&a, &c).unwrap() < 1e-10);
        let moved = make([2., 6.], 4.0_f64.next_up(), 2e-8);
        assert!(protected_gap(&a, &moved).is_err());
    }

    /// Knots are removed only if they carry nothing. A change far below the
    /// position gate keeps them.
    #[test]
    fn only_redundant_knots_are_eliminated() {
        let axis = |d: usize| Axis::new(d, [vec![0.; d + 1], vec![1.; d + 1]].concat()).unwrap();
        let poles = (0..8)
            .map(|i| {
                [
                    (i % 4) as f64 * 30.,
                    (i / 4) as f64 * 50.,
                    (i * i % 5) as f64,
                ]
            })
            .collect();
        let weights = vec![1., 0.8, 0.9, 1., 1., 0.8, 0.9, 1.];
        let s = Surface::new(axis(3), axis(1), poles, weights).unwrap();
        let mut knotted = s.clone();
        for t in [0.3, 0.3, 0.7] {
            knotted = insert_knot(&knotted, Direction::U, t).unwrap();
        }
        let (reduced, count, deviation) = eliminate(&knotted).unwrap();
        assert_eq!((count, reduced.axes().0), (3, s.axes().0));
        assert!(deviation < 1e-12);
        let mut q = knotted.poles().to_vec();
        q[2][2] += 1e-9;
        let (u, v) = knotted.axes();
        let moved = Surface::new(u.clone(), v.clone(), q, knotted.weights().to_vec()).unwrap();
        let (kept, _, _) = eliminate(&moved).unwrap();
        assert!(inner_knots(kept.axes().0).contains(&0.3));
    }
}
