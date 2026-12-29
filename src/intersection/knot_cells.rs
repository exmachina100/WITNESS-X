//! Exact native rational knot cells and complete cell-pair coverage.
//!
//! Cells are homogeneous knot-insertion restrictions of the original
//! support and keep its chart, degree and weights. Their boxes are padded
//! at the scale of the original support, because rounding committed while
//! inserting knots is proportional to the source poles, not to the size
//! of the resulting child. Box overlap is never reported as a root.
use crate::{
    enclosure::{BoundsRelation, RefinedCandidate, SurfaceBounds},
    nurbs::{Axis, Surface},
    refine::restrict_surface,
    Error,
};

const MAX_CELLS: usize = 128;
const MAX_NODES: usize = 65_536;
const MAX_DEPTH: usize = 12;

/// Index of one nonzero original knot span on each axis. Repeated knots
/// contribute no cell. Inventories are ordered V-major, then U.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct KnotCellId {
    pub u: usize,
    pub v: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub struct NativeKnotCell {
    pub id: KnotCellId,
    /// Bit-exact original knot values bounding this cell, U then V.
    pub native_uv: [[f64; 2]; 2],
    /// Rational Bezier restriction, still on the original native chart.
    pub surface: Surface,
    pub bounds: SurfaceBounds,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CellPairScreenOptions {
    pub tolerance_mm: f64,
    /// Shared subdivision budget over all cell pairs.
    pub node_budget: usize,
    pub max_depth: usize,
}
impl Default for CellPairScreenOptions {
    fn default() -> Self {
        Self {
            tolerance_mm: 1e-10,
            node_budget: 16384,
            max_depth: 5,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum CellPairDisposition {
    /// The two whole-cell boxes are apart beyond tolerance.
    SeparatedHull,
    /// Every subdivided box pair is apart beyond tolerance.
    SeparatedSubdivided { nodes: usize },
    /// Search finished to the depth limit; these boxes stay possible.
    Unresolved {
        nodes: usize,
        boxes: Vec<RefinedCandidate>,
    },
    /// Budget ended here. Boxes include all unvisited work of this pair.
    BudgetExhausted { boxes: Vec<RefinedCandidate> },
}
impl CellPairDisposition {
    pub fn separated(&self) -> bool {
        matches!(self, Self::SeparatedHull | Self::SeparatedSubdivided { .. })
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct CellPairRecord {
    pub a: KnotCellId,
    pub b: KnotCellId,
    pub disposition: CellPairDisposition,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CellPairScreenState {
    /// Every original cell pair has a separation record.
    Separated,
    Unresolved,
    BudgetExhausted,
}

/// One record for every original cell pair, A-major. Nothing is dropped.
#[derive(Clone, Debug, PartialEq)]
pub struct CellPairScreen {
    pub state: CellPairScreenState,
    pub a_cells: Vec<NativeKnotCell>,
    pub b_cells: Vec<NativeKnotCell>,
    pub records: Vec<CellPairRecord>,
    pub checked_nodes: usize,
}

pub(super) fn spans(axis: &Axis) -> Vec<[f64; 2]> {
    axis.knots()
        .windows(2)
        .filter(|w| w[0] < w[1])
        .map(|w| [w[0], w[1]])
        .collect()
}

/// Per-axis outward pad covering homogeneous insertion rounding.
///
/// A restriction inserts at most n = 2(pu+pv) knots. Each insertion is a
/// convex combination with weights formed from rounded alpha and rounded
/// homogeneous weights, so one step adds at most a small multiple of
/// eps * scale * weight_ratio and carried weight error grows linearly.
/// Their sum is bounded by the quadratic factor below with ample slack.
/// This is a forward-error allowance, not directed interval arithmetic.
fn source_pad(surface: &Surface) -> Result<[f64; 3], Error> {
    let (u, v) = surface.axes();
    let n = (2 * (u.degree() + v.degree()) + 2) as f64;
    let (lo, hi) = surface
        .weights()
        .iter()
        .fold((f64::INFINITY, 0.0_f64), |(l, h), &w| (l.min(w), h.max(w)));
    let factor = 16. * f64::EPSILON * n * n * (hi / lo);
    let pad: [f64; 3] = std::array::from_fn(|k| {
        let m = surface
            .poles()
            .iter()
            .map(|p| p[k].abs())
            .fold(0., f64::max);
        (factor * m).next_up()
    });
    if pad.iter().all(|x| x.is_finite()) {
        Ok(pad)
    } else {
        Err(Error::InvalidInput)
    }
}

/// All nonzero original knot rectangles as exact rational Bezier cells.
pub fn native_knot_cells(surface: &Surface) -> Result<Vec<NativeKnotCell>, Error> {
    let pad = source_pad(surface)?;
    let us = spans(surface.axes().0);
    let vs = spans(surface.axes().1);
    if us.len() * vs.len() > MAX_CELLS {
        return Err(Error::InvalidInput);
    }
    let mut cells = Vec::with_capacity(us.len() * vs.len());
    for (v, &vr) in vs.iter().enumerate() {
        for (u, &ur) in us.iter().enumerate() {
            let native_uv = [ur, vr];
            let cell = restrict_surface(surface, native_uv)?;
            let (cu, cv) = cell.axes();
            if cu.pole_count() != cu.degree() + 1 || cv.pole_count() != cv.degree() + 1 {
                return Err(Error::ConstraintViolation);
            }
            let bounds = SurfaceBounds::from_surface(&cell)?.padded(pad)?;
            cells.push(NativeKnotCell {
                id: KnotCellId { u, v },
                native_uv,
                surface: cell,
                bounds,
            });
        }
    }
    Ok(cells)
}

fn split(work: RefinedCandidate, scale: [f64; 4]) -> Option<[RefinedCandidate; 2]> {
    let ranges = [work.a_uv[0], work.a_uv[1], work.b_uv[0], work.b_uv[1]];
    // Compare widths relative to each cell, not raw native units.
    let axis = (0..4).max_by(|&i, &j| {
        let w = |k: usize| (ranges[k][1] - ranges[k][0]) / scale[k];
        w(i).total_cmp(&w(j)).then_with(|| j.cmp(&i))
    })?;
    let [lo, hi] = ranges[axis];
    let mid = lo + (hi - lo) * 0.5;
    if mid <= lo || mid >= hi {
        return None;
    }
    let mut pair = [work; 2];
    for (k, w) in pair.iter_mut().enumerate() {
        w.depth += 1;
        let r = if axis < 2 {
            &mut w.a_uv[axis]
        } else {
            &mut w.b_uv[axis - 2]
        };
        r[1 - k] = mid;
    }
    Some(pair)
}

/// Deterministic conservative pruning over every original knot-cell pair.
/// A pair is discarded only with a recorded separation; anything touching,
/// near, or unfinished keeps its original UV boxes. Never proves contact.
pub fn screen_knot_cell_pairs(
    a: &Surface,
    b: &Surface,
    options: CellPairScreenOptions,
) -> Result<CellPairScreen, Error> {
    if !options.tolerance_mm.is_finite()
        || options.tolerance_mm < 0.
        || !(1..=MAX_NODES).contains(&options.node_budget)
        || options.max_depth > MAX_DEPTH
    {
        return Err(Error::InvalidInput);
    }
    let pads = [source_pad(a)?, source_pad(b)?];
    let a_cells = native_knot_cells(a)?;
    let b_cells = native_knot_cells(b)?;
    let mut records = Vec::with_capacity(a_cells.len() * b_cells.len());
    let mut used = 0;
    let mut exhausted = false;
    for ca in &a_cells {
        for cb in &b_cells {
            let disposition = if ca.bounds.relation(&cb.bounds, options.tolerance_mm)?
                == BoundsRelation::Separated
            {
                CellPairDisposition::SeparatedHull
            } else {
                screen_pair(a, b, ca, cb, pads, options, &mut used)?
            };
            exhausted |= matches!(disposition, CellPairDisposition::BudgetExhausted { .. });
            records.push(CellPairRecord {
                a: ca.id,
                b: cb.id,
                disposition,
            });
        }
    }
    let state = if exhausted {
        CellPairScreenState::BudgetExhausted
    } else if records.iter().all(|r| r.disposition.separated()) {
        CellPairScreenState::Separated
    } else {
        CellPairScreenState::Unresolved
    };
    Ok(CellPairScreen {
        state,
        a_cells,
        b_cells,
        records,
        checked_nodes: used,
    })
}

fn screen_pair(
    a: &Surface,
    b: &Surface,
    ca: &NativeKnotCell,
    cb: &NativeKnotCell,
    pads: [[f64; 3]; 2],
    options: CellPairScreenOptions,
    used: &mut usize,
) -> Result<CellPairDisposition, Error> {
    let width = |r: [f64; 2]| r[1] - r[0];
    let scale = [
        width(ca.native_uv[0]),
        width(ca.native_uv[1]),
        width(cb.native_uv[0]),
        width(cb.native_uv[1]),
    ];
    let mut pending = vec![RefinedCandidate {
        a_uv: ca.native_uv,
        b_uv: cb.native_uv,
        depth: 0,
    }];
    let mut boxes = Vec::new();
    let mut nodes = 0;
    while let Some(work) = pending.pop() {
        if *used == options.node_budget {
            boxes.push(work);
            boxes.extend(pending.into_iter().rev());
            return Ok(CellPairDisposition::BudgetExhausted { boxes });
        }
        *used += 1;
        nodes += 1;
        // Always restrict the original support, so error never compounds
        // through a chain of approximate children.
        let bound = |s: &Surface, uv, pad| -> Result<SurfaceBounds, Error> {
            SurfaceBounds::from_surface(&restrict_surface(s, uv)?)?.padded(pad)
        };
        if bound(a, work.a_uv, pads[0])?
            .relation(&bound(b, work.b_uv, pads[1])?, options.tolerance_mm)?
            == BoundsRelation::Separated
        {
            continue;
        }
        if work.depth == options.max_depth {
            boxes.push(work);
            continue;
        }
        match split(work, scale) {
            Some([left, right]) => {
                pending.push(right);
                pending.push(left);
            }
            None => boxes.push(work),
        }
    }
    Ok(if boxes.is_empty() {
        CellPairDisposition::SeparatedSubdivided { nodes }
    } else {
        CellPairDisposition::Unresolved { nodes, boxes }
    })
}
