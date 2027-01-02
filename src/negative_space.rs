//! Designing the invisible: a whole native surface keeps its distance from a
//! protected volume.
//!
//! The volume is a closed axis-aligned box. Distances are signed: positive
//! outside, and inside minus the depth below the nearest face. For a convex
//! body this is the maximum over unit directions n of n.p - h(n), with h the
//! support function of the box. So every direction gives a lower bound.
//!
//! The surface is split at its knots into rational Bezier cells with outward
//! rounded homogeneous controls. Weights are positive, hence every point of a
//! cell is in the hull of its controls, and the least n.P - h(n) over the
//! controls bounds the cell. Cells are halved where that is not enough. No
//! station, mesh or fitted shape takes part. Cell corners are points of the
//! surface, and only they can prove a breach.
use crate::{
    boundary::enclosed::{cell, halves, homogeneous, spans, I, ZERO},
    nurbs::{Axis, Surface},
    orthogonal::Box3,
    Error, Point,
};

mod retained;
pub use retained::{
    certify_retained_clearance, RetainedClearanceError, RetainedClearanceReport, RetainedFace,
};

/// Bezier cells that one call may use, knot cells included. Halving forms at
/// most twice as many, because it tries both directions.
pub const MAX_CLEARANCE_CELLS: usize = 4096;
/// Halvings per direction. Every cell limit is an exact binary64.
const MAX_HALVINGS: u32 = 48;
/// The position gate of the kernel. A clearance within it is undecided.
const POSITION_MM: f64 = 1e-8;
/// Steps of the search for a separating direction. Each gives a valid bound.
const DIRECTIONS: usize = 12;

mod oriented;
pub use oriented::{certify_oriented_clearance, OrientedBox, OrientedBoxError};

/// A part of the surface.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct ClearanceCell {
    /// Nonempty knot span in U and V, counted from zero.
    pub span: [usize; 2],
    /// Exact limits within that span, from 0 to 1.
    pub fraction: [[f64; 2]; 2],
    /// The same limits as native parameters, rounded.
    pub uv: [[f64; 2]; 2],
}

/// A point of the surface.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct ClearanceWitness {
    pub span: [usize; 2],
    /// Exact place within that span.
    pub fraction: [f64; 2],
    /// The same place as native parameters, rounded.
    pub uv: [f64; 2],
    /// Upper bound of its signed distance.
    pub distance_upper_mm: f64,
}

/// What is proved about the signed distance of the whole surface. It lies
/// between `lower_bound_mm` and `nearest.distance_upper_mm`.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct ClearanceReport {
    pub required_mm: f64,
    pub lower_bound_mm: f64,
    /// Lower bound of distance minus requirement. Negative or small values
    /// of a refusal are bounds, not distances.
    pub lower_margin_mm: f64,
    /// The cell with the least lower bound.
    pub cell: ClearanceCell,
    /// The nearest cell corner seen.
    pub nearest: ClearanceWitness,
    /// Cells used.
    pub cells: usize,
}

#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum ClearanceError {
    Geometry(Error),
    /// More knot cells than one call may use.
    CellLimit {
        cells: usize,
        limit: usize,
    },
    /// `nearest` is a point of the surface closer than required.
    Breach(Box<ClearanceReport>),
    /// Neither clearance nor breach is proved: contact, a distance within the
    /// position gate of the requirement, or the cell budget.
    Unresolved(Box<ClearanceReport>),
    /// The distance is proved, but at a corner of a knot cell no nonzero
    /// normal is.
    Singular {
        span: [usize; 2],
        uv: [f64; 2],
        report: Box<ClearanceReport>,
    },
}
impl From<Error> for ClearanceError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}

type Controls = Vec<[I; 3]>;

struct Work {
    net: Vec<[I; 4]>,
    span: [usize; 2],
    fraction: [[f64; 2]; 2],
    halvings: [u32; 2],
    lower: f64,
}

struct Volume {
    lo: Point,
    hi: Point,
}
impl Volume {
    /// Outward bounds of the signed distance of a point, from the distances
    /// to the two faces of every axis.
    fn distance(&self, p: &[I; 3]) -> [f64; 2] {
        let d: [I; 3] = std::array::from_fn(|k| {
            let (a, b) = (I::point(self.lo[k]) - p[k], p[k] - I::point(self.hi[k]));
            I {
                lo: a.lo.max(b.lo),
                hi: a.hi.max(b.hi),
            }
        });
        let signed = |d: [f64; 3]| {
            if d.iter().all(|d| *d <= 0.) {
                let d = d.into_iter().fold(f64::NEG_INFINITY, f64::max);
                I { lo: d, hi: d }
            } else {
                let s = d.iter().filter(|d| **d > 0.);
                s.fold(ZERO, |s, d| s + I::point(*d).sqr()).sqrt()
            }
        };
        [signed(d.map(|d| d.lo)).lo, signed(d.map(|d| d.hi)).hi]
    }
    /// Lower bound of n.p - h(n) for all controls, per length of n.
    fn support(&self, n: Point, controls: &Controls) -> f64 {
        let far: Point = std::array::from_fn(|k| if n[k] > 0. { self.hi[k] } else { self.lo[k] });
        let length = n.iter().fold(ZERO, |s, n| s + I::point(*n).sqr()).sqrt();
        let value = |p: &[I; 3]| {
            let d = (0..3).fold(ZERO, |s, k| s + I::point(n[k]) * (p[k] - I::point(far[k])));
            d.div(length).lo
        };
        controls.iter().map(value).fold(f64::INFINITY, f64::min)
    }
    fn nearest(&self, p: Point) -> Point {
        std::array::from_fn(|k| p[k].clamp(self.lo[k], self.hi[k]))
    }
    /// Lower bound of the signed distance of the hull of the controls.
    fn lower(&self, controls: &Controls, p: usize) -> f64 {
        // The box around the controls.
        let hull: [I; 3] = std::array::from_fn(|k| {
            let c = controls.iter().map(|p| p[k]);
            c.fold(I::point(controls[0][k].lo), |h, c| I {
                lo: h.lo.min(c.lo),
                hi: h.hi.max(c.hi),
            })
        });
        // Each of the two differences falls short of its largest value, as
        // `distance` needs for the lower end.
        let mut best = self.distance(&hull)[0];
        // Walk in the hull toward the volume (Gilbert). Only the directions
        // matter, so this part may round.
        let middle = |p: &[I; 3]| p.map(|c| c.lo / 2. + c.hi / 2.);
        let points: Vec<Point> = controls.iter().map(middle).collect();
        // The normal of a nearly flat cell, for a start.
        let last = points.len() - 1;
        let normal = crate::cross(
            std::array::from_fn(|k| points[last][k] - points[0][k]),
            std::array::from_fn(|k| points[last - p][k] - points[p][k]),
        );
        let scale = normal.iter().fold(0_f64, |s, n| s.max(n.abs()));
        if scale > 0. && scale.is_finite() {
            for sign in [1., -1.] {
                let n = normal.map(|n| sign * n / scale);
                best = best.max(self.support(n, controls));
            }
        }
        let n = points.len() as f64;
        let mut x: Point = std::array::from_fn(|k| points.iter().map(|p| p[k] / n).sum());
        for _ in 0..DIRECTIONS {
            let q = self.nearest(x);
            let d: Point = std::array::from_fn(|k| x[k] - q[k]);
            let scale = d.iter().fold(0_f64, |s, d| s.max(d.abs()));
            if !(scale > 0. && scale.is_finite()) {
                break;
            }
            let d = d.map(|d| d / scale);
            best = best.max(self.support(d, controls));
            let along = |p: &Point| (0..3).map(|k| p[k] * d[k]).sum::<f64>();
            let Some(p) = points.iter().min_by(|a, b| along(a).total_cmp(&along(b))) else {
                break;
            };
            // Nearest point to q on the way to that control.
            let e: Point = std::array::from_fn(|k| (p[k] - x[k]) / scale);
            let size: f64 = e.iter().map(|e| e * e).sum();
            let t = -(0..3).map(|k| e[k] * d[k]).sum::<f64>() / size;
            if !(t > 0. && t.is_finite()) {
                break;
            }
            let t = t.min(1.);
            x = std::array::from_fn(|k| x[k] + t * (p[k] - x[k]));
        }
        best
    }
}

/// Cartesian controls. `None` unless every weight is certainly positive.
fn cartesian(net: &[[I; 4]]) -> Option<Controls> {
    net.iter()
        .map(|h| (h[3].lo > 0.).then(|| [0, 1, 2].map(|k| h[k].div(h[3]))))
        .collect()
}

/// Controls of both halves in one direction, U index fastest.
fn split(net: &[[I; 4]], [p, q]: [usize; 2], axis: usize) -> [Vec<[I; 4]>; 2] {
    let at = |line: usize, i: usize| {
        if axis == 0 {
            line * (p + 1) + i
        } else {
            i * (p + 1) + line
        }
    };
    let (lines, n) = if axis == 0 { (q, p) } else { (p, q) };
    let mut out = [net.to_vec(), net.to_vec()];
    for line in 0..=lines {
        for k in 0..4 {
            let row: Vec<I> = (0..=n).map(|i| net[at(line, i)][k]).collect();
            let (a, b) = halves(&row);
            for i in 0..=n {
                out[0][at(line, i)][k] = a[i];
                out[1][at(line, i)][k] = b[i];
            }
        }
    }
    out
}

/// Direction in which the controls vary more.
fn longer(c: &Controls, [p, q]: [usize; 2]) -> usize {
    let size = |a: usize, b: usize| {
        (0..3)
            .map(|k| (c[b][k].hi - c[a][k].lo).abs())
            .fold(0., f64::max)
    };
    let row = |j: usize| (0..p).map(move |i| (j * (p + 1) + i, 1));
    let column = |i: usize| (0..q).map(move |j| (j * (p + 1) + i, p + 1));
    let sum = |steps: &mut dyn Iterator<Item = (usize, usize)>| {
        steps.map(|(a, step)| size(a, a + step)).sum::<f64>()
    };
    let u = (0..=q).map(|j| sum(&mut row(j))).fold(0., f64::max);
    let v = (0..=p).map(|i| sum(&mut column(i))).fold(0., f64::max);
    usize::from(v > u)
}

/// Is the normal at a corner of a knot cell certainly nonzero? End
/// derivatives of a rational Bezier cell are positive multiples of the
/// first control differences.
fn regular(c: &Controls, [p, q]: [usize; 2], [u, v]: [bool; 2]) -> bool {
    let at = |i: usize, j: usize| {
        let (i, j) = (if u { p - i } else { i }, if v { q - j } else { j });
        c[j * (p + 1) + i]
    };
    let (o, a, b) = (at(0, 0), at(1, 0), at(0, 1));
    let a: [I; 3] = std::array::from_fn(|k| a[k] - o[k]);
    let b: [I; 3] = std::array::from_fn(|k| b[k] - o[k]);
    (0..3).any(|k| {
        let (i, j) = ((k + 1) % 3, (k + 2) % 3);
        let n = a[i] * b[j] - a[j] * b[i];
        n.lo > 0. || n.hi < 0.
    })
}

struct Search<'a> {
    axes: [&'a Axis; 2],
    volume: Volume,
    nearest: Option<ClearanceWitness>,
}
impl Search<'_> {
    fn native(&self, axis: usize, span: usize, f: f64) -> f64 {
        let (_, a, b) = spans(self.axes[axis])[span];
        if f == 1. {
            b
        } else {
            a + (b - a) * f
        }
    }
    /// Bound a cell and look at its corners, which are surface points.
    fn enter(&mut self, mut w: Work) -> Result<(Work, Controls), Error> {
        let c = cartesian(&w.net).ok_or(Error::Singular)?;
        // A part is never nearer than the whole.
        w.lower = w.lower.max(self.volume.lower(&c, self.axes[0].degree()));
        let [p, q] = self.axes.map(Axis::degree);
        for (i, j) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
            let upper = self.volume.distance(&c[j * q * (p + 1) + i * p])[1];
            if self.nearest.is_none_or(|n| upper < n.distance_upper_mm) {
                let fraction = [w.fraction[0][i], w.fraction[1][j]];
                self.nearest = Some(ClearanceWitness {
                    span: w.span,
                    fraction,
                    uv: [0, 1].map(|k| self.native(k, w.span[k], fraction[k])),
                    distance_upper_mm: upper,
                });
            }
        }
        Ok((w, c))
    }
    fn halve(&mut self, w: &Work, axis: usize) -> Result<[Work; 2], Error> {
        let degree = self.axes.map(Axis::degree);
        let [a, b] = w.fraction[axis];
        let middle = (a + b) / 2.;
        let mut part = |net, limits| {
            let mut child = Work {
                net,
                span: w.span,
                fraction: w.fraction,
                halvings: w.halvings,
                lower: w.lower,
            };
            child.fraction[axis] = limits;
            child.halvings[axis] += 1;
            self.enter(child).map(|(child, _)| child)
        };
        let [low, high] = split(&w.net, degree, axis);
        Ok([part(low, [a, middle])?, part(high, [middle, b])?])
    }
    fn place(&self, w: &Work) -> ClearanceCell {
        ClearanceCell {
            span: w.span,
            fraction: w.fraction,
            uv: [0, 1].map(|k| w.fraction[k].map(|f| self.native(k, w.span[k], f))),
        }
    }
}

/// Prove that every point of the untrimmed surface is more than
/// `required_mm` away from the closed volume.
///
/// A refusal carries the proved lower margin, the cell it belongs to and the
/// nearest point seen. A trimmed face of the surface is covered by a proof,
/// but a breach may lie outside its trim. The call does not say whether the
/// volume is inside or outside a body that the surface bounds.
pub fn certify_clearance(
    surface: &Surface,
    volume: &Box3,
    required_mm: f64,
) -> Result<ClearanceReport, ClearanceError> {
    let volume = Volume {
        lo: volume.min(),
        hi: volume.max(),
    };
    certify(
        surface,
        || homogeneous(surface, [0.; 3]),
        volume,
        required_mm,
    )
}

/// The search, for the homogeneous controls of the surface in the frame of the
/// volume. They are formed only for admitted input.
fn certify(
    surface: &Surface,
    net: impl FnOnce() -> Vec<[I; 4]>,
    volume: Volume,
    required_mm: f64,
) -> Result<ClearanceReport, ClearanceError> {
    if !(required_mm >= 0. && required_mm.is_finite()) {
        return Err(Error::InvalidInput.into());
    }
    let (u, v) = surface.axes();
    let (us, vs) = (spans(u), spans(v));
    let knot_cells = us.len() * vs.len();
    if knot_cells > MAX_CLEARANCE_CELLS {
        return Err(ClearanceError::CellLimit {
            cells: knot_cells,
            limit: MAX_CLEARANCE_CELLS,
        });
    }
    let degree = [u.degree(), v.degree()];
    let mut search = Search {
        axes: [u, v],
        volume,
        nearest: None,
    };
    let gate = (required_mm + POSITION_MM).next_up();
    // Cells that are clear, by their least bound, and cells that are not yet.
    let mut clear: Option<(f64, ClearanceCell)> = None;
    let mut open: Vec<Work> = vec![];
    let mut singular = None;
    let mut cells = 0;
    let keep = |w: Work, place: ClearanceCell, open: &mut Vec<Work>, clear: &mut Option<_>| {
        if w.lower <= gate {
            open.push(w);
        } else if clear.is_none_or(|(l, _)| w.lower < l) {
            *clear = Some((w.lower, place));
        }
    };

    let net = net();
    for (j, vs) in vs.iter().enumerate() {
        for (i, us) in us.iter().enumerate() {
            let (w, c) = search.enter(Work {
                net: cell(surface, &net, [*us, *vs]).net,
                span: [i, j],
                fraction: [[0., 1.]; 2],
                halvings: [0; 2],
                lower: f64::NEG_INFINITY,
            })?;
            if !w.lower.is_finite() {
                return Err(Error::InvalidInput.into());
            }
            for (a, b) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
                if singular.is_none() && !regular(&c, degree, [a == 1, b == 1]) {
                    singular = Some(([i, j], [[us.1, us.2][a], [vs.1, vs.2][b]]));
                }
            }
            cells += 1;
            let place = search.place(&w);
            keep(w, place, &mut open, &mut clear);
        }
    }

    loop {
        // The least bound first. It is also the one a breach is under.
        let next = (0..open.len()).min_by(|a, b| open[*a].lower.total_cmp(&open[*b].lower));
        let (lower, place) = match (next.map(|n| &open[n]), clear) {
            (Some(w), _) => (w.lower, search.place(w)),
            (None, Some(c)) => c,
            (None, None) => return Err(Error::InvalidInput.into()),
        };
        let nearest = search.nearest.ok_or(Error::InvalidInput)?;
        let report = ClearanceReport {
            required_mm,
            lower_bound_mm: lower,
            lower_margin_mm: (lower - required_mm).next_down(),
            cell: place,
            nearest,
            cells,
        };
        if nearest.distance_upper_mm < required_mm {
            return Err(ClearanceError::Breach(report.into()));
        }
        let Some(next) = next else {
            return match singular {
                Some((span, uv)) => Err(ClearanceError::Singular {
                    span,
                    uv,
                    report: report.into(),
                }),
                None => Ok(report),
            };
        };
        if cells + 2 > MAX_CLEARANCE_CELLS {
            return Err(ClearanceError::Unresolved(report.into()));
        }
        // Halve in the direction that raises the bound more, or else in the
        // longer one: a straight direction needs no halving near a face, and
        // a cell through the volume gains nothing at first from either.
        let w = open.swap_remove(next);
        let first = cartesian(&w.net).map_or(0, |c| longer(&c, degree));
        let mut best: Option<(f64, [Work; 2])> = None;
        for axis in [first, 1 - first] {
            if w.halvings[axis] == MAX_HALVINGS {
                continue;
            }
            let [a, b] = search.halve(&w, axis)?;
            let gain = a.lower.min(b.lower);
            if best.as_ref().is_none_or(|(g, _)| gain > *g) {
                best = Some((gain, [a, b]));
            }
        }
        let Some((_, children)) = best else {
            return Err(ClearanceError::Unresolved(report.into()));
        };
        for child in children {
            cells += 1;
            let place = search.place(&child);
            keep(child, place, &mut open, &mut clear);
        }
    }
}
