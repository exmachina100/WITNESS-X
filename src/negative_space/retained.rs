//! Clearance of the part of a surface that its trims retain.
//!
//! Each cell of the support is compared with the trim arcs themselves. An
//! arc of positive weights lies in the box of its controls, which halving
//! tightens. If no box reaches a cell, no trim does, and the whole cell is on
//! one side. An arc whose box does not hold a point can be replaced by its
//! chord without changing the winding about that point, so the parity of the
//! chords decides the side. Everything is rounded outward, and a doubt keeps
//! the cell: a cell that may hold a trim must be clear as a whole or be
//! halved, and only points of it that are themselves decided prove a breach.
use super::{
    cartesian, longer, regular, ClearanceCell, ClearanceWitness, Volume, MAX_CLEARANCE_CELLS,
    MAX_HALVINGS, POSITION_MM,
};
use crate::{
    boundary::enclosed::{cell, halves, homogeneous, spans, I},
    nurbs::{Axis, Surface},
    orthogonal::Box3,
    trim::{FreeTrimRegion, TrimSegment, TrimmedSurface},
    Error,
};

/// Twice the width, in parts of the domain, within which `classify` calls a
/// point `Boundary`. Such points count as retained.
const BAND: f64 = 2e-10;
/// Arc pieces kept for one cell, and rounds of halving them.
const MAX_PIECES: usize = 24;
const ROUNDS: usize = 8;
/// Widths of the band at which a cell counts as a sliver along a trim. Slivers
/// come last, because their retained points can hardly be told.
const SLIVER: f64 = 16.;
/// Least part of a cell worth cutting away beside a trim.
const WORTHWHILE: f64 = 0.125;
/// Halvings of one arc while the side of a point is sought.
const MAX_ARC_HALVINGS: usize = 60;

/// A rational surface with the closed loops that bound its retained part.
/// The loops are as their own type has admitted them: simple, disjoint,
/// and holes inside the outer loop. Their direction does not matter.
#[derive(Clone, Debug)]
pub struct RetainedFace<'a> {
    surface: &'a Surface,
    loops: Vec<Vec<Vec<[I; 3]>>>,
}
impl<'a> From<&'a FreeTrimRegion> for RetainedFace<'a> {
    fn from(f: &'a FreeTrimRegion) -> Self {
        let arc = |c: &crate::trim::UvCurve| {
            let w = c.weights().iter().map(|w| I::point(*w));
            let p = c.poles().iter().zip(w);
            p.map(|(p, w)| [I::point(p[0]) * w, I::point(p[1]) * w, w])
                .collect()
        };
        let ring = |r: &Vec<_>| r.iter().map(arc).collect();
        Self {
            surface: f.surface(),
            loops: f.loops().iter().map(ring).collect(),
        }
    }
}
impl<'a> From<&'a TrimmedSurface> for RetainedFace<'a> {
    fn from(f: &'a TrimmedSurface) -> Self {
        let ring = |p: &[[f64; 2]]| {
            let end = |p: &[f64; 2]| [I::point(p[0]), I::point(p[1]), I::point(1.)];
            let next = p.iter().cycle().skip(1);
            p.iter()
                .zip(next)
                .map(|(a, b)| vec![end(a), end(b)])
                .collect()
        };
        let d = f.domain();
        let holes = d.holes().iter().map(|h| ring(h));
        Self {
            surface: f.surface(),
            loops: std::iter::once(ring(d.outer())).chain(holes).collect(),
        }
    }
}

/// What is proved about the signed distance of the whole retained part. It is
/// at least `lower_bound_mm`, and `nearest` bounds it above.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct RetainedClearanceReport {
    pub required_mm: f64,
    pub lower_bound_mm: f64,
    /// Lower bound of distance minus requirement.
    pub lower_margin_mm: f64,
    /// The kept cell with the least lower bound.
    pub cell: ClearanceCell,
    /// One of the trims that may reach that cell. `None` if the cell is
    /// retained as a whole.
    pub trim: Option<TrimSegment>,
    /// The nearest cell corner or center seen that is certainly retained.
    pub nearest: Option<ClearanceWitness>,
    /// Cells used, at most `MAX_CLEARANCE_CELLS`.
    pub cells: usize,
    /// Parts that are certainly trimmed away: whole cells, and strips of other
    /// cells beside a trim.
    pub excluded: usize,
}

#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum RetainedClearanceError {
    Geometry(Error),
    /// More knot cells than one call may use.
    CellLimit {
        cells: usize,
        limit: usize,
    },
    /// `nearest` is a retained point closer than required.
    Breach(Box<RetainedClearanceReport>),
    /// Neither clearance nor a retained breach is proved: contact, a distance
    /// within the position gate of the requirement, a place too close to a
    /// trim, or the cell budget.
    Unresolved(Box<RetainedClearanceReport>),
    /// The distance is proved, but at a corner of a knot cell that may be
    /// retained no nonzero normal is.
    Singular {
        span: [usize; 2],
        uv: [f64; 2],
        report: Box<RetainedClearanceReport>,
    },
}
impl From<Error> for RetainedClearanceError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}

type Rect = [I; 2];

/// A part of one trim arc and a box that holds it.
#[derive(Clone)]
struct Piece {
    at: TrimSegment,
    net: Vec<[I; 3]>,
    hull: Rect,
}
impl Piece {
    fn new(at: TrimSegment, net: Vec<[I; 3]>) -> Option<Self> {
        let point = |h: &[I; 3]| (h[2].lo > 0.).then(|| [h[0].div(h[2]), h[1].div(h[2])]);
        let mut hull = point(net.first()?)?;
        for h in &net {
            let p = point(h)?;
            hull = [0, 1].map(|k| join(hull[k], p[k]));
        }
        Some(Self { at, net, hull })
    }
    fn halves(&self) -> Option<[Self; 2]> {
        let parts = [0, 1, 2].map(|k| {
            let row: Vec<I> = self.net.iter().map(|h| h[k]).collect();
            halves(&row)
        });
        let n = 0..self.net.len();
        let a = n.clone().map(|i| [0, 1, 2].map(|k| parts[k].0[i]));
        let b = n.map(|i| [0, 1, 2].map(|k| parts[k].1[i]));
        Some([
            Self::new(self.at, a.collect())?,
            Self::new(self.at, b.collect())?,
        ])
    }
    fn end(&self, last: bool) -> I {
        let h = if last {
            self.net[self.net.len() - 1]
        } else {
            self.net[0]
        };
        h[1].div(h[2])
    }
}
fn join(a: I, b: I) -> I {
    I {
        lo: a.lo.min(b.lo),
        hi: a.hi.max(b.hi),
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Side {
    Retained,
    Away,
    /// May hold a trim, or not decided.
    Open,
}

struct Trims {
    loops: Vec<Vec<Piece>>,
    /// `BAND` in native units of U and V.
    band: [f64; 2],
}
impl Trims {
    /// Certainly more than the band apart in U or in V?
    fn apart(&self, a: &Rect, b: &Rect) -> bool {
        (0..2).any(|k| (b[k] - a[k]).lo > self.band[k] || (a[k] - b[k]).lo > self.band[k])
    }
    /// The pieces that may reach a rectangle, halved to about its size.
    fn near(&self, r: &Rect, from: &[Piece]) -> Vec<Piece> {
        let mut near: Vec<Piece> = from.to_vec();
        for _ in 0..ROUNDS {
            near.retain(|p| !self.apart(r, &p.hull));
            if near.is_empty() || near.len() > MAX_PIECES {
                break;
            }
            let large = |p: &Piece| {
                (0..2)
                    .any(|k| p.hull[k].hi - p.hull[k].lo > (r[k].hi - r[k].lo + self.band[k]) / 2.)
            };
            if !near.iter().any(large) {
                break;
            }
            let part = |p: Piece| match p.halves() {
                Some(h) if large(&p) => h.to_vec(),
                _ => vec![p],
            };
            near = near.into_iter().flat_map(part).collect();
        }
        near.retain(|p| !self.apart(r, &p.hull));
        near
    }
    /// The side of a rectangle that no trim reaches, by one of its points.
    fn side(&self, r: &Rect) -> Side {
        // A second and a third point serve only if an end of a piece is level
        // with the one before.
        for t in [0.4, 0.57, 0.71] {
            let p = [0, 1].map(|k| (r[k].lo + (r[k].hi - r[k].lo) * t).clamp(r[k].lo, r[k].hi));
            let inside: Option<Vec<bool>> = self.loops.iter().map(|l| encloses(l, p)).collect();
            if let Some(inside) = inside {
                return if inside[0] && !inside[1..].contains(&true) {
                    Side::Retained
                } else {
                    Side::Away
                };
            }
        }
        Side::Open
    }
    fn locate(&self, r: &Rect, from: &[Piece]) -> (Side, Vec<Piece>) {
        let near = self.near(r, from);
        let side = if near.is_empty() {
            self.side(r)
        } else {
            Side::Open
        };
        (side, near)
    }
}
/// Controls on both sides of a place in one direction, U index fastest.
fn split_at(net: &[[I; 4]], [p, q]: [usize; 2], axis: usize, t: I) -> [Vec<[I; 4]>; 2] {
    let s = I::point(1.) - t;
    let (lines, n, step, stride) = if axis == 0 {
        (q, p, 1, p + 1)
    } else {
        (p, q, p + 1, 1)
    };
    let mut out = [net.to_vec(), net.to_vec()];
    for line in 0..=lines {
        let at = |i: usize| line * stride + i * step;
        let mut w: Vec<[I; 4]> = (0..=n).map(|i| net[at(i)]).collect();
        for level in 0..=n {
            out[0][at(level)] = w[0];
            out[1][at(n - level)] = w[n - level];
            for i in 0..n - level {
                w[i] = [0, 1, 2, 3].map(|k| s * w[i][k] + t * w[i + 1][k]);
            }
        }
    }
    out
}
/// Is the point inside the closed loop? `None` if that is not certain.
fn encloses(ring: &[Piece], p: [f64; 2]) -> Option<bool> {
    let mut inside = false;
    let mut stack: Vec<(Piece, usize)> = vec![];
    for arc in ring {
        let mut next = Some((arc.clone(), 0));
        while let Some((c, depth)) = next.take().or_else(|| stack.pop()) {
            let [u, v] = c.hull;
            if v.hi < p[1] || v.lo > p[1] || u.hi < p[0] {
                continue;
            }
            if u.lo > p[0] {
                // The ray toward larger U meets the chord if its ends are on
                // different sides, whatever the slope.
                let above = |y: I| (y.lo > p[1] || y.hi < p[1]).then_some(y.lo > p[1]);
                inside ^= above(c.end(false))? != above(c.end(true))?;
            } else if depth == MAX_ARC_HALVINGS {
                return None;
            } else {
                stack.extend(c.halves()?.map(|h| (h, depth + 1)));
            }
        }
    }
    Some(inside)
}

/// Bounds of the place of x between a and b, from 0 to 1.
fn part_of([a, b]: [f64; 2], x: f64) -> I {
    (I::point(x) - I::point(a)).div(I::point(b) - I::point(a))
}

struct Work {
    net: Vec<[I; 4]>,
    span: [usize; 2],
    fraction: [[f64; 2]; 2],
    halvings: [u32; 2],
    lower: f64,
    near: Vec<Piece>,
    sliver: bool,
    /// Strips dropped from this cell itself.
    cuts: usize,
}

struct Search<'a> {
    spans: [Vec<(usize, f64, f64)>; 2],
    degree: [usize; 2],
    volume: Volume,
    trims: &'a Trims,
    nearest: Option<ClearanceWitness>,
}
impl Search<'_> {
    /// Bounds of an exact place within a span.
    fn native(&self, axis: usize, span: usize, f: f64) -> I {
        let (_, a, b) = self.spans[axis][span];
        let (a, b) = (I::point(a), I::point(b));
        if f == 0. {
            a
        } else if f == 1. {
            b
        } else {
            a + (b - a) * I::point(f)
        }
    }
    fn rounded(&self, axis: usize, span: usize, f: f64) -> f64 {
        let x = self.native(axis, span, f);
        x.lo / 2. + x.hi / 2.
    }
    fn rect(&self, span: [usize; 2], fraction: [[f64; 2]; 2]) -> Rect {
        [0, 1].map(|k| {
            let [a, b] = fraction[k].map(|f| self.native(k, span[k], f));
            join(a, b)
        })
    }
    /// Drop the strips of a cell that lie beside all its trims and are
    /// certainly trimmed away.
    fn cut(&self, w: &mut Work) {
        for (k, high) in [(0, false), (0, true), (1, false), (1, true)] {
            let (_, lo, hi) = self.spans[k][w.span[k]];
            let gap = 2. * self.trims.band[k];
            let reach = w.near.iter().map(|p| p.hull[k]).reduce(join);
            let Some(reach) = reach else { return };
            let x = if high { reach.hi + gap } else { reach.lo - gap };
            let at = (x - lo) / (hi - lo);
            let [a, b] = w.fraction[k];
            let strip = if high { [at, b] } else { [a, at] };
            // False for a place outside the cell or without a number.
            if !(a < at && at < b && strip[1] - strip[0] >= WORTHWHILE * (b - a)) {
                continue;
            }
            let mut fraction = w.fraction;
            fraction[k] = strip;
            let r = self.rect(w.span, fraction);
            if w.near.iter().all(|p| self.trims.apart(&r, &p.hull))
                && self.trims.side(&r) == Side::Away
            {
                w.cuts += 1;
                let parts = split_at(&w.net, self.degree, k, part_of([a, b], at));
                let [low, above] = parts;
                (w.net, w.fraction[k]) = if high {
                    (low, [a, at])
                } else {
                    (above, [at, b])
                };
            }
        }
    }
    fn sliver(&self, w: &Work) -> bool {
        let r = self.rect(w.span, w.fraction);
        !w.near.is_empty() && (0..2).any(|k| r[k].hi - r[k].lo <= SLIVER * self.trims.band[k])
    }
    /// Bound a cell and look at its retained corners. `None` if the cell is
    /// trimmed away.
    fn enter(&mut self, mut w: Work) -> Result<Option<Work>, Error> {
        let r = self.rect(w.span, w.fraction);
        let (side, near) = self.trims.locate(&r, &w.near);
        if side == Side::Away {
            return Ok(None);
        }
        w.near = near;
        if side == Side::Open {
            self.cut(&mut w);
            w.sliver = self.sliver(&w);
        }
        let c = cartesian(&w.net).ok_or(Error::Singular)?;
        let [p, q] = self.degree;
        w.lower = w.lower.max(self.volume.lower(&c, p));
        for (i, j) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
            let p = &c[j * q * (p + 1) + i * p];
            self.witness(&w, side, [w.fraction[0][i], w.fraction[1][j]], p);
        }
        if side == Side::Open {
            // A curved trim can pass near all corners. The center is a surface
            // point too: the last control of the lower quarter.
            let [u, v] = w.fraction.map(|[a, b]| (a + b) / 2.);
            let [half, _] = split_at(&w.net, self.degree, 0, part_of(w.fraction[0], u));
            let [quarter, _] = split_at(&half, self.degree, 1, part_of(w.fraction[1], v));
            let c = cartesian(&quarter).ok_or(Error::Singular)?;
            self.witness(&w, side, [u, v], &c[c.len() - 1]);
        }
        Ok(Some(w))
    }
    /// Take a surface point of a cell as the nearest if it is nearer and
    /// certainly retained.
    fn witness(&mut self, w: &Work, side: Side, fraction: [f64; 2], p: &[I; 3]) {
        let upper = self.volume.distance(p)[1];
        if self.nearest.is_some_and(|n| upper >= n.distance_upper_mm) {
            return;
        }
        let at = [0, 1].map(|k| self.native(k, w.span[k], fraction[k]));
        if side == Side::Retained || self.trims.locate(&at, &w.near).0 == Side::Retained {
            self.nearest = Some(ClearanceWitness {
                span: w.span,
                fraction,
                uv: [0, 1].map(|k| self.rounded(k, w.span[k], fraction[k])),
                distance_upper_mm: upper,
            });
        }
    }
    fn halve(&mut self, w: &Work, axis: usize) -> Result<[Option<Work>; 2], Error> {
        let [a, b] = w.fraction[axis];
        let middle = (a + b) / 2.;
        let [low, high] = split_at(&w.net, self.degree, axis, part_of([a, b], middle));
        let mut part = |net, limits| {
            let mut child = Work {
                net,
                span: w.span,
                fraction: w.fraction,
                halvings: w.halvings,
                lower: w.lower,
                near: w.near.clone(),
                sliver: false,
                cuts: 0,
            };
            child.fraction[axis] = limits;
            child.halvings[axis] += 1;
            self.enter(child)
        };
        Ok([part(low, [a, middle])?, part(high, [middle, b])?])
    }
    fn place(&self, w: &Work) -> Place {
        let cell = ClearanceCell {
            span: w.span,
            fraction: w.fraction,
            uv: [0, 1].map(|k| w.fraction[k].map(|f| self.rounded(k, w.span[k], f))),
        };
        (w.lower, cell, w.near.first().map(|p| p.at))
    }
}
type Place = (f64, ClearanceCell, Option<TrimSegment>);

/// Prove that every retained point of a trimmed face is more than
/// `required_mm` away from the closed volume.
///
/// Places that are trimmed away neither breach nor count. A point that the
/// trim calls `Boundary` is retained. The call does not say whether the volume
/// is inside or outside a body that the face bounds.
pub fn certify_retained_clearance<'a>(
    face: impl Into<RetainedFace<'a>>,
    volume: &Box3,
    required_mm: f64,
) -> Result<RetainedClearanceReport, RetainedClearanceError> {
    if !(required_mm >= 0. && required_mm.is_finite()) {
        return Err(Error::InvalidInput.into());
    }
    let RetainedFace { surface, loops } = face.into();
    let (u, v) = surface.axes();
    let axes = [u, v];
    let all = axes.map(spans);
    let knot_cells = all[0].len() * all[1].len();
    if knot_cells > MAX_CLEARANCE_CELLS {
        return Err(RetainedClearanceError::CellLimit {
            cells: knot_cells,
            limit: MAX_CLEARANCE_CELLS,
        });
    }
    let mut pieces = vec![];
    for (loop_index, ring) in loops.into_iter().enumerate() {
        let arcs = ring.into_iter().enumerate().map(|(segment_index, net)| {
            let at = TrimSegment {
                loop_index,
                segment_index,
            };
            Piece::new(at, net).ok_or(Error::Singular)
        });
        pieces.push(arcs.collect::<Result<Vec<_>, _>>()?);
    }
    let trims = Trims {
        loops: pieces,
        band: axes.map(|a| {
            let [lo, hi] = a.domain();
            (((hi - lo).next_up()) * BAND).next_up()
        }),
    };
    let every: Vec<Piece> = trims.loops.concat();
    let mut search = Search {
        spans: all.clone(),
        degree: axes.map(Axis::degree),
        volume: Volume {
            lo: volume.min(),
            hi: volume.max(),
        },
        trims: &trims,
        nearest: None,
    };
    let gate = (required_mm + POSITION_MM).next_up();
    let mut clear: Option<Place> = None;
    let mut open: Vec<Work> = vec![];
    let mut singular = None;
    let (mut cells, mut excluded) = (0, 0);

    let net = homogeneous(surface, [0.; 3]);
    for (j, vs) in all[1].iter().enumerate() {
        for (i, us) in all[0].iter().enumerate() {
            cells += 1;
            let Some(w) = search.enter(Work {
                net: cell(surface, &net, [*us, *vs]).net,
                span: [i, j],
                fraction: [[0., 1.]; 2],
                halvings: [0; 2],
                lower: f64::NEG_INFINITY,
                near: every.clone(),
                sliver: false,
                cuts: 0,
            })?
            else {
                excluded += 1;
                continue;
            };
            if !w.lower.is_finite() {
                return Err(Error::InvalidInput.into());
            }
            let c = cartesian(&w.net).ok_or(Error::Singular)?;
            for (a, b) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
                let uv = [[us.1, us.2][a], [vs.1, vs.2][b]];
                if singular.is_none()
                    && !regular(&c, search.degree, [a == 1, b == 1])
                    && trims.locate(&uv.map(I::point), &w.near).0 != Side::Away
                {
                    singular = Some(([i, j], uv));
                }
            }
            excluded += w.cuts;
            keep(w, &search, gate, &mut open, &mut clear);
        }
    }

    loop {
        // The least bound first, slivers last.
        let least = |sliver: Option<bool>| {
            let some = (0..open.len()).filter(|i| sliver.is_none_or(|s| s == open[*i].sliver));
            some.min_by(|a, b| open[*a].lower.total_cmp(&open[*b].lower))
        };
        let next = least(Some(false)).or_else(|| least(Some(true)));
        let place = match (least(None), clear) {
            (Some(n), _) => search.place(&open[n]),
            (None, Some(c)) => c,
            // Not reached: a loop encloses area, so some cell is kept.
            (None, None) => return Err(Error::InvalidInput.into()),
        };
        let (lower_bound_mm, cell, trim) = place;
        let report = RetainedClearanceReport {
            required_mm,
            lower_bound_mm,
            lower_margin_mm: (lower_bound_mm - required_mm).next_down(),
            cell,
            trim,
            nearest: search.nearest,
            cells,
            excluded,
        };
        if search
            .nearest
            .is_some_and(|n| n.distance_upper_mm < required_mm)
        {
            return Err(RetainedClearanceError::Breach(report.into()));
        }
        let Some(next) = next else {
            return match singular {
                Some((span, uv)) => Err(RetainedClearanceError::Singular {
                    span,
                    uv,
                    report: report.into(),
                }),
                None => Ok(report),
            };
        };
        if cells + 2 > MAX_CLEARANCE_CELLS {
            return Err(RetainedClearanceError::Unresolved(report.into()));
        }
        // Halve in the direction that raises the bound of what remains more,
        // then in the one that raises either half more, where a half that is
        // trimmed away counts most, or else in the longer one.
        let w = open.swap_remove(next);
        let first = cartesian(&w.net).map_or(0, |c| longer(&c, search.degree));
        let mut best: Option<([f64; 2], [Option<Work>; 2])> = None;
        for axis in [first, 1 - first] {
            if w.halvings[axis] == MAX_HALVINGS {
                continue;
            }
            let parts = search.halve(&w, axis)?;
            let bound = |w: &Option<Work>| w.as_ref().map_or(f64::INFINITY, |w| w.lower);
            let [a, b] = [bound(&parts[0]), bound(&parts[1])];
            let gain = [a.min(b), a.max(b)];
            if best.as_ref().is_none_or(|(g, _)| gain > *g) {
                best = Some((gain, parts));
            }
        }
        let Some((_, parts)) = best else {
            return Err(RetainedClearanceError::Unresolved(report.into()));
        };
        for part in parts {
            cells += 1;
            match part {
                Some(w) => {
                    excluded += w.cuts;
                    keep(w, &search, gate, &mut open, &mut clear)
                }
                None => excluded += 1,
            }
        }
    }
}
fn keep(w: Work, s: &Search, gate: f64, open: &mut Vec<Work>, clear: &mut Option<Place>) {
    if w.lower <= gate {
        open.push(w);
    } else if clear.is_none_or(|(l, ..)| w.lower < l) {
        *clear = Some(s.place(&w));
    }
}
