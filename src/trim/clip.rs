//! Clip paired intersection branches to the material of two trimmed faces.
//!
//! Crossings of a branch with a curved outline are isolated in UV, then
//! solved on the original geometry: the point of the original outline arc
//! that lies on the other original support. The paired UV approximation is
//! only a starting guess. Outlines of both faces meeting the branch at one
//! point are joined only at rounding level, never by a tolerance.
use super::{
    arc_box, arrange_free_region, arrangement::on_domain_side, boxes_separated,
    partition::validate_pair_with_proof, ArrangementCut, ArrangementError, CutEnd, Error,
    FaceArrangement, FreeTrimRegion, OutlineContact, PairedFreeTrimPartitionError, TrimLocation,
    TrimSegment, Uv, UvCurve,
};
use crate::intersection::LiftProof;
use crate::{cross, distance, intersection::PairedPcurveSegment, norm, nurbs::Axis, Point};

/// Normalized parameter gap below which two events need a joint solution.
const JOINT_REACH: f64 = 1e-6;
/// Residual limit of a crossing, matching the branch station tolerance.
const STATION_MM: f64 = 1e-9;
/// Largest accepted move from the UV guess to the solved point.
const MAX_MOVE: f64 = 1e-6;
const MAX_CROSSINGS: usize = 64;
const MAX_DEPTH: usize = 48;

#[derive(Clone, Debug, PartialEq)]
pub enum ClipError {
    InvalidInput,
    Geometry(Error),
    /// The supplied spans, or clipped spans, fail their certificate.
    Pair(PairedFreeTrimPartitionError),
    /// Tangent, coincident or otherwise unresolved outline contact.
    UnresolvedCrossing {
        side: usize,
        segment: TrimSegment,
    },
    /// Contacts too close to order and not provably one point, including a
    /// crossing at an outline vertex.
    AmbiguousContact {
        parameter: f64,
    },
    /// The solved crossing is not where the certified branch crosses.
    CrossingMismatch {
        side: usize,
        segment: TrimSegment,
        gap_mm: f64,
    },
    /// The branch runs along an outline instead of crossing it.
    AlongOutline {
        side: usize,
        parameter: f64,
    },
    Budget,
}
impl std::fmt::Display for ClipError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "paired branch clip: {self:?}")
    }
}
impl std::error::Error for ClipError {}
impl From<Error> for ClipError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ClippedEnd {
    /// Paired native UV, A then B.
    pub uv: [f64; 4],
    /// The outline met on each side; None if the end is inside that face.
    pub contacts: [Option<OutlineContact>; 2],
    /// Distance between the two original supports at this end.
    pub gap_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct ClippedBranch {
    pub closed: bool,
    pub segments: Vec<PairedPcurveSegment>,
    pub ends: Option<[ClippedEnd; 2]>,
}
impl ClippedBranch {
    /// Replace one side's coordinates at one end by a vertex already known
    /// to be the same topological point, then certify the spans again.
    pub(crate) fn with_end_uv(
        &self,
        regions: [&FreeTrimRegion; 2],
        end: usize,
        side: usize,
        uv: Uv,
        tolerance_mm: f64,
    ) -> Result<Self, ClipError> {
        let mut out = self.clone();
        let Some(ends) = &mut out.ends else {
            return Err(ClipError::InvalidInput);
        };
        let own = &mut ends[end].uv;
        (own[2 * side], own[2 * side + 1]) = (uv[0], uv[1]);
        let n = out.segments.len();
        let s = &mut out.segments[if end == 0 { 0 } else { n - 1 }];
        let c = if side == 0 { &mut s.a } else { &mut s.b };
        let mut p = c.poles().to_vec();
        let (at, near) = if end == 0 { (0, 1) } else { (3, 2) };
        let old = std::mem::replace(&mut p[at], uv);
        p[near] = std::array::from_fn(|k| p[near][k] + (uv[k] - old[k]));
        *c = UvCurve::new(c.axis().clone(), p, c.weights().to_vec())?;
        let curves = [0, 1].map(|k| out.cut(k).curves);
        // This endpoint repair is internal to native shell Boolean. Keep the
        // original Boolean interval certificate on the repaired full spans.
        let evidence = validate_pair_with_proof(
            regions[0],
            regions[1],
            &curves[0],
            &curves[1],
            tolerance_mm,
            LiftProof::BooleanInterval,
        )
        .map_err(ClipError::Pair)?;
        for (s, e) in out.segments.iter_mut().zip(evidence) {
            s.evidence = e;
        }
        Ok(out)
    }
    /// This piece as a cut of A (0) or B (1).
    pub fn cut(&self, side: usize) -> ArrangementCut {
        ArrangementCut {
            curves: self
                .segments
                .iter()
                .map(|s| if side == 0 { s.a.clone() } else { s.b.clone() })
                .collect(),
            ends: self.ends.as_ref().map(|e| {
                [0, 1].map(|i| e[i].contacts[side].map_or(CutEnd::Interior, CutEnd::Outline))
            }),
        }
    }
}

fn split_mid(c: &UvCurve) -> Result<(UvCurve, UvCurve), Error> {
    let [l, r] = c.axis().domain();
    c.split_bezier(l + (r - l) * 0.5)
}
/// Chord direction and half-angle of the cone holding every tangent. For
/// positive weights tangents stay in the cone of the control legs.
fn cone(c: &UvCurve, w: Uv) -> Option<(Uv, f64)> {
    let unit = |p: Uv, q: Uv| {
        let d: Uv = std::array::from_fn(|k| (q[k] - p[k]) / w[k]);
        let n = d[0].hypot(d[1]);
        (n > 0.).then(|| d.map(|x| x / n))
    };
    let p = c.poles();
    let axis = unit(p[0], p[p.len() - 1])?;
    let mut half = 0.0_f64;
    for v in p.windows(2) {
        let d = unit(v[0], v[1])?;
        let a = (axis[0] * d[1] - axis[1] * d[0])
            .atan2(axis[0] * d[0] + axis[1] * d[1])
            .abs();
        half = half.max(a);
    }
    (half < 1.).then_some((axis, half))
}
fn crossing_cones(a: &UvCurve, b: &UvCurve, w: Uv) -> bool {
    let (Some((p, x)), Some((q, y))) = (cone(a, w), cone(b, w)) else {
        return false;
    };
    let angle = (p[0] * q[1] - p[1] * q[0])
        .abs()
        .atan2((p[0] * q[0] + p[1] * q[1]).abs());
    angle > x + y + 1e-7
}

/// All transverse crossings as native parameter pairs. A box pair is
/// dropped only when apart, and accepted only when disjoint tangent cones
/// allow at most one crossing and Newton finds it inside. `slack` extends
/// acceptance past the true end of an open branch, in span fractions.
pub(crate) fn crossings(
    span: &UvCurve,
    arc: &UvCurve,
    bounds: [[f64; 2]; 2],
    slack: [f64; 2],
    arc_slack: f64,
    budget: &mut usize,
) -> Option<Vec<[f64; 2]>> {
    let w = bounds.map(|b| b[1] - b[0]);
    let whole = span.axis().domain();
    let reach = whole[1] - whole[0];
    let mut found: Vec<[f64; 2]> = Vec::new();
    let mut stack = vec![(span.clone(), arc.clone(), 0)];
    while let Some((c, d, depth)) = stack.pop() {
        *budget = budget.checked_sub(1)?;
        if boxes_separated(arc_box(&c, bounds), arc_box(&d, bounds)) {
            continue;
        }
        if crossing_cones(&c, &d, w) {
            let ([l, r], [m, n]) = (c.axis().domain(), d.axis().domain());
            let low = if l == whole[0] { slack[0] * reach } else { 0. };
            let high = if r == whole[1] { slack[1] * reach } else { 0. };
            let (mut s, mut t) = (0.5 * (l + r), 0.5 * (m + n));
            let mut ok = false;
            for _ in 0..24 {
                let (Ok(x), Ok(y)) = (c.jet(s.clamp(l, r)), d.jet(t.clamp(m, n))) else {
                    break;
                };
                let f: Uv = std::array::from_fn(|k| {
                    (y[0][k] + (t - t.clamp(m, n)) * y[1][k]
                        - x[0][k]
                        - (s - s.clamp(l, r)) * x[1][k])
                        / w[k]
                });
                let (u, v) = (
                    std::array::from_fn::<f64, 2, _>(|k| x[1][k] / w[k]),
                    std::array::from_fn::<f64, 2, _>(|k| -y[1][k] / w[k]),
                );
                let det = u[0] * v[1] - u[1] * v[0];
                let (ds, dt) = (
                    (f[0] * v[1] - f[1] * v[0]) / det,
                    (u[0] * f[1] - u[1] * f[0]) / det,
                );
                if !(ds.is_finite() && dt.is_finite()) {
                    break;
                }
                s += ds;
                t += dt;
                if ds.abs() <= 1e-14 * reach.max(s.abs()) && dt.abs() <= 1e-14 * t.abs().max(n - m)
                {
                    ok = true;
                    break;
                }
            }
            let fuzz = 1e-13 * reach.max(l.abs().max(r.abs()));
            let edge = 1e-13 * (n - m).max(m.abs().max(n.abs()));
            let ends = arc.axis().domain();
            let near = arc_slack * (ends[1] - ends[0]);
            let before = if m == ends[0] { near } else { 0. };
            let after = if n == ends[1] { near } else { 0. };
            if ok
                && (l - low - fuzz..=r + high + fuzz).contains(&s)
                && (m - before - edge..=n + after + edge).contains(&t)
            {
                if !found.iter().any(|q| (q[0] - s).abs() <= 1e-9 * reach) {
                    found.push([s, t]);
                }
                continue;
            }
        }
        if depth == MAX_DEPTH {
            return None;
        }
        let size = |b: [[f64; 2]; 2]| b.iter().map(|x| x[1] - x[0]).fold(0., f64::max);
        if size(arc_box(&c, bounds)) >= size(arc_box(&d, bounds)) {
            let (x, y) = split_mid(&c).ok()?;
            stack.push((y, d.clone(), depth + 1));
            stack.push((x, d, depth + 1));
        } else {
            let (x, y) = split_mid(&d).ok()?;
            stack.push((c.clone(), y, depth + 1));
            stack.push((c, x, depth + 1));
        }
    }
    Some(found)
}

impl FreeTrimRegion {
    /// Whether a closed native rectangle lies wholly outside the material:
    /// no outline arc reaches it and its center is outside.
    pub(crate) fn excludes(&self, rect: [[f64; 2]; 2]) -> Result<bool, Error> {
        let center = rect.map(|r| r[0] + (r[1] - r[0]) * 0.5);
        if self.classify(center)? != TrimLocation::Outside {
            return Ok(false);
        }
        let (u, v) = self.surface().axes();
        let bounds = [u.domain(), v.domain()];
        let target = std::array::from_fn(|k| {
            rect[k].map(|x| (x - bounds[k][0]) / (bounds[k][1] - bounds[k][0]))
        });
        for arc in self.loops().iter().flatten() {
            let mut stack = vec![(arc.clone(), 0)];
            while let Some((c, depth)) = stack.pop() {
                if boxes_separated(arc_box(&c, bounds), target) {
                    continue;
                }
                if depth == 10 {
                    return Ok(false);
                }
                let (l, r) = split_mid(&c)?;
                stack.push((l, depth + 1));
                stack.push((r, depth + 1));
            }
        }
        Ok(true)
    }
}

struct Event {
    s: f64,
    contacts: [Option<OutlineContact>; 2],
    uv: [f64; 4],
    gap: f64,
}

struct Clipper<'a> {
    regions: [&'a FreeTrimRegion; 2],
    bounds: [[[f64; 2]; 2]; 2],
    curves: [Vec<UvCurve>; 2],
    closed: bool,
    rounding_mm: f64,
}
fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|k| a[k] - b[k])
}
impl Clipper<'_> {
    fn arc(&self, side: usize, at: TrimSegment) -> &UvCurve {
        &self.regions[side].loops()[at.loop_index][at.segment_index]
    }
    fn locate(&self, s: f64) -> usize {
        let c = &self.curves[0];
        c.partition_point(|x| x.axis().domain()[1] < s)
            .min(c.len() - 1)
    }
    fn uv(&self, side: usize, s: f64) -> Result<Uv, Error> {
        let c = &self.curves[side][self.locate(s)];
        let [l, r] = c.axis().domain();
        c.bezier_point(s.clamp(l, r))
    }
    fn lift(&self, side: usize, uv: Uv) -> Result<[Point; 3], Error> {
        let j = self.regions[side].surface().jet_ordered(uv[0], uv[1], 1)?;
        Ok([j[0][0], j[1][0], j[0][1]])
    }
    /// Lifted original arc position and derivative.
    fn arc_lift(&self, side: usize, c: &UvCurve, t: f64) -> Result<[Point; 2], Error> {
        let j = c.jet(t)?;
        let [p, u, v] = self.lift(side, j[0])?;
        Ok([p, std::array::from_fn(|k| u[k] * j[1][0] + v[k] * j[1][1])])
    }
    fn moved(&self, side: usize, p: Uv, q: Uv) -> f64 {
        let w = self.bounds[side].map(|b| b[1] - b[0]);
        ((p[0] - q[0]) / w[0]).hypot((p[1] - q[1]) / w[1])
    }

    /// Point of one original outline arc on the other original support.
    fn solve_single(
        &self,
        side: usize,
        at: TrimSegment,
        t: f64,
        s: f64,
    ) -> Result<Event, ClipError> {
        let c = self.arc(side, at);
        let other = 1 - side;
        let guess = self.uv(other, s)?;
        let [lo, hi] = c.axis().domain();
        let b = self.bounds[other];
        let value = |t: f64, q: Uv| -> Result<([Point; 2], [Point; 3]), Error> {
            Ok((self.arc_lift(side, c, t)?, self.lift(other, q)?))
        };
        let (mut t, mut q) = (t.clamp(lo, hi), guess);
        let mut now = value(t, q)?;
        let mut gap = distance(now.0[0], now.1[0]);
        for _ in 0..16 {
            let r = sub(now.1[0], now.0[0]);
            let (x, y, z) = (now.0[1], now.1[1].map(|v| -v), now.1[2].map(|v| -v));
            let det = dot(x, cross(y, z));
            let limit = 1e-10 * norm(x) * norm(y) * norm(z);
            if !det.is_finite() || det.abs() <= limit {
                return Err(ClipError::UnresolvedCrossing { side, segment: at });
            }
            let next_t = (t + dot(r, cross(y, z)) / det).clamp(lo, hi);
            let next_q = [
                (q[0] + dot(x, cross(r, z)) / det).clamp(b[0][0], b[0][1]),
                (q[1] + dot(x, cross(y, r)) / det).clamp(b[1][0], b[1][1]),
            ];
            let next = value(next_t, next_q)?;
            let next_gap = distance(next.0[0], next.1[0]);
            if next_gap >= gap {
                break;
            }
            (t, q, now, gap) = (next_t, next_q, next, next_gap);
        }
        let contact = self.contact(side, at, t, s)?;
        let gap = distance(self.lift(side, contact.uv)?[0], now.1[0]);
        if gap > STATION_MM
            || self.moved(side, contact.uv, self.uv(side, s)?) > MAX_MOVE
            || self.moved(other, q, guess) > MAX_MOVE
        {
            return Err(ClipError::CrossingMismatch {
                side,
                segment: at,
                gap_mm: gap,
            });
        }
        let mut contacts = [None; 2];
        contacts[side] = Some(contact);
        let uv = if side == 0 {
            [contact.uv[0], contact.uv[1], q[0], q[1]]
        } else {
            [q[0], q[1], contact.uv[0], contact.uv[1]]
        };
        Ok(Event {
            s,
            contacts,
            uv,
            gap,
        })
    }

    fn contact(
        &self,
        side: usize,
        at: TrimSegment,
        t: f64,
        s: f64,
    ) -> Result<OutlineContact, ClipError> {
        let [lo, hi] = self.arc(side, at).axis().domain();
        let f = (t - lo) / (hi - lo);
        if !(1e-9..=1. - 1e-9).contains(&f) {
            return Err(ClipError::AmbiguousContact { parameter: s });
        }
        Ok(self.regions[side].arc_contact(at.loop_index, at.segment_index, t)?)
    }

    /// One spatial point on an outline arc of each face: three equations in
    /// two arc parameters, so distinct outlines keep a visible residual.
    fn solve_joint(&self, at: [&OutlineContact; 2], s: f64) -> Result<Event, ClipError> {
        let c = [0, 1].map(|k| self.arc(k, at[k].segment));
        let mut t = [at[0].native_parameter, at[1].native_parameter];
        let value = |t: [f64; 2]| -> Result<[[Point; 2]; 2], Error> {
            Ok([self.arc_lift(0, c[0], t[0])?, self.arc_lift(1, c[1], t[1])?])
        };
        let mut now = value(t)?;
        let mut gap = distance(now[0][0], now[1][0]);
        for _ in 0..16 {
            let r = sub(now[1][0], now[0][0]);
            let (x, y) = (now[0][1], now[1][1].map(|v| -v));
            let (xx, xy, yy) = (dot(x, x), dot(x, y), dot(y, y));
            let det = xx * yy - xy * xy;
            if !det.is_finite() || det <= 1e-12 * xx * yy {
                // Parallel outlines still share the point if one arc
                // parameter alone closes the gap.
                break;
            }
            let step = [
                (yy * dot(x, r) - xy * dot(y, r)) / det,
                (xx * dot(y, r) - xy * dot(x, r)) / det,
            ];
            let next: [f64; 2] = std::array::from_fn(|k| {
                let [l, h] = c[k].axis().domain();
                (t[k] + step[k]).clamp(l, h)
            });
            let v = value(next)?;
            let g = distance(v[0][0], v[1][0]);
            if g >= gap {
                break;
            }
            (t, now, gap) = (next, v, g);
        }
        let a = self.contact(0, at[0].segment, t[0], s)?;
        let b = self.contact(1, at[1].segment, t[1], s)?;
        let gap = distance(self.lift(0, a.uv)?[0], self.lift(1, b.uv)?[0]);
        if gap > self.rounding_mm {
            return Err(ClipError::AmbiguousContact { parameter: s });
        }
        Ok(Event {
            s,
            contacts: [Some(a), Some(b)],
            uv: [a.uv[0], a.uv[1], b.uv[0], b.uv[1]],
            gap,
        })
    }

    fn events(&self) -> Result<Vec<Event>, ClipError> {
        let n = self.curves[0].len();
        let range = self.range();
        let mut raw = Vec::new();
        let mut budget = 1 << 20;
        for side in 0..2 {
            let region = self.regions[side];
            for (loop_index, ring) in region.loops().iter().enumerate() {
                for (segment_index, arc) in ring.iter().enumerate() {
                    // The support ends on a domain side: a branch can only
                    // stop there, which its own ends already record.
                    if on_domain_side(region, arc).is_some() {
                        continue;
                    }
                    let segment = TrimSegment {
                        loop_index,
                        segment_index,
                    };
                    for (i, span) in self.curves[side].iter().enumerate() {
                        let slack = [
                            if !self.closed && i == 0 { 1e-9 } else { 0. },
                            if !self.closed && i + 1 == n { 1e-9 } else { 0. },
                        ];
                        let hits = crossings(span, arc, self.bounds[side], slack, 0., &mut budget)
                            .ok_or(ClipError::UnresolvedCrossing { side, segment })?;
                        for [s, t] in hits {
                            let s = s.clamp(range[0], range[1]);
                            raw.push(self.solve_single(side, segment, t, s)?);
                        }
                        if raw.len() > MAX_CROSSINGS * 2 {
                            return Err(ClipError::Budget);
                        }
                    }
                }
            }
        }
        if !self.closed {
            for s in range {
                let uv = [self.uv(0, s)?, self.uv(1, s)?];
                let mut contacts = [None; 2];
                for side in 0..2 {
                    contacts[side] = self.regions[side]
                        .domain_side_contact(uv[side])
                        .map_err(|_| ClipError::AmbiguousContact { parameter: s })?;
                }
                raw.push(Event {
                    s,
                    contacts,
                    uv: [uv[0][0], uv[0][1], uv[1][0], uv[1][1]],
                    gap: distance(self.lift(0, uv[0])?[0], self.lift(1, uv[1])?[0]),
                });
            }
        }
        raw.sort_by(|a, b| a.s.total_cmp(&b.s));
        let reach = JOINT_REACH * (range[1] - range[0]).max(1.);
        let mut out: Vec<Event> = Vec::new();
        for e in raw {
            let Some(prev) = out.last_mut().filter(|p| e.s - p.s <= reach) else {
                out.push(e);
                continue;
            };
            *prev = self.merge(prev, &e, range)?;
        }
        // The same neighbourhood across the parameter seam of a loop.
        if self.closed && out.len() > 1 {
            let (a, b) = (&out[0], &out[out.len() - 1]);
            if (a.s - range[0]) + (range[1] - b.s) <= reach {
                let joined = self.merge(b, a, range)?;
                out.pop();
                out[0] = joined;
            }
        }
        Ok(out)
    }

    fn merge(&self, p: &Event, q: &Event, range: [f64; 2]) -> Result<Event, ClipError> {
        let near = |x: f64, y: f64| {
            let d = (x - y).abs();
            d <= 1e-9 || (self.closed && (range[1] - range[0] - d).abs() <= 1e-9)
        };
        let mut both = [None; 2];
        for side in 0..2 {
            both[side] = match (&p.contacts[side], &q.contacts[side]) {
                // One crossing seen from both spans at a shared joint.
                (Some(x), Some(y)) if x.segment == y.segment && near(p.s, q.s) => Some(*x),
                (Some(_), Some(_)) => return Err(ClipError::AmbiguousContact { parameter: p.s }),
                (x, y) => x.or(*y),
            };
        }
        let s = if !self.closed && (q.s == range[0] || q.s == range[1]) {
            q.s
        } else {
            p.s
        };
        match &both {
            [Some(a), Some(b)] => self.solve_joint([a, b], s),
            // A curved outline met at, but not provably at, a branch end.
            _ if p.contacts.iter().chain(&q.contacts).flatten().count() < 2 => {
                Err(ClipError::AmbiguousContact { parameter: s })
            }
            _ => {
                let keep = if p.gap <= q.gap { p } else { q };
                Ok(Event {
                    s,
                    contacts: keep.contacts,
                    uv: keep.uv,
                    gap: keep.gap,
                })
            }
        }
    }

    fn range(&self) -> [f64; 2] {
        let c = &self.curves[0];
        [c[0].axis().domain()[0], c[c.len() - 1].axis().domain()[1]]
    }

    /// Whether the open parameter interval is inside both materials.
    fn kept(&self, from: f64, to: f64) -> Result<bool, ClipError> {
        let [lo, hi] = self.range();
        let mut keep = true;
        for side in 0..2 {
            let mut seen = None;
            for f in [0.25, 0.5, 0.75] {
                let mut s = from + f * (to - from);
                if s > hi {
                    s -= hi - lo;
                }
                let here = self.regions[side].classify(self.uv(side, s)?)?;
                if here == TrimLocation::Boundary || seen.is_some_and(|x| x != here) {
                    return Err(ClipError::AlongOutline { side, parameter: s });
                }
                seen = Some(here);
            }
            keep &= seen == Some(TrimLocation::Inside);
        }
        Ok(keep)
    }

    /// Branch spans between two parameters, possibly across the loop seam,
    /// with their outer poles placed on the solved events.
    fn piece(&self, from: &Event, to: &Event, wrap: bool) -> Result<[Vec<UvCurve>; 2], ClipError> {
        let [lo, hi] = self.range();
        let windows = if wrap {
            vec![[from.s, hi], [lo, to.s]]
        } else {
            vec![[from.s, to.s]]
        };
        let mut parts: [Vec<UvCurve>; 2] = [vec![], vec![]];
        for [x, y] in windows {
            for i in 0..self.curves[0].len() {
                let [l, r] = self.curves[0][i].axis().domain();
                let (p, q) = (x.max(l), y.min(r));
                // Skip only what is beyond parameter resolution.
                if q - p <= 1e-12 * (r - l) {
                    continue;
                }
                for (side, part) in parts.iter_mut().enumerate() {
                    let mut c = self.curves[side][i].clone();
                    if p > l {
                        c = c.split_bezier(p)?.1;
                    }
                    if q < r {
                        c = c.split_bezier(q)?.0;
                    }
                    part.push(c);
                }
            }
        }
        if parts[0].is_empty() {
            return Err(ClipError::AmbiguousContact { parameter: from.s });
        }
        for (side, part) in parts.iter_mut().enumerate() {
            let n = part.len();
            for (k, e, near) in [(0, from, 1), (n - 1, to, 2)] {
                let c = &part[k];
                let mut p = c.poles().to_vec();
                if p.len() != 4 {
                    return Err(ClipError::InvalidInput);
                }
                let end = if near == 1 { 0 } else { 3 };
                // Moving the neighbouring pole too keeps the end tangent.
                for x in 0..2 {
                    let v = e.uv[2 * side + x];
                    p[near][x] += v - p[end][x];
                    p[end][x] = v;
                }
                part[k] = UvCurve::new(c.axis().clone(), p, c.weights().to_vec())?;
            }
        }
        Ok(parts)
    }
}

/// Continuous parameters and a fresh certificate on the original supports.
fn certify(
    a: &FreeTrimRegion,
    b: &FreeTrimRegion,
    parts: [Vec<UvCurve>; 2],
    tolerance_mm: f64,
    proof: LiftProof,
) -> Result<Vec<PairedPcurveSegment>, ClipError> {
    let mut cursor = 0.;
    let mut out: [Vec<UvCurve>; 2] = [vec![], vec![]];
    for (x, y) in parts[0].iter().zip(&parts[1]) {
        let [l, r] = x.axis().domain();
        let next = cursor + (r - l);
        for (c, o) in [x, y].into_iter().zip(&mut out) {
            let d = c.axis().degree();
            let axis = Axis::new(d, [vec![cursor; d + 1], vec![next; d + 1]].concat())?;
            let mut p = c.poles().to_vec();
            if let Some(prev) = o.last() {
                // Splitting is exact at joints; a loop seam is already equal.
                let at = prev.poles()[prev.poles().len() - 1];
                if at != p[0] {
                    return Err(ClipError::Geometry(Error::ConstraintViolation));
                }
                p[0] = at;
            }
            o.push(UvCurve::new(axis, p, c.weights().to_vec())?);
        }
        cursor = next;
    }
    let evidence = validate_pair_with_proof(a, b, &out[0], &out[1], tolerance_mm, proof)
        .map_err(ClipError::Pair)?;
    let [x, y] = out;
    Ok(x.into_iter()
        .zip(y)
        .zip(evidence)
        .map(|((a, b), evidence)| PairedPcurveSegment { a, b, evidence })
        .collect())
}

/// Parts of one certified branch lying inside both trimmed faces, in branch
/// order. Untouched branches come back whole; an empty list means the
/// branch misses the common material. Each new end is an actual point of an
/// original outline arc on both original supports.
pub fn clip_paired_branch(
    a: &FreeTrimRegion,
    b: &FreeTrimRegion,
    segments: &[PairedPcurveSegment],
    tolerance_mm: f64,
) -> Result<Vec<ClippedBranch>, ClipError> {
    clip_paired_branch_with_proof(a, b, segments, tolerance_mm, LiftProof::Legacy)
}

pub(crate) fn clip_paired_branch_with_proof(
    a: &FreeTrimRegion,
    b: &FreeTrimRegion,
    segments: &[PairedPcurveSegment],
    tolerance_mm: f64,
    proof: LiftProof,
) -> Result<Vec<ClippedBranch>, ClipError> {
    let curves = [
        segments.iter().map(|s| s.a.clone()).collect::<Vec<_>>(),
        segments.iter().map(|s| s.b.clone()).collect::<Vec<_>>(),
    ];
    if curves
        .iter()
        .flatten()
        .any(|c| c.poles().len() != 4 || c.weights().iter().any(|w| *w != 1.))
    {
        return Err(ClipError::InvalidInput);
    }
    let evidence = validate_pair_with_proof(a, b, &curves[0], &curves[1], tolerance_mm, proof)
        .map_err(ClipError::Pair)?;
    for c in &curves {
        if c.windows(2).any(|w| w[0].poles()[3] != w[1].poles()[0]) {
            return Err(ClipError::InvalidInput);
        }
    }
    let loops = |c: &[UvCurve]| c.len() > 2 && c[0].poles()[0] == c[c.len() - 1].poles()[3];
    let closed = loops(&curves[0]);
    if closed != loops(&curves[1]) {
        return Err(ClipError::InvalidInput);
    }
    let scale = [a, b]
        .iter()
        .flat_map(|r| r.surface().poles())
        .flatten()
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    let regions = [a, b];
    let clipper = Clipper {
        regions,
        bounds: regions.map(|r| {
            let (u, v) = r.surface().axes();
            [u.domain(), v.domain()]
        }),
        curves,
        closed,
        rounding_mm: 256. * f64::EPSILON * scale,
    };
    let events = clipper.events()?;
    let [lo, hi] = clipper.range();
    let whole = || {
        segments
            .iter()
            .zip(&evidence)
            .map(|(s, e)| PairedPcurveSegment {
                evidence: *e,
                ..s.clone()
            })
            .collect()
    };
    if closed && events.is_empty() {
        return Ok(if clipper.kept(lo, hi)? {
            vec![ClippedBranch {
                closed: true,
                segments: whole(),
                ends: None,
            }]
        } else {
            vec![]
        });
    }
    let end = |e: &Event| ClippedEnd {
        uv: e.uv,
        contacts: e.contacts,
        gap_mm: e.gap,
    };
    let mut out = Vec::new();
    let steps = if closed {
        events.len()
    } else {
        events.len() - 1
    };
    for i in 0..steps {
        let wrap = i + 1 == events.len();
        let (from, to) = (&events[i], &events[(i + 1) % events.len()]);
        let stop = if wrap { to.s + (hi - lo) } else { to.s };
        if !clipper.kept(from.s, stop)? {
            continue;
        }
        let parts = clipper.piece(from, to, wrap)?;
        out.push(ClippedBranch {
            closed: false,
            segments: certify(a, b, parts, tolerance_mm, proof)?,
            ends: Some([end(from), end(to)]),
        });
    }
    Ok(out)
}

#[derive(Clone, Debug, PartialEq)]
pub enum SideImprint {
    /// No part of any branch lies in the common material.
    Untouched,
    Split(Box<FaceArrangement>),
    /// These (piece, end) pairs stop inside the face. Its division needs
    /// further cuts, from neighbouring faces, so none is reported.
    Incomplete {
        open_ends: Vec<(usize, usize)>,
    },
}

#[derive(Clone, Debug, PartialEq)]
pub enum TrimmedImprintError {
    Clip {
        branch: usize,
        source: ClipError,
    },
    Arrangement {
        side: usize,
        source: ArrangementError,
    },
    StaleSource,
    ReplayMismatch,
}
impl std::fmt::Display for TrimmedImprintError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "trimmed face imprint: {self:?}")
    }
}
impl std::error::Error for TrimmedImprintError {}

/// Result for a pair of trimmed faces. Cut origins in both sides index the
/// same pieces, so shared edges keep one identity.
#[derive(Clone, Debug, PartialEq)]
pub struct TrimmedImprint {
    sources: [FreeTrimRegion; 2],
    branches: Vec<Vec<PairedPcurveSegment>>,
    pieces: Vec<ClippedBranch>,
    sides: [SideImprint; 2],
    tolerance_mm: f64,
}
impl TrimmedImprint {
    pub fn pieces(&self) -> &[ClippedBranch] {
        &self.pieces
    }
    /// Result on A (0) or B (1).
    ///
    /// # Panics
    /// If side is not 0 or 1.
    pub fn side(&self, side: usize) -> &SideImprint {
        &self.sides[side]
    }
    pub fn revalidate(
        &self,
        a: &FreeTrimRegion,
        b: &FreeTrimRegion,
    ) -> Result<Self, TrimmedImprintError> {
        if [a, b] != [&self.sources[0], &self.sources[1]] {
            return Err(TrimmedImprintError::StaleSource);
        }
        let cuts: Vec<_> = self.branches.iter().map(Vec::as_slice).collect();
        let next = imprint_trimmed_faces(a, b, &cuts, self.tolerance_mm)?;
        if &next != self {
            return Err(TrimmedImprintError::ReplayMismatch);
        }
        Ok(next)
    }
}

/// Clip branches to two arbitrary trimmed faces and divide each face whose
/// cuts are complete. A side with loose ends is reported, not guessed.
pub fn imprint_trimmed_faces(
    a: &FreeTrimRegion,
    b: &FreeTrimRegion,
    branches: &[&[PairedPcurveSegment]],
    tolerance_mm: f64,
) -> Result<TrimmedImprint, TrimmedImprintError> {
    let mut pieces = Vec::new();
    for (branch, segments) in branches.iter().enumerate() {
        pieces.extend(
            clip_paired_branch(a, b, segments, tolerance_mm)
                .map_err(|source| TrimmedImprintError::Clip { branch, source })?,
        );
    }
    let side = |side: usize, region: &FreeTrimRegion| {
        if pieces.is_empty() {
            return Ok(SideImprint::Untouched);
        }
        let open_ends: Vec<_> = pieces
            .iter()
            .enumerate()
            .flat_map(|(i, p)| {
                p.ends
                    .iter()
                    .flatten()
                    .enumerate()
                    .filter(|(_, e)| e.contacts[side].is_none())
                    .map(move |(k, _)| (i, k))
            })
            .collect();
        if !open_ends.is_empty() {
            return Ok(SideImprint::Incomplete { open_ends });
        }
        let cuts: Vec<_> = pieces.iter().map(|p| p.cut(side)).collect();
        arrange_free_region(region, &cuts)
            .map(|x| SideImprint::Split(Box::new(x)))
            .map_err(|source| TrimmedImprintError::Arrangement { side, source })
    };
    let sides = [side(0, a)?, side(1, b)?];
    Ok(TrimmedImprint {
        sources: [a.clone(), b.clone()],
        branches: branches.iter().map(|b| b.to_vec()).collect(),
        pieces,
        sides,
        tolerance_mm,
    })
}
