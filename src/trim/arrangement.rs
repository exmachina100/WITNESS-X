//! Planar arrangement of one existing free region by complete cuts.
//!
//! Outline, hole and cut arcs become edges between exact shared vertices.
//! Faces are the cycles that keep material on their left, so curved
//! outlines, cuts through holes and cuts meeting inside the face need no
//! case-by-case code. Vertices are matched bit for bit: nothing is welded.
//! Every resulting face still passes the existing native region guards.
use super::{
    refined_arc_separation, Error, FreeTrimRegion, ImprintArcOrigin, ImprintArcUse, ImprintFace,
    TrimLocation, TrimSegment, Uv, UvCurve, MAX_VERTICES,
};
use std::collections::BTreeMap;

/// Existing relative UV transversality limit.
const MIN_SINE: f64 = 1e-7;
/// Rounding allowance between an arc evaluated two ways, in units of the
/// native coordinate magnitude. Not a geometric tolerance.
const ROUNDING: f64 = 16. * f64::EPSILON;

/// Exact halvings of a curved arc next to a cut end.
pub(crate) const MAX_REFINEMENT: usize = 8;

/// A point strictly inside one original boundary arc.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OutlineContact {
    pub segment: TrimSegment,
    pub native_parameter: f64,
    /// The shared vertex, used bit for bit by every incident edge.
    pub uv: [f64; 2],
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum CutEnd {
    Outline(OutlineContact),
    /// Must be shared, bit for bit, with an end of another cut.
    Interior,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ArrangementCut {
    pub curves: Vec<UvCurve>,
    /// None for a closed cut.
    pub ends: Option<[CutEnd; 2]>,
}

#[derive(Clone, Debug, PartialEq)]
pub enum ArrangementError {
    InvalidInput,
    Geometry(Error),
    CutDiscontinuous {
        cut: usize,
        segment: usize,
    },
    /// The stated contact is not that point of that original arc.
    EndMismatch {
        cut: usize,
        end: usize,
    },
    /// A contact coincides with an original outline vertex, or two different
    /// contacts cannot be ordered along one arc.
    VertexContact {
        cut: usize,
        end: usize,
    },
    /// An interior end shared with no other cut. No face is inferred.
    DanglingEnd {
        cut: usize,
        end: usize,
        uv: [f64; 2],
    },
    OutsideMaterial {
        cut: usize,
        segment: usize,
        location: TrimLocation,
    },
    /// A cut touches another edge away from a declared shared vertex.
    Contact {
        cut: usize,
        segment: usize,
    },
    NonTransverse {
        uv: [f64; 2],
        normalized_sine: f64,
    },
    /// Both sides of this cut border the same face, so it separates nothing.
    Slit {
        cut: usize,
    },
    InvalidFace {
        face: usize,
        source: Error,
    },
    AreaMismatch {
        relative_gap: f64,
    },
    StaleSource,
    ReplayMismatch,
}
impl std::fmt::Display for ArrangementError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "free region arrangement: {self:?}")
    }
}
impl std::error::Error for ArrangementError {}
impl From<Error> for ArrangementError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}

/// Faces of one arrangement, outer loops counterclockwise and holes
/// clockwise in native UV, with the request kept for exact replay.
#[derive(Clone, Debug, PartialEq)]
pub struct FaceArrangement {
    source: FreeTrimRegion,
    cuts: Vec<ArrangementCut>,
    faces: Vec<ImprintFace>,
}
impl FaceArrangement {
    pub fn faces(&self) -> &[ImprintFace] {
        &self.faces
    }
    pub fn cuts(&self) -> &[ArrangementCut] {
        &self.cuts
    }
    pub fn revalidate(&self, current: &FreeTrimRegion) -> Result<Self, ArrangementError> {
        if current != &self.source {
            return Err(ArrangementError::StaleSource);
        }
        let next = arrange_free_region(current, &self.cuts)?;
        if &next != self {
            return Err(ArrangementError::ReplayMismatch);
        }
        Ok(next)
    }
}

/// Straight arc running along an original domain side.
pub(super) fn on_domain_side(region: &FreeTrimRegion, c: &UvCurve) -> Option<usize> {
    let axes = region.surface().axes();
    let d = [axes.0.domain(), axes.1.domain()];
    let [p, q] = c.poles() else { return None };
    (c.weights()[0] == c.weights()[1])
        .then(|| (0..2).find(|&k| p[k] == q[k] && d[k].contains(&p[k])))
        .flatten()
}

impl FreeTrimRegion {
    /// Signed ring areas in the normalized chart, by quadrature. Rings are
    /// already simple and separated, so only the signs carry topology.
    pub(crate) fn ring_areas(&self) -> Result<Vec<f64>, Error> {
        let chart = Chart::new(self);
        self.loops().iter().map(|r| chart.area(r)).collect()
    }
    pub(crate) fn rings_alternate(&self) -> bool {
        self.ring_areas().is_ok_and(|a| {
            a.iter().all(|x| *x != 0.) && a[1..].iter().all(|x| (*x > 0.) != (a[0] > 0.))
        })
    }
    /// Contact at a native parameter strictly inside one original arc.
    pub fn arc_contact(
        &self,
        loop_index: usize,
        segment_index: usize,
        native_parameter: f64,
    ) -> Result<OutlineContact, Error> {
        let arc = self
            .loops()
            .get(loop_index)
            .and_then(|r| r.get(segment_index))
            .ok_or(Error::InvalidInput)?;
        let (left, _) = arc.split_bezier(native_parameter)?;
        let mut uv = left.poles()[left.poles().len() - 1];
        if let Some(k) = on_domain_side(self, arc) {
            uv[k] = arc.poles()[0][k];
        }
        Ok(OutlineContact {
            segment: TrimSegment {
                loop_index,
                segment_index,
            },
            native_parameter,
            uv,
        })
    }
    /// Contact for a point lying exactly on a straight arc along a domain
    /// side; None if there is no such arc. A vertex hit is an error.
    pub fn domain_side_contact(&self, uv: [f64; 2]) -> Result<Option<OutlineContact>, Error> {
        for (loop_index, ring) in self.loops().iter().enumerate() {
            for (segment_index, c) in ring.iter().enumerate() {
                let Some(k) = on_domain_side(self, c) else {
                    continue;
                };
                let (p, q, x) = (c.poles()[0], c.poles()[1], uv[1 - k]);
                let (p1, q1) = (p[1 - k], q[1 - k]);
                if uv[k] != p[k] || x < p1.min(q1) || x > p1.max(q1) {
                    continue;
                }
                let [lo, hi] = c.axis().domain();
                let native_parameter = lo + (hi - lo) * ((x - p1) / (q1 - p1));
                if x == p1 || x == q1 || native_parameter <= lo || native_parameter >= hi {
                    return Err(Error::ConstraintViolation);
                }
                return Ok(Some(OutlineContact {
                    segment: TrimSegment {
                        loop_index,
                        segment_index,
                    },
                    native_parameter,
                    uv,
                }));
            }
        }
        Ok(None)
    }
}

struct Edge {
    curve: UvCurve,
    origin: ImprintArcOrigin,
    /// Stored curve runs against its origin.
    reversed: bool,
}
type Key = [u64; 2];
/// Edges in face order, each with its direction of use.
pub(crate) type Traversal = Vec<(usize, bool)>;
/// Native parameter, vertex, cut and end index of one outline contact.
type Mark = (f64, Uv, usize, usize);
fn key(p: Uv) -> Key {
    // Adding zero merges the two signed zeros and nothing else.
    p.map(|x| (x + 0.).to_bits())
}
fn first(c: &UvCurve) -> Uv {
    c.poles()[0]
}
fn last(c: &UvCurve) -> Uv {
    c.poles()[c.poles().len() - 1]
}

struct Chart {
    width: Uv,
}
impl Chart {
    fn new(region: &FreeTrimRegion) -> Self {
        let axes = region.surface().axes();
        let d = [axes.0.domain(), axes.1.domain()];
        Self {
            width: d.map(|x| x[1] - x[0]),
        }
    }
    fn unit(&self, d: Uv) -> Result<Uv, Error> {
        let v: Uv = std::array::from_fn(|k| d[k] / self.width[k]);
        let n = v[0].hypot(v[1]);
        if !n.is_finite() || n <= 0. {
            return Err(Error::Singular);
        }
        Ok(v.map(|x| x / n))
    }
    /// Signed area in the normalized chart by composite Gauss quadrature of
    /// Green's integral. Used for orientation and a conservation check.
    fn area(&self, ring: &[UvCurve]) -> Result<f64, Error> {
        const RULE: [(f64, f64); 5] = [
            (0., 128. / 225.),
            (0.538_469_310_105_683_1, 0.478_628_670_499_366_47),
            (-0.538_469_310_105_683_1, 0.478_628_670_499_366_47),
            (0.906_179_845_938_664, 0.236_926_885_056_189_08),
            (-0.906_179_845_938_664, 0.236_926_885_056_189_08),
        ];
        const PARTS: usize = 8;
        let origin = first(&ring[0]);
        let mut sum = 0.;
        for c in ring {
            let [l, r] = c.axis().domain();
            let parts = if c.axis().degree() == 1 { 1 } else { PARTS };
            let h = 0.5 * (r - l) / parts as f64;
            for k in 0..parts {
                for (x, w) in RULE {
                    let j = c.jet(l + h * (2. * k as f64 + 1. + x))?;
                    let p: Uv = std::array::from_fn(|i| (j[0][i] - origin[i]) / self.width[i]);
                    let d: Uv = std::array::from_fn(|i| j[1][i] / self.width[i]);
                    sum += 0.5 * w * h * (p[0] * d[1] - p[1] * d[0]);
                }
            }
        }
        if sum.is_finite() {
            Ok(sum)
        } else {
            Err(Error::Singular)
        }
    }
}

/// Split one original arc at ordered contacts. The poles of a restricted
/// arc are rounded results, so both neighbours take the declared vertex as
/// their end pole after it is checked to be that point up to rounding.
fn split_arc(
    region: &FreeTrimRegion,
    arc: &UvCurve,
    marks: &[Mark],
) -> Result<Vec<UvCurve>, ArrangementError> {
    let axes = region.surface().axes();
    let scale = [axes.0.domain(), axes.1.domain()].map(|d| d[0].abs().max(d[1].abs()));
    let near = |p: Uv, q: Uv| (0..2).all(|k| (p[k] - q[k]).abs() <= ROUNDING * scale[k]);
    let straight = on_domain_side(region, arc);
    let mut out = Vec::with_capacity(marks.len() + 1);
    let mut rest = arc.clone();
    for &(t, uv, cut, end) in marks {
        let (left, right) = rest
            .split_bezier(t)
            .map_err(|_| ArrangementError::VertexContact { cut, end })?;
        if !near(last(&left), uv) || straight.is_some_and(|k| uv[k] != first(arc)[k]) {
            return Err(ArrangementError::EndMismatch { cut, end });
        }
        if uv == first(&left) || uv == last(&right) {
            return Err(ArrangementError::VertexContact { cut, end });
        }
        let with = |c: &UvCurve, at: usize| -> Result<UvCurve, Error> {
            let mut p = c.poles().to_vec();
            p[at] = uv;
            if let Some(k) = straight {
                for q in &mut p {
                    q[k] = uv[k];
                }
            }
            UvCurve::new(c.axis().clone(), p, c.weights().to_vec())
        };
        out.push(with(&left, left.poles().len() - 1)?);
        rest = with(&right, 0)?;
    }
    out.push(rest);
    Ok(out)
}

/// Exact halving of a curved original piece towards its cut ends. The
/// region guards are sufficient conditions on control hulls; near a sharp
/// junction they need a shorter arc, not a weaker test. The image, and all
/// arcs away from junctions, stay as they are.
fn refine_towards(
    c: UvCurve,
    ends: [bool; 2],
    mode: Refinement,
    out: &mut Vec<UvCurve>,
) -> Result<(), Error> {
    let line = c.axis().degree() == 1;
    if mode.level == 0 || (line && !mode.lines) || ends == [false; 2] {
        out.push(c);
        return Ok(());
    }
    let [lo, hi] = c.axis().domain();
    let (mut l, mut r) = c.split_bezier(lo + (hi - lo) * 0.5)?;
    if let Some(k) = (0..2).find(|&k| line && first(&c)[k] == last(&c)[k]) {
        // Halving must not round an arc off a constant-coordinate side.
        for x in [&mut l, &mut r] {
            let mut p = x.poles().to_vec();
            for q in &mut p {
                q[k] = first(&c)[k];
            }
            *x = UvCurve::new(x.axis().clone(), p, x.weights().to_vec())?;
        }
    }
    let next = Refinement {
        level: mode.level - 1,
        ..mode
    };
    refine_towards(l, [ends[0], false], next, out)?;
    refine_towards(r, [false, ends[1]], next, out)
}

/// Halving depth beside cut ends. A shell refines straight arcs too, so
/// both faces of one edge always split into matching pieces.
#[derive(Clone, Copy)]
pub(crate) struct Refinement {
    pub level: usize,
    pub lines: bool,
}

fn check_cut(
    source: &FreeTrimRegion,
    cut: usize,
    c: &ArrangementCut,
) -> Result<(), ArrangementError> {
    if c.curves.is_empty() || c.curves.len() > MAX_VERTICES {
        return Err(ArrangementError::InvalidInput);
    }
    let n = c.curves.len();
    for (segment, x) in c.curves.iter().enumerate() {
        if x.poles().len() != x.axis().degree() + 1 {
            return Err(ArrangementError::InvalidInput);
        }
        if (segment + 1 < n || c.ends.is_none()) && last(x) != first(&c.curves[(segment + 1) % n]) {
            return Err(ArrangementError::CutDiscontinuous { cut, segment });
        }
        let [lo, hi] = x.axis().domain();
        let location = source.classify(x.bezier_point(lo + (hi - lo) * 0.5)?)?;
        if location != TrimLocation::Inside {
            return Err(ArrangementError::OutsideMaterial {
                cut,
                segment,
                location,
            });
        }
    }
    if let Some(ends) = &c.ends {
        for (end, e) in ends.iter().enumerate() {
            let at = if end == 0 {
                first(&c.curves[0])
            } else {
                last(&c.curves[n - 1])
            };
            if let CutEnd::Outline(o) = e {
                if o.uv != at {
                    return Err(ArrangementError::EndMismatch { cut, end });
                }
            }
        }
    }
    Ok(())
}

fn boundary_edges(
    source: &FreeTrimRegion,
    cuts: &[ArrangementCut],
    chart: &Chart,
    mode: Refinement,
) -> Result<(Vec<Edge>, f64), ArrangementError> {
    let mut marks: BTreeMap<(usize, usize), Vec<Mark>> = BTreeMap::new();
    for (cut, c) in cuts.iter().enumerate() {
        for (end, e) in c.ends.iter().flatten().enumerate() {
            if let CutEnd::Outline(o) = e {
                let at = (o.segment.loop_index, o.segment.segment_index);
                source
                    .loops()
                    .get(at.0)
                    .and_then(|r| r.get(at.1))
                    .ok_or(ArrangementError::EndMismatch { cut, end })?;
                marks
                    .entry(at)
                    .or_default()
                    .push((o.native_parameter, o.uv, cut, end));
            }
        }
    }
    let mut edges = Vec::new();
    let mut total = 0.;
    for (loop_index, ring) in source.loops().iter().enumerate() {
        let area = chart.area(ring)?;
        total += area.abs() * if loop_index == 0 { 1. } else { -1. };
        // Material on the left: outline counterclockwise, holes clockwise.
        let reverse = (area > 0.) != (loop_index == 0);
        for (segment_index, arc) in ring.iter().enumerate() {
            let mut here = marks
                .remove(&(loop_index, segment_index))
                .unwrap_or_default();
            here.sort_by(|a, b| a.0.total_cmp(&b.0));
            // Several cuts may meet the outline at one identical vertex.
            here.dedup_by(|b, a| a.0 == b.0 && a.1 == b.1);
            if let Some(w) = here
                .windows(2)
                .find(|w| w[0].0 >= w[1].0 || w[0].1 == w[1].1)
            {
                return Err(ArrangementError::VertexContact {
                    cut: w[1].2,
                    end: w[1].3,
                });
            }
            let pieces = split_arc(source, arc, &here)?;
            let n = pieces.len();
            let mut refined = Vec::with_capacity(n);
            for (i, c) in pieces.into_iter().enumerate() {
                refine_towards(c, [i > 0, i + 1 < n], mode, &mut refined)?;
            }
            for curve in refined {
                edges.push(Edge {
                    curve: if reverse {
                        curve.reversed_bezier()?
                    } else {
                        curve
                    },
                    origin: ImprintArcOrigin::Original(TrimSegment {
                        loop_index,
                        segment_index,
                    }),
                    reversed: reverse,
                });
            }
        }
    }
    Ok((edges, total))
}

/// Divide one region into all faces bounded by its outline, holes and the
/// supplied complete cuts.
///
/// Cuts may end anywhere strictly inside original outline or hole arcs, on
/// domain sides, or at interior points shared bit for bit with other cuts,
/// and may be closed. Cuts must otherwise be disjoint; crossings have to be
/// split into shared vertices first. All or nothing.
///
/// Curved original arcs may be returned in several exact sub-intervals next
/// to a cut end, where the region guards need shorter arcs.
pub fn arrange_free_region(
    source: &FreeTrimRegion,
    cuts: &[ArrangementCut],
) -> Result<FaceArrangement, ArrangementError> {
    check_cuts(source, cuts)?;
    let mut level = 0;
    loop {
        match arrange(
            source,
            cuts,
            Refinement {
                level,
                lines: false,
            },
            &mut false,
        ) {
            Err(ArrangementError::InvalidFace { .. }) if level < MAX_REFINEMENT => level += 1,
            done => return done,
        }
    }
}

fn check_cuts(source: &FreeTrimRegion, cuts: &[ArrangementCut]) -> Result<(), ArrangementError> {
    if cuts.is_empty() || cuts.len() > MAX_VERTICES {
        return Err(ArrangementError::InvalidInput);
    }
    for (i, c) in cuts.iter().enumerate() {
        check_cut(source, i, c)?;
    }
    Ok(())
}

/// One attempt at a stated refinement, for callers coordinating faces.
pub(crate) fn arrange_refined(
    source: &FreeTrimRegion,
    cuts: &[ArrangementCut],
    mode: Refinement,
    cap_exceeded: &mut bool,
) -> Result<FaceArrangement, ArrangementError> {
    *cap_exceeded = false;
    check_cuts(source, cuts)?;
    arrange(source, cuts, mode, cap_exceeded)
}

fn arrange(
    source: &FreeTrimRegion,
    cuts: &[ArrangementCut],
    mode: Refinement,
    cap_exceeded: &mut bool,
) -> Result<FaceArrangement, ArrangementError> {
    use ArrangementError::*;
    let chart = Chart::new(source);
    let (mut edges, whole) = boundary_edges(source, cuts, &chart, mode)?;
    let boundary = edges.len();
    for (branch, c) in cuts.iter().enumerate() {
        for (segment, curve) in c.curves.iter().enumerate() {
            edges.push(Edge {
                curve: curve.clone(),
                origin: ImprintArcOrigin::Cut { branch, segment },
                reversed: false,
            });
        }
    }
    let name = |e: usize| match edges[e].origin {
        ImprintArcOrigin::Cut { branch, segment } => (branch, segment),
        ImprintArcOrigin::Original(_) => unreachable!("cut edges follow boundary edges"),
    };
    // Directions leaving each vertex: (edge, leaves along its own sense).
    let mut at: BTreeMap<Key, Vec<(usize, bool, Uv)>> = BTreeMap::new();
    for (i, e) in edges.iter().enumerate() {
        let [l, r] = e.curve.axis().domain();
        let out = chart.unit(e.curve.jet(l)?[1])?;
        let back = chart.unit(e.curve.jet(r)?[1].map(|x| -x))?;
        at.entry(key(first(&e.curve)))
            .or_default()
            .push((i, true, out));
        at.entry(key(last(&e.curve)))
            .or_default()
            .push((i, false, back));
    }
    for (cut, c) in cuts.iter().enumerate() {
        for end in 0..2 * usize::from(c.ends.is_some()) {
            let uv = if end == 0 {
                first(&c.curves[0])
            } else {
                last(&c.curves[c.curves.len() - 1])
            };
            if at[&key(uv)].len() < 2 {
                return Err(DanglingEnd { cut, end, uv });
            }
        }
    }
    for (k, v) in at.iter().filter(|(_, v)| v.len() > 2) {
        for (i, a) in v.iter().enumerate() {
            for b in &v[..i] {
                let sine = a.2[0] * b.2[1] - a.2[1] * b.2[0];
                let cosine = a.2[0] * b.2[0] + a.2[1] * b.2[1];
                if cosine > 0. && sine.abs() <= MIN_SINE {
                    return Err(NonTransverse {
                        uv: k.map(f64::from_bits),
                        normalized_sine: sine.abs(),
                    });
                }
            }
        }
    }
    let successor = |e: usize, forward: bool| -> Option<(usize, bool)> {
        let c = &edges[e].curve;
        let v = &at[&key(if forward { last(c) } else { first(c) })];
        let (_, _, d) = *v.iter().find(|x| x.0 == e && x.1 != forward)?;
        // First edge clockwise from where we came: tightest left face.
        v.iter()
            .filter(|x| (x.0, x.1) != (e, !forward) && (x.1 || x.0 >= boundary))
            .map(|x| {
                let sine = d[0] * x.2[1] - d[1] * x.2[0];
                let cosine = d[0] * x.2[0] + d[1] * x.2[1];
                ((-sine).atan2(cosine).rem_euclid(std::f64::consts::TAU), x)
            })
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(_, x)| (x.0, x.1))
    };
    let mut used = vec![[false; 2]; edges.len()];
    let mut loops: Vec<Traversal> = Vec::new();
    let mut adjacent = std::collections::BTreeSet::new();
    let mut slit = None;
    for start in (0..edges.len()).flat_map(|e| [(e, true), (e, false)]) {
        if (!start.1 && start.0 < boundary) || used[start.0][usize::from(start.1)] {
            continue;
        }
        let mut ring = Vec::new();
        let mut now = start;
        loop {
            if std::mem::replace(&mut used[now.0][usize::from(now.1)], true) {
                return Err(Geometry(Error::ConstraintViolation));
            }
            if ring.contains(&(now.0, !now.1)) {
                // Reported only if no undeclared contact explains it.
                slit = slit.or(Some(name(now.0).0));
            }
            ring.push(now);
            let next = successor(now.0, now.1).ok_or(Geometry(Error::ConstraintViolation))?;
            adjacent.insert((now.0.min(next.0), now.0.max(next.0)));
            now = next;
            if now == start {
                break;
            }
        }
        loops.push(ring);
    }
    // Any contact between a cut and an edge it does not follow in some face
    // loop is undeclared. Loop neighbours are guarded by the region itself.
    let axes = source.surface().axes();
    let bounds = [axes.0.domain(), axes.1.domain()];
    let mut budget = 1 << 20;
    for i in boundary..edges.len() {
        for j in 0..i {
            if !adjacent.contains(&(j, i))
                && refined_arc_separation(&edges[j].curve, &edges[i].curve, bounds, &mut budget)
                    .is_err()
            {
                let (cut, segment) = name(i);
                return Err(Contact { cut, segment });
            }
        }
    }
    if let Some(cut) = slit {
        return Err(Slit { cut });
    }
    let mut outers = Vec::new();
    let mut inner = Vec::new();
    let mut total = 0.;
    for ring in loops {
        let curves = ring
            .iter()
            .map(|&(e, forward)| {
                if forward {
                    Ok(edges[e].curve.clone())
                } else {
                    edges[e].curve.reversed_bezier()
                }
            })
            .collect::<Result<Vec<_>, _>>()?;
        let area = chart.area(&curves)?;
        total += area;
        if area > 0. {
            outers.push((area, vec![(ring, curves)]));
        } else {
            inner.push((ring, curves));
        }
    }
    let relative_gap = (total - whole).abs() / whole;
    if !relative_gap.is_finite() || relative_gap > 1e-9 {
        return Err(AreaMismatch { relative_gap });
    }
    let plain = outers
        .iter()
        .enumerate()
        .map(|(face, o)| {
            let over = o.1[0].1.len() > MAX_VERTICES;
            FreeTrimRegion::new(source.surface().clone(), o.1[0].1.clone(), vec![]).map_err(
                |source| {
                    if over && matches!(source, Error::InvalidInput) {
                        *cap_exceeded = true;
                    }
                    InvalidFace { face, source }
                },
            )
        })
        .collect::<Result<Vec<_>, _>>()?;
    for hole in inner {
        let p = first(&hole.1[0]);
        let mut owner: Option<usize> = None;
        for (i, region) in plain.iter().enumerate() {
            if region.classify(p)? == TrimLocation::Inside
                && owner.is_none_or(|o| outers[i].0 < outers[o].0)
            {
                owner = Some(i);
            }
        }
        let owner = owner.ok_or(Geometry(Error::ConstraintViolation))?;
        outers[owner].1.push(hole);
    }
    let faces = outers
        .into_iter()
        .enumerate()
        .map(|(face, (_, rings))| {
            let mut arcs = Vec::new();
            let mut curves = Vec::with_capacity(rings.len());
            for (loop_index, (ring, c)) in rings.into_iter().enumerate() {
                for (segment_index, (e, forward)) in ring.into_iter().enumerate() {
                    arcs.push(ImprintArcUse {
                        origin: edges[e].origin,
                        source_span: edges[e].curve.axis().domain(),
                        target: TrimSegment {
                            loop_index,
                            segment_index,
                        },
                        reversed: edges[e].reversed == forward,
                    });
                }
                curves.push(c);
            }
            let over = curves
                .iter()
                .try_fold(0_usize, |n, c| {
                    n.checked_add(c.len()).filter(|v| *v <= MAX_VERTICES)
                })
                .is_none();
            let holes = curves.split_off(1);
            let region =
                FreeTrimRegion::new(source.surface().clone(), curves.swap_remove(0), holes)
                    .map_err(|source| {
                        if over && matches!(source, Error::InvalidInput) {
                            *cap_exceeded = true;
                        }
                        InvalidFace { face, source }
                    })?;
            Ok(ImprintFace { region, arcs })
        })
        .collect::<Result<_, ArrangementError>>()?;
    Ok(FaceArrangement {
        source: source.clone(),
        cuts: cuts.to_vec(),
        faces,
    })
}

/// Whether two arcs share one end vertex and nothing else. Loop neighbours
/// are guarded by the region; opposite edges of a crossing need this test.
/// Near the vertex both control hulls must lie strictly on different sides
/// of the line halving their directions; the far halves must be separated.
fn meet_only_at_vertex(
    a: &UvCurve,
    b: &UvCurve,
    chart: &Chart,
    bounds: [[f64; 2]; 2],
    budget: &mut usize,
) -> Result<bool, Error> {
    let shared: Vec<(bool, bool)> = [(true, true), (true, false), (false, true), (false, false)]
        .into_iter()
        .filter(|&(x, y)| {
            let end = |c: &UvCurve, start| key(if start { first(c) } else { last(c) });
            end(a, x) == end(b, y)
        })
        .collect();
    let [(x, y)] = shared[..] else {
        return Ok(false);
    };
    let from = |c: &UvCurve, start: bool| {
        if start {
            Ok(c.clone())
        } else {
            c.reversed_bezier()
        }
    };
    let (mut a, mut b) = (from(a, x)?, from(b, y)?);
    let v = first(&a);
    for _ in 0..=MAX_REFINEMENT {
        let da = chart.unit(a.jet(a.axis().domain()[0])?[1])?;
        let db = chart.unit(b.jet(b.axis().domain()[0])?[1])?;
        let m = [da[0] - db[0], da[1] - db[1]];
        let side = |c: &UvCurve, s: f64| {
            c.poles()[1..].iter().all(|p| {
                s * (0..2)
                    .map(|k| (p[k] - v[k]) / chart.width[k] * m[k])
                    .sum::<f64>()
                    > 0.
            })
        };
        if side(&a, 1.) && side(&b, -1.) {
            return Ok(true);
        }
        let half = |c: &UvCurve| {
            let [l, r] = c.axis().domain();
            c.split_bezier(l + (r - l) * 0.5)
        };
        let ((na, fa), (nb, fb)) = (half(&a)?, half(&b)?);
        if [(&na, &fb), (&fa, &nb), (&fa, &fb)]
            .into_iter()
            .any(|(p, q)| refined_arc_separation(p, q, bounds, budget).is_err())
        {
            return Ok(false);
        }
        (a, b) = (na, nb);
    }
    Ok(false)
}

/// One region per face with the edges of its rings in order.
pub(crate) type TraversedFace = (FreeTrimRegion, Vec<Traversal>);

/// Coverage/contact/area-proven provisional traversal counts. These are
/// not admitted regions: an over-cap piece or an unassigned hole is never
/// returned as geometry. Every small sibling must already independently
/// satisfy the unchanged region constructor, and every piece is validated
/// again before the final arrangement can succeed.
pub(crate) struct ArrangementCapState {
    pub(crate) rings: Vec<Vec<Traversal>>,
    pub(crate) excess: usize,
    pub(crate) owned_holes: bool,
}

#[derive(Default)]
pub(crate) struct ArrangementDiagnostics {
    pub(crate) pinched: Option<Traversal>,
    pub(crate) over_cap: Option<Traversal>,
    pub(crate) cap_state: Option<ArrangementCapState>,
}

// Record a deterministic integer potential only after the original
// traversal contact/area checks. Before hole ownership is known this is
// an outer-loop lower bound; do not compare it as if owned holes were
// counted. This bounded retry never skips final region validation.
type OuterTraversal = (f64, Vec<(Traversal, Vec<UvCurve>)>);

fn cap_state(
    source: &FreeTrimRegion,
    outers: &[OuterTraversal],
    owned_holes: bool,
) -> Option<ArrangementCapState> {
    let counts: Vec<usize> = outers
        .iter()
        .map(|(_, rings)| {
            if owned_holes {
                rings.iter().map(|(r, _)| r.len()).sum()
            } else {
                rings[0].0.len()
            }
        })
        .collect();
    let excess = counts
        .iter()
        .map(|&n| n.saturating_sub(MAX_VERTICES))
        .sum::<usize>();
    if excess == 0 {
        return None;
    }
    for ((_, rings), count) in outers.iter().zip(counts) {
        if count <= MAX_VERTICES {
            let holes = if owned_holes {
                rings[1..].iter().map(|(_, c)| c.clone()).collect()
            } else {
                vec![]
            };
            FreeTrimRegion::new(source.surface().clone(), rings[0].1.clone(), holes).ok()?;
        }
    }
    let rings = outers
        .iter()
        .map(|(_, r)| {
            if owned_holes {
                r.iter().map(|(t, _)| t.clone()).collect()
            } else {
                vec![r[0].0.clone()]
            }
        })
        .collect();
    Some(ArrangementCapState {
        rings,
        excess,
        owned_holes,
    })
}

/// Divide a region along edges that already meet only at identical end
/// poles. The first `boundary` edges are the complete outline and holes with
/// material on their left; the others are cuts, which may also end at
/// original outline vertices. Contact errors name the edge as `cut`.
/// `pinched` receives a loop that passes one vertex twice, which no single
/// region can represent; the result is then an error.
/// `over_cap` identifies the actual outer traversal only when the unchanged
/// region arc cap would be exceeded. It never substitutes for validation.
pub(crate) fn arrange_edges(
    source: &FreeTrimRegion,
    edges: &[UvCurve],
    boundary: usize,
    diagnostic: &mut ArrangementDiagnostics,
) -> Result<Vec<TraversedFace>, ArrangementError> {
    let chart = Chart::new(source);
    let mut whole = 0.;
    for (i, ring) in source.loops().iter().enumerate() {
        whole += chart.area(ring)?.abs() * if i == 0 { 1. } else { -1. };
    }
    traverse(
        source,
        &chart,
        edges,
        boundary,
        whole,
        &|e| (e, 0),
        diagnostic,
    )
}

fn traverse(
    source: &FreeTrimRegion,
    chart: &Chart,
    edges: &[UvCurve],
    boundary: usize,
    whole: f64,
    name: &dyn Fn(usize) -> (usize, usize),
    diagnostic: &mut ArrangementDiagnostics,
) -> Result<Vec<TraversedFace>, ArrangementError> {
    use ArrangementError::*;
    // Directions leaving each vertex: (edge, leaves along its own sense).
    let mut at: BTreeMap<Key, Vec<(usize, bool, Uv)>> = BTreeMap::new();
    for (i, e) in edges.iter().enumerate() {
        let [l, r] = e.axis().domain();
        let out = chart.unit(e.jet(l)?[1])?;
        let back = chart.unit(e.jet(r)?[1].map(|x| -x))?;
        at.entry(key(first(e))).or_default().push((i, true, out));
        at.entry(key(last(e))).or_default().push((i, false, back));
    }
    for (k, v) in at.iter().filter(|(_, v)| v.len() > 2) {
        for (i, a) in v.iter().enumerate() {
            for b in &v[..i] {
                let sine = a.2[0] * b.2[1] - a.2[1] * b.2[0];
                let cosine = a.2[0] * b.2[0] + a.2[1] * b.2[1];
                if cosine > 0. && sine.abs() <= MIN_SINE {
                    return Err(NonTransverse {
                        uv: k.map(f64::from_bits),
                        normalized_sine: sine.abs(),
                    });
                }
            }
        }
    }
    let successor = |e: usize, forward: bool| -> Option<(usize, bool)> {
        let c = &edges[e];
        let v = &at[&key(if forward { last(c) } else { first(c) })];
        let (_, _, d) = *v.iter().find(|x| x.0 == e && x.1 != forward)?;
        // First edge clockwise from where we came: tightest left face.
        v.iter()
            .filter(|x| (x.0, x.1) != (e, !forward) && (x.1 || x.0 >= boundary))
            .map(|x| {
                let sine = d[0] * x.2[1] - d[1] * x.2[0];
                let cosine = d[0] * x.2[0] + d[1] * x.2[1];
                ((-sine).atan2(cosine).rem_euclid(std::f64::consts::TAU), x)
            })
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(_, x)| (x.0, x.1))
    };
    let mut used = vec![[false; 2]; edges.len()];
    let mut loops: Vec<Traversal> = Vec::new();
    let mut adjacent = std::collections::BTreeSet::new();
    let mut slit = None;
    for start in (0..edges.len()).flat_map(|e| [(e, true), (e, false)]) {
        if (!start.1 && start.0 < boundary) || used[start.0][usize::from(start.1)] {
            continue;
        }
        let mut ring = Vec::new();
        let mut now = start;
        loop {
            if std::mem::replace(&mut used[now.0][usize::from(now.1)], true) {
                return Err(Geometry(Error::ConstraintViolation));
            }
            if ring.contains(&(now.0, !now.1)) {
                // Reported only if no undeclared contact explains it.
                slit = slit.or(Some(name(now.0).0));
            }
            ring.push(now);
            let next = successor(now.0, now.1).ok_or(Geometry(Error::ConstraintViolation))?;
            adjacent.insert((now.0.min(next.0), now.0.max(next.0)));
            now = next;
            if now == start {
                break;
            }
        }
        loops.push(ring);
    }
    // Any contact between a cut and an edge it does not follow in some face
    // loop is undeclared. Loop neighbours are guarded by the region itself.
    let axes = source.surface().axes();
    let bounds = [axes.0.domain(), axes.1.domain()];
    let mut budget = 1 << 20;
    for i in boundary..edges.len() {
        for j in 0..i {
            if !adjacent.contains(&(j, i))
                && refined_arc_separation(&edges[j], &edges[i], bounds, &mut budget).is_err()
                && !meet_only_at_vertex(&edges[j], &edges[i], chart, bounds, &mut budget)?
            {
                let (cut, segment) = name(i);
                return Err(Contact { cut, segment });
            }
        }
    }
    if let Some(cut) = slit {
        return Err(Slit { cut });
    }
    diagnostic.pinched = loops
        .iter()
        .find(|ring| {
            let mut seen = std::collections::BTreeSet::new();
            !ring.iter().all(|&(e, forward)| {
                seen.insert(key(if forward {
                    first(&edges[e])
                } else {
                    last(&edges[e])
                }))
            })
        })
        .cloned();
    let mut outers = Vec::new();
    let mut inner = Vec::new();
    let mut total = 0.;
    for ring in loops {
        let curves = ring
            .iter()
            .map(|&(e, forward)| {
                if forward {
                    Ok(edges[e].clone())
                } else {
                    edges[e].reversed_bezier()
                }
            })
            .collect::<Result<Vec<_>, _>>()?;
        let area = chart.area(&curves)?;
        total += area;
        if area > 0. {
            outers.push((area, vec![(ring, curves)]));
        } else {
            inner.push((ring, curves));
        }
    }
    let relative_gap = (total - whole).abs() / whole;
    if !relative_gap.is_finite() || relative_gap > 1e-9 {
        return Err(AreaMismatch { relative_gap });
    }
    if diagnostic.pinched.is_none() {
        diagnostic.cap_state = cap_state(source, &outers, inner.is_empty());
    }
    let plain = outers
        .iter()
        .enumerate()
        .map(|(face, o)| {
            if o.1[0].0.len() > MAX_VERTICES {
                diagnostic.over_cap = Some(o.1[0].0.clone());
            }
            FreeTrimRegion::new(source.surface().clone(), o.1[0].1.clone(), vec![])
                .map_err(|source| InvalidFace { face, source })
        })
        .collect::<Result<Vec<_>, _>>()?;
    for hole in inner {
        let p = first(&hole.1[0]);
        let mut owner: Option<usize> = None;
        for (i, region) in plain.iter().enumerate() {
            if region.classify(p)? == TrimLocation::Inside
                && owner.is_none_or(|o| outers[i].0 < outers[o].0)
            {
                owner = Some(i);
            }
        }
        let owner = owner.ok_or(Geometry(Error::ConstraintViolation))?;
        outers[owner].1.push(hole);
    }
    if diagnostic.pinched.is_none() {
        diagnostic.cap_state = cap_state(source, &outers, true);
    }
    outers
        .into_iter()
        .enumerate()
        .map(|(face, (_, rings))| {
            let (used, mut curves): (Vec<_>, Vec<_>) = rings.into_iter().unzip();
            if used
                .iter()
                .try_fold(0_usize, |n, r| {
                    n.checked_add(r.len()).filter(|v| *v <= MAX_VERTICES)
                })
                .is_none()
            {
                diagnostic.over_cap = Some(used[0].clone());
            }
            let holes = curves.split_off(1);
            let region =
                FreeTrimRegion::new(source.surface().clone(), curves.swap_remove(0), holes)
                    .map_err(|source| InvalidFace { face, source })?;
            Ok((region, used))
        })
        .collect()
}
