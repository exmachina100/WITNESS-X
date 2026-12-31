//! Booleans of bodies that touch: flush faces, shared edges and corners.
//!
//! Used only when some vertex, edge or face of one body lies on the other
//! within the caller's sewing tolerance. All contacts become shared vertices
//! and shared spans first; faces are then divided along spans that already
//! agree, and each piece is judged inside, outside or on the other body.
//!
//! Coincident faces are admitted only when both supports lie in one plane or
//! have an exactly identical rational support under a proved affine chart.
//! Smooth tangency stays refused, as does
//! any result that would touch itself along an edge or at a point.
//! Every numeric search here only proposes contacts. A missed or wrong one
//! cannot pass the arrangement contact check, classification agreement and
//! the unchanged whole-edge sewing certificate.
use super::{
    measure, pair_branches, uncovered, NativeSolid, Operand, ShellBooleanError,
    ShellBooleanOptions, MIN_SIDE, R,
};
use crate::{
    brep_boolean::{NativeBooleanOperation, NativeBooleanSourceFace},
    cross, distance,
    enclosure::{BoundsRelation, SurfaceBounds},
    intersection::{pullback, validate_paired_pcurves_with_proof, LiftProof, PairedPcurveSegment},
    norm,
    nurbs::{Axis, Surface},
    sewing::{
        sew_closed_native_boolean_region_shell, NativeHoledTrimShell, NativeSewArc, NativeSewFace,
    },
    trim::{
        arrange_edges, crossings, lift_jet, ArrangementError, ClipError, FreeTrimRegion,
        TrimLocation, TrimSegment, UvCurve,
    },
    Error, Point,
};
use std::collections::{BTreeMap, BTreeSet, VecDeque};

type Uv = [f64; 2];
/// Chords per edge for contact search.
const CHORDS: usize = 16;
/// Relative width added around a support so that branches along an outline
/// run through its interior. The bodies differ so that a branch along two
/// flush outlines does not leave both supports at nearly one point.
const MARGIN: [f64; 2] = [0.05, 0.07];
/// Coverage depth where a smooth seam, not a traced branch, explains contact.
const SEAM_DEPTH: [usize; 2] = [20, 40];
const SEAM_STATIONS: usize = 128;
/// Relative overrun at which a crossing beside an arc end still counts; the
/// end vertex itself then decides by distance.
const CROSS_SLACK: f64 = 1e-6;
/// Rounds of adding shared vertices to spans.
const MAX_ROUNDS: usize = 64;
const PROBES: [f64; 3] = [0.25, 0.5, 0.75];

fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn minus(a: Point, b: Point) -> Point {
    std::array::from_fn(|k| a[k] - b[k])
}
fn unit(a: Point) -> Point {
    let n = norm(a);
    a.map(|x| x / n)
}
fn at(c: &UvCurve, f: f64) -> f64 {
    let [l, r] = c.axis().domain();
    if f <= 0. {
        l
    } else if f >= 1. {
        r
    } else {
        l + (r - l) * f
    }
}
fn lift(s: &Surface, uv: Uv) -> Result<Point, Error> {
    Ok(s.jet_ordered(uv[0], uv[1], 0)?[0][0])
}
/// Position and derivative by the normalized parameter.
fn path(s: &Surface, c: &UvCurve, f: f64) -> Result<[Point; 2], Error> {
    let [l, r] = c.axis().domain();
    let j = lift_jet(s, &c.jet(at(c, f))?)?;
    Ok([j[0], j[1].map(|x| x * (r - l))])
}
fn with_ends(c: &UvCurve, a: Uv, b: Uv) -> Result<UvCurve, Error> {
    let mut p = c.poles().to_vec();
    let n = p.len();
    p[0] = a;
    p[n - 1] = b;
    UvCurve::new(c.axis().clone(), p, c.weights().to_vec())
}
/// Exact normalized sub-interval. A coordinate constant on the arc, such as
/// a domain side, stays bitwise constant.
fn restrict(c: &UvCurve, x0: f64, x1: f64) -> Result<UvCurve, Error> {
    let (t0, t1) = (at(c, x0), at(c, x1));
    let mut out = c.clone();
    if x1 < 1. {
        out = out.split_bezier(t1)?.0;
    }
    if x0 > 0. {
        out = out.split_bezier(t0)?.1;
    }
    let mut p = out.poles().to_vec();
    for k in 0..2 {
        let q = c.poles()[0][k];
        if c.poles().iter().all(|x| x[k] == q) {
            p.iter_mut().for_each(|x| x[k] = q);
        }
    }
    UvCurve::new(out.axis().clone(), p, out.weights().to_vec())
}

/// A native point too close to an outline to be decided counts as on it.
fn place(r: &FreeTrimRegion, uv: Uv) -> TrimLocation {
    r.classify(uv).unwrap_or(TrimLocation::Boundary)
}

struct Boxed {
    lo: Point,
    hi: Point,
}
impl Boxed {
    fn new(points: &[Point]) -> Self {
        Self {
            lo: std::array::from_fn(|k| points.iter().map(|p| p[k]).fold(f64::INFINITY, f64::min)),
            hi: std::array::from_fn(|k| {
                points
                    .iter()
                    .map(|p| p[k])
                    .fold(f64::NEG_INFINITY, f64::max)
            }),
        }
    }
    fn near(&self, p: Point, pad: f64) -> bool {
        (0..3).all(|k| self.lo[k] - pad <= p[k] && p[k] <= self.hi[k] + pad)
    }
    fn meets(&self, o: &Self, pad: f64) -> bool {
        (0..3).all(|k| self.lo[k] - pad <= o.hi[k] && o.lo[k] <= self.hi[k] + pad)
    }
}

/// Nearest native point by Gauss-Newton from a coarse grid in every knot
/// cell. A numeric proposal: the caller judges the distance.
fn invert(s: &Surface, p: Point) -> Result<(Uv, f64), Error> {
    let breaks = |a: &Axis| {
        let mut k = a.knots().to_vec();
        k.dedup();
        k
    };
    let (us, vs) = (breaks(s.axes().0), breaks(s.axes().1));
    let mut starts = Vec::new();
    let n = if s.axes().0.degree() == 1 && s.axes().1.degree() == 1 {
        1
    } else {
        4
    };
    for u in us.windows(2) {
        for v in vs.windows(2) {
            for i in 0..n {
                for j in 0..n {
                    let f =
                        |w: &[f64], i: usize| w[0] + (w[1] - w[0]) * (i as f64 + 0.5) / n as f64;
                    let uv = [f(u, i), f(v, j)];
                    starts.push((distance(lift(s, uv)?, p), uv));
                }
            }
        }
    }
    starts.sort_by(|a, b| a.0.total_cmp(&b.0));
    let d = [s.axes().0.domain(), s.axes().1.domain()];
    let mut best = (starts[0].1, starts[0].0);
    for &(_, start) in starts.iter().take(4) {
        let mut uv = start;
        for _ in 0..30 {
            let j = s.jet_ordered(uv[0], uv[1], 1)?;
            let (r, a, b) = (minus(p, j[0][0]), j[1][0], j[0][1]);
            let (e, f, g) = (dot(a, a), dot(a, b), dot(b, b));
            let det = e * g - f * f;
            if det <= 1e-20 * e * g {
                break;
            }
            let (x, y) = (dot(r, a), dot(r, b));
            let step = [(g * x - f * y) / det, (e * y - f * x) / det];
            let next: Uv = std::array::from_fn(|k| (uv[k] + step[k]).clamp(d[k][0], d[k][1]));
            let moved = (0..2)
                .map(|k| (next[k] - uv[k]).abs() / (d[k][1] - d[k][0]))
                .fold(0., f64::max);
            uv = next;
            if moved <= 1e-15 {
                break;
            }
        }
        let gap = distance(lift(s, uv)?, p);
        if gap < best.1 {
            best = (uv, gap);
        }
        if best.1 < 1e-12 {
            break;
        }
    }
    Ok(best)
}

/// Same native surface with its end polynomials continued past every side
/// by a small margin. UV coordinates and all interior knots are unchanged.
fn extended(s: &Surface, margin: f64) -> Result<Surface, Error> {
    type H = [f64; 4];
    // One axis at its start; `lines` holds the poles along that axis.
    fn start(degree: usize, knots: &mut [f64], lines: &mut [Vec<H>], margin: f64) {
        let p = degree;
        let old = knots.to_vec();
        let a = old[0] - margin * (old[p + 1] - old[0]);
        knots[..=p].fill(a);
        for line in lines {
            let source = line[..=p].to_vec();
            for (i, out) in line.iter_mut().enumerate().take(p) {
                let mut d = source.clone();
                for r in 1..=p {
                    let x = knots[i + r];
                    for j in (r..=p).rev() {
                        let w = (x - old[j]) / (old[j + p + 1 - r] - old[j]);
                        d[j] = std::array::from_fn(|k| (1. - w) * d[j - 1][k] + w * d[j][k]);
                    }
                }
                *out = d[p];
            }
        }
    }
    fn both(a: &Axis, lines: &mut [Vec<H>], margin: f64) -> Result<Axis, Error> {
        let mut k = a.knots().to_vec();
        for _ in 0..2 {
            start(a.degree(), &mut k, lines, margin);
            k = k.iter().rev().map(|x| -x).collect();
            lines.iter_mut().for_each(|l| l.reverse());
        }
        Axis::new(a.degree(), k)
    }
    let (u, v) = s.axes();
    let (n, m) = (u.pole_count(), v.pole_count());
    let h: Vec<H> = s
        .poles()
        .iter()
        .zip(s.weights())
        .map(|(p, &w)| [p[0] * w, p[1] * w, p[2] * w, w])
        .collect();
    let mut rows: Vec<Vec<H>> = h.chunks(n).map(<[H]>::to_vec).collect();
    let nu = both(u, &mut rows, margin)?;
    let mut columns: Vec<Vec<H>> = (0..n)
        .map(|i| (0..m).map(|j| rows[j][i]).collect())
        .collect();
    let nv = both(v, &mut columns, margin)?;
    let mut poles = Vec::with_capacity(n * m);
    let mut weights = Vec::with_capacity(n * m);
    for j in 0..m {
        for c in &columns {
            let q = c[j];
            poles.push([q[0] / q[3], q[1] / q[3], q[2] / q[3]]);
            weights.push(q[3]);
        }
    }
    Surface::new(nu, nv, poles, weights)
}

/// Parts of a branch inside both native domains, without the margin except
/// for a rounding allowance that keeps a branch along a domain side whole.
fn native_part(
    segments: &[PairedPcurveSegment],
    closed: bool,
    own: [&Surface; 2],
) -> Result<Vec<(Vec<PairedPcurveSegment>, bool)>, Error> {
    const SCAN: usize = 16;
    let inside = |s: &PairedPcurveSegment, f: f64| -> Result<bool, Error> {
        for (c, s) in [&s.a, &s.b].into_iter().zip(own) {
            let uv = c.bezier_point(at(c, f))?;
            for (x, axis) in uv.into_iter().zip([s.axes().0, s.axes().1]) {
                let [lo, hi] = axis.domain();
                let slack = CROSS_SLACK * (hi - lo);
                if x < lo - slack || x > hi + slack {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    };
    let mut runs: Vec<Vec<PairedPcurveSegment>> = Vec::new();
    // Whether the last run reaches the end of the previous segment.
    let (mut open, mut from_start, mut cut) = (false, false, false);
    for (index, s) in segments.iter().enumerate() {
        let mut stops = vec![0.];
        let mut flags = vec![inside(s, 0.)?];
        for i in 1..=SCAN {
            let f = i as f64 / SCAN as f64;
            let now = inside(s, f)?;
            let was = flags[flags.len() - 1];
            if now != was {
                let (mut l, mut r) = ((i - 1) as f64 / SCAN as f64, f);
                for _ in 0..50 {
                    let m = 0.5 * (l + r);
                    if inside(s, m)? == was {
                        l = m;
                    } else {
                        r = m;
                    }
                }
                // Stay on the inner side of the limit.
                stops.push(if was { l } else { r });
                flags.push(now);
            }
        }
        stops.push(1.);
        for (w, keep) in stops.windows(2).zip(flags) {
            if !keep || w[1] - w[0] <= 1e-9 {
                open = open && keep;
                cut = true;
                continue;
            }
            let piece = if w == [0., 1.] {
                s.clone()
            } else {
                PairedPcurveSegment {
                    a: restrict(&s.a, w[0], w[1])?,
                    b: restrict(&s.b, w[0], w[1])?,
                    evidence: s.evidence,
                }
            };
            if index == 0 && w[0] == 0. {
                from_start = true;
            }
            match runs.last_mut() {
                Some(run) if open && w[0] == 0. => run.push(piece),
                _ => runs.push(vec![piece]),
            }
            open = w[1] == 1.;
            cut |= !open;
        }
    }
    if closed && !cut {
        return Ok(runs.into_iter().map(|r| (r, true)).collect());
    }
    // A closed branch cut elsewhere still runs through its start point.
    if closed && open && from_start && runs.len() > 1 {
        let head = runs.remove(0);
        if let Some(tail) = runs.last_mut() {
            tail.extend(head);
        }
    }
    Ok(runs.into_iter().map(|r| (r, false)).collect())
}

/// Affine support: origin and the two native unit derivatives.
fn affine(s: &Surface) -> Option<(Uv, [Point; 3])> {
    let (u, v) = s.axes();
    if u.degree() != 1 || v.degree() != 1 || s.poles().len() != 4 {
        return None;
    }
    let p = s.poles();
    let w = s.weights();
    let scale = p.iter().flatten().fold(1_f64, |a, x| a.max(x.abs()));
    let flat =
        (0..3).all(|k| (p[3][k] - p[1][k] - p[2][k] + p[0][k]).abs() <= 16. * f64::EPSILON * scale);
    if !flat || w.iter().any(|x| *x != w[0]) {
        return None;
    }
    let ([a, b], [c, d]) = (u.domain(), v.domain());
    Some((
        [a, c],
        [
            p[0],
            minus(p[1], p[0]).map(|x| x / (b - a)),
            minus(p[2], p[0]).map(|x| x / (d - c)),
        ],
    ))
}

/// Exact dyadic chart scale and shift. A matching normalized knot *sample*
/// is not a proof: each stored knot must be the exact real affine image.
/// Signed power-of-two scaling and error-free addition are sufficient
/// for this deliberately bounded profile.
#[derive(Clone, Copy)]
struct ChartAxis {
    scale: f64,
    shift: f64,
}
impl ChartAxis {
    fn map(self, x: f64) -> f64 {
        x.mul_add(self.scale, self.shift)
    }
    fn exact_map(self, x: f64) -> Option<f64> {
        let m = x * self.scale;
        if !m.is_finite() || (m != 0. && !m.is_normal()) || m / self.scale != x {
            return None;
        }
        exact_sum(m, self.shift)
    }
}
fn exact_sum(a: f64, b: f64) -> Option<f64> {
    let s = a + b;
    let z = s - a;
    (s.is_finite() && (a - (s - z)) + (b - z) == 0.).then_some(s)
}
fn chart_axis(a: &Axis, b: &Axis, reverse: bool) -> Option<ChartAxis> {
    if a.degree() != b.degree() || a.knots().len() != b.knots().len() {
        return None;
    }
    let [lo, hi] = a.domain();
    let [l, h] = b.domain();
    let width = exact_sum(hi, -lo)?;
    let bw = exact_sum(h, -l)?;
    let scale = bw / width;
    // IEEE-754 normal powers of two have zero significand bits.
    if !scale.is_normal() || scale <= 0. || scale.to_bits() & ((1_u64 << 52) - 1) != 0 {
        return None;
    }
    let scale = if reverse { -scale } else { scale };
    let origin = (ChartAxis { scale, shift: 0. }).exact_map(lo)?;
    let m = ChartAxis {
        scale,
        shift: exact_sum(if reverse { h } else { l }, -origin)?,
    };
    let n = a.knots().len();
    a.knots()
        .iter()
        .enumerate()
        .all(|(i, &x)| m.exact_map(x) == Some(b.knots()[if reverse { n - 1 - i } else { i }]))
        .then_some(m)
}
/// Structural rational identity on the entire two native supports. Both
/// positive-weight nets use the same normalized weight gauge from Surface.
/// Cox-de Boor bases transform by the corresponding exact signed dyadic
/// affine knot map; a reversed knot axis reverses that control index.
/// No tolerance-based chart or coordinate matching enters this proof.
fn equivalent_chart(a: &Surface, b: &Surface, signed: bool) -> Option<[ChartAxis; 2]> {
    // Preserve the preceding positive chart path and certificate verbatim.
    if a.poles() == b.poles() && a.weights() == b.weights() {
        if let (Some(u), Some(v)) = (
            chart_axis(a.axes().0, b.axes().0, false),
            chart_axis(a.axes().1, b.axes().1, false),
        ) {
            return Some([u, v]);
        }
    }
    if !signed {
        return None;
    }
    let (au, av) = a.axes();
    let (bu, bv) = b.axes();
    let (nu, nv) = (au.pole_count(), av.pole_count());
    if nu != bu.pole_count() || nv != bv.pole_count() {
        return None;
    }
    for [ru, rv] in [[true, false], [false, true], [true, true]] {
        let (Some(u), Some(v)) = (chart_axis(au, bu, ru), chart_axis(av, bv, rv)) else {
            continue;
        };
        let same = (0..nv).all(|j| {
            (0..nu).all(|i| {
                let x = j * nu + i;
                let y = (if rv { nv - 1 - j } else { j }) * nu + if ru { nu - 1 - i } else { i };
                a.poles()[x] == b.poles()[y] && a.weights()[x] == b.weights()[y]
            })
        });
        if same {
            return Some([u, v]);
        }
    }
    None
}

fn exact_chart_uv(m: [ChartAxis; 2], p: Uv) -> Option<Uv> {
    Some([m[0].exact_map(p[0])?, m[1].exact_map(p[1])?])
}

/// Directed identical original pcurve traversal via exact parameter and
/// surface-chart maps. The requested reversal is physical curve traversal,
/// not the sign of either native surface parameter.
fn same_chart_arc(a: &UvCurve, b: &UvCurve, m: [ChartAxis; 2], reverse: bool) -> bool {
    if chart_axis(a.axis(), b.axis(), reverse).is_none() {
        return false;
    }
    let n = a.poles().len();
    a.poles().iter().enumerate().all(|(i, &p)| {
        let j = if reverse { n - 1 - i } else { i };
        exact_chart_uv(m, p) == Some(b.poles()[j]) && a.weights()[i] == b.weights()[j]
    })
}

fn same_chart_ring(a: &[UvCurve], b: &[UvCurve], m: [ChartAxis; 2], reverse: bool) -> bool {
    let n = a.len();
    if n != b.len() || n == 0 {
        return false;
    }
    // Rings are already simple; at most one arc begins at any native
    // corner. Exact start-pole filtering avoids an unbounded permutation.
    let Some(start) = exact_chart_uv(m, a[0].poles()[0]) else {
        return false;
    };
    (0..n)
        .filter(|&k| {
            let p = b[k].poles();
            p[if reverse { p.len() - 1 } else { 0 }] == start
        })
        .any(|k| {
            (0..n).all(|i| {
                let j = if reverse {
                    (k + n - i) % n
                } else {
                    (k + i) % n
                };
                same_chart_arc(&a[i], &b[j], m, reverse)
            })
        })
}

/// Exact directed face trim identity, including outer/hole role and cyclic
/// arc starts. A reversed face use reverses physical loop traversal, so
/// comparing that oriented traversal also proves equal material normals.
/// Return whether a negative native surface axis was required.
pub(super) fn same_oriented_face_chart(a: &NativeSewFace, b: &NativeSewFace) -> Option<bool> {
    if a.region == b.region && a.reversed == b.reversed {
        return Some(false);
    }
    let m = equivalent_chart(a.region.surface(), b.region.surface(), true)?;
    let (ar, br) = (a.region.loops(), b.region.loops());
    let reverse = a.reversed != b.reversed;
    if ar.len() != br.len() || !same_chart_ring(&ar[0], &br[0], m, reverse) {
        return None;
    }
    let mut used = BTreeSet::new();
    for ring in &ar[1..] {
        let mut matches = br[1..]
            .iter()
            .enumerate()
            .filter(|(_, other)| same_chart_ring(ring, other, m, reverse));
        let (j, _) = matches.next()?;
        if matches.next().is_some() || !used.insert(j) {
            return None;
        }
    }
    Some(m.iter().any(|a| a.scale < 0.))
}

pub(super) fn has_signed_support_pair(
    a: &NativeHoledTrimShell,
    b: &NativeHoledTrimShell,
    tolerance_mm: f64,
) -> bool {
    a.faces().iter().any(|f| {
        b.faces().iter().any(|g| {
            let (s, t) = (f.region.surface(), g.region.surface());
            // Require an actual new structural recognition. A planar
            // contact formerly admitted by the original lane is not enough
            // to trigger the alternate Boolean path.
            equivalent_chart(s, t, true).is_some_and(|m| m.iter().any(|axis| axis.scale < 0.))
                && matches!(coincident(s, t, tolerance_mm, false), Ok(false))
        })
    })
}

fn coincident(a: &Surface, b: &Surface, tolerance_mm: f64, signed: bool) -> Result<bool, Error> {
    if a == b || equivalent_chart(a, b, signed).is_some() {
        return Ok(true);
    }
    let mid = |x: &Axis| {
        let [l, r] = x.domain();
        l + (r - l) * 0.5
    };
    let j = a.jet_ordered(mid(a.axes().0), mid(a.axes().1), 1)?;
    let n = cross(j[1][0], j[0][1]);
    if norm(n) <= 1e-10 * norm(j[1][0]) * norm(j[0][1]) {
        return Ok(false);
    }
    let n = unit(n);
    Ok(a.poles()
        .iter()
        .chain(b.poles())
        .all(|p| dot(minus(*p, j[0][0]), n).abs() <= 0.5 * tolerance_mm))
}

/// One face arc using an operand edge.
#[derive(Clone, Copy)]
struct ArcUse {
    face: usize,
    ring: usize,
    segment: usize,
    /// Runs along the canonical edge direction.
    forward: bool,
    /// Material is on the left when following the canonical direction.
    left: bool,
}
struct Line {
    operand: usize,
    uses: [ArcUse; 2],
    /// Canonical normalized position and vertex, ends included, in order.
    marks: Vec<(f64, usize)>,
    points: Vec<Point>,
    sagitta: f64,
    hull: Boxed,
}
/// Transverse intersection piece in the interior of one face of each body.
struct Section {
    faces: [usize; 2],
    ends: [usize; 2],
    curves: [UvCurve; 2],
}
/// Extra line dividing one pinched face, unrelated to the other body.
struct Divider {
    operand: usize,
    face: usize,
    ends: [usize; 2],
    curve: UvCurve,
}
/// What the arrangement needs before it can succeed.
enum Need {
    Halve(Vec<usize>),
    Divide(Divider),
}
#[derive(Clone, Copy)]
enum Origin {
    /// Edges with their covered canonical positions, along the span.
    Edges([Option<(usize, [f64; 2])>; 2]),
    Section(usize),
    Divider(usize),
}
struct SpanUse {
    operand: usize,
    face: usize,
    /// Oriented along the span; all uses share the normalized parameter.
    curve: UvCurve,
    /// For outline uses: material is on the left of the span.
    left: Option<bool>,
    /// Does not separate its face, so it is no edge there.
    contact_only: bool,
}
struct Span {
    ends: [usize; 2],
    origin: Origin,
    uses: Vec<SpanUse>,
}
struct Part {
    operand: usize,
    face: usize,
    region: FreeTrimRegion,
    arcs: Vec<(usize, bool)>,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Side {
    In,
    Out,
    /// On the other body's surface, outward normals equal or opposite.
    Same,
    Opposite,
}

struct Fuse<'a, 'b> {
    ops: &'b [Operand<'a>; 2],
    o: &'b ShellBooleanOptions,
    vertices: Vec<Point>,
    lines: Vec<Line>,
    sections: Vec<Section>,
    dividers: Vec<Divider>,
    hulls: [Vec<Boxed>; 2],
    /// Per face of A, whether each face of B has the same support.
    same: Vec<Vec<bool>>,
    corners: BTreeMap<(usize, usize, usize), Uv>,
    analytic: bool,
    used_analytic: bool,
    round_sections: bool,
    used_round_section: bool,
    signed_charts: bool,
    proof: LiftProof,
}

fn contact_error(ops: &[Operand<'_>; 2], faces: [usize; 2]) -> ShellBooleanError {
    ShellBooleanError::EdgeContact {
        faces: [0, 1].map(|k| ops[k].face(faces[k]).id),
    }
}

impl<'a, 'b> Fuse<'a, 'b> {
    fn surface(&self, operand: usize, face: usize) -> &'a Surface {
        self.ops[operand].face(face).region.surface()
    }
    fn arc(&self, operand: usize, u: ArcUse) -> &'a UvCurve {
        &self.ops[operand].face(u.face).region.loops()[u.ring][u.segment]
    }
    fn on_line(&self, line: usize, x: f64) -> Result<[Point; 2], Error> {
        let l = &self.lines[line];
        let u = l.uses[0];
        let (s, c) = (self.surface(l.operand, u.face), self.arc(l.operand, u));
        if u.forward {
            path(s, c, x)
        } else {
            let [p, d] = path(s, c, 1. - x)?;
            Ok([p, d.map(|x| -x)])
        }
    }
    fn new(ops: &'b [Operand<'a>; 2], o: &'b ShellBooleanOptions, signed_charts: bool) -> R<Self> {
        let hulls = [0, 1].map(|k| {
            ops[k]
                .shell
                .faces()
                .iter()
                .map(|f| Boxed::new(f.region.surface().poles()))
                .collect()
        });
        let mut same = Vec::new();
        for f in ops[0].shell.faces() {
            let row = ops[1]
                .shell
                .faces()
                .iter()
                .map(|g| {
                    coincident(
                        f.region.surface(),
                        g.region.surface(),
                        o.tolerance_mm,
                        signed_charts,
                    )
                })
                .collect::<Result<Vec<_>, _>>()?;
            same.push(row);
        }
        let mut this = Self {
            ops,
            o,
            vertices: vec![],
            lines: vec![],
            sections: vec![],
            dividers: vec![],
            hulls,
            same,
            corners: BTreeMap::new(),
            analytic: false,
            used_analytic: false,
            round_sections: false,
            used_round_section: false,
            signed_charts,
            proof: LiftProof::BooleanInterval,
        };
        for (operand, op) in ops.iter().enumerate() {
            let mut names: BTreeMap<u64, usize> = BTreeMap::new();
            // Material side of every ring, holes included.
            let mut ccw = Vec::new();
            for f in op.shell.faces() {
                ccw.push(f.region.ring_areas()?);
            }
            for (&id, (ends, uses)) in &op.edges {
                let mut found = Vec::new();
                for u in uses {
                    let f = op.face(u.face);
                    let mut k = 0;
                    for (ring, r) in f.region.loops().iter().enumerate() {
                        for segment in 0..r.len() {
                            if f.arcs[k].edge_id == id {
                                let keeps = (ccw[u.face][ring] > 0.) == (ring == 0);
                                found.push(ArcUse {
                                    face: u.face,
                                    ring,
                                    segment,
                                    forward: u.forward,
                                    left: keeps == u.forward,
                                });
                            }
                            k += 1;
                        }
                    }
                }
                let uses: [ArcUse; 2] = found
                    .try_into()
                    .map_err(|_| ShellBooleanError::InvalidInput)?;
                this.lines.push(Line {
                    operand,
                    uses,
                    marks: vec![],
                    points: vec![],
                    sagitta: 0.,
                    hull: Boxed::new(&[]),
                });
                let line = this.lines.len() - 1;
                let mut points = Vec::new();
                for i in 0..=2 * CHORDS {
                    points.push(this.on_line(line, i as f64 / (2 * CHORDS) as f64)?[0]);
                }
                let sagitta = points
                    .windows(3)
                    .step_by(2)
                    .map(|w| distance(w[1], std::array::from_fn(|k| 0.5 * (w[0][k] + w[2][k]))))
                    .fold(0., f64::max);
                let mut marks = Vec::new();
                for (x, v) in [(0., ends[0]), (1., ends[1])] {
                    let p = points[if x == 0. { 0 } else { 2 * CHORDS }];
                    let vertex = *names.entry(v).or_insert_with(|| this.vertex(p));
                    marks.push((x, vertex));
                }
                let l = &mut this.lines[line];
                l.hull = Boxed::new(&points);
                (l.marks, l.points, l.sagitta) = (marks, points, sagitta);
            }
            // Distinct corners of one body must stay distinct.
            if names.values().collect::<BTreeSet<_>>().len() != names.len() {
                return Err(ShellBooleanError::InvalidInput);
            }
        }
        Ok(this)
    }
    /// Existing vertex within tolerance, or a new one.
    fn vertex(&mut self, p: Point) -> usize {
        let near = (0..self.vertices.len())
            .map(|i| (distance(self.vertices[i], p), i))
            .min_by(|a, b| a.0.total_cmp(&b.0));
        match near {
            Some((d, i)) if d <= self.o.tolerance_mm => i,
            _ => {
                self.vertices.push(p);
                self.vertices.len() - 1
            }
        }
    }
    fn nearest(&self, line: usize, p: Point) -> R<(f64, f64)> {
        let l = &self.lines[line];
        let n = l.points.len() - 1;
        let start = (0..=n)
            .min_by(|&a, &b| distance(l.points[a], p).total_cmp(&distance(l.points[b], p)))
            .unwrap_or(0);
        let mut x = start as f64 / n as f64;
        for _ in 0..30 {
            let [q, d] = self.on_line(line, x)?;
            let next = (x + dot(minus(p, q), d) / dot(d, d)).clamp(0., 1.);
            let moved = (next - x).abs();
            x = next;
            if moved <= 1e-15 {
                break;
            }
        }
        Ok((x, distance(self.on_line(line, x)?[0], p)))
    }
    fn mark(&mut self, line: usize, x: f64, v: usize) -> bool {
        let m = &mut self.lines[line].marks;
        if x <= 0. || x >= 1. || m.iter().any(|q| q.1 == v || q.0 == x) {
            return false;
        }
        m.push((x, v));
        m.sort_by(|a, b| a.0.total_cmp(&b.0));
        true
    }
    /// Put vertices from `from` on every edge they lie on.
    fn settle(&mut self, from: usize) -> R<bool> {
        let mut any = false;
        for v in from..self.vertices.len() {
            let p = self.vertices[v];
            for line in 0..self.lines.len() {
                let l = &self.lines[line];
                if l.marks.iter().any(|m| m.1 == v)
                    || !l.hull.near(p, l.sagitta + self.o.tolerance_mm)
                {
                    continue;
                }
                let (x, d) = self.nearest(line, p)?;
                if d <= self.o.tolerance_mm {
                    any |= self.mark(line, x, v);
                }
            }
        }
        Ok(any)
    }
    /// Crossings of edges of the two bodies.
    fn cross_edges(&mut self) -> R<bool> {
        let tol = self.o.tolerance_mm;
        let mut any = false;
        for i in 0..self.lines.len() {
            for j in i + 1..self.lines.len() {
                let (a, b) = (&self.lines[i], &self.lines[j]);
                let pad = a.sagitta + b.sagitta + tol;
                if a.operand == b.operand || !a.hull.meets(&b.hull, pad) {
                    continue;
                }
                let mut starts = Vec::new();
                for (k, p) in a.points.windows(2).enumerate() {
                    for (l, q) in b.points.windows(2).enumerate() {
                        if Boxed::new(p).meets(&Boxed::new(q), 2. * pad) {
                            let n = 2. * CHORDS as f64;
                            starts.push([(k as f64 + 0.5) / n, (l as f64 + 0.5) / n]);
                        }
                    }
                }
                for [mut x, mut y] in starts {
                    let mut hit = None;
                    for _ in 0..20 {
                        let ([p, d], [q, e]) = (self.on_line(i, x)?, self.on_line(j, y)?);
                        let r = minus(q, p);
                        let (aa, ab, bb) = (dot(d, d), dot(d, e), dot(e, e));
                        let det = aa * bb - ab * ab;
                        if det <= 1e-12 * aa * bb {
                            break;
                        }
                        let (u, v) = (dot(r, d), dot(r, e));
                        let (dx, dy) = ((u * bb - v * ab) / det, (u * ab - v * aa) / det);
                        x = (x + dx).clamp(0., 1.);
                        y = (y + dy).clamp(0., 1.);
                        hit = (distance(p, q) <= tol).then_some(p);
                        if dx.abs() + dy.abs() <= 1e-15 {
                            break;
                        }
                    }
                    if let Some(p) = hit {
                        let v = self.vertex(p);
                        any |= self.mark(i, x, v);
                        any |= self.mark(j, y, v);
                    }
                }
            }
        }
        Ok(any)
    }
    /// Native point if `p` lies on the support within tolerance.
    fn on_face(&self, operand: usize, face: usize, p: Point) -> R<Option<Uv>> {
        if !self.hulls[operand][face].near(p, self.o.tolerance_mm) {
            return Ok(None);
        }
        let (uv, d) = invert(self.surface(operand, face), p)?;
        Ok((d <= self.o.tolerance_mm).then_some(uv))
    }
    fn locate(&self, operand: usize, face: usize, uv: Uv) -> TrimLocation {
        let r = &self.ops[operand].face(face).region;
        let d = [r.surface().axes().0.domain(), r.surface().axes().1.domain()];
        if (0..2).any(|k| uv[k] < d[k][0] || uv[k] > d[k][1]) {
            return TrimLocation::Outside;
        }
        place(r, uv)
    }
    fn touches_face(&self) -> R<bool> {
        for l in &self.lines {
            for &(_, v) in &l.marks {
                let other = 1 - l.operand;
                for face in 0..self.hulls[other].len() {
                    if let Some(uv) = self.on_face(other, face, self.vertices[v])? {
                        if self.locate(other, face, uv) != TrimLocation::Outside {
                            return Ok(true);
                        }
                    }
                }
            }
        }
        Ok(false)
    }

    /// Whether the span between two marks of one edge runs along another.
    fn runs_along(&self, line: usize, [a, b]: [f64; 2], other: usize) -> R<bool> {
        for f in PROBES {
            let p = self.on_line(line, a + (b - a) * f)?[0];
            if self.nearest(other, p)?.1 > self.o.tolerance_mm {
                return Ok(false);
            }
        }
        Ok(true)
    }
    /// Stations of common edges along which two faces continue smoothly.
    fn seam(&self, i: usize, j: usize) -> R<Vec<[f64; 4]>> {
        let mut out = Vec::new();
        for (x, a) in self.lines.iter().enumerate() {
            let Some(u) = a.uses.iter().find(|u| a.operand == 0 && u.face == i) else {
                continue;
            };
            for (y, b) in self.lines.iter().enumerate() {
                let Some(w) = b.uses.iter().find(|u| b.operand == 1 && u.face == j) else {
                    continue;
                };
                for m in a.marks.windows(2) {
                    let ends = [m[0].1, m[1].1];
                    if !b.marks.windows(2).any(|n| {
                        let q = [n[0].1, n[1].1];
                        q == ends || [q[1], q[0]] == ends
                    }) || !self.runs_along(x, [m[0].0, m[1].0], y)?
                    {
                        continue;
                    }
                    for k in 0..=SEAM_STATIONS {
                        let f = m[0].0 + (m[1].0 - m[0].0) * k as f64 / SEAM_STATIONS as f64;
                        let g = self.nearest(y, self.on_line(x, f)?[0])?.0;
                        let uv = |operand, u: &ArcUse, f: f64| -> R<Uv> {
                            let c = self.arc(operand, *u);
                            Ok(c.bezier_point(at(c, if u.forward { f } else { 1. - f }))?)
                        };
                        let (p, q) = (uv(0, u, f)?, uv(1, w, g)?);
                        let (n, o) = (
                            unit(self.ops[0].normal(i, p)?.1),
                            unit(self.ops[1].normal(j, q)?.1),
                        );
                        if norm(cross(n, o)) > MIN_SIDE {
                            return Ok(vec![]);
                        }
                        out.push([p[0], p[1], q[0], q[1]]);
                    }
                }
            }
        }
        Ok(out)
    }

    /// Trace all transverse pairs, then cut the branches at every vertex and
    /// keep the parts running through the interior of both faces.
    fn trace(&mut self) -> R<()> {
        let extend = |k: usize| -> R<Vec<Surface>> {
            let faces = self.ops[k].shell.faces().iter();
            Ok(faces
                .map(|f| extended(f.region.surface(), MARGIN[k]))
                .collect::<Result<_, _>>()?)
        };
        let wide = [extend(0)?, extend(1)?];
        let mut found: Vec<([usize; 2], Vec<PairedPcurveSegment>, bool)> = Vec::new();
        for i in 0..wide[0].len() {
            for j in 0..wide[1].len() {
                let (fa, fb) = (self.ops[0].face(i), self.ops[1].face(j));
                let bounds = |f: &NativeSewFace| SurfaceBounds::from_surface(f.region.surface());
                if self.same[i][j]
                    || bounds(fa)?.relation(&bounds(fb)?, self.o.tolerance_mm)?
                        == BoundsRelation::Separated
                {
                    continue;
                }
                let seam = self.seam(i, j)?;
                if !seam.is_empty() {
                    let mut boxes = uncovered(fa, fb, &seam, SEAM_DEPTH, self.o)?;
                    if !boxes.is_empty() {
                        boxes.truncate(super::MAX_REPORTED);
                        return Err(ShellBooleanError::Unresolved {
                            faces: [fa.id, fb.id],
                            boxes,
                        });
                    }
                    continue;
                }
                let own = [self.surface(0, i), self.surface(1, j)];
                if self.analytic {
                    if let Some(sections) = super::axis_sections::complete(
                        own[0],
                        own[1],
                        self.o.intersection.trace.curves.tolerance_mm,
                        self.o.tolerance_mm,
                    ) {
                        self.used_analytic |= !sections.is_empty();
                        for section in sections {
                            found.push(([i, j], vec![section], false));
                        }
                        continue;
                    }
                }

                if self.round_sections {
                    if let Some(sections) = super::axis_sections::complete_round_section(
                        own[0],
                        own[1],
                        self.o.intersection.trace.curves.tolerance_mm,
                    ) {
                        self.used_round_section |= !sections.is_empty();
                        for section in sections {
                            found.push(([i, j], vec![section], false));
                        }
                        continue;
                    }
                }
                for b in pair_branches(fa, fb, [&wide[0][i], &wide[1][j]], self.o, self.proof)? {
                    for (segments, closed) in native_part(&b.segments, b.closed, own)? {
                        found.push(([i, j], segments, closed));
                    }
                }
            }
        }
        for (faces, segments, _) in &found {
            self.cross_outlines(*faces, segments, &wide)?;
        }
        while self.settle(0)? {}
        for (faces, segments, closed) in &found {
            self.keep(*faces, segments, *closed, &wide)?;
        }
        Ok(())
    }
    /// Vertices where outline edges of either face cross the branch.
    fn cross_outlines(
        &mut self,
        faces: [usize; 2],
        segments: &[PairedPcurveSegment],
        wide: &[Vec<Surface>; 2],
    ) -> R<()> {
        for side in 0..2 {
            let support = &wide[1 - side][faces[1 - side]];
            let own = self.surface(side, faces[side]);
            let bounds = [own.axes().0.domain(), own.axes().1.domain()];
            for line in 0..self.lines.len() {
                let l = &self.lines[line];
                let Some(&u) = l.uses.iter().find(|u| u.face == faces[side]) else {
                    continue;
                };
                if l.operand != side {
                    continue;
                }
                // An edge running along the branch does not cross it. Its own
                // ends, and other edges, supply the vertices there.
                if self.follows(line, support, segments, &wide[0][faces[0]])? {
                    continue;
                }
                let arc = self.arc(side, u);
                // Past a smooth seam an edge continues the branch end to end.
                // Its end vertex is known, so only the rest is searched.
                let ends = [arc.poles()[0], arc.poles()[arc.poles().len() - 1]];
                let reach = (0..2)
                    .map(|k| (ends[1][k] - ends[0][k]).abs() / (bounds[k][1] - bounds[k][0]))
                    .fold(0., f64::max);
                let skip = (8. * CROSS_SLACK / reach).min(0.1);
                let rest = restrict(arc, skip, 1. - skip)?;
                for s in segments {
                    let span = if side == 0 { &s.a } else { &s.b };
                    let find = |arc: &UvCurve| {
                        let mut budget = 1 << 14;
                        crossings(
                            span,
                            arc,
                            bounds,
                            [CROSS_SLACK; 2],
                            CROSS_SLACK,
                            &mut budget,
                        )
                    };
                    let hits = find(arc).or_else(|| find(&rest)).ok_or_else(|| {
                        ShellBooleanError::Clip {
                            faces: [0, 1].map(|k| self.ops[k].face(faces[k]).id),
                            source: ClipError::UnresolvedCrossing {
                                side,
                                segment: TrimSegment {
                                    loop_index: u.ring,
                                    segment_index: u.segment,
                                },
                            },
                        }
                    })?;
                    for [_, t] in hits {
                        let [lo, hi] = arc.axis().domain();
                        let f = ((t - lo) / (hi - lo)).clamp(0., 1.);
                        let x = self.onto(line, if u.forward { f } else { 1. - f }, support)?;
                        let p = self.on_line(line, x)?[0];
                        let v = self.vertex(p);
                        self.mark(line, x, v);
                    }
                }
            }
        }
        Ok(())
    }
    fn follows(
        &self,
        line: usize,
        support: &Surface,
        segments: &[PairedPcurveSegment],
        wa: &Surface,
    ) -> R<bool> {
        let tol = self.o.tolerance_mm;
        if let Some((_, [base, a, b])) = affine(support) {
            // The whole plane counts: an edge may run past the support.
            let n = unit(cross(a, b));
            for f in PROBES {
                if dot(minus(self.on_line(line, f)?[0], base), n).abs() > tol {
                    return Ok(false);
                }
            }
            return Ok(true);
        }
        let l = &self.lines[line];
        let mut run = 0;
        for p in &l.points {
            run = if invert(support, *p)?.1 <= tol {
                run + 1
            } else {
                0
            };
            if run == 3 {
                return Ok(true);
            }
        }
        for s in segments {
            for i in 0..=8 {
                let p = path(wa, &s.a, i as f64 / 8.)?[0];
                run = if l.hull.near(p, l.sagitta + tol) && self.nearest(line, p)?.1 <= tol {
                    run + 1
                } else {
                    0
                };
                if run == 3 {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }
    /// Solve for the point of an edge on a support, from a close guess.
    fn onto(&self, line: usize, guess: f64, s: &Surface) -> R<f64> {
        let mut x = guess;
        let mut sine = 0.;
        for _ in 0..12 {
            let [p, d] = self.on_line(line, x)?;
            let (uv, _) = invert(s, p)?;
            let j = s.jet_ordered(uv[0], uv[1], 1)?;
            let n = cross(j[1][0], j[0][1]);
            let step = dot(minus(j[0][0], p), n) / dot(d, n);
            if !step.is_finite() {
                return Ok(guess);
            }
            sine = dot(d, n).abs() / (norm(d) * norm(n));
            x = (x + step).clamp(0., 1.);
            if step.abs() <= 1e-15 {
                break;
            }
        }
        // The guess is off by a curve error divided by the crossing angle. A
        // more distant solution is another crossing; then keep the guess.
        let limit = self.o.tolerance_mm / sine.clamp(1e-3, 1.);
        let moved = distance(self.on_line(line, x)?[0], self.on_line(line, guess)?[0]);
        Ok(if moved <= limit { x } else { guess })
    }
    fn keep(
        &mut self,
        faces: [usize; 2],
        segments: &[PairedPcurveSegment],
        closed: bool,
        wide: &[Vec<Surface>; 2],
    ) -> R<()> {
        let tol = self.o.tolerance_mm;
        let n = segments.len();
        let sa = &wide[0][faces[0]];
        let clip = |parameter: f64| ShellBooleanError::Clip {
            faces: [0, 1].map(|k| self.ops[k].face(faces[k]).id),
            source: ClipError::AmbiguousContact { parameter },
        };
        // Position: segment index plus normalized parameter.
        let point = |x: f64| -> R<[Point; 2]> {
            let k = (x as usize).min(n - 1);
            Ok(path(sa, &segments[k].a, x - k as f64)?)
        };
        let mut samples = Vec::new();
        for i in 0..=8 * n {
            samples.push(point(i as f64 / 8.)?[0]);
        }
        let hull = Boxed::new(&samples);
        let reach = samples
            .windows(2)
            .map(|w| distance(w[0], w[1]))
            .fold(0., f64::max);
        let mut events: Vec<(f64, usize)> = Vec::new();
        for (v, &p) in self.vertices.iter().enumerate() {
            if !hull.near(p, reach) {
                continue;
            }
            let near = (0..samples.len())
                .min_by(|&a, &b| distance(samples[a], p).total_cmp(&distance(samples[b], p)))
                .unwrap_or(0);
            let mut x = near as f64 / 8.;
            for _ in 0..30 {
                let [q, d] = point(x)?;
                let next = (x + dot(minus(p, q), d) / dot(d, d)).clamp(0., n as f64);
                let moved = (next - x).abs();
                x = next;
                if moved <= 1e-14 {
                    break;
                }
            }
            if distance(point(x)?[0], p) > tol {
                continue;
            }
            // A joint within tolerance takes over the event.
            if distance(point(x.round())?[0], p) <= tol {
                x = x.round();
            }
            if closed && x == n as f64 {
                x = 0.;
            }
            events.push((x, v));
        }
        events.sort_by(|a, b| a.0.total_cmp(&b.0));
        if events.windows(2).any(|w| w[0].0 == w[1].0) {
            return Err(clip(events[0].0));
        }
        // Intervals between events; None marks an end without a vertex.
        let mut intervals: Vec<([f64; 2], [Option<usize>; 2])> = Vec::new();
        for w in events.windows(2) {
            intervals.push(([w[0].0, w[1].0], [Some(w[0].1), Some(w[1].1)]));
        }
        match (events.first(), events.last(), closed) {
            (Some(a), Some(b), true) => {
                intervals.push(([b.0, a.0 + n as f64], [Some(b.1), Some(a.1)]));
            }
            (Some(a), Some(b), false) => {
                if a.0 > 0. {
                    intervals.push(([0., a.0], [None, Some(a.1)]));
                }
                if b.0 < n as f64 {
                    intervals.push(([b.0, n as f64], [Some(b.1), None]));
                }
            }
            _ => intervals.push(([0., n as f64], [None, None])),
        }
        let wrap = |x: f64| if x >= n as f64 { x - n as f64 } else { x };
        for ([l, r], ends) in intervals {
            let mut votes = Vec::new();
            for f in [0.2, 0.5, 0.8] {
                let x = wrap(l + (r - l) * f);
                let k = (x as usize).min(n - 1);
                let p = point(x)?[0];
                let mut along = false;
                for (i, line) in self.lines.iter().enumerate() {
                    if line.uses.iter().any(|u| u.face == faces[line.operand])
                        && line.hull.near(p, line.sagitta + tol)
                    {
                        along |= self.nearest(i, p)?.1 <= tol;
                    }
                }
                let mut inside = !along;
                for (side, c) in [&segments[k].a, &segments[k].b].into_iter().enumerate() {
                    if !inside {
                        break;
                    }
                    let uv = c.bezier_point(at(c, x - k as f64))?;
                    match self.locate(side, faces[side], uv) {
                        TrimLocation::Inside => {}
                        TrimLocation::Outside => inside = false,
                        TrimLocation::Boundary => return Err(clip(x)),
                    }
                }
                votes.push(inside);
            }
            if votes.iter().any(|v| *v != votes[0]) {
                return Err(clip(l));
            }
            if !votes[0] {
                continue;
            }
            if !(closed && ends == [None, None]) && ends.contains(&None) {
                // Leaves through no known outline contact.
                return Err(clip(l));
            }
            let mut stops = vec![l];
            let mut x = l.floor() + 1.;
            while x < r {
                stops.push(x);
                x += 1.;
            }
            stops.push(r);
            let mut names = Vec::new();
            for (i, &x) in stops.iter().enumerate() {
                let end = if i == 0 {
                    ends[0]
                } else if i + 1 == stops.len() {
                    ends[1].or(names.first().copied())
                } else {
                    None
                };
                names.push(match end {
                    Some(v) => v,
                    None => {
                        self.vertices.push(point(wrap(x))?[0]);
                        self.vertices.len() - 1
                    }
                });
            }
            for (w, v) in stops.windows(2).zip(names.windows(2)) {
                let base = w[0].floor();
                let s = &segments[wrap(base) as usize];
                let piece = |c: &UvCurve| restrict(c, w[0] - base, w[1] - base);
                self.sections.push(Section {
                    faces,
                    ends: [v[0], v[1]],
                    curves: [piece(&s.a)?, piece(&s.b)?],
                });
            }
        }
        Ok(())
    }

    /// The one native point of a vertex on a face, used bit for bit.
    fn corner(&mut self, operand: usize, face: usize, v: usize) -> R<Uv> {
        if let Some(&uv) = self.corners.get(&(operand, face, v)) {
            return Ok(uv);
        }
        let mut uv = None;
        for l in self.lines.iter().filter(|l| l.operand == operand) {
            let (Some(&u), Some(m)) = (
                l.uses.iter().find(|u| u.face == face),
                l.marks.iter().find(|m| m.1 == v),
            ) else {
                continue;
            };
            let c = self.arc(operand, u);
            let f = if u.forward { m.0 } else { 1. - m.0 };
            uv = Some(if f <= 0. {
                c.poles()[0]
            } else if f >= 1. {
                c.poles()[c.poles().len() - 1]
            } else {
                let p = restrict(c, 0., f)?;
                p.poles()[p.poles().len() - 1]
            });
            break;
        }
        let uv = match uv {
            Some(uv) => uv,
            None => {
                let s = self.surface(operand, face);
                let mut uv = invert(s, self.vertices[v])?.0;
                // Rounding must not put a vertex beside a knot line.
                for (x, axis) in uv.iter_mut().zip([s.axes().0, s.axes().1]) {
                    let [lo, hi] = axis.domain();
                    let near = 1e-12 * (hi - lo);
                    if let Some(k) = axis.knots().iter().find(|k| (*k - *x).abs() <= near) {
                        *x = *k;
                    }
                }
                uv
            }
        };
        self.corners.insert((operand, face, v), uv);
        Ok(uv)
    }

    fn spans(&mut self) -> R<Result<Vec<Span>, (Origin, f64)>> {
        let mut spans: Vec<Span> = Vec::new();
        for line in 0..self.lines.len() {
            let operand = self.lines[line].operand;
            let marks = self.lines[line].marks.clone();
            for m in marks.windows(2) {
                let (x, ends) = ([m[0].0, m[1].0], [m[0].1, m[1].1]);
                let mut target = None;
                for (i, s) in spans.iter().enumerate() {
                    let Origin::Edges([Some((other, _)), None]) = s.origin else {
                        continue;
                    };
                    if self.lines[other].operand != operand
                        && (s.ends == ends || s.ends == [ends[1], ends[0]])
                        && self.runs_along(line, x, other)?
                    {
                        target = Some(i);
                    }
                }
                let along = target.is_none_or(|i| spans[i].ends == ends);
                let mut uses = Vec::new();
                for u in self.lines[line].uses {
                    let c = self.arc(operand, u);
                    let mut piece = if u.forward {
                        restrict(c, x[0], x[1])?
                    } else {
                        restrict(c, 1. - x[1], 1. - x[0])?
                    };
                    if u.forward != along {
                        piece = piece.reversed_bezier()?;
                    }
                    let e = if along { ends } else { [ends[1], ends[0]] };
                    let (p, q) = (
                        self.corner(operand, u.face, e[0])?,
                        self.corner(operand, u.face, e[1])?,
                    );
                    uses.push(SpanUse {
                        operand,
                        face: u.face,
                        curve: with_ends(&piece, p, q)?,
                        left: Some(u.left == along),
                        contact_only: false,
                    });
                }
                match target {
                    None => spans.push(Span {
                        ends,
                        origin: Origin::Edges([Some((line, x)), None]),
                        uses,
                    }),
                    Some(i) => {
                        // Both bodies must follow one parametrization.
                        for mut u in uses {
                            let r = &spans[i].uses[0];
                            let (s, t) = (
                                self.surface(r.operand, r.face),
                                self.surface(operand, u.face),
                            );
                            let limit = 0.5 * self.o.tolerance_mm;
                            if validate_paired_pcurves_with_proof(
                                s, t, &r.curve, &u.curve, limit, self.proof,
                            )
                            .is_err()
                            {
                                match self.transfer(s, &r.curve, t, &u.curve)? {
                                    Ok(c) => u.curve = c,
                                    Err(f) => return Ok(Err((spans[i].origin, f))),
                                }
                            }
                            spans[i].uses.push(u);
                        }
                        let Origin::Edges(e) = &mut spans[i].origin else {
                            continue;
                        };
                        e[1] = Some((line, if along { x } else { [x[1], x[0]] }));
                    }
                }
            }
        }
        // Edges of one body running through the interior of a flush face.
        for span in &mut spans {
            let Origin::Edges([Some((line, x)), None]) = span.origin else {
                continue;
            };
            let other = 1 - self.lines[line].operand;
            for face in 0..self.hulls[other].len() {
                let mut hits = 0;
                for f in PROBES {
                    let p = self.on_line(line, x[0] + (x[1] - x[0]) * f)?[0];
                    if let Some(uv) = self.on_face(other, face, p)? {
                        match self.locate(other, face, uv) {
                            TrimLocation::Inside => hits += 1,
                            TrimLocation::Outside => {}
                            TrimLocation::Boundary => hits = usize::MAX / 2,
                        }
                    }
                }
                if hits == 0 {
                    continue;
                }
                let own = span.uses[0].face;
                if hits != PROBES.len() {
                    let faces = if other == 1 { [own, face] } else { [face, own] };
                    return Err(contact_error(self.ops, faces));
                }
                let (p, q) = (
                    self.corner(other, face, span.ends[0])?,
                    self.corner(other, face, span.ends[1])?,
                );
                let guess =
                    UvCurve::new(Axis::new(1, vec![0., 0., 1., 1.])?, vec![p, q], vec![1.; 2])?;
                let r = &span.uses[0];
                let s = self.surface(r.operand, r.face);
                match self.transfer(s, &r.curve, self.surface(other, face), &guess)? {
                    Ok(curve) => span.uses.push(SpanUse {
                        operand: other,
                        face,
                        curve,
                        left: None,
                        contact_only: false,
                    }),
                    Err(f) => return Ok(Err((span.origin, f))),
                }
            }
        }
        for i in 0..self.sections.len() {
            let (faces, ends) = (self.sections[i].faces, self.sections[i].ends);
            let mut uses = Vec::new();
            for operand in 0..2 {
                let face = faces[operand];
                let (p, q) = (
                    self.corner(operand, face, ends[0])?,
                    self.corner(operand, face, ends[1])?,
                );
                uses.push(SpanUse {
                    operand,
                    face,
                    curve: with_ends(&self.sections[i].curves[operand], p, q)?,
                    left: None,
                    contact_only: false,
                });
            }
            spans.push(Span {
                ends,
                origin: Origin::Section(i),
                uses,
            });
        }
        for (i, d) in self.dividers.iter().enumerate() {
            spans.push(Span {
                ends: d.ends,
                origin: Origin::Divider(i),
                uses: vec![SpanUse {
                    operand: d.operand,
                    face: d.face,
                    curve: d.curve.clone(),
                    left: None,
                    contact_only: false,
                }],
            });
        }
        Ok(Ok(spans))
    }
    /// The same space curve in another support's UV, at the same normalized
    /// parameter, between the end poles of `ends`. Err asks for a split.
    fn transfer(
        &self,
        s: &Surface,
        c: &UvCurve,
        t: &Surface,
        ends: &UvCurve,
    ) -> R<Result<UvCurve, f64>> {
        let (p, q) = (ends.poles()[0], ends.poles()[ends.poles().len() - 1]);
        let limit = 0.5 * self.o.tolerance_mm;
        let good =
            |x: &UvCurve| validate_paired_pcurves_with_proof(s, t, c, x, limit, self.proof).is_ok();
        if s == t {
            let x = with_ends(c, p, q)?;
            if good(&x) {
                return Ok(Ok(x));
            }
        }
        if let Some(m) = equivalent_chart(s, t, self.signed_charts) {
            let signed = m.iter().any(|a| a.scale < 0.);
            let mapped = if signed {
                c.poles()
                    .iter()
                    .map(|&uv| exact_chart_uv(m, uv))
                    .collect::<Option<Vec<_>>>()
            } else {
                Some(
                    c.poles()
                        .iter()
                        .map(|uv| [m[0].map(uv[0]), m[1].map(uv[1])])
                        .collect(),
                )
            };
            if let Some(poles) = mapped {
                let mapped = UvCurve::new(c.axis().clone(), poles, c.weights().to_vec())?;
                // Signed chart transfer is an exact structural lane. Do
                // not alter even an endpoint to manufacture equivalence.
                // Other numerical contact paths retain their own checks.
                if !signed || (mapped.poles()[0] == p && mapped.poles().last() == Some(&q)) {
                    let x = if signed {
                        mapped
                    } else {
                        with_ends(&mapped, p, q)?
                    };
                    if good(&x) {
                        return Ok(Ok(x));
                    }
                }
            }
        }
        // Coordinate shared by both ends stays bitwise constant if it can.
        let settle = |x: UvCurve| -> Result<UvCurve, Error> {
            let mut poles = x.poles().to_vec();
            for k in 0..2 {
                let w = if k == 0 { t.axes().0 } else { t.axes().1 }.domain();
                let near = 1e-9 * (w[1] - w[0]);
                if p[k] == q[k] && poles.iter().all(|x| (x[k] - p[k]).abs() <= near) {
                    poles.iter_mut().for_each(|x| x[k] = p[k]);
                }
            }
            with_ends(
                &UvCurve::new(x.axis().clone(), poles, x.weights().to_vec())?,
                p,
                q,
            )
        };
        let bezier = |poles: Vec<Uv>, weights: Vec<f64>| -> Result<UvCurve, Error> {
            let d = poles.len() - 1;
            let axis = Axis::new(d, [vec![0.; d + 1], vec![1.; d + 1]].concat())?;
            UvCurve::new(axis, poles, weights)
        };
        if let Some((o, [base, a, b])) = affine(t) {
            let (e, f, g) = (dot(a, a), dot(a, b), dot(b, b));
            let det = e * g - f * f;
            let uv = |x: Point| -> Uv {
                let r = minus(x, base);
                let (x, y) = (dot(r, a), dot(r, b));
                [o[0] + (g * x - f * y) / det, o[1] + (e * y - f * x) / det]
            };
            let mapped = if affine(s).is_some() {
                let poles = c
                    .poles()
                    .iter()
                    .map(|&q| Ok(uv(lift(s, q)?)))
                    .collect::<Result<Vec<_>, Error>>()?;
                Some((poles, c.weights().to_vec()))
            } else {
                let origin = path(s, c, 0.)?[0];
                pullback(s, c, 0, origin).ok().map(|h| {
                    h.iter()
                        .map(|q| {
                            let x = std::array::from_fn(|k| origin[k] + q[k] / q[3]);
                            (uv(x), q[3])
                        })
                        .unzip()
                })
            };
            if let Some((poles, weights)) = mapped.filter(|m| m.0.len() <= 4) {
                let x = settle(bezier(poles, weights)?)?;
                if good(&x) {
                    return Ok(Ok(x));
                }
            }
        }
        // Knot lines of the target must be span ends.
        const SCAN: usize = 16;
        let mut path_uv = Vec::new();
        for i in 0..=SCAN {
            path_uv.push(invert(t, path(s, c, i as f64 / SCAN as f64)?[0])?.0);
        }
        for (k, axis) in [t.axes().0, t.axes().1].into_iter().enumerate() {
            let [lo, hi] = axis.domain();
            let near = 1e-9 * (hi - lo);
            for &knot in axis.knots().iter().filter(|&&x| x > lo && x < hi) {
                for i in 0..SCAN {
                    let d = [path_uv[i][k] - knot, path_uv[i + 1][k] - knot];
                    let inner = |x: f64| x.abs() > near;
                    if d[0] * d[1] > 0. || !(inner(d[0]) || inner(d[1])) {
                        continue;
                    }
                    // Touching a knot line at a span end is no crossing.
                    if (i == 0 && !inner(d[0])) || (i + 1 == SCAN && !inner(d[1])) {
                        continue;
                    }
                    let (mut l, mut r) = (i as f64 / SCAN as f64, (i + 1) as f64 / SCAN as f64);
                    for _ in 0..60 {
                        let m = 0.5 * (l + r);
                        let y = invert(t, path(s, c, m)?[0])?.0[k] - knot;
                        if y * d[0] > 0. {
                            l = m;
                        } else {
                            r = m;
                        }
                    }
                    return Ok(Err(0.5 * (l + r)));
                }
            }
        }
        let velocity = |uv: Uv, f: f64| -> R<Uv> {
            let j = t.jet_ordered(uv[0], uv[1], 1)?;
            let (a, b, r) = (j[1][0], j[0][1], path(s, c, f)?[1]);
            let (e, f, g) = (dot(a, a), dot(a, b), dot(b, b));
            let det = e * g - f * f;
            let (x, y) = (dot(r, a), dot(r, b));
            Ok([(g * x - f * y) / det, (e * y - f * x) / det])
        };
        let (d, e) = (velocity(p, 0.)?, velocity(q, 1.)?);
        let x = settle(bezier(
            vec![
                p,
                std::array::from_fn(|k| p[k] + d[k] / 3.),
                std::array::from_fn(|k| q[k] - e[k] / 3.),
                q,
            ],
            vec![1.; 4],
        )?)?;
        Ok(if good(&x) { Ok(x) } else { Err(0.5) })
    }
    /// Add one shared vertex inside a span.
    fn split(&mut self, origin: Origin, f: f64) -> R<()> {
        let v = self.vertices.len();
        match origin {
            Origin::Edges(e) => {
                let (line, [a, b]) = e[0].ok_or(ShellBooleanError::InvalidInput)?;
                let x = a + (b - a) * f;
                let p = self.on_line(line, x)?[0];
                self.vertices.push(p);
                if !self.mark(line, x, v) {
                    return Err(ShellBooleanError::InvalidInput);
                }
                if let Some((other, _)) = e[1] {
                    let y = self.nearest(other, p)?.0;
                    if !self.mark(other, y, v) {
                        return Err(ShellBooleanError::InvalidInput);
                    }
                }
            }
            Origin::Section(i) => {
                let s = &self.sections[i];
                let (faces, ends) = (s.faces, s.ends);
                let half = |x: f64, y: f64| -> R<[UvCurve; 2]> {
                    Ok([restrict(&s.curves[0], x, y)?, restrict(&s.curves[1], x, y)?])
                };
                let (l, r) = (half(0., f)?, half(f, 1.)?);
                let p = path(self.surface(0, faces[0]), &s.curves[0], f)?[0];
                self.vertices.push(p);
                self.sections[i] = Section {
                    faces,
                    ends: [ends[0], v],
                    curves: l,
                };
                self.sections.push(Section {
                    faces,
                    ends: [v, ends[1]],
                    curves: r,
                });
            }
            Origin::Divider(i) => {
                let d = &self.dividers[i];
                let (operand, face, ends) = (d.operand, d.face, d.ends);
                let (l, r) = (restrict(&d.curve, 0., f)?, restrict(&d.curve, f, 1.)?);
                let p = path(self.surface(operand, face), &d.curve, f)?[0];
                self.vertices.push(p);
                let half = |ends, curve| Divider {
                    operand,
                    face,
                    ends,
                    curve,
                };
                self.dividers[i] = half([ends[0], v], l);
                self.dividers.push(half([v, ends[1]], r));
            }
        }
        Ok(())
    }

    /// A straight native line parting the two visits of a pinched loop to
    /// its repeated vertex. The arrangement itself verifies that the line
    /// touches nothing else; None if no line between two corners works.
    fn unpinch(
        &self,
        [operand, face]: [usize; 2],
        // Start vertex and native point along the pinched loop.
        ring: &[(usize, Uv)],
        curves: &[UvCurve],
        boundary: usize,
    ) -> R<Option<Divider>> {
        let region = &self.ops[operand].face(face).region;
        let s = region.surface();
        let mut twice = None;
        for (i, x) in ring.iter().enumerate() {
            if let Some(j) = ring[..i].iter().position(|y| y.0 == x.0) {
                twice = Some((j, i));
                break;
            }
        }
        let Some((i, j)) = twice else {
            return Ok(None);
        };
        let mut lines = Vec::new();
        for x in &ring[i + 1..j] {
            for y in ring[j + 1..].iter().chain(&ring[..i]) {
                if x.0 != y.0 {
                    lines.push((distance(self.vertices[x.0], self.vertices[y.0]), *x, *y));
                }
            }
        }
        lines.sort_by(|a, b| a.0.total_cmp(&b.0));
        for (_, x, y) in lines {
            let curve = UvCurve::new(
                Axis::new(1, vec![0., 0., 1., 1.])?,
                vec![x.1, y.1],
                vec![1.; 2],
            )?;
            if place(region, curve.bezier_point(0.5)?) != TrimLocation::Inside
                || validate_paired_pcurves_with_proof(
                    s,
                    s,
                    &curve,
                    &curve,
                    self.o.tolerance_mm,
                    self.proof,
                )
                .is_err()
            {
                continue;
            }
            let mut all = curves.to_vec();
            all.push(curve.clone());
            if matches!(
                arrange_edges(region, &all, boundary, &mut None),
                Ok(_) | Err(ArrangementError::InvalidFace { .. })
            ) {
                return Ok(Some(Divider {
                    operand,
                    face,
                    ends: [x.0, y.0],
                    curve,
                }));
            }
        }
        Ok(None)
    }

    /// Divide every face. Err names spans to halve for the region guards, or
    /// a line that parts a pinched face.
    fn divide(&self, spans: &mut [Span]) -> R<Result<Vec<Part>, Need>> {
        let mut parts = Vec::new();
        for (operand, op) in self.ops.iter().enumerate() {
            for (face, f) in op.shell.faces().iter().enumerate() {
                let find = |spans: &[Span]| -> Vec<(usize, usize)> {
                    let mut on = Vec::new();
                    for (i, s) in spans.iter().enumerate() {
                        for (k, u) in s.uses.iter().enumerate() {
                            if (u.operand, u.face, u.contact_only) == (operand, face, false) {
                                on.push((i, k));
                            }
                        }
                    }
                    on
                };
                // A line of contact ending inside a face divides nothing.
                let degree = loop {
                    let on = find(spans);
                    let mut degree: BTreeMap<usize, usize> = BTreeMap::new();
                    for &(i, _) in &on {
                        for v in spans[i].ends {
                            *degree.entry(v).or_default() += 1;
                        }
                    }
                    let loose: Vec<_> = on
                        .into_iter()
                        .filter(|&(i, k)| {
                            matches!(spans[i].origin, Origin::Edges(_))
                                && spans[i].uses[k].left.is_none()
                                && spans[i].ends.iter().any(|v| degree[v] == 1)
                        })
                        .collect();
                    if loose.is_empty() {
                        break degree;
                    }
                    for (i, k) in loose {
                        spans[i].uses[k].contact_only = true;
                    }
                };
                let mut on = find(spans);
                on.sort_by_key(|&(i, k)| spans[i].uses[k].left.is_none());
                let boundary = on
                    .iter()
                    .filter(|&&(i, k)| spans[i].uses[k].left.is_some())
                    .count();
                let curves = on
                    .iter()
                    .map(|&(i, k)| {
                        let u = &spans[i].uses[k];
                        if u.left == Some(false) {
                            u.curve.reversed_bezier()
                        } else {
                            Ok(u.curve.clone())
                        }
                    })
                    .collect::<Result<Vec<_>, _>>()?;
                let mut pinched = None;
                let made = match arrange_edges(&f.region, &curves, boundary, &mut pinched) {
                    Ok(made) => made,
                    Err(source @ ArrangementError::InvalidFace { .. }) => {
                        if let Some(ring) = pinched {
                            let ring: Vec<_> = ring
                                .into_iter()
                                .map(|(e, forward)| {
                                    let (i, k) = on[e];
                                    let along = forward == (spans[i].uses[k].left != Some(false));
                                    let c = curves[e].poles();
                                    (
                                        spans[i].ends[usize::from(!along)],
                                        if forward { c[0] } else { c[c.len() - 1] },
                                    )
                                })
                                .collect();
                            return match self.unpinch([operand, face], &ring, &curves, boundary)? {
                                Some(d) => Ok(Err(Need::Divide(d))),
                                None => Err(ShellBooleanError::Arrangement {
                                    operand,
                                    face_id: f.id,
                                    source,
                                }),
                            };
                        }
                        let joins = |i: usize| spans[i].ends.iter().any(|v| degree[v] > 2);
                        let mut list: Vec<usize> =
                            on.iter().map(|x| x.0).filter(|&i| joins(i)).collect();
                        if list.is_empty() {
                            list = on.iter().map(|x| x.0).collect();
                        }
                        return Ok(Err(Need::Halve(list)));
                    }
                    Err(source) => {
                        return Err(ShellBooleanError::Arrangement {
                            operand,
                            face_id: f.id,
                            source,
                        })
                    }
                };
                for (region, rings) in made {
                    let arcs = rings
                        .into_iter()
                        .flatten()
                        .map(|(e, forward)| {
                            let (i, k) = on[e];
                            (i, forward == (spans[i].uses[k].left != Some(false)))
                        })
                        .collect();
                    parts.push(Part {
                        operand,
                        face,
                        region,
                        arcs,
                    });
                }
            }
        }
        Ok(Ok(parts))
    }

    fn pair(&self, operand: usize, face: usize, other: usize) -> bool {
        if operand == 0 {
            self.same[face][other]
        } else {
            self.same[other][face]
        }
    }
    /// Unit direction from a span to its left or right on the face, and the
    /// outward normal.
    fn into(&self, u: &SpanUse, left: bool, f: f64) -> R<(Point, Point)> {
        let j = u.curve.jet(at(&u.curve, f))?;
        let ([_, su, sv], n) = self.ops[u.operand].normal(u.face, j[0])?;
        let turn = if left { 1. } else { -1. };
        let push = |d: Uv| -> Point { std::array::from_fn(|k| su[k] * d[0] + sv[k] * d[1]) };
        let along = unit(push(j[1]));
        let d = push([-j[1][1] * turn, j[1][0] * turn]);
        let c = dot(d, along);
        let d = std::array::from_fn(|k| d[k] - c * along[k]);
        Ok((unit(d), unit(n)))
    }
    /// Which side of the other body a piece lies on beside one span. None
    /// if the other body does not reach the span.
    fn judge(&self, p: &Part, s: &Span, forward: bool) -> R<Option<Side>> {
        let conflict = || ShellBooleanError::InconsistentClassification {
            operand: p.operand,
            face_id: self.ops[p.operand].face(p.face).id,
        };
        let theirs: Vec<&SpanUse> = s.uses.iter().filter(|u| u.operand != p.operand).collect();
        if theirs.is_empty() {
            return Ok(None);
        }
        let own = s
            .uses
            .iter()
            .find(|u| (u.operand, u.face) == (p.operand, p.face))
            .ok_or(ShellBooleanError::InvalidInput)?;
        let mut answer: Option<Side> = None;
        for f in PROBES {
            let (d, n) = self.into(own, forward, f)?;
            // On a certified common support both faces leave the edge in one
            // tangent plane: to the same side they overlap, else they do not.
            let same = |u: &SpanUse| self.pair(p.operand, p.face, u.face);
            let on = |m: Point| {
                if dot(n, m) > 0. {
                    Side::Same
                } else {
                    Side::Opposite
                }
            };
            let side = match theirs[..] {
                [u] if u.left.is_none() => {
                    let (_, m) = self.into(u, true, f)?;
                    let x = dot(d, m);
                    if same(u) {
                        on(m)
                    } else if x.abs() < MIN_SIDE {
                        return Err(conflict());
                    } else if x < 0. {
                        Side::In
                    } else {
                        Side::Out
                    }
                }
                [u, w] => {
                    let (Some(l), Some(r)) = (u.left, w.left) else {
                        return Err(conflict());
                    };
                    // Angles about the edge, from the first face into the
                    // material to the second face.
                    let (a, m) = self.into(u, l, f)?;
                    let (b, q) = self.into(w, r, f)?;
                    let inward = m.map(|x| -x);
                    let angle = |x: Point| {
                        dot(x, inward)
                            .atan2(dot(x, a))
                            .rem_euclid(std::f64::consts::TAU)
                    };
                    let (wedge, x) = (angle(b), angle(d));
                    let full = std::f64::consts::TAU;
                    let clear = MIN_SIDE..=full - MIN_SIDE;
                    if !clear.contains(&wedge) {
                        return Err(conflict());
                    }
                    if same(u) && dot(d, a) > 0. {
                        on(m)
                    } else if same(w) && dot(d, b) > 0. {
                        on(q)
                    } else if !clear.contains(&x) || (x - wedge).abs() < MIN_SIDE {
                        // Tangent without a common support.
                        return Err(conflict());
                    } else if x < wedge {
                        Side::In
                    } else {
                        Side::Out
                    }
                }
                _ => return Err(conflict()),
            };
            if answer.replace(side).is_some_and(|x| x != side) {
                return Err(conflict());
            }
        }
        Ok(answer)
    }
    fn classify(&self, spans: &[Span], parts: &[Part]) -> R<Vec<Side>> {
        let conflict = |p: &Part| ShellBooleanError::InconsistentClassification {
            operand: p.operand,
            face_id: self.ops[p.operand].face(p.face).id,
        };
        let mut sides: Vec<Option<Side>> = vec![None; parts.len()];
        let mut users: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
        for (i, p) in parts.iter().enumerate() {
            for &(s, forward) in &p.arcs {
                match self.judge(p, &spans[s], forward)? {
                    Some(side) => {
                        if sides[i].replace(side).is_some_and(|x| x != side) {
                            return Err(conflict(p));
                        }
                    }
                    None => users.entry((p.operand, s)).or_default().push(i),
                }
            }
        }
        // Untouched spans never cross the other body's surface.
        let spread = |sides: &mut Vec<Option<Side>>, mut work: VecDeque<usize>| -> R<()> {
            while let Some(i) = work.pop_front() {
                for &(s, _) in &parts[i].arcs {
                    for &j in users.get(&(parts[i].operand, s)).into_iter().flatten() {
                        if !matches!(sides[i], Some(Side::In | Side::Out)) {
                            return Err(conflict(&parts[i]));
                        }
                        match sides[j] {
                            None => {
                                sides[j] = sides[i];
                                work.push_back(j);
                            }
                            x if x != sides[i] => return Err(conflict(&parts[j])),
                            _ => {}
                        }
                    }
                }
            }
            Ok(())
        };
        let known = (0..parts.len()).filter(|&i| sides[i].is_some()).collect();
        spread(&mut sides, known)?;
        // Bodies meeting only at points have no span to judge from.
        while let Some(i) = sides.iter().position(Option::is_none) {
            let p = &parts[i];
            let other = 1 - p.operand;
            let mut found = None;
            for &(s, _) in &p.arcs {
                let u = &spans[s].uses[0];
                let q = path(self.surface(u.operand, u.face), &u.curve, 0.5)?[0];
                if let Some(x) = measure::contains(self.ops[other].shell, q, self.o.tolerance_mm)? {
                    found = Some(if x { Side::In } else { Side::Out });
                    break;
                }
            }
            sides[i] = Some(found.ok_or(ShellBooleanError::ContainmentUnresolved)?);
            spread(&mut sides, VecDeque::from([i]))?;
        }
        Ok(sides.into_iter().flatten().collect())
    }

    /// A kept face touched by kept material without a shared edge or corner.
    fn check_contacts(&self, spans: &[Span], parts: &[Part], kept: &[usize]) -> R<()> {
        let mut used: [BTreeSet<usize>; 2] = Default::default();
        let mut corners: BTreeSet<(usize, usize, usize)> = BTreeSet::new();
        for &i in kept {
            let p = &parts[i];
            for &(s, _) in &p.arcs {
                for v in spans[s].ends {
                    used[p.operand].insert(v);
                    corners.insert((p.operand, p.face, v));
                }
            }
        }
        for (operand, own) in used.iter().enumerate() {
            let other = 1 - operand;
            for &v in own {
                let p = self.vertices[v];
                for &i in kept.iter().filter(|&&i| parts[i].operand == other) {
                    let part = &parts[i];
                    if corners.contains(&(other, part.face, v)) {
                        continue;
                    }
                    if let Some(uv) = self.on_face(other, part.face, p)? {
                        if place(&part.region, uv) != TrimLocation::Outside {
                            return Err(ShellBooleanError::NonManifoldContact { point_mm: p });
                        }
                    }
                }
            }
        }
        Ok(())
    }

    fn assemble(
        &self,
        spans: &[Span],
        parts: &[Part],
        sides: &[Side],
        operation: NativeBooleanOperation,
    ) -> R<NativeSolid> {
        use NativeBooleanOperation::*;
        let kept: Vec<usize> = (0..parts.len())
            .filter(|&i| {
                let (first, side) = (parts[i].operand == 0, sides[i]);
                match (operation, first) {
                    (Union, true) => matches!(side, Side::Out | Side::Same),
                    (Union, false) => side == Side::Out,
                    (Intersection, true) => matches!(side, Side::In | Side::Same),
                    (Intersection, false) | (Difference, false) => side == Side::In,
                    (Difference, true) => matches!(side, Side::Out | Side::Opposite),
                }
            })
            .collect();
        // Nothing removed and nothing added: the operand itself, unmarked.
        for (operand, op) in self.ops.iter().enumerate() {
            let whole = parts.iter().filter(|p| p.operand == operand).count();
            if kept.len() == whole
                && kept.iter().all(|&i| parts[i].operand == operand)
                && !(operation == Difference && operand == 1)
            {
                return NativeSolid::single(op.shell.clone(), operand);
            }
        }
        self.check_contacts(spans, parts, &kept)?;
        let mut faces = Vec::new();
        let mut users: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for (k, &i) in kept.iter().enumerate() {
            let p = &parts[i];
            let arcs = p
                .arcs
                .iter()
                .map(|&(s, forward)| {
                    users.entry(s).or_default().push(k);
                    let v = spans[s].ends.map(|v| v as u64 + 1);
                    NativeSewArc {
                        edge_id: s as u64 + 1,
                        vertices: if forward { v } else { [v[1], v[0]] },
                    }
                })
                .collect();
            let flip = operation == Difference && p.operand == 1;
            let outward = self.ops[p.operand].signs[p.face] * if flip { -1. } else { 1. };
            let ccw = p.region.ring_areas()?[0] > 0.;
            faces.push(NativeSewFace {
                id: k as u64 + 1,
                region: p.region.clone(),
                reversed: ccw == (outward < 0.),
                arcs,
            });
        }
        for (s, u) in &users {
            if u.len() > 2 {
                return Err(ShellBooleanError::NonManifoldContact {
                    point_mm: self.vertices[spans[*s].ends[0]],
                });
            }
        }
        let mut owner: Vec<Option<usize>> = vec![None; faces.len()];
        let mut shells = Vec::new();
        let mut at_vertex: BTreeMap<u64, usize> = BTreeMap::new();
        for start in 0..faces.len() {
            if owner[start].is_some() {
                continue;
            }
            let shell = shells.len();
            let mut group = Vec::new();
            let mut work = vec![start];
            while let Some(k) = work.pop() {
                if owner[k].is_some() {
                    continue;
                }
                owner[k] = Some(shell);
                group.push(faces[k].clone());
                for &(s, _) in &parts[kept[k]].arcs {
                    work.extend(&users[&s]);
                }
                for a in &faces[k].arcs {
                    // Two shells of one solid must not meet at a corner.
                    if *at_vertex.entry(a.vertices[0]).or_insert(shell) != shell {
                        return Err(ShellBooleanError::NonManifoldContact {
                            point_mm: self.vertices[a.vertices[0] as usize - 1],
                        });
                    }
                }
            }
            let sources = group
                .iter()
                .map(|f| {
                    let p = &parts[kept[f.id as usize - 1]];
                    (
                        f.id,
                        NativeBooleanSourceFace {
                            operand: p.operand,
                            face_id: self.ops[p.operand].face(p.face).id,
                        },
                    )
                })
                .collect();
            let sewn = sew_closed_native_boolean_region_shell(&group, self.o.tolerance_mm)
                .map_err(ShellBooleanError::Sewing)?;
            shells.push((sewn, sources));
        }
        NativeSolid::new(shells)
    }
}

/// None if no vertex, edge or face of one body lies on the other, unless
/// `always` asks for a result by this method anyway.
pub(super) fn boolean_with_proof(
    ops: &[Operand<'_>; 2],
    operation: NativeBooleanOperation,
    o: &ShellBooleanOptions,
    always: bool,
    proof: LiftProof,
) -> R<Option<NativeSolid>> {
    run(ops, operation, o, always, proof, ContactMode::Original)
}
pub(super) fn boolean_analytic_with_proof(
    ops: &[Operand<'_>; 2],
    operation: NativeBooleanOperation,
    o: &ShellBooleanOptions,
    proof: LiftProof,
) -> R<Option<NativeSolid>> {
    run(ops, operation, o, true, proof, ContactMode::Analytic)
}
pub(super) fn boolean_rational_round_section(
    ops: &[Operand<'_>; 2],
    operation: NativeBooleanOperation,
    o: &ShellBooleanOptions,
) -> R<Option<NativeSolid>> {
    run(
        ops,
        operation,
        o,
        true,
        LiftProof::Refined,
        ContactMode::Round,
    )
}
/// An explicitly signed exact-contact retry. The original contact modes
/// never interpret a negative native chart scale as coincident.
pub(super) fn boolean_signed_chart(
    ops: &[Operand<'_>; 2],
    operation: NativeBooleanOperation,
    o: &ShellBooleanOptions,
) -> R<Option<NativeSolid>> {
    let result = run(
        ops,
        operation,
        o,
        true,
        LiftProof::BooleanInterval,
        ContactMode::Signed,
    );
    if matches!(
        &result,
        Err(ShellBooleanError::Unresolved { .. } | ShellBooleanError::Arrangement { .. })
    ) {
        if let Ok(Some(solid)) = run(
            ops,
            operation,
            o,
            true,
            LiftProof::BooleanInterval,
            ContactMode::SignedAnalytic,
        ) {
            return Ok(Some(solid));
        }
    }
    result
}
#[derive(Clone, Copy, PartialEq, Eq)]
enum ContactMode {
    Original,
    Analytic,
    Round,
    Signed,
    SignedAnalytic,
}
fn run(
    ops: &[Operand<'_>; 2],
    operation: NativeBooleanOperation,
    o: &ShellBooleanOptions,
    always: bool,
    proof: LiftProof,
    mode: ContactMode,
) -> R<Option<NativeSolid>> {
    let signed = matches!(mode, ContactMode::Signed | ContactMode::SignedAnalytic);
    let analytic = matches!(
        mode,
        ContactMode::Analytic | ContactMode::Round | ContactMode::SignedAnalytic
    );
    let round_sections = mode == ContactMode::Round;
    let mut fuse = Fuse::new(ops, o, signed)?;
    fuse.analytic = analytic;
    fuse.proof = proof;
    fuse.round_sections = round_sections;
    let corners = |fuse: &Fuse<'_, '_>| -> [BTreeSet<usize>; 2] {
        [0, 1].map(|k| {
            let lines = fuse.lines.iter().filter(|l| l.operand == k);
            lines.flat_map(|l| l.marks.iter().map(|m| m.1)).collect()
        })
    };
    let [a, b] = corners(&fuse);
    let mut touching = !a.is_disjoint(&b);
    touching |= fuse.settle(0)?;
    touching |= fuse.cross_edges()?;
    if !(always || touching || fuse.touches_face()?) {
        return Ok(None);
    }
    while fuse.settle(0)? {}
    fuse.trace()?;
    if (round_sections && !fuse.used_round_section)
        || (analytic && !round_sections && !fuse.used_analytic)
    {
        return Ok(None);
    }
    for _ in 0..MAX_ROUNDS {
        fuse.corners.clear();
        let mut spans = match fuse.spans()? {
            Ok(spans) => spans,
            Err((origin, f)) => {
                fuse.split(origin, f)?;
                continue;
            }
        };
        let parts = match fuse.divide(&mut spans)? {
            Ok(parts) => parts,
            Err(Need::Divide(d)) => {
                fuse.dividers.push(d);
                continue;
            }
            Err(Need::Halve(list)) => {
                for i in list.into_iter().collect::<BTreeSet<_>>() {
                    fuse.split(spans[i].origin, 0.5)?;
                }
                continue;
            }
        };
        let sides = fuse.classify(&spans, &parts)?;
        return fuse.assemble(&spans, &parts, &sides, operation).map(Some);
    }
    Err(ShellBooleanError::ContactUnresolved)
}

#[cfg(test)]
mod signed_chart_tests {
    use super::*;

    fn source() -> Surface {
        let u = Axis::new(2, vec![0., 0., 0., 0.25, 0.75, 1., 1., 1.]).unwrap();
        let v = Axis::new(1, vec![0., 0., 0.5, 1., 1.]).unwrap();
        let mut p = vec![];
        let mut w = vec![];
        for j in 0..3 {
            for i in 0..5 {
                p.push([
                    i as f64,
                    j as f64,
                    (i * i + 3 * i * j + 2 * j * j) as f64 * 0.125,
                ]);
                w.push(0.5 + ((i + 2 * j) % 5) as f64 * 0.125);
            }
        }
        Surface::new(u, v, p, w).unwrap()
    }

    fn mapped(s: &Surface, maps: [ChartAxis; 2]) -> Surface {
        let (u, v) = s.axes();
        let (nu, nv) = (u.pole_count(), v.pole_count());
        let axis = |a: &Axis, m: ChartAxis| {
            let mut k: Vec<_> = a.knots().iter().map(|&x| m.exact_map(x).unwrap()).collect();
            if m.scale < 0. {
                k.reverse();
            }
            Axis::new(a.degree(), k).unwrap()
        };
        let mut p = vec![];
        let mut w = vec![];
        for j in 0..nv {
            for i in 0..nu {
                let x = if maps[0].scale < 0. { nu - 1 - i } else { i };
                let y = if maps[1].scale < 0. { nv - 1 - j } else { j };
                let k = y * nu + x;
                p.push(s.poles()[k]);
                w.push(s.weights()[k]);
            }
        }
        Surface::new(axis(u, maps[0]), axis(v, maps[1]), p, w).unwrap()
    }

    #[test]
    fn signed_dyadic_multispan_basis_and_control_identity() {
        let a = source();
        for [ru, rv] in [[true, false], [false, true], [true, true]] {
            let maps = [
                ChartAxis {
                    scale: if ru { -2. } else { 2. },
                    shift: 4.,
                },
                ChartAxis {
                    scale: if rv { -4. } else { 4. },
                    shift: -2.,
                },
            ];
            let b = mapped(&a, maps);
            assert!(equivalent_chart(&a, &b, false).is_none());
            let m = equivalent_chart(&a, &b, true).unwrap();
            for k in 0..2 {
                assert_eq!((m[k].scale, m[k].shift), (maps[k].scale, maps[k].shift));
            }
            let mut max_gap = 0_f64;
            // Never compare opposite derivative side conventions exactly at
            // interior knots; those have equal position, but may have a
            // genuine derivative jump. All samples below are off-knot.
            for u in [0.125, 0.375, 0.625, 0.875] {
                for v in [0.25, 0.75] {
                    let j = a.jet_ordered(u, v, 3).unwrap();
                    let q = exact_chart_uv(m, [u, v]).unwrap();
                    let k = b.jet_ordered(q[0], q[1], 3).unwrap();
                    for i in 0..=3 {
                        for l in 0..=3 - i {
                            let f = m[0].scale.powi(i as i32) * m[1].scale.powi(l as i32);
                            let gap = norm(std::array::from_fn(|d| j[i][l][d] - f * k[i][l][d]));
                            max_gap = max_gap.max(gap);
                        }
                    }
                }
            }
            assert!(max_gap < 1e-9, "signed world three-jet gap {max_gap}");
        }
    }

    #[test]
    fn signed_face_identity_requires_directed_outer_and_hole_roles() {
        let axis = || Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
        let s = Surface::new(
            axis(),
            axis(),
            vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [1., 1., 0.]],
            vec![1.; 4],
        )
        .unwrap();
        let chart = [
            ChartAxis {
                scale: -1.,
                shift: 1.,
            },
            ChartAxis {
                scale: 1.,
                shift: 0.,
            },
        ];
        let t = mapped(&s, chart);
        let ring = |corners: [Uv; 4]| -> Vec<UvCurve> {
            (0..4)
                .map(|i| {
                    UvCurve::new(axis(), vec![corners[i], corners[(i + 1) % 4]], vec![1.; 2])
                        .unwrap()
                })
                .collect()
        };
        let corners = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]];
        let a = NativeSewFace {
            id: 1,
            region: FreeTrimRegion::new(s, ring(corners), vec![]).unwrap(),
            reversed: false,
            arcs: vec![],
        };
        let mapped_corners = corners.map(|p| exact_chart_uv(chart, p).unwrap());
        let mut g = NativeSewFace {
            id: 2,
            region: FreeTrimRegion::new(t.clone(), ring(mapped_corners), vec![]).unwrap(),
            reversed: false,
            arcs: vec![],
        };
        assert_eq!(same_oriented_face_chart(&a, &g), Some(true));
        g.reversed = true;
        assert!(same_oriented_face_chart(&a, &g).is_none());
        // Reverse the actual physical traversal and face-use flag together;
        // the same physical outward orientation is then recovered.
        let reversed = [
            mapped_corners[2],
            mapped_corners[1],
            mapped_corners[0],
            mapped_corners[3],
        ];
        g.region = FreeTrimRegion::new(t.clone(), ring(reversed), vec![]).unwrap();
        assert_eq!(same_oriented_face_chart(&a, &g), Some(true));
        // Same full support and exact outer ring; a hole means different
        // material and can never certify duplicate face or solid identity.
        let hole = ring([[0.25, 0.25], [0.25, 0.75], [0.75, 0.75], [0.75, 0.25]]);
        g.region = FreeTrimRegion::new(t, ring(reversed), vec![hole]).unwrap();
        assert!(same_oriented_face_chart(&a, &g).is_none());
    }

    #[test]
    fn signed_equivalence_rejects_real_shift_tilt_knot_and_weight_change() {
        let a = source();
        let m = [
            ChartAxis {
                scale: -2.,
                shift: 4.,
            },
            ChartAxis {
                scale: -4.,
                shift: -2.,
            },
        ];
        let b = mapped(&a, m);
        assert!(equivalent_chart(&a, &b, true).is_some());
        let (u, v) = b.axes();
        for mode in 0..3 {
            let mut p = b.poles().to_vec();
            let mut w = b.weights().to_vec();
            if mode == 0 {
                p.iter_mut().for_each(|p| p[0] += 2_f64.powi(-48));
            } else if mode == 1 {
                p.iter_mut().for_each(|p| p[2] += p[1] * 2_f64.powi(-48));
            } else {
                w[0] = w[0].next_up();
            }
            let changed = Surface::new(u.clone(), v.clone(), p, w).unwrap();
            assert_ne!(b, changed);
            assert!(equivalent_chart(&a, &changed, true).is_none());
        }
        let mut k = u.knots().to_vec();
        k[3] = k[3].next_up();
        let changed = Surface::new(
            Axis::new(u.degree(), k).unwrap(),
            v.clone(),
            b.poles().to_vec(),
            b.weights().to_vec(),
        )
        .unwrap();
        assert!(equivalent_chart(&a, &changed, true).is_none());
        let wrong = ChartAxis {
            scale: -1.,
            shift: 1.,
        };
        assert!(wrong.exact_map(0.1).is_none());
    }
}
