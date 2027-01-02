//! One candidate edge across several native faces, with an individual
//! continuity order per segment.
//!
//! Every segment owns its face, edge interval, monotone map, transverse
//! offset and seam scale, and is proved at exactly its own order by the
//! existing certifier. Junction rule, for orders a and b of two adjacent
//! segments: the transverse rows 0..=min(a, b) are prescribed from both
//! faces and must join with min(a, b) continuous derivatives along the
//! edge. Rows above min(a, b) are prescribed on one side only.
//!
//! For min >= 1 that needs, with edge tangent t and transverse direction d,
//! one common normal and II_A(t, d) = II_B(t, d). For min = 2 also equal
//! II(t, t). II(d, d) may always differ unless both sides ask for order 2.
//!
//! Where orders differ, the patch is divided at the junction into two
//! patches of the existing network, each with its own seam order, joined by
//! an interior seam of the required smoothness, and rejoined exactly. No
//! prescribed value is invented for the free rows.
use super::{
    certify_strip_normal,
    corresponded_side::{join_strips, segment_curve, selected, MAX_SEGMENTS, MIN_SHARE},
    match_mixed_impl, prepare_curve_strip,
    segmented_trim::{
        self, Refusal, SegmentedSideIssue, SegmentedTrimMatch, SolverSide, TrimSideSegment,
    },
    trim_jet_extension, trim_multicell, uv, SegmentContinuityBound, TrimCorrespondence,
    TrimMatchError, TrimMatchedBoundary, TrimStripIssue,
};
use crate::{
    boundary::BoundaryPatch,
    differential::{analyze, certify_composed_trim_normal},
    network::{Edge, EdgeRef, Edit, NetworkError, Seam},
    nurbs::{Axis, Surface},
    refine::{align_mixed_network, elevate_degree, restrict_surface, Direction},
    spline_network::{SplineNetwork, TransverseMap},
    trim::UvCurve,
    Error, Point,
};

#[path = "knotted_side.rs"]
mod knotted_side;
pub use knotted_side::{
    match_certified_knotted_sides, match_certified_mixed_axis_sides, measure_corner_conflict,
    CertifiedKnottedSides, CertifiedMixedAxisSides, CornerCause, CornerConflict, CornerMeasure,
    CornerReport, EliminatedKnots, InteriorLine, KnottedSideError, MixedAxisError, NETWORK_POLES,
};

const POSITION_MM: f64 = 1e-8;
/// Relative size of a jump in a prescribed derivative row that already
/// rules out an exact join. Only a preflight with numbers: acceptance rests
/// on the exact join and the final proof.
const ROW_JUMP: f64 = 1e-8;
const STATIONS: usize = 33;

/// One original segment of a side.
#[derive(Clone, Copy, Debug)]
pub struct NeighborSegment<'a> {
    /// `segment.order` is this segment's own order, 0 to 2.
    pub segment: TrimSideSegment<'a>,
    /// Exact edge fractions. They abut and cover [0, 1].
    pub side_interval: [f64; 2],
    pub correspondence: &'a TrimCorrespondence,
    /// Whether the arc is traversed against its native parameter.
    pub reverse: bool,
    /// Into the retained part of this segment's face.
    pub uv_offset: [f64; 2],
    /// Ratio of the patch's inward speed to the lift of `uv_offset`.
    pub scale: f64,
}
#[derive(Clone, Copy, Debug)]
pub struct NeighborSideMatch<'a> {
    pub candidate_edge: Edge,
    pub segments: &'a [NeighborSegment<'a>],
    /// Minimum continuous derivatives of the patch along the edge at every
    /// junction, 0 to 2. The rule above applies if it asks for more.
    pub junction_order: usize,
}
impl NeighborSideMatch<'_> {
    fn required(&self, joint: usize) -> usize {
        let order = |i: usize| self.segments[i].segment.order;
        order(joint).min(order(joint + 1)).max(self.junction_order)
    }
    /// Indices after which the order changes.
    fn changes(&self) -> Vec<usize> {
        self.segments
            .windows(2)
            .enumerate()
            .filter(|(_, w)| w[0].segment.order != w[1].segment.order)
            .map(|(i, _)| i)
            .collect()
    }
    fn greatest(&self) -> f64 {
        self.segments.iter().fold(0., |m, s| m.max(s.scale))
    }
}

/// Measured f64 comparison of the two original faces at a junction, using
/// their own one-sided jets. Curvature gaps are per mm, along the unit edge
/// tangent t and unit transverse direction d of the first segment.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct JunctionMeasure {
    pub position_gap_mm: f64,
    pub normal_angle_deg: f64,
    pub edge_curvature_gap: f64,
    pub twist_curvature_gap: f64,
    pub transverse_curvature_gap: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum NeighborSideError {
    Side {
        side: usize,
        issue: SegmentedSideIssue,
    },
    SideCoverage {
        side: usize,
        segment: usize,
    },
    /// The rows prescribed by both faces do not join as the orders require.
    /// `available` is the number of continuous derivatives they do have,
    /// `None` if a prescribed row itself jumps.
    JunctionIncompatible {
        side: usize,
        joint: usize,
        required: usize,
        available: Option<usize>,
        measure: JunctionMeasure,
    },
    /// Different orders within one side are admitted on `VMin` and `VMax`
    /// only, with `UMin` and `UMax` sides of one order each.
    MixedOrderLayout {
        side: usize,
    },
    /// See `CertifiedTrimError::ContinuityNotProved`.
    ContinuityNotProved {
        side: usize,
        segment: usize,
        order: usize,
        bound: SegmentContinuityBound,
    },
    Match(TrimMatchError),
}
impl<T: Into<TrimMatchError>> From<T> for NeighborSideError {
    fn from(value: T) -> Self {
        Self::Match(value.into())
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct NeighborSideReport {
    pub candidate_edge: Edge,
    /// Whole-segment bounds, each at that segment's own order.
    pub proved: Vec<SegmentContinuityBound>,
    pub junctions: Vec<JunctionMeasure>,
    /// Continuous derivatives of the patch along the edge guaranteed by its
    /// knots at each junction.
    pub junction_continuity: Vec<usize>,
}
#[derive(Clone, Debug, PartialEq)]
pub struct CertifiedNeighborSides {
    pub boundary: TrimMatchedBoundary,
    pub sides: Vec<NeighborSideReport>,
}

/// A side decided from original data, as exact strips stated on the edge
/// fractions. Offsets are rescaled so that one seam scale serves the side.
struct Prepared {
    strips: Vec<Surface>,
    auxiliary: bool,
    measures: Vec<JunctionMeasure>,
    /// Joining derivatives of the rows shared at each junction, up to 2.
    available: Vec<Option<usize>>,
}

fn admit(m: &NeighborSideMatch<'_>, side: usize) -> Result<Vec<UvCurve>, NeighborSideError> {
    use SegmentedSideIssue::*;
    let refuse = |issue| NeighborSideError::Side { side, issue };
    if !(1..=MAX_SEGMENTS).contains(&m.segments.len()) {
        return Err(refuse(SegmentCount));
    }
    if m.junction_order > 2 {
        return Err(NetworkError::InvalidInput.into());
    }
    let mut pieces: Vec<UvCurve> = vec![];
    let mut ends: Vec<[Point; 2]> = vec![];
    let mut reached = 0.;
    for (segment, c) in m.segments.iter().enumerate() {
        let s = &c.segment;
        if s.order > 2 {
            return Err(refuse(UnsupportedOrder { segment }));
        }
        if !(1e-3..=1e3).contains(&c.scale) || !c.uv_offset.iter().all(|x| x.is_finite()) {
            return Err(NetworkError::InvalidInput.into());
        }
        if s.neighbor
            .loops()
            .get(s.ring)
            .and_then(|r| r.get(s.arc))
            .is_none()
        {
            return Err(refuse(InvalidArcOrInterval { segment }));
        }
        let [a, b] = c.side_interval;
        if a != reached || !(b > a && b <= 1.) {
            return Err(NeighborSideError::SideCoverage { side, segment });
        }
        if b - a <= MIN_SHARE {
            return Err(refuse(DegenerateSegment { segment }));
        }
        reached = b;
        let piece = selected(s, c.reverse).map_err(|_| refuse(InvalidArcOrInterval { segment }))?;
        let lift = |p: [f64; 2]| -> Result<Point, Error> {
            Ok(s.neighbor.surface().jet_ordered(p[0], p[1], 0)?[0][0])
        };
        let q = piece.poles();
        ends.push([lift(q[0])?, lift(q[q.len() - 1])?]);
        pieces.push(piece);
    }
    if reached != 1. {
        return Err(NeighborSideError::SideCoverage {
            side,
            segment: m.segments.len() - 1,
        });
    }
    // Different supports share no UV point, so the shared junction is a
    // world position within the unchanged position gate.
    for (joint, w) in ends.windows(2).enumerate() {
        let gap_mm = crate::distance(w[0][1], w[1][0]);
        if !gap_mm.is_finite() || gap_mm > POSITION_MM {
            return Err(refuse(SegmentGap { joint, gap_mm }));
        }
    }
    if crate::distance(ends[0][0], ends[ends.len() - 1][1]) <= POSITION_MM {
        return Err(refuse(ClosedSide));
    }
    Ok(pieces)
}

fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Compare the exact one-sided pullbacks of both faces at their junction.
fn junction(a: &Surface, b: &Surface) -> Result<JunctionMeasure, TrimMatchError> {
    let x = a.jet(a.axes().0.domain()[1], 0.)?;
    let y = b.jet(b.axes().0.domain()[0], 0.)?;
    let (p, q) = (analyze(&x)?, analyze(&y)?);
    let sign = if dot(p.normal, q.normal) < 0. {
        -1.
    } else {
        1.
    };
    let gap = |r: Point, s: Point| -> f64 {
        let (lr, ls) = (crate::norm(r), crate::norm(s));
        (0..3)
            .flat_map(|i| (0..3).map(move |j| (i, j)))
            .map(|(i, j)| r[i] * s[j] * (p.shape_operator[i][j] - sign * q.shape_operator[i][j]))
            .sum::<f64>()
            .abs()
            / (lr * ls)
    };
    let (t, d) = (x[1][0], x[0][1]);
    Ok(JunctionMeasure {
        position_gap_mm: crate::distance(x[0][0], y[0][0]),
        normal_angle_deg: crate::norm(crate::cross(p.normal, q.normal))
            .atan2(dot(p.normal, q.normal) * sign)
            .to_degrees(),
        edge_curvature_gap: gap(t, t),
        twist_curvature_gap: gap(t, d),
        transverse_curvature_gap: gap(d, d),
    })
}

/// Continuous along-derivatives, up to `most`, of the transverse rows
/// 0..=`rows` across a junction. Preflight in Cartesian jets.
fn row_continuity(
    a: &Surface,
    b: &Surface,
    rows: usize,
    most: usize,
) -> Result<Option<usize>, TrimMatchError> {
    let x = a.jet(a.axes().0.domain()[1], 0.)?;
    let y = b.jet(b.axes().0.domain()[0], 0.)?;
    let mut available = None;
    for k in 0..=most {
        // Total order three is all that native jets provide. A (2, 2) pair
        // is decided by the exact strip join alone in its last entry.
        for r in (0..=rows).filter(|r| k + r <= 3) {
            let size = crate::norm(x[k][r]).max(crate::norm(y[k][r])).max(1.);
            if crate::distance(x[k][r], y[k][r]) > ROW_JUMP * size {
                return Ok(available);
            }
        }
        available = Some(k);
    }
    Ok(available)
}

fn prepare(
    candidate: &Surface,
    m: &NeighborSideMatch<'_>,
    normal_direction: Point,
    side: usize,
) -> Result<Prepared, NeighborSideError> {
    let pieces = admit(m, side)?;
    let greatest = m.greatest();
    let mut curves = vec![];
    for (c, piece) in m.segments.iter().zip(&pieces) {
        curves.push((
            segment_curve(
                candidate,
                m.candidate_edge,
                &c.segment,
                piece,
                c.reverse,
                c.uv_offset,
                c.side_interval,
                c.correspondence,
            )?,
            // Never longer than the caller's own offset.
            c.uv_offset.map(|x| x * (c.scale / greatest)),
            c.segment.neighbor.surface(),
            c.segment.order,
        ));
    }
    let highest = curves.iter().map(|c| c.3).max().unwrap_or(0);
    let mut strips = vec![];
    for (c, offset, source, order) in &curves {
        let (strip, _, auxiliary) = prepare_curve_strip(source, c, *offset, *order)?;
        strips.push((strip, auxiliary));
    }
    // One transverse basis for the whole side.
    let auxiliary = strips.iter().any(|(_, a)| *a);
    let mut strips: Vec<Surface> = if auxiliary {
        curves
            .iter()
            .map(|(c, offset, source, _)| {
                Ok(trim_jet_extension::prepare_curve(source, c, *offset, highest.max(1))?.0)
            })
            .collect::<Result<_, TrimMatchError>>()?
    } else {
        strips.into_iter().map(|(s, _)| s).collect()
    };
    let across = strips
        .iter()
        .map(|s| s.axes().1.degree())
        .max()
        .unwrap_or(1);
    for (strip, c) in strips.iter_mut().zip(&curves) {
        while strip.axes().1.degree() < across {
            *strip = elevate_degree(strip, Direction::V)?;
        }
        if c.3 > 0 {
            let [a, b] = strip.axes().0.domain();
            certify_strip_normal(strip, a + (b - a) * 0.5, normal_direction, false)?;
        }
    }
    let mut measures = vec![];
    let mut joins = vec![];
    for (joint, w) in strips.windows(2).enumerate() {
        let measure = junction(&w[0], &w[1])?;
        let (a, b) = (
            m.segments[joint].segment.order,
            m.segments[joint + 1].segment.order,
        );
        let required = m.required(joint);
        let available = row_continuity(&w[0], &w[1], a.min(b), 2)?;
        if available.is_none_or(|k| k < required) {
            return Err(NeighborSideError::JunctionIncompatible {
                side,
                joint,
                required,
                available,
                measure,
            });
        }
        measures.push(measure);
        joins.push(available);
    }
    Ok(Prepared {
        strips,
        auxiliary,
        measures,
        available: joins,
    })
}

fn guaranteed(axis: &Axis, g: f64) -> usize {
    let [lo, hi] = axis.domain();
    let multiplicity = axis
        .knots()
        .iter()
        .filter(|k| ((**k - lo) / (hi - lo) - g).abs() <= 1e-12)
        .count();
    axis.degree().saturating_sub(multiplicity)
}

/// Join one side's strips between two of its segments and require the
/// smoothness their junctions need.
fn joined(
    m: &NeighborSideMatch<'_>,
    p: &Prepared,
    range: std::ops::Range<usize>,
    side: usize,
) -> Result<Surface, NeighborSideError> {
    let strip = join_strips(p.strips[range.clone()].to_vec())?;
    for joint in range.start..range.end - 1 {
        let required = m.required(joint);
        let [lo, hi] = strip.axes().0.domain();
        let g = (m.segments[joint].side_interval[1] - lo) / (hi - lo);
        let available = guaranteed(strip.axes().0, g);
        if available < required {
            return Err(NeighborSideError::JunctionIncompatible {
                side,
                joint,
                required,
                available: Some(available),
                measure: p.measures[joint],
            });
        }
    }
    trim_multicell::require_continuity(&strip, 0)?;
    Ok(strip)
}

fn seam_map(scale: f64) -> TransverseMap {
    TransverseMap {
        scale,
        acceleration: 0.,
        jerk: 0.,
    }
}
fn chart(
    edge: Edge,
    reverse: bool,
    uv_offset: [f64; 2],
    scale: f64,
) -> SegmentedTrimMatch<'static> {
    SegmentedTrimMatch {
        candidate_edge: edge,
        segments: &[],
        reverse,
        uv_offset,
        widths: [1.; 2],
        map: seam_map(scale),
        shear: [0.; 2],
    }
}

/// Divide the patch where orders change, solve all parts and seams in one
/// existing network, and rejoin the parts exactly.
fn solve_divided(
    candidate: &Surface,
    matches: &[NeighborSideMatch<'_>],
    prepared: &[Prepared],
    normal_direction: Point,
) -> Result<TrimMatchedBoundary, NeighborSideError> {
    // (fraction, smoothness needed by the side that changes order there)
    let mut cuts: Vec<(f64, usize)> = vec![];
    for (side, m) in matches.iter().enumerate() {
        let changes = m.changes();
        if !changes.is_empty() && !matches!(m.candidate_edge, Edge::VMin | Edge::VMax) {
            return Err(NeighborSideError::MixedOrderLayout { side });
        }
        for joint in changes {
            cuts.push((m.segments[joint].side_interval[1], m.required(joint)));
        }
    }
    cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
    cuts.dedup_by(|b, a| {
        let same = a.0 == b.0;
        if same {
            a.1 = a.1.max(b.1);
        }
        same
    });
    // The interior seam serves both edges. A junction of the opposite edge at
    // the same fraction can need more smoothness, which this edge's shared
    // rows must then have as well.
    for (g, order) in &mut cuts {
        let here = |m: &NeighborSideMatch<'_>| {
            (0..m.segments.len() - 1).find(|j| m.segments[*j].side_interval[1] == *g)
        };
        for m in matches {
            if let Some(joint) = here(m) {
                *order = (*order).max(m.required(joint));
            }
        }
        for (side, (m, p)) in matches.iter().zip(prepared).enumerate() {
            if let Some(joint) = here(m) {
                if p.available[joint].is_none_or(|k| k < *order) {
                    return Err(NeighborSideError::JunctionIncompatible {
                        side,
                        joint,
                        required: *order,
                        available: p.available[joint],
                        measure: p.measures[joint],
                    });
                }
            }
        }
    }
    let breaks: Vec<f64> = std::iter::once(0.)
        .chain(cuts.iter().map(|c| c.0))
        .chain([1.])
        .collect();
    let parts = breaks.len() - 1;

    let mut refined = candidate.clone();
    for d in [Direction::U, Direction::V] {
        while [refined.axes().0, refined.axes().1][usize::from(d == Direction::V)].degree() < 5 {
            refined = elevate_degree(&refined, d)?;
        }
    }
    let [lo, hi] = refined.axes().0.domain();
    let native = |f: f64| {
        if f == 1. {
            hi
        } else {
            lo + (hi - lo) * f
        }
    };
    let across = refined.axes().1.domain();
    let mut surfaces = vec![];
    for w in breaks.windows(2) {
        surfaces.push(restrict_surface(
            &refined,
            [[native(w[0]), native(w[1])], across],
        )?);
    }
    let (mut seams, mut maps) = (vec![], vec![]);
    let mut free = std::collections::BTreeSet::new();
    let mut add = |a: EdgeRef, b: EdgeRef, order: usize, widths: [f64; 2], scale: f64| {
        seams.push(Seam {
            a,
            b,
            reverse: false,
            order,
            widths,
        });
        maps.push(seam_map(scale));
    };
    let at = |patch, edge| EdgeRef { patch, edge };
    for (k, cut) in cuts.iter().enumerate() {
        // Equal native speed on both parts, so order means C^order in U.
        let widths = [breaks[k + 1] - breaks[k], breaks[k + 2] - breaks[k + 1]];
        add(at(k, Edge::UMax), at(k + 1, Edge::UMin), cut.1, widths, 1.);
        free.insert((k, Edge::UMax));
        free.insert((k + 1, Edge::UMin));
    }
    for (side, (m, p)) in matches.iter().zip(prepared).enumerate() {
        match m.candidate_edge {
            Edge::UMin | Edge::UMax => {
                let strip = joined(m, p, 0..m.segments.len(), side)?;
                let patch = if m.candidate_edge == Edge::UMin {
                    0
                } else {
                    parts - 1
                };
                surfaces.push(strip);
                add(
                    at(patch, m.candidate_edge),
                    at(surfaces.len() - 1, Edge::VMin),
                    m.segments[0].segment.order,
                    [1.; 2],
                    m.greatest(),
                );
            }
            _ => {
                let mut start = 0;
                for end in m
                    .changes()
                    .into_iter()
                    .map(|j| j + 1)
                    .chain([m.segments.len()])
                {
                    let strip = joined(m, p, start..end, side)?;
                    let [a, b] = strip.axes().0.domain();
                    for (k, w) in breaks.windows(2).enumerate() {
                        if w[0] < a || w[1] > b {
                            continue;
                        }
                        surfaces.push(restrict_surface(&strip, [[w[0], w[1]], [0., 1.]])?);
                        add(
                            at(k, m.candidate_edge),
                            at(surfaces.len() - 1, Edge::VMin),
                            m.segments[start].segment.order,
                            [1.; 2],
                            m.greatest(),
                        );
                    }
                    start = end;
                }
            }
        }
    }
    let aligned = align_mixed_network(&surfaces, &seams)?;
    let mut locks = vec![];
    for (patch, s) in aligned.iter().enumerate() {
        let (nu, nv) = (s.axes().0.pole_count(), s.axes().1.pole_count());
        for v in 0..nv {
            for u in 0..nu {
                let border = v == 0
                    || v + 1 == nv
                    || (u == 0 && !free.contains(&(patch, Edge::UMin)))
                    || (u + 1 == nu && !free.contains(&(patch, Edge::UMax)));
                if patch >= parts || border {
                    locks.push(Edit::Pole {
                        patch,
                        u,
                        v,
                        target: s.poles()[v * nu + u],
                    });
                }
            }
        }
    }
    let shears = vec![[0.; 2]; seams.len()];
    let network = SplineNetwork::new_variable_shear(aligned, seams, maps, shears, true)?;
    let solved = network.propose(&locks)?;
    let surface = join_strips(solved.surfaces[..parts].to_vec())?;
    for (side, m) in matches.iter().enumerate() {
        for joint in m.changes() {
            let (g, required) = (m.segments[joint].side_interval[1], m.required(joint));
            let available = guaranteed(surface.axes().0, g);
            if available < required {
                return Err(NeighborSideError::JunctionIncompatible {
                    side,
                    joint,
                    required,
                    available: Some(available),
                    measure: prepared[side].measures[joint],
                });
            }
        }
    }
    let bound = certify_composed_trim_normal(&surface, normal_direction)?.lower_bound;
    // The four locked boundaries, measured as in the undivided solve.
    let mut protected = 0_f64;
    for edge in [Edge::UMin, Edge::UMax, Edge::VMin, Edge::VMax] {
        for i in 0..STATIONS {
            let f = i as f64 / (STATIONS - 1) as f64;
            let [a, b] = uv(candidate, edge, f);
            let [c, d] = uv(&surface, edge, f);
            let x = candidate.jet_ordered(a, b, 0)?[0][0];
            let y = surface.jet_ordered(c, d, 0)?[0][0];
            protected = protected.max(crate::distance(x, y));
        }
    }
    if !protected.is_finite() || protected > POSITION_MM {
        return Err(NetworkError::Validation.into());
    }
    Ok(TrimMatchedBoundary {
        patch: BoundaryPatch {
            surface,
            projected_normal_lower_bound: bound,
        },
        native_edges: vec![],
        edges: vec![],
        max_protected_edge_gap_mm: protected,
        bridge_regularity: None,
    })
}

fn prove(
    surface: &Surface,
    m: &NeighborSideMatch<'_>,
    measures: Vec<JunctionMeasure>,
    side: usize,
) -> Result<NeighborSideReport, NeighborSideError> {
    let along = match m.candidate_edge {
        Edge::UMin | Edge::UMax => surface.axes().1,
        _ => surface.axes().0,
    };
    let mut junction_continuity = vec![];
    for (joint, measure) in measures.iter().enumerate() {
        let available = guaranteed(along, m.segments[joint].side_interval[1]);
        let required = m.required(joint);
        if available < required {
            return Err(NeighborSideError::JunctionIncompatible {
                side,
                joint,
                required,
                available: Some(available),
                measure: *measure,
            });
        }
        junction_continuity.push(available);
    }
    let proved = m
        .segments
        .iter()
        .enumerate()
        .map(|(segment, c)| {
            segmented_trim::certify_corresponded_segment(
                surface,
                &chart(m.candidate_edge, c.reverse, c.uv_offset, c.scale),
                &c.segment,
                c.side_interval,
                c.correspondence,
                c.segment.order,
            )
            .map_err(|e| match e {
                Refusal::Side => TrimMatchError::Unsupported(TrimStripIssue::TransverseSide).into(),
                Refusal::Bound(bound) => NeighborSideError::ContinuityNotProved {
                    side,
                    segment,
                    order: c.segment.order,
                    bound,
                },
            })
        })
        .collect::<Result<_, _>>()?;
    Ok(NeighborSideReport {
        candidate_edge: m.candidate_edge,
        proved,
        junctions: measures,
        junction_continuity,
    })
}

/// Prove an existing surface edge against every original segment at that
/// segment's own order, without solving. Junction rows are checked first.
pub fn certify_neighbor_side(
    surface: &Surface,
    m: &NeighborSideMatch<'_>,
    normal_direction: Point,
) -> Result<NeighborSideReport, NeighborSideError> {
    let p = prepare(surface, m, normal_direction, 0)?;
    prove(surface, m, p.measures, 0)
}

/// Solve one patch whose edges may each cross several native faces with a
/// different order per segment. It is returned only if every original
/// segment is proved at its own order and every junction has the smoothness
/// stated in the module rule. Orders are never lowered. A segment is also
/// never solved to more than it asks for, except where rows are shared.
///
/// Proofs are one-sided along the edges. They do not cover patch corners or
/// claim curvature continuity across the junction line inside the patch.
pub fn match_certified_neighbor_sides(
    candidate: &Surface,
    matches: &[NeighborSideMatch<'_>],
    normal_direction: Point,
) -> Result<CertifiedNeighborSides, NeighborSideError> {
    let mut used = std::collections::BTreeSet::new();
    if matches.is_empty() || !matches.iter().all(|m| used.insert(m.candidate_edge)) {
        return Err(NetworkError::InvalidInput.into());
    }
    let prepared = matches
        .iter()
        .enumerate()
        .map(|(side, m)| prepare(candidate, m, normal_direction, side))
        .collect::<Result<Vec<_>, _>>()?;
    let boundary = if matches.iter().any(|m| !m.changes().is_empty()) {
        solve_divided(candidate, matches, &prepared, normal_direction)?
    } else {
        let sides = matches
            .iter()
            .zip(&prepared)
            .enumerate()
            .map(|(side, (m, p))| {
                Ok(SolverSide {
                    source: chart(m.candidate_edge, false, [0.; 2], m.greatest()),
                    order: m.segments[0].segment.order,
                    strip: joined(m, p, 0..m.segments.len(), side)?,
                    used_auxiliary: p.auxiliary,
                })
            })
            .collect::<Result<Vec<_>, NeighborSideError>>()?;
        let sides: Vec<_> = sides.iter().collect();
        match_mixed_impl(candidate, &[], &[], &sides, normal_direction, &[])?
    };
    let sides = matches
        .iter()
        .zip(prepared)
        .enumerate()
        .map(|(side, (m, p))| prove(&boundary.patch.surface, m, p.measures, side))
        .collect::<Result<_, _>>()?;
    Ok(CertifiedNeighborSides { boundary, sides })
}
