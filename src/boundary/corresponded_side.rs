//! One candidate edge against an ordered chain of original trim segments,
//! each with its own nonuniform correspondence.
//!
//! The segments are NOT recombined into one parent arc. Every segment owns
//! an exact fraction interval of the edge and a monotone map onto its
//! original arc, so they may be different curves. Their exact strips are
//! stitched for the existing solver, with junction smoothness established
//! only by exact inverse knot insertion. The existing certifier then proves
//! each original segment on its own interval; the intervals cover the edge
//! without omission.
use super::{
    certify_strip_normal,
    corresponded_trim::{compose, exceeds_solve_budget, MAX_COMPOSED_DEGREE},
    match_mixed_impl, prepare_curve_strip, restrict_arc,
    segmented_trim::{
        self, Refusal, SegmentedSideIssue, SegmentedTrimMatch, SolverSide, TrimSideSegment,
    },
    trim_jet_extension, trim_multicell, uv, validate_trim_inward, SegmentContinuityBound,
    TrimCorrespondence, TrimEdgeMatch, TrimMatchError, TrimMatchedBoundary, TrimStripIssue,
};
use crate::{
    network::{Edge, NetworkError},
    nurbs::{Axis, Surface},
    refine::{elevate_degree, restrict_surface, Direction},
    spline_network::TransverseMap,
    trim::UvCurve,
    Error, Point,
};

pub(super) const MAX_SEGMENTS: usize = 8;
/// Smallest admitted share of the edge, as for uniform segmented sides.
pub(super) const MIN_SHARE: f64 = 1e-6;
const STATIONS: usize = 33;
const POSITION_MM: f64 = 1e-8;

/// One original segment on the edge fractions `side_interval`.
#[derive(Clone, Copy, Debug)]
pub struct CorrespondedSegment<'a> {
    pub segment: TrimSideSegment<'a>,
    /// Exact fractions of the candidate edge. The first starts at 0, each
    /// next one starts where the previous ends, the last ends at 1.
    pub side_interval: [f64; 2],
    /// From the fraction within `side_interval` to the arc fraction, both in
    /// the candidate edge's direction.
    pub correspondence: &'a TrimCorrespondence,
}

/// Segments are listed in the candidate edge's increasing direction and
/// share one support, transverse offset and seam chart. `reverse` means
/// every arc is traversed against its native parameter.
#[derive(Clone, Copy, Debug)]
pub struct CorrespondedSideMatch<'a> {
    pub candidate_edge: Edge,
    pub segments: &'a [CorrespondedSegment<'a>],
    pub reverse: bool,
    pub uv_offset: [f64; 2],
    pub widths: [f64; 2],
    pub map: TransverseMap,
    pub shear: [f64; 2],
}
impl<'a> CorrespondedSideMatch<'a> {
    pub fn new(
        candidate_edge: Edge,
        segments: &'a [CorrespondedSegment<'a>],
        reverse: bool,
        uv_offset: [f64; 2],
    ) -> Self {
        Self {
            candidate_edge,
            segments,
            reverse,
            uv_offset,
            widths: [1.; 2],
            map: TransverseMap {
                scale: 1.,
                acceleration: 0.,
                jerk: 0.,
            },
            shear: [0.; 2],
        }
    }
    fn order(&self) -> usize {
        self.segments
            .iter()
            .map(|s| s.segment.order)
            .max()
            .unwrap_or(0)
    }
    fn chart(&self) -> SegmentedTrimMatch<'a> {
        SegmentedTrimMatch {
            candidate_edge: self.candidate_edge,
            segments: &[],
            reverse: self.reverse,
            uv_offset: self.uv_offset,
            widths: self.widths,
            map: self.map,
            shear: self.shear,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum CorrespondedSideError {
    Side {
        side: usize,
        issue: SegmentedSideIssue,
    },
    /// Fraction intervals do not cover the edge exactly once in order.
    /// `segment` is the first one that starts or ends wrongly.
    SideCoverage {
        side: usize,
        segment: usize,
    },
    /// At the junction after segment `joint`, only `available` continuous
    /// derivatives of the composed homogeneous strip, or of the solved
    /// surface along the edge, are proved. The side needs `required`.
    JunctionContinuity {
        side: usize,
        joint: usize,
        required: usize,
        available: usize,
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
impl<T: Into<TrimMatchError>> From<T> for CorrespondedSideError {
    fn from(value: T) -> Self {
        Self::Match(value.into())
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct CertifiedSideReport {
    pub candidate_edge: Edge,
    /// Strictest request on the side. Every segment is proved at it.
    pub solved_order: usize,
    /// One whole-segment bound per original segment, in listed order.
    pub proved: Vec<SegmentContinuityBound>,
}
#[derive(Clone, Debug, PartialEq)]
pub struct CertifiedSidesBoundary {
    pub boundary: TrimMatchedBoundary,
    pub sides: Vec<CertifiedSideReport>,
}

/// Original arc restricted to its span, in the edge direction.
pub(super) fn selected(
    s: &TrimSideSegment<'_>,
    reverse: bool,
) -> Result<UvCurve, SegmentedSideIssue> {
    let arc = &s.neighbor.loops()[s.ring][s.arc];
    let piece = restrict_arc(arc, s.span)
        .map_err(|_| SegmentedSideIssue::InvalidArcOrInterval { segment: 0 })?;
    Ok(if reverse {
        piece.reversed_bezier()?
    } else {
        piece
    })
}

/// Everything decided from the original data alone: arcs, support, exact
/// joints and exact coverage. Nothing is snapped or reordered.
fn admit(
    m: &CorrespondedSideMatch<'_>,
    side: usize,
) -> Result<Vec<UvCurve>, CorrespondedSideError> {
    use SegmentedSideIssue::*;
    let refuse = |issue| CorrespondedSideError::Side { side, issue };
    if !(1..=MAX_SEGMENTS).contains(&m.segments.len()) {
        return Err(refuse(SegmentCount));
    }
    if !segmented_trim::valid_chart(m.widths, m.map, m.shear) {
        return Err(NetworkError::InvalidInput.into());
    }
    let surface = m.segments[0].segment.neighbor.surface();
    let mut pieces: Vec<UvCurve> = vec![];
    let mut reached = 0.;
    for (segment, c) in m.segments.iter().enumerate() {
        let s = &c.segment;
        if s.order > 2 {
            return Err(refuse(UnsupportedOrder { segment }));
        }
        if s.neighbor.surface() != surface {
            return Err(refuse(MismatchedSupport { segment }));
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
            return Err(CorrespondedSideError::SideCoverage { side, segment });
        }
        if b - a <= MIN_SHARE {
            return Err(refuse(DegenerateSegment { segment }));
        }
        reached = b;
        pieces.push(selected(s, m.reverse).map_err(|e| {
            refuse(match e {
                InvalidArcOrInterval { .. } => InvalidArcOrInterval { segment },
                e => e,
            })
        })?);
    }
    if reached != 1. {
        return Err(CorrespondedSideError::SideCoverage {
            side,
            segment: m.segments.len() - 1,
        });
    }
    let last = |c: &UvCurve| c.poles()[c.poles().len() - 1];
    for (joint, w) in pieces.windows(2).enumerate() {
        let (a, b) = (&m.segments[joint].segment, &m.segments[joint + 1].segment);
        let end = a.span[usize::from(!m.reverse)];
        let start = b.span[usize::from(m.reverse)];
        let same_parameter = std::ptr::eq(a.neighbor, b.neighbor)
            && (a.ring, a.arc) == (b.ring, b.arc)
            && end == start;
        let (p, q) = (last(&w[0]), w[1].poles()[0]);
        if p != q && !same_parameter {
            let x = surface.jet_ordered(p[0], p[1], 0)?[0][0];
            let y = surface.jet_ordered(q[0], q[1], 0)?[0][0];
            return Err(refuse(SegmentGap {
                joint,
                gap_mm: crate::distance(x, y),
            }));
        }
    }
    if pieces[0].poles()[0] == last(&pieces[pieces.len() - 1]) {
        return Err(refuse(ClosedSide));
    }
    Ok(pieces)
}

/// Continuous derivatives the axis guarantees at every junction, checked
/// against the side's order.
fn junctions(
    axis: &Axis,
    m: &CorrespondedSideMatch<'_>,
    side: usize,
) -> Result<(), CorrespondedSideError> {
    let [lo, hi] = axis.domain();
    let required = m.order();
    for (joint, s) in m.segments[..m.segments.len() - 1].iter().enumerate() {
        let g = s.side_interval[1];
        let multiplicity = axis
            .knots()
            .iter()
            .filter(|k| ((**k - lo) / (hi - lo) - g).abs() <= 1e-12)
            .count();
        let available = axis.degree().saturating_sub(multiplicity);
        if available < required {
            return Err(CorrespondedSideError::JunctionContinuity {
                side,
                joint,
                required,
                available,
            });
        }
    }
    Ok(())
}

/// Exact composed pcurve of one segment, stated on its edge interval, after
/// the side, degree, budget and measured position checks on its original arc.
#[allow(clippy::too_many_arguments)]
pub(super) fn segment_curve(
    candidate: &Surface,
    edge: Edge,
    s: &TrimSideSegment<'_>,
    piece: &UvCurve,
    reverse: bool,
    uv_offset: [f64; 2],
    [f0, f1]: [f64; 2],
    phi: &TrimCorrespondence,
) -> Result<UvCurve, TrimMatchError> {
    validate_trim_inward(TrimEdgeMatch::new(
        edge, s.neighbor, s.ring, s.arc, s.span, reverse, s.order, uv_offset,
    ))?;
    let composed = (piece.poles().len() - 1) * (phi.ordinates().len() - 1);
    if composed > MAX_COMPOSED_DEGREE {
        return Err(TrimMatchError::Unsupported(TrimStripIssue::DegreeLimit));
    }
    if exceeds_solve_budget(candidate, edge, composed) {
        return Err(NetworkError::Geometry(Error::InvalidInput).into());
    }
    // Measured refusal on the original arc through its own map.
    let arc = &s.neighbor.loops()[s.ring][s.arc];
    let mut gap_mm = 0_f64;
    for i in 0..STATIONS {
        let y = i as f64 / (STATIONS - 1) as f64;
        let f = if i + 1 == STATIONS {
            f1
        } else {
            f0 + (f1 - f0) * y
        };
        let z = phi.evaluate(y)?;
        let z = if reverse { 1. - z } else { z };
        let t = if z == 1. {
            s.span[1]
        } else {
            s.span[0] + (s.span[1] - s.span[0]) * z
        };
        let [a, b] = uv(candidate, edge, f);
        let [u, v] = arc.jet(t)?[0];
        let p = candidate.jet_ordered(a, b, 0)?[0][0];
        let q = s.neighbor.surface().jet_ordered(u, v, 0)?[0][0];
        gap_mm = gap_mm.max(crate::distance(p, q));
    }
    if !gap_mm.is_finite() || gap_mm > POSITION_MM {
        return Err(TrimMatchError::BoundaryGap {
            ring: s.ring,
            arc: s.arc,
            gap_mm,
        });
    }
    let local = compose(piece, phi)?;
    let n = local.axis().degree();
    Ok(UvCurve::new(
        Axis::new(n, [vec![f0; n + 1], vec![f1; n + 1]].concat())?,
        local.poles().to_vec(),
        local.weights().to_vec(),
    )?)
}

/// Exact homogeneous join in U of surfaces on abutting U domains. Smoothness
/// is kept only where inverse knot insertion reproduces every coefficient.
pub(super) fn join_strips(strips: Vec<Surface>) -> Result<Surface, TrimMatchError> {
    let degree = strips
        .iter()
        .map(|s| s.axes().0.degree())
        .max()
        .unwrap_or(1);
    let mut cells = vec![];
    let mut cuts: Vec<f64> = vec![];
    for mut strip in strips {
        while strip.axes().0.degree() < degree {
            strip = elevate_degree(&strip, Direction::U)?;
        }
        let across = strip.axes().1.domain();
        for w in strip.axes().0.knots().windows(2).filter(|w| w[0] < w[1]) {
            if !cells.is_empty() {
                cuts.push(w[0]);
            }
            cells.push(restrict_surface(&strip, [[w[0], w[1]], across])?);
        }
    }
    if cuts.is_empty() {
        cells.pop().ok_or(Error::InvalidInput.into())
    } else {
        trim_multicell::stitch(&cells, &cuts)
    }
}

fn prepare<'a>(
    candidate: &Surface,
    m: &CorrespondedSideMatch<'a>,
    normal_direction: Point,
    side: usize,
) -> Result<SolverSide<'a>, CorrespondedSideError> {
    let pieces = admit(m, side)?;
    let order = m.order();
    let source = m.segments[0].segment.neighbor.surface();
    let mut curves = vec![];
    for (c, piece) in m.segments.iter().zip(&pieces) {
        curves.push(segment_curve(
            candidate,
            m.candidate_edge,
            &c.segment,
            piece,
            m.reverse,
            m.uv_offset,
            c.side_interval,
            c.correspondence,
        )?);
    }

    // All segments use the same kind of strip, so that they share one
    // transverse basis.
    let mut strips = vec![];
    let mut used_auxiliary = false;
    for c in &curves {
        let (strip, _, auxiliary) = prepare_curve_strip(source, c, m.uv_offset, order)?;
        used_auxiliary |= auxiliary;
        strips.push((strip, auxiliary));
    }
    if used_auxiliary {
        for (c, (strip, auxiliary)) in curves.iter().zip(&mut strips) {
            if !*auxiliary {
                *strip = trim_jet_extension::prepare_curve(source, c, m.uv_offset, order.max(1))?.0;
            }
        }
    }
    let strip = join_strips(strips.into_iter().map(|(s, _)| s).collect())?;
    junctions(strip.axes().0, m, side)?;
    trim_multicell::require_continuity(&strip, order)?;
    if order > 0 {
        certify_strip_normal(&strip, 0.5, normal_direction, false)?;
    }
    Ok(SolverSide {
        source: m.chart(),
        order,
        strip,
        used_auxiliary,
    })
}

fn prove(
    surface: &Surface,
    m: &CorrespondedSideMatch<'_>,
    side: usize,
) -> Result<CertifiedSideReport, CorrespondedSideError> {
    let order = m.order();
    let along = match m.candidate_edge {
        Edge::UMin | Edge::UMax => surface.axes().1,
        _ => surface.axes().0,
    };
    junctions(along, m, side)?;
    let chart = m.chart();
    let proved = m
        .segments
        .iter()
        .enumerate()
        .map(|(segment, c)| {
            segmented_trim::certify_corresponded_segment(
                surface,
                &chart,
                &c.segment,
                c.side_interval,
                c.correspondence,
                order,
            )
            .map_err(|e| match e {
                Refusal::Side => TrimMatchError::Unsupported(TrimStripIssue::TransverseSide).into(),
                Refusal::Bound(bound) => CorrespondedSideError::ContinuityNotProved {
                    side,
                    segment,
                    order,
                    bound,
                },
            })
        })
        .collect::<Result<_, _>>()?;
    Ok(CertifiedSideReport {
        candidate_edge: m.candidate_edge,
        solved_order: order,
        proved,
    })
}

/// Prove an existing surface edge against every original segment under the
/// supplied intervals and maps, without solving.
pub fn certify_corresponded_side(
    surface: &Surface,
    m: &CorrespondedSideMatch<'_>,
) -> Result<CertifiedSideReport, CorrespondedSideError> {
    admit(m, 0)?;
    prove(surface, m, 0)
}

/// Solve one patch whose edges may each meet a chain of original trim
/// segments with individual nonuniform maps, and return it only if every
/// original segment is proved. One side per candidate edge; a side with one
/// segment is allowed. Orders may differ per side. Within a side the
/// strictest request is solved and proved on all of its segments.
///
/// Proofs are one-sided along the edges. They do not cover the neighborhood
/// of a patch corner, nor smoothness of the patch interior away from the
/// edges where the candidate itself has lower continuity.
pub fn match_certified_corresponded_sides(
    candidate: &Surface,
    matches: &[CorrespondedSideMatch<'_>],
    normal_direction: Point,
) -> Result<CertifiedSidesBoundary, CorrespondedSideError> {
    if matches.is_empty() || matches.len() > 4 {
        return Err(NetworkError::InvalidInput.into());
    }
    let sides = matches
        .iter()
        .enumerate()
        .map(|(side, m)| prepare(candidate, m, normal_direction, side))
        .collect::<Result<Vec<_>, _>>()?;
    let sides: Vec<_> = sides.iter().collect();
    let boundary = match_mixed_impl(candidate, &[], &[], &sides, normal_direction, &[])?;
    let sides = matches
        .iter()
        .enumerate()
        .map(|(side, m)| prove(&boundary.patch.surface, m, side))
        .collect::<Result<_, _>>()?;
    Ok(CertifiedSidesBoundary { boundary, sides })
}
