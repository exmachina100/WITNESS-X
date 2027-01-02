//! One logical candidate side made of several original trim segments.
//!
//! A side is admitted only when its ordered segments are restrictions of
//! ONE positive-weight rational Bezier pcurve on one identical support.
//! Each restriction may carry its own native interval and its own
//! projective parameter gauge t = c*y/(1-y+c*y), c > 0, both of which are
//! recovered in closed form from the homogeneous C1 condition at each
//! joint. The parent is then certified by control-net comparison of every
//! original segment with the parent's own exact restriction. That bound
//! holds for the entire segment; it is neither sampled nor fitted.
//!
//! The parent only drives the solver. Original segments stay untouched and
//! every reported residual is measured on them. Acceptance does not rest on
//! the parent, the solver or stations: `segmented_proof` encloses the
//! solved surface directly against each original arc and support.
#[path = "segmented_proof.rs"]
mod proof;
pub use proof::SegmentContinuityBound;
/// Outward rounded Bezier cells, shared inside the crate.
pub(crate) mod enclosed {
    pub(crate) use super::proof::{cell, halves, homogeneous, spans, I, ZERO};
}
pub(in crate::boundary) use proof::{protected_rail_gap, Refusal};

use super::{
    certify_strip_normal, match_mixed_impl, measure, prepare_curve_strip, restrict_arc, uv,
    validate_trim_inward, Residuals, TrimEdgeMatch, TrimMatchError, TrimMatchReport,
    TrimMatchedBoundary, TrimStripIssue,
};
use crate::{
    boundary::{EdgeMatch, TrimCorrespondence},
    network::{Edge, EdgeRef, NetworkError, Seam},
    nurbs::{Axis, IsoCurve, Surface},
    refine::{align_mixed_network, surface_deviation_bound, Direction},
    spline_network::TransverseMap,
    trim::{FreeTrimRegion, UvCurve},
    Error, Point,
};

const MAX_SEGMENTS: usize = 8;
/// Smallest admitted share of the side's parameter or of its UV extent.
const MIN_SHARE: f64 = 1e-6;
/// Control-net deviation of a segment from its parent, in UV normalized by
/// the support domain.
const PARENT_UV_TOL: f64 = 1e-12;
use proof::POSITION_MM;
const TANGENT_DEG: f64 = 1e-6;
const CURVATURE_PER_MM: f64 = 1e-7;
/// Below this, the candidate already uses the parent's own gauge and the
/// parent is kept bit for bit.
const GAUGE_TOL: f64 = 1e-12;
const MAX_GAUGE_HALVINGS: usize = 40;
const STATIONS: usize = 33;

/// One original trim arc, or a partial span of it.
#[derive(Clone, Copy, Debug)]
pub struct TrimSideSegment<'a> {
    pub neighbor: &'a FreeTrimRegion,
    pub ring: usize,
    pub arc: usize,
    /// Increasing interval in the original arc's native parameter.
    pub span: [f64; 2],
    /// Requested geometric continuity, 0 to 2, on this segment.
    pub order: usize,
}

/// Segments are listed in the candidate edge's increasing direction.
/// `reverse` means every arc is traversed against its native parameter.
#[derive(Clone, Copy, Debug)]
pub struct SegmentedTrimMatch<'a> {
    pub candidate_edge: Edge,
    pub segments: &'a [TrimSideSegment<'a>],
    pub reverse: bool,
    /// Same meaning as [`TrimEdgeMatch::uv_offset`], shared by the side.
    pub uv_offset: [f64; 2],
    pub widths: [f64; 2],
    pub map: TransverseMap,
    pub shear: [f64; 2],
}
impl<'a> SegmentedTrimMatch<'a> {
    pub fn new(
        candidate_edge: Edge,
        segments: &'a [TrimSideSegment<'a>],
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
}

/// Joint `i` lies between listed segments `i` and `i + 1`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SegmentedSideIssue {
    /// Only 2 to 8 segments are admitted.
    SegmentCount,
    UnsupportedOrder {
        segment: usize,
    },
    InvalidArcOrInterval {
        segment: usize,
    },
    /// Not the identical native support surface of segment zero.
    MismatchedSupport {
        segment: usize,
    },
    /// Consecutive endpoints are not the same UV point. There is no
    /// tolerance: a small gap is reported, never merged.
    SegmentGap {
        joint: usize,
        gap_mm: f64,
    },
    ClosedSide,
    DegenerateSegment {
        segment: usize,
    },
    TangentBreak {
        joint: usize,
        angle_deg: f64,
    },
    CurvatureBreak {
        joint: usize,
        gap_per_mm: f64,
    },
    /// The joint may be geometrically smooth, but no single rational
    /// Bezier parent reproduces this segment. General piecewise sides are
    /// unsupported. The deviation is infinite if no parent exists at all.
    NotOneRationalArc {
        segment: usize,
        deviation_uv: f64,
    },
    /// The candidate edge's end speeds imply a projective gauge in which
    /// the parent no longer has admissible finite positive weights.
    DegenerateGauge {
        gauge: f64,
    },
    Geometry(Error),
}
impl From<Error> for SegmentedSideIssue {
    fn from(value: Error) -> Self {
        Self::Geometry(value)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SegmentedMatchError {
    /// `side` indexes the supplied segmented matches.
    Side {
        side: usize,
        issue: SegmentedSideIssue,
    },
    /// Whole-segment continuity against the original arc and support could
    /// not be proved within the unchanged gates. `bound` is the outward
    /// enclosure on the refusing subinterval, infinite where none exists.
    /// It is not evidence that the surface actually violates the gate.
    ContinuityNotProved {
        side: usize,
        segment: usize,
        order: usize,
        bound: SegmentContinuityBound,
    },
    /// The exact composition, preflight, solve or residual gate refused.
    Match(TrimMatchError),
}
impl<T: Into<TrimMatchError>> From<T> for SegmentedMatchError {
    fn from(value: T) -> Self {
        Self::Match(value.into())
    }
}

/// Strictly monotone map from the side fraction to one original segment's
/// native parameter: affine onto the segment, then projective with one
/// positive factor, then affine onto the native interval.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SegmentParameterMap {
    fractions: [f64; 2],
    native: [f64; 2],
    factor: f64,
}
fn projective(c: f64, y: f64) -> [f64; 2] {
    let d = 1. - y + c * y;
    [c * y / d, c / (d * d)]
}
impl SegmentParameterMap {
    /// Fractions of the complete side covered by this segment.
    pub fn side_interval(&self) -> [f64; 2] {
        self.fractions
    }
    /// Native parameters at the two ends, in side traversal order.
    pub fn native_interval(&self) -> [f64; 2] {
        self.native
    }
    /// Positive projective gauge of this segment within the parent.
    pub fn projective_factor(&self) -> f64 {
        self.factor
    }
    fn evaluate(&self, f: f64) -> Result<[f64; 2], Error> {
        let [a, b] = self.fractions;
        if !(a <= f && f <= b) {
            return Err(Error::InvalidInput);
        }
        let [z, dz] = projective(self.factor, ((f - a) / (b - a)).clamp(0., 1.));
        let extent = self.native[1] - self.native[0];
        let t = if f == a {
            self.native[0]
        } else if f == b {
            self.native[1]
        } else {
            self.native[0] + extent * z
        };
        Ok([t, extent * dz / (b - a)])
    }
    pub fn native_parameter(&self, side_fraction: f64) -> Result<f64, Error> {
        Ok(self.evaluate(side_fraction)?[0])
    }
    /// Signed derivative: positive throughout, or negative throughout for
    /// a reversed side.
    pub fn native_derivative(&self, side_fraction: f64) -> Result<f64, Error> {
        Ok(self.evaluate(side_fraction)?[1])
    }
}

/// Outward deviation of every original segment from a parent, normalized
/// UV and lifted. Used again whenever parent or maps change.
fn parent_bounds(
    segments: &[TrimSideSegment<'_>],
    parent: &UvCurve,
    maps: &[SegmentParameterMap],
) -> Result<[f64; 2], SegmentedSideIssue> {
    let share = |m: &SegmentParameterMap| m.fractions[1] - m.fractions[0];
    if let Some(segment) = maps
        .iter()
        .position(|m| share(m).is_nan() || share(m) <= MIN_SHARE)
    {
        return Err(SegmentedSideIssue::DegenerateSegment { segment });
    }
    let surface = segments[0].neighbor.surface();
    let domain = [surface.axes().0.domain(), surface.axes().1.domain()];
    let mut uv = 0_f64;
    for (segment, (s, m)) in segments.iter().zip(maps).enumerate() {
        let arc = &s.neighbor.loops()[s.ring][s.arc];
        let deviation_uv = proof::parent_deviation(parent, arc, m, domain);
        if !(m.factor.is_finite() && m.factor > 0. && deviation_uv <= PARENT_UV_TOL) {
            return Err(SegmentedSideIssue::NotOneRationalArc {
                segment,
                deviation_uv,
            });
        }
        uv = uv.max(deviation_uv);
    }
    let [a, b] = proof::derivative_bounds(surface);
    let lifted = (uv * (a + b).next_up()).next_up();
    if !lifted.is_finite() || lifted > POSITION_MM {
        return Err(SegmentedSideIssue::Geometry(Error::ConstraintViolation));
    }
    Ok([uv, lifted])
}

/// Certified single-arc parent of one ordered segment chain.
#[derive(Clone, Debug, PartialEq)]
pub struct CertifiedTrimSide {
    parent: UvCurve,
    maps: Vec<SegmentParameterMap>,
    uv_bound: f64,
    source_bound_mm: f64,
}
impl CertifiedTrimSide {
    /// Parent pcurve on [0, 1] in side traversal order.
    pub fn parent(&self) -> &UvCurve {
        &self.parent
    }
    pub fn maps(&self) -> &[SegmentParameterMap] {
        &self.maps
    }
    /// Control-net bound over every complete segment, UV normalized by the
    /// support domain.
    pub fn max_uv_deviation_bound(&self) -> f64 {
        self.uv_bound
    }
    /// The same deviation lifted by a derivative bound of the support.
    pub fn max_source_deviation_bound_mm(&self) -> f64 {
        self.source_bound_mm
    }
    /// Move to the candidate's gauge, x = C f / (1 - f + C f), and prove
    /// the moved, rounded parent and maps again.
    fn regauge(
        &mut self,
        segments: &[TrimSideSegment<'_>],
        gauge: f64,
    ) -> Result<(), SegmentedSideIssue> {
        let refuse = SegmentedSideIssue::DegenerateGauge { gauge };
        if !(gauge.is_finite() && gauge > 0.) {
            return Err(refuse);
        }
        if (gauge - 1.).abs() <= GAUGE_TOL {
            return Ok(());
        }
        let parent = UvCurve::new(
            self.parent.axis().clone(),
            self.parent.poles().to_vec(),
            scaled_weights(&self.parent, gauge),
        )
        .map_err(|_| refuse)?;
        let mut maps = self.maps.clone();
        for m in &mut maps {
            let f = m.fractions.map(|x| x / (gauge * (1. - x) + x));
            let speed = f.map(|f| 1. - f + gauge * f);
            m.factor *= speed[1] / speed[0];
            m.fractions = f;
        }
        let [uv_bound, source_bound_mm] = parent_bounds(segments, &parent, &maps)?;
        *self = Self {
            parent,
            maps,
            uv_bound,
            source_bound_mm,
        };
        Ok(())
    }
}

fn scaled_weights(curve: &UvCurve, c: f64) -> Vec<f64> {
    let mut scale = 1.;
    curve
        .weights()
        .iter()
        .map(|w| {
            let r = w * scale;
            scale *= c;
            r
        })
        .collect()
}

type H = [f64; 3];
/// Multi-affine polar form of a homogeneous Bernstein polynomial. Yields
/// the exact control points of any affine restriction or extension.
fn polar(h: &[H], a: f64, b: f64, b_count: usize) -> H {
    let mut work = h.to_vec();
    let p = h.len() - 1;
    for level in 0..p {
        let t = if level < b_count { b } else { a };
        for i in 0..p - level {
            work[i] = std::array::from_fn(|k| (1. - t) * work[i][k] + t * work[i + 1][k]);
        }
    }
    work[0]
}

fn unit(v: Point) -> Result<(Point, f64), Error> {
    let n = crate::norm(v);
    if !n.is_finite() || n <= 1e-12 {
        return Err(Error::Singular);
    }
    Ok((v.map(|x| x / n), n))
}
fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
/// Unit tangent and curvature vector of a lifted trim curve. Both are
/// independent of the segment's own parameterization.
fn tangent_curvature(s: &Surface, c: &UvCurve, t: f64) -> Result<(Point, Point), Error> {
    let j = c.lifted_jet(s, t)?;
    let (tangent, speed) = unit(j[1])?;
    let along = dot(j[2], tangent);
    let k = std::array::from_fn(|i| (j[2][i] - along * tangent[i]) / (speed * speed));
    Ok((tangent, k))
}

/// Projective gauge, cumulative parameter break and homogeneous scale of
/// every segment within their common parent on [0, 1].
struct Chain {
    factors: Vec<f64>,
    breaks: Vec<f64>,
    scales: Vec<f64>,
}

/// Homogeneous C1 at each joint, given the first segment's gauge. With r
/// the first/zeroth weight ratio of the next segment, g the
/// penultimate/last ratio of the previous one and e the adjacent legs:
///   c r e_b = l g e_a   and   c r - 1 = l (1 - g),
/// where l is the relative parent length and c the next gauge. No positive
/// solution means the chain leaves the affine chart in this gauge; the
/// error is the first segment that cannot continue.
fn chain(pieces: &[UvCurve], legs: &[[f64; 2]], first: f64) -> Result<Chain, usize> {
    let n = pieces[0].axis().degree();
    let mut factors = vec![first];
    let mut breaks = vec![0., 1.];
    let mut scales = vec![1.];
    for (i, w) in pieces.windows(2).enumerate() {
        let (wa, wb) = (w[0].weights(), w[1].weights());
        let g = wa[n - 1] / (wa[n] * factors[i]);
        let r = wb[1] / wb[0];
        let (ea, eb) = (legs[i][1], legs[i + 1][0]);
        let l = eb / (g * ea - eb * (1. - g));
        let c = (1. + l * (1. - g)) / r;
        if !(l.is_finite() && l > 0. && c.is_finite() && c > 0.) {
            return Err(i + 1);
        }
        scales.push(scales[i] * wa[n] * factors[i].powi(n as i32) / wb[0]);
        factors.push(c);
        breaks.push(breaks[i + 1] + l * (breaks[i + 1] - breaks[i]));
    }
    let length = breaks[breaks.len() - 1];
    if !length.is_finite() {
        return Err(pieces.len() - 1);
    }
    breaks.iter_mut().for_each(|b| *b /= length);
    Ok(Chain {
        factors,
        breaks,
        scales,
    })
}

/// A positive-weight parent admits every sufficiently small first gauge.
/// Find one, then move to the parent's own balanced gauge, in which its
/// two end weights are equal. The choice is therefore independent of how
/// segment zero happened to be parameterized.
fn balanced_chain(pieces: &[UvCurve], legs: &[[f64; 2]]) -> Result<Chain, SegmentedSideIssue> {
    let refuse = |segment| SegmentedSideIssue::NotOneRationalArc {
        segment,
        deviation_uv: f64::INFINITY,
    };
    let n = pieces[0].axis().degree();
    let mut first = 1.;
    let mut found = chain(pieces, legs, first);
    for _ in 0..MAX_GAUGE_HALVINGS {
        if found.is_ok() {
            break;
        }
        first *= 0.5;
        found = chain(pieces, legs, first);
    }
    let probe = found.map_err(refuse)?;
    let last = pieces.len() - 1;
    let end = probe.scales[last] * pieces[last].weights()[n] * probe.factors[last].powi(n as i32);
    let gauge = (pieces[0].weights()[0] / end).powf(1. / n as f64);
    if !(gauge.is_finite() && gauge > 0.) {
        return Err(refuse(last));
    }
    if (gauge - 1.).abs() <= GAUGE_TOL {
        return Ok(probe);
    }
    let x = probe.breaks[1];
    chain(pieces, legs, first * gauge / (gauge * (1. - x) + x)).map_err(refuse)
}

/// Prove that the ordered segments are one rational Bezier trim arc, and
/// return that arc with a strictly monotone map onto each original.
/// Requested orders are range-checked here but do not relax the proof.
pub fn certify_trim_side(
    segments: &[TrimSideSegment<'_>],
    reverse: bool,
) -> Result<CertifiedTrimSide, SegmentedSideIssue> {
    use SegmentedSideIssue::*;
    if !(2..=MAX_SEGMENTS).contains(&segments.len()) {
        return Err(SegmentCount);
    }
    let surface = segments[0].neighbor.surface();
    let domain = [surface.axes().0.domain(), surface.axes().1.domain()];
    let extent = domain.map(|d| d[1] - d[0]);
    let mut pieces: Vec<UvCurve> = vec![];
    for (segment, s) in segments.iter().enumerate() {
        if s.order > 2 {
            return Err(UnsupportedOrder { segment });
        }
        if s.neighbor.surface() != surface {
            return Err(MismatchedSupport { segment });
        }
        let arc = s
            .neighbor
            .loops()
            .get(s.ring)
            .and_then(|r| r.get(s.arc))
            .ok_or(InvalidArcOrInterval { segment })?;
        let piece = restrict_arc(arc, s.span).map_err(|_| InvalidArcOrInterval { segment })?;
        pieces.push(if reverse {
            piece.reversed_bezier()?
        } else {
            piece
        });
    }

    // Topology first: joints are identical UV points, or the same native
    // parameter of the same original arc. Nothing is snapped.
    let last = |c: &UvCurve| c.poles()[c.poles().len() - 1];
    for (joint, w) in pieces.windows(2).enumerate() {
        let (a, b) = (&segments[joint], &segments[joint + 1]);
        let ends = |s: &TrimSideSegment<'_>| s.span[usize::from(!reverse)];
        let starts = |s: &TrimSideSegment<'_>| s.span[usize::from(reverse)];
        let same_parameter = std::ptr::eq(a.neighbor, b.neighbor)
            && (a.ring, a.arc) == (b.ring, b.arc)
            && ends(a) == starts(b);
        let (p, q) = (last(&w[0]), w[1].poles()[0]);
        if p != q && !same_parameter {
            let x = surface.jet_ordered(p[0], p[1], 0)?[0][0];
            let y = surface.jet_ordered(q[0], q[1], 0)?[0][0];
            return Err(SegmentGap {
                joint,
                gap_mm: crate::distance(x, y),
            });
        }
    }
    let first_pole = pieces[0].poles()[0];
    let last_pole = last(&pieces[pieces.len() - 1]);
    if first_pole == last_pole {
        return Err(ClosedSide);
    }

    let normalized =
        |p: [f64; 2]| -> [f64; 2] { std::array::from_fn(|k| (p[k] - domain[k][0]) / extent[k]) };
    let lengths: Vec<f64> = pieces
        .iter()
        .map(|c| {
            c.poles()
                .windows(2)
                .map(|w| {
                    let (a, b) = (normalized(w[0]), normalized(w[1]));
                    (a[0] - b[0]).hypot(a[1] - b[1])
                })
                .sum()
        })
        .collect();
    let total: f64 = lengths.iter().sum();
    if let Some(segment) = lengths.iter().position(|l| *l <= MIN_SHARE * total) {
        return Err(DegenerateSegment { segment });
    }

    // Parameter-independent joint geometry gives a measured refusal.
    for (joint, w) in pieces.windows(2).enumerate() {
        let (ta, ka) = tangent_curvature(surface, &w[0], w[0].axis().domain()[1])?;
        let (tb, kb) = tangent_curvature(surface, &w[1], w[1].axis().domain()[0])?;
        let angle_deg = crate::norm(crate::cross(ta, tb))
            .atan2(dot(ta, tb))
            .to_degrees();
        if angle_deg > TANGENT_DEG {
            return Err(TangentBreak { joint, angle_deg });
        }
        let gap_per_mm = crate::distance(ka, kb);
        let scale = crate::norm(ka).max(crate::norm(kb));
        if gap_per_mm > CURVATURE_PER_MM.max(1e-9 * scale) {
            return Err(CurvatureBreak { joint, gap_per_mm });
        }
    }

    let degree = pieces.iter().map(|c| c.axis().degree()).max().unwrap_or(1);
    let constant: [Option<f64>; 2] = std::array::from_fn(|k| {
        pieces
            .iter()
            .flat_map(|c| c.poles())
            .all(|p| p[k] == first_pole[k])
            .then_some(first_pole[k])
    });
    for piece in &mut pieces {
        while piece.axis().degree() < degree {
            *piece = piece.elevated_bezier()?;
        }
    }

    let n = degree;
    let mut legs = vec![];
    for (segment, c) in pieces.iter().enumerate() {
        let leg = |j: usize| {
            let (a, b) = (normalized(c.poles()[j]), normalized(c.poles()[j + 1]));
            (b[0] - a[0]).hypot(b[1] - a[1])
        };
        let pair = [leg(0), leg(n - 1)];
        if pair.iter().any(|l| *l <= MIN_SHARE * lengths[segment]) {
            return Err(DegenerateSegment { segment });
        }
        legs.push(pair);
    }
    let Chain {
        factors,
        breaks,
        scales,
    } = balanced_chain(&pieces, &legs)?;
    if let Some(segment) = breaks
        .windows(2)
        .position(|w| w[1] - w[0] <= MIN_SHARE || !(w[1] - w[0]).is_finite())
    {
        return Err(DegenerateSegment { segment });
    }

    let homogeneous = |c: &UvCurve, factor: f64, scale: f64| -> Vec<H> {
        c.poles()
            .iter()
            .zip(scaled_weights(c, factor))
            .map(|(&p, w)| {
                let q = normalized(p);
                let w = w * scale;
                [q[0] * w, q[1] * w, w]
            })
            .collect()
    };
    let nets: Vec<Vec<H>> = pieces
        .iter()
        .zip(factors.iter().zip(&scales))
        .map(|(c, (&f, &s))| homogeneous(c, f, s))
        .collect();
    // Extend from the widest segment: the least extrapolation.
    let widest = (0..nets.len())
        .max_by(|&i, &j| {
            (breaks[i + 1] - breaks[i])
                .total_cmp(&(breaks[j + 1] - breaks[j]))
                .then(j.cmp(&i))
        })
        .unwrap_or(0);
    let refuse = |deviation_uv| NotOneRationalArc {
        segment: usize::from(widest == 0),
        deviation_uv,
    };
    let width = breaks[widest + 1] - breaks[widest];
    let (a, b) = (-breaks[widest] / width, (1. - breaks[widest]) / width);
    let mut poles = vec![];
    let mut weights = vec![];
    for j in 0..=n {
        let h = polar(&nets[widest], a, b, j);
        if !(h.iter().all(|x| x.is_finite()) && h[2] > 0.) {
            return Err(refuse(f64::INFINITY));
        }
        poles.push(if j == 0 {
            first_pole
        } else if j == n {
            last_pole
        } else {
            std::array::from_fn(|k| {
                constant[k].unwrap_or_else(|| domain[k][0] + extent[k] * (h[k] / h[2]))
            })
        });
        weights.push(h[2]);
    }
    let axis = Axis::new(n, [vec![0.; n + 1], vec![1.; n + 1]].concat())?;
    let parent = UvCurve::new(axis, poles, weights).map_err(|_| refuse(f64::INFINITY))?;

    let maps: Vec<SegmentParameterMap> = segments
        .iter()
        .enumerate()
        .map(|(i, s)| SegmentParameterMap {
            fractions: [breaks[i], breaks[i + 1]],
            native: if reverse {
                [s.span[1], s.span[0]]
            } else {
                s.span
            },
            factor: factors[i],
        })
        .collect();
    // Certify the returned, rounded parent against every whole original.
    let [uv_bound, source_bound_mm] = parent_bounds(segments, &parent, &maps)?;
    Ok(CertifiedTrimSide {
        parent,
        maps,
        uv_bound,
        source_bound_mm,
    })
}

#[derive(Clone, Debug, PartialEq)]
pub struct SegmentMatchReport {
    /// Residuals on the original arc. Angle and curvature are present only
    /// if this segment requested them.
    pub report: TrimMatchReport,
    /// Certified side fractions, and the same in the native along-edge
    /// parameter of the returned surface.
    pub candidate_interval: [f64; 2],
    pub candidate_parameter_interval: [f64; 2],
    pub map: SegmentParameterMap,
    /// Proved over the entire original segment at the side's solve order.
    pub proved: SegmentContinuityBound,
}
#[derive(Clone, Debug, PartialEq)]
pub struct SegmentedSideReport {
    pub candidate_edge: Edge,
    /// Strictest segment order. One surface side has one solve order; all
    /// segments pass its residual gates, so none is downgraded.
    pub solved_order: usize,
    pub segments: Vec<SegmentMatchReport>,
    /// Whole-edge control-net bound between the returned patch edge and the
    /// exact lift of the certified parent.
    pub certified_boundary_gap_bound_mm: f64,
    /// Whole-segment bound between the parent and the original arcs. Not
    /// to be added to the previous one: see `SegmentMatchReport::proved`
    /// for the total original-to-surface bound.
    pub certified_source_bound_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct SegmentedMatchedBoundary {
    pub boundary: TrimMatchedBoundary,
    pub sides: Vec<SegmentedSideReport>,
}

/// What the solver needs from one prepared logical side. The strip runs in
/// the candidate edge's direction.
pub(super) struct SolverSide<'a> {
    pub(super) source: SegmentedTrimMatch<'a>,
    pub(super) order: usize,
    pub(super) strip: Surface,
    pub(super) used_auxiliary: bool,
}

/// A segmented side after certification and exact strip composition.
struct PreparedSide<'a> {
    solver: SolverSide<'a>,
    cell: Surface,
    side: CertifiedTrimSide,
}

fn fractions(m: &SegmentParameterMap) -> impl Iterator<Item = f64> {
    let [a, b] = m.fractions;
    (0..STATIONS).map(move |i| {
        if i + 1 == STATIONS {
            b
        } else {
            a + (b - a) * i as f64 / (STATIONS - 1) as f64
        }
    })
}

/// The candidate edge may use any projective gauge of the parent. It is
/// fixed by end speeds; everything else about the edge must then agree.
fn candidate_gauge(
    candidate: &Surface,
    edge: Edge,
    source: &Surface,
    parent: &UvCurve,
) -> Result<f64, Error> {
    let mut ratio = [0.; 2];
    for (k, f) in [0., 1.].into_iter().enumerate() {
        let [u, v] = uv(candidate, edge, f);
        let j = candidate.jet_ordered(u, v, 1)?;
        let (tangent, axis) = match edge {
            Edge::UMin | Edge::UMax => (j[0][1], candidate.axes().1),
            _ => (j[1][0], candidate.axes().0),
        };
        let [lo, hi] = axis.domain();
        let speed = unit(tangent)?.1 * (hi - lo);
        ratio[k] = speed / unit(parent.lifted_jet(source, f)?[1])?.1;
    }
    Ok((ratio[0] / ratio[1]).sqrt())
}

fn prepare<'a>(
    candidate: &Surface,
    m: SegmentedTrimMatch<'a>,
    normal_direction: Point,
) -> Result<PreparedSide<'a>, SegmentedMatchError> {
    // The caller replaces the placeholder with the actual side index.
    let refuse = |issue| SegmentedMatchError::Side { side: 0, issue };
    let mut side = certify_trim_side(m.segments, m.reverse).map_err(refuse)?;
    let source = m.segments[0].neighbor.surface();
    let gauge = candidate_gauge(candidate, m.candidate_edge, source, &side.parent)?;
    side.regauge(m.segments, gauge).map_err(refuse)?;
    let order = m.segments.iter().map(|s| s.order).max().unwrap_or(0);
    let (strip, cell, used_auxiliary) =
        prepare_curve_strip(source, &side.parent, m.uv_offset, order)?;
    for (s, map) in m.segments.iter().zip(&side.maps) {
        validate_trim_inward(TrimEdgeMatch::new(
            m.candidate_edge,
            s.neighbor,
            s.ring,
            s.arc,
            s.span,
            m.reverse,
            s.order,
            m.uv_offset,
        ))?;
        // Measured on the original arc through its certified map.
        let mut gap = 0_f64;
        for f in fractions(map) {
            let [a, b] = uv(candidate, m.candidate_edge, f);
            let t = map.native_parameter(f)?;
            let [u, v] = s.neighbor.loops()[s.ring][s.arc].jet(t)?[0];
            let p = candidate.jet_ordered(a, b, 0)?[0][0];
            let q = source.jet_ordered(u, v, 0)?[0][0];
            gap = gap.max(crate::distance(p, q));
        }
        if !gap.is_finite() || gap > POSITION_MM {
            return Err(TrimMatchError::BoundaryGap {
                ring: s.ring,
                arc: s.arc,
                gap_mm: gap,
            }
            .into());
        }
    }
    if order > 0 {
        certify_strip_normal(&strip, 0.5, normal_direction, false)?;
    }
    Ok(PreparedSide {
        solver: SolverSide {
            source: m,
            order,
            strip,
            used_auxiliary,
        },
        cell,
        side,
    })
}

/// Whole-curve bound between two boundary curves after exact elevation and
/// knot union. Ruling both by one common vector reuses the native surface
/// refinement; it does not affect the difference being bounded.
fn edge_bound(a: &IsoCurve, b: &IsoCurve) -> Result<f64, TrimMatchError> {
    let ruled = |c: &IsoCurve| -> Result<Surface, Error> {
        let [lo, hi] = c.axis().domain();
        let knots = c
            .axis()
            .knots()
            .iter()
            .map(|t| (t - lo) / (hi - lo))
            .collect();
        let shifted = c.poles().iter().map(|p| [p[0], p[1], p[2] + 1.]);
        Surface::new(
            Axis::new(c.axis().degree(), knots)?,
            Axis::new(1, vec![0., 0., 1., 1.])?,
            c.poles().iter().copied().chain(shifted).collect(),
            [c.weights(), c.weights()].concat(),
        )
    };
    let edge = |patch| EdgeRef {
        patch,
        edge: Edge::VMin,
    };
    let seam = Seam {
        a: edge(0),
        b: edge(1),
        reverse: false,
        order: 0,
        widths: [1.; 2],
    };
    let s = align_mixed_network(&[ruled(a)?, ruled(b)?], &[seam])?;
    Ok(surface_deviation_bound(&s[0], &s[1])?)
}

/// Rounded f64 break parameters for representability checks and diagnostics.
/// The proof uses exact normalized side fractions, not these rounded values.
fn native_interval(along: &Axis, m: &SegmentParameterMap) -> [f64; 2] {
    let [lo, hi] = along.domain();
    m.fractions.map(|f| {
        if f == 0. {
            lo
        } else if f == 1. {
            hi
        } else {
            lo + (hi - lo) * f
        }
    })
}
fn along(surface: &Surface, edge: Edge) -> &Axis {
    match edge {
        Edge::UMin | Edge::UMax => surface.axes().1,
        _ => surface.axes().0,
    }
}

/// The solver's own admitted seam chart ranges. In particular a negative
/// scale would describe a surface folded back over the retained face.
pub(super) fn valid_chart(widths: [f64; 2], map: TransverseMap, shear: [f64; 2]) -> bool {
    map.valid()
        && widths.iter().all(|w| (1e-3..=1e3).contains(w))
        && shear.iter().all(|s| (-1.0..=1.0).contains(s))
}

fn prove(
    surface: &Surface,
    m: &SegmentedTrimMatch<'_>,
    maps: &[SegmentParameterMap],
    order: usize,
    side: usize,
) -> Result<Vec<SegmentContinuityBound>, SegmentedMatchError> {
    if !valid_chart(m.widths, m.map, m.shear) {
        return Err(NetworkError::InvalidInput.into());
    }
    let axis = along(surface, m.candidate_edge);
    let natives: Vec<_> = maps.iter().map(|map| native_interval(axis, map)).collect();
    // Break parameters are rounded in the native domain. A segment without
    // its own strictly increasing interval would leave part of the original
    // side unexamined.
    let degenerate = |segment| SegmentedMatchError::Side {
        side,
        issue: SegmentedSideIssue::DegenerateSegment { segment },
    };
    let mut reached = axis.domain()[0];
    let mut fraction_reached = 0.;
    for (segment, (n, map)) in natives.iter().zip(maps).enumerate() {
        let f = map.fractions;
        if !(f[0] == fraction_reached
            && f[0] < f[1]
            && f[1] <= 1.
            && n[0] == reached
            && n[1].is_finite()
            && n[0] < n[1])
        {
            return Err(degenerate(segment));
        }
        reached = n[1];
        fraction_reached = f[1];
    }
    if natives.len() != m.segments.len() || reached != axis.domain()[1] || fraction_reached != 1. {
        return Err(degenerate(natives.len().saturating_sub(1)));
    }
    m.segments
        .iter()
        .zip(maps.iter().zip(natives))
        .enumerate()
        .map(|(segment, (s, (map, native)))| {
            proof::certify_segment(surface, m, s, map, native, None, order).map_err(|e| match e {
                proof::Refusal::Side => {
                    TrimMatchError::Unsupported(TrimStripIssue::TransverseSide).into()
                }
                proof::Refusal::Bound(bound) => SegmentedMatchError::ContinuityNotProved {
                    side,
                    segment,
                    order,
                    bound,
                },
            })
        })
        .collect()
}

/// The same whole-segment proof for one ordinary trim match, whose
/// correspondence over the complete edge is affine, or `phi` if supplied.
pub(super) fn certify_single_arc(
    surface: &Surface,
    m: &TrimEdgeMatch<'_>,
    phi: Option<&TrimCorrespondence>,
) -> Result<SegmentContinuityBound, proof::Refusal> {
    let segment = TrimSideSegment {
        neighbor: m.neighbor,
        ring: m.ring,
        arc: m.arc,
        span: m.span,
        order: m.order,
    };
    let side = SegmentedTrimMatch {
        candidate_edge: m.candidate_edge,
        segments: std::slice::from_ref(&segment),
        reverse: m.reverse,
        uv_offset: m.uv_offset,
        widths: m.widths,
        map: m.map,
        shear: m.shear,
    };
    let map = SegmentParameterMap {
        fractions: [0., 1.],
        native: if m.reverse {
            [m.span[1], m.span[0]]
        } else {
            m.span
        },
        factor: 1.,
    };
    let whole = along(surface, m.candidate_edge).domain();
    proof::certify_segment(surface, &side, &segment, &map, whole, phi, m.order)
}

/// The same proof for one original segment on an explicit fraction interval
/// of the edge, under its own correspondence.
pub(super) fn certify_corresponded_segment(
    surface: &Surface,
    chart: &SegmentedTrimMatch<'_>,
    segment: &TrimSideSegment<'_>,
    side_interval: [f64; 2],
    phi: &TrimCorrespondence,
    order: usize,
) -> Result<SegmentContinuityBound, proof::Refusal> {
    let [a, b] = segment.span;
    let map = SegmentParameterMap {
        fractions: side_interval,
        native: if chart.reverse { [b, a] } else { [a, b] },
        factor: 1.,
    };
    let native = native_interval(along(surface, chart.candidate_edge), &map);
    proof::certify_segment(surface, chart, segment, &map, native, Some(phi), order)
}

/// Prove an existing surface edge against the original segments, without
/// solving. Returns whole-segment outward bounds at the strictest requested
/// order, or refuses if any of them cannot be proved within the gates.
/// `m.widths`, `m.map` and `m.shear` describe the seam chart that was
/// solved; an unsuitable chart can only cause a refusal.
pub fn certify_segmented_continuity(
    surface: &Surface,
    m: &SegmentedTrimMatch<'_>,
) -> Result<Vec<SegmentContinuityBound>, SegmentedMatchError> {
    let refuse = |issue| SegmentedMatchError::Side { side: 0, issue };
    let mut side = certify_trim_side(m.segments, m.reverse).map_err(refuse)?;
    let source = m.segments[0].neighbor.surface();
    let gauge = candidate_gauge(surface, m.candidate_edge, source, &side.parent)?;
    side.regauge(m.segments, gauge).map_err(refuse)?;
    let order = m.segments.iter().map(|s| s.order).max().unwrap_or(0);
    prove(surface, m, &side.maps, order, 0)
}

fn report(
    surface: &Surface,
    p: &PreparedSide<'_>,
    side: usize,
) -> Result<SegmentedSideReport, SegmentedMatchError> {
    let edge = p.solver.source.candidate_edge;
    let (direction, end) = match edge {
        Edge::UMin => (Direction::V, 0),
        Edge::UMax => (Direction::V, 1),
        Edge::VMin => (Direction::U, 0),
        Edge::VMax => (Direction::U, 1),
    };
    let across = match direction {
        Direction::U => surface.axes().1,
        Direction::V => surface.axes().0,
    };
    let bound = edge_bound(
        &surface.iso_curve(direction, across.domain()[end])?,
        &p.solver.strip.iso_curve(Direction::U, 0.)?,
    )?;
    if bound > POSITION_MM {
        return Err(NetworkError::Validation.into());
    }
    let proved = prove(
        surface,
        &p.solver.source,
        &p.side.maps,
        p.solver.order,
        side,
    )?;
    let strip_stations = super::trim_multicell::validation_fractions(&p.solver.strip, false);
    let mut segments = vec![];
    for ((s, map), proved) in p
        .solver
        .source
        .segments
        .iter()
        .zip(&p.side.maps)
        .zip(proved)
    {
        let [a, b] = map.fractions;
        let mut stations: Vec<f64> = fractions(map)
            .chain(strip_stations.iter().copied().filter(|f| a < *f && *f < b))
            .collect();
        stations.sort_by(f64::total_cmp);
        stations.dedup();
        let mut points = vec![];
        for &f in &stations {
            let t = map.native_parameter(f)?;
            points.push((f, s.neighbor.loops()[s.ring][s.arc].jet(t)?[0]));
        }
        let r = measure(surface, edge, &p.cell, p.solver.order, &points)?;
        let Residuals {
            gap,
            angle,
            curvature,
        } = r;
        r.gate(s.ring, s.arc, p.solver.order)?;
        segments.push(SegmentMatchReport {
            report: TrimMatchReport {
                candidate_edge: edge,
                ring: s.ring,
                arc: s.arc,
                neighbor_span: s.span,
                reverse: p.solver.source.reverse,
                requested_order: s.order,
                max_gap_mm: gap,
                max_normal_angle_deg: (s.order > 0).then_some(angle),
                max_shape_operator_gap: (s.order > 1).then_some(curvature),
                stations: stations.len(),
                used_auxiliary_jet_strip: p.solver.used_auxiliary,
            },
            candidate_interval: [a, b],
            candidate_parameter_interval: native_interval(along(surface, edge), map),
            map: *map,
            proved,
        });
    }
    Ok(SegmentedSideReport {
        candidate_edge: edge,
        solved_order: p.solver.order,
        segments,
        certified_boundary_gap_bound_mm: bound,
        certified_source_bound_mm: p.side.source_bound_mm,
    })
}

/// Mixed-order solve in which a candidate edge may meet an ordered chain
/// of original trim segments. Native edges, single trim arcs and chains
/// share one solve, one side per candidate edge. All four candidate
/// boundaries and every neighbor remain locked, and no source is modified.
///
/// Admitted: 2 to 8 segments that are provably one rational Bezier pcurve
/// on one identical support, within the existing strip profile. Corners,
/// piecewise curves, closed chains and several supports are refused.
pub fn match_segmented_neighbors(
    candidate: &Surface,
    native: &[EdgeMatch<'_>],
    trimmed: &[TrimEdgeMatch<'_>],
    segmented: &[SegmentedTrimMatch<'_>],
    normal_direction: Point,
) -> Result<SegmentedMatchedBoundary, SegmentedMatchError> {
    if native.len() + trimmed.len() + segmented.len() > 4 {
        return Err(NetworkError::InvalidInput.into());
    }
    let mut prepared = vec![];
    for (side, m) in segmented.iter().enumerate() {
        prepared.push(
            prepare(candidate, *m, normal_direction).map_err(|e| match e {
                SegmentedMatchError::Side { issue, .. } => {
                    SegmentedMatchError::Side { side, issue }
                }
                e => e,
            })?,
        );
    }
    let boundary = match_mixed_impl(
        candidate,
        native,
        trimmed,
        &prepared.iter().map(|p| &p.solver).collect::<Vec<_>>(),
        normal_direction,
        &[],
    )?;
    let sides = prepared
        .iter()
        .enumerate()
        .map(|(side, p)| report(&boundary.patch.surface, p, side))
        .collect::<Result<_, _>>()?;
    Ok(SegmentedMatchedBoundary { boundary, sides })
}
