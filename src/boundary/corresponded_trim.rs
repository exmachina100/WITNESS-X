//! Certified trim matching under an explicit nonuniform correspondence.
//!
//! An ordinary trim match pairs the candidate edge fraction f with the
//! original arc affinely. Here the caller supplies a strictly monotone
//! rational map y = phi(f) from edge fraction to arc fraction. It is
//! composed exactly into the selected pcurve for the existing strip and
//! solver. The existing certifier then compares the solved surface with the
//! ORIGINAL arc and support under the same phi. Nothing is fitted, inferred
//! or sampled for acceptance.
use super::{
    certified_trim::{CertifiedTrimError, CertifiedTrimmedBoundary},
    certify_strip_normal, match_mixed_impl, prepare_curve_strip, restrict_arc,
    segmented_trim::{SegmentedTrimMatch, SolverSide},
    uv, validate_trim_inward, SegmentContinuityBound, TrimEdgeMatch, TrimMatchError,
};
use crate::{
    differential::exceeds_normal_pair_budget,
    network::{Edge, NetworkError},
    nurbs::{Axis, Surface},
    trim::UvCurve,
    Error, Point,
};

const MAX_DEGREE: usize = 6;
/// Existing strip limit along the edge.
pub(super) const MAX_COMPOSED_DEGREE: usize = 12;
const STATIONS: usize = 33;
const POSITION_MM: f64 = 1e-8;

/// Strictly increasing rational Bernstein map of [0, 1] onto itself.
///
/// With positive weights the derivative is a nonnegative combination of
/// ordinate differences, so strictly increasing ordinates prove strict
/// monotonicity everywhere. Other monotone maps are refused.
#[derive(Clone, Debug, PartialEq)]
pub struct TrimCorrespondence {
    ordinates: Vec<f64>,
    weights: Vec<f64>,
}
impl TrimCorrespondence {
    pub fn new(ordinates: Vec<f64>, weights: Vec<f64>) -> Result<Self, Error> {
        let n = ordinates.len();
        if !(2..=MAX_DEGREE + 1).contains(&n)
            || weights.len() != n
            || ordinates[0] != 0.
            || ordinates[n - 1] != 1.
            || !ordinates
                .windows(2)
                .all(|w| w[1].is_finite() && w[1] - w[0] >= 1e-6)
            || !weights.iter().all(|w| (1e-3..=1e3).contains(w))
        {
            return Err(Error::InvalidInput);
        }
        Ok(Self { ordinates, weights })
    }
    pub fn ordinates(&self) -> &[f64] {
        &self.ordinates
    }
    pub fn weights(&self) -> &[f64] {
        &self.weights
    }
    /// Arc fraction, in edge direction, at one edge fraction.
    pub fn evaluate(&self, f: f64) -> Result<f64, Error> {
        if !(0. ..=1.).contains(&f) {
            return Err(Error::InvalidInput);
        }
        if f == 0. || f == 1. {
            return Ok(f);
        }
        let mut h: Vec<[f64; 2]> = self
            .ordinates
            .iter()
            .zip(&self.weights)
            .map(|(y, w)| [y * w, *w])
            .collect();
        for level in (1..h.len()).rev() {
            for i in 0..level {
                h[i] = std::array::from_fn(|k| (1. - f) * h[i][k] + f * h[i + 1][k]);
            }
        }
        Ok((h[0][0] / h[0][1]).clamp(0., 1.))
    }
}

/// `edge.span` and `edge.reverse` select and orient the arc as usual. The
/// correspondence then runs from the candidate edge's start.
#[derive(Clone, Copy, Debug)]
pub struct CorrespondedTrimMatch<'a> {
    pub edge: TrimEdgeMatch<'a>,
    pub correspondence: &'a TrimCorrespondence,
}

fn binomial(n: usize, k: usize) -> f64 {
    (0..k.min(n - k)).fold(1., |r, i| r * (n - i) as f64 / (i + 1) as f64)
}
fn product(a: &[f64], b: &[f64]) -> Vec<f64> {
    let (m, n) = (a.len() - 1, b.len() - 1);
    let mut out = vec![0.; m + n + 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] += x * y * binomial(m, i) * binomial(n, j) / binomial(m + n, i + j);
        }
    }
    out
}

/// Exact homogeneous composition of a single-span pcurve with phi, up to
/// f64 coefficient rounding. It only drives the solver.
pub(super) fn compose(curve: &UvCurve, phi: &TrimCorrespondence) -> Result<UvCurve, Error> {
    let upper: Vec<f64> = phi
        .ordinates
        .iter()
        .zip(&phi.weights)
        .map(|(y, w)| y * w)
        .collect();
    let lower: Vec<f64> = phi
        .ordinates
        .iter()
        .zip(&phi.weights)
        .map(|(y, w)| (1. - y) * w)
        .collect();
    let base = curve.poles()[0];
    let component = |k: usize| {
        let mut work: Vec<Vec<f64>> = curve
            .poles()
            .iter()
            .zip(curve.weights())
            .map(|(p, w)| vec![if k == 2 { *w } else { (p[k] - base[k]) * w }])
            .collect();
        for level in (1..work.len()).rev() {
            for i in 0..level {
                let a = product(&lower, &work[i]);
                let b = product(&upper, &work[i + 1]);
                work[i] = a.iter().zip(b).map(|(x, y)| x + y).collect();
            }
        }
        work.swap_remove(0)
    };
    let polynomial = curve.weights().iter().chain(&phi.weights).all(|w| *w == 1.);
    let [u, v, w] = [component(0), component(1), component(2)];
    let n = w.len() - 1;
    let last = curve.poles()[curve.poles().len() - 1];
    let poles = (0..=n)
        .map(|i| match i {
            0 => base,
            i if i == n => last,
            _ => [base[0] + u[i] / w[i], base[1] + v[i] / w[i]],
        })
        .collect();
    // The denominator of a polynomial composition is one identically.
    let weights = if polynomial { vec![1.; n + 1] } else { w };
    UvCurve::new(
        Axis::new(n, [vec![0.; n + 1], vec![1.; n + 1]].concat())?,
        poles,
        weights,
    )
}

fn prove(
    surface: &Surface,
    m: &CorrespondedTrimMatch<'_>,
    edge: usize,
) -> Result<SegmentContinuityBound, CertifiedTrimError> {
    super::certified_trim::prove(surface, &m.edge, Some(m.correspondence), edge)
}

/// Prove an existing surface edge against one original arc under an
/// explicit correspondence, without solving.
pub fn certify_corresponded_continuity(
    surface: &Surface,
    m: &CorrespondedTrimMatch<'_>,
) -> Result<SegmentContinuityBound, CertifiedTrimError> {
    prove(surface, m, 0)
}

/// The solved patch is at least quintic, and at least as high along the
/// edge as the composed arc. If that alone exceeds the final normal guard's
/// budget, a solve can refuse with the guard's error before composing.
pub(super) fn exceeds_solve_budget(candidate: &Surface, edge: Edge, composed: usize) -> bool {
    let (u, v) = candidate.axes();
    let (along, across) = match edge {
        Edge::UMin | Edge::UMax => (v, u),
        _ => (u, v),
    };
    exceeds_normal_pair_budget(along.degree().max(composed).max(5), across.degree().max(5))
}

fn prepare<'a>(
    candidate: &Surface,
    m: &CorrespondedTrimMatch<'a>,
    normal_direction: Point,
) -> Result<SolverSide<'a>, TrimMatchError> {
    let e = &m.edge;
    if e.order > 2 {
        return Err(NetworkError::InvalidInput.into());
    }
    validate_trim_inward(*e)?;
    let original = &e.neighbor.loops()[e.ring][e.arc];
    let mut selected = restrict_arc(original, e.span)?;
    if e.reverse {
        selected = selected.reversed_bezier()?;
    }
    let composed = (selected.poles().len() - 1) * (m.correspondence.ordinates.len() - 1);
    if composed > MAX_COMPOSED_DEGREE {
        return Err(TrimMatchError::Unsupported(
            super::TrimStripIssue::DegreeLimit,
        ));
    }
    if exceeds_solve_budget(candidate, e.candidate_edge, composed) {
        return Err(NetworkError::Geometry(Error::InvalidInput).into());
    }
    let curve = compose(&selected, m.correspondence)?;
    // Measured refusal on the original arc through phi.
    let mut gap_mm = 0_f64;
    for i in 0..STATIONS {
        let f = i as f64 / (STATIONS - 1) as f64;
        let y = m.correspondence.evaluate(f)?;
        let y = if e.reverse { 1. - y } else { y };
        let t = if y == 1. {
            e.span[1]
        } else {
            e.span[0] + (e.span[1] - e.span[0]) * y
        };
        let [a, b] = uv(candidate, e.candidate_edge, f);
        let [u, v] = original.jet(t)?[0];
        let p = candidate.jet_ordered(a, b, 0)?[0][0];
        let q = e.neighbor.surface().jet_ordered(u, v, 0)?[0][0];
        gap_mm = gap_mm.max(crate::distance(p, q));
    }
    if gap_mm > POSITION_MM {
        return Err(TrimMatchError::BoundaryGap {
            ring: e.ring,
            arc: e.arc,
            gap_mm,
        });
    }
    let (strip, _, used_auxiliary) =
        prepare_curve_strip(e.neighbor.surface(), &curve, e.uv_offset, e.order)?;
    if e.order > 0 {
        certify_strip_normal(&strip, 0.5, normal_direction, false)?;
    }
    Ok(SolverSide {
        source: SegmentedTrimMatch {
            candidate_edge: e.candidate_edge,
            segments: &[],
            reverse: e.reverse,
            uv_offset: e.uv_offset,
            widths: e.widths,
            map: e.map,
            shear: e.shear,
        },
        order: e.order,
        strip,
        used_auxiliary,
    })
}

/// Solve one patch against original trim arcs with explicit nonuniform
/// correspondences and return it only if every edge is proved on its whole
/// original arc. Orders may differ per edge. All four candidate boundaries
/// and every neighbor stay locked.
///
/// `proved` holds one-sided statements along each selected edge. Where two
/// edges meet it does not assert one common tangent plane of all faces.
/// `boundary.edges` is empty, because no station report is involved.
pub fn match_certified_corresponded_trims(
    candidate: &Surface,
    matches: &[CorrespondedTrimMatch<'_>],
    normal_direction: Point,
) -> Result<CertifiedTrimmedBoundary, CertifiedTrimError> {
    let sides = matches
        .iter()
        .map(|m| prepare(candidate, m, normal_direction))
        .collect::<Result<Vec<_>, _>>()?;
    let sides: Vec<_> = sides.iter().collect();
    let boundary = match_mixed_impl(candidate, &[], &[], &sides, normal_direction, &[])?;
    let proved = matches
        .iter()
        .enumerate()
        .map(|(i, m)| prove(&boundary.patch.surface, m, i))
        .collect::<Result<_, _>>()?;
    Ok(CertifiedTrimmedBoundary { boundary, proved })
}
