//! Single-arc trim matching accepted only on a whole-domain proof.
//!
//! The existing entry points validate at stations and stay unchanged. Here
//! every returned edge is additionally enclosed, over its whole length,
//! against the original arc on the original support by the same certifier
//! that guards segmented sides. The strip, the solver's residuals and the
//! stations are not inputs of that proof.
use super::{
    match_trimmed_neighbors, segmented_trim, validate_trim_inward, SegmentContinuityBound,
    TrimCorrespondence, TrimEdgeMatch, TrimMatchError, TrimMatchedBoundary, TrimStripIssue,
};
use crate::{network::NetworkError, nurbs::Surface, Point};

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum CertifiedTrimError {
    /// The whole-edge proof did not close within the unchanged gates.
    /// `bound` belongs to the refusing subinterval and is infinite where no
    /// enclosure exists. Unproved does not mean violated.
    ContinuityNotProved {
        /// Index into the supplied trim matches.
        edge: usize,
        order: usize,
        bound: SegmentContinuityBound,
    },
    Match(TrimMatchError),
}
impl<T: Into<TrimMatchError>> From<T> for CertifiedTrimError {
    fn from(value: T) -> Self {
        Self::Match(value.into())
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct CertifiedTrimmedBoundary {
    pub boundary: TrimMatchedBoundary,
    /// One proved whole-edge bound per supplied trim match, in order.
    pub proved: Vec<SegmentContinuityBound>,
}

pub(super) fn prove(
    surface: &Surface,
    m: &TrimEdgeMatch<'_>,
    phi: Option<&TrimCorrespondence>,
    edge: usize,
) -> Result<SegmentContinuityBound, CertifiedTrimError> {
    let arc = m.neighbor.loops().get(m.ring).and_then(|r| r.get(m.arc));
    let valid = arc.is_some_and(|c| {
        let [lo, hi] = c.axis().domain();
        lo <= m.span[0] && m.span[0] < m.span[1] && m.span[1] <= hi
    });
    if !valid || !m.uv_offset.iter().all(|x| x.is_finite()) {
        return Err(TrimMatchError::Unsupported(TrimStripIssue::InvalidArcOrInterval).into());
    }
    let chart = segmented_trim::valid_chart(m.widths, m.map, m.shear);
    if m.order > 2 || !chart {
        return Err(NetworkError::InvalidInput.into());
    }
    validate_trim_inward(*m)?;
    // The certifier proves the retained side again, over the entire arc and
    // from the trim ring itself.
    segmented_trim::certify_single_arc(surface, m, phi).map_err(|e| match e {
        segmented_trim::Refusal::Side => {
            TrimMatchError::Unsupported(TrimStripIssue::TransverseSide).into()
        }
        segmented_trim::Refusal::Bound(bound) => CertifiedTrimError::ContinuityNotProved {
            edge,
            order: m.order,
            bound,
        },
    })
}

/// Prove an existing surface edge against one original trim arc without
/// solving. The correspondence is the match's own affine one. `widths`,
/// `map` and `shear` describe the seam chart; an unsuitable chart can only
/// cause a refusal.
pub fn certify_trimmed_continuity(
    surface: &Surface,
    m: &TrimEdgeMatch<'_>,
) -> Result<SegmentContinuityBound, CertifiedTrimError> {
    prove(surface, m, None, 0)
}

/// [`match_trimmed_neighbors`] followed by the whole-edge proof of every
/// supplied match. Native isoparametric edges are not accepted, because
/// they have no such proof yet and would dilute the meaning of the result.
pub fn match_certified_trimmed_neighbors(
    candidate: &Surface,
    matches: &[TrimEdgeMatch<'_>],
    normal_direction: Point,
) -> Result<CertifiedTrimmedBoundary, CertifiedTrimError> {
    let boundary = match_trimmed_neighbors(candidate, matches, normal_direction)?;
    let proved = matches
        .iter()
        .enumerate()
        .map(|(edge, m)| prove(&boundary.patch.surface, m, None, edge))
        .collect::<Result<_, _>>()?;
    Ok(CertifiedTrimmedBoundary { boundary, proved })
}
