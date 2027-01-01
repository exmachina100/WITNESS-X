//! Source compatibility of the knotted-side API with integration `2a20a4f0`.
//! The exhaustive match, the full pattern and the struct literal compile only
//! while no public variant or field is added, removed or renamed.
use witness_x::boundary::{
    CertifiedKnottedSides, EliminatedKnots, InteriorLine, KnottedSideError, NeighborSideError,
    NeighborSideReport, TrimMatchError, TrimMatchedBoundary,
};
use witness_x::{network::NetworkError, Error};

fn name(e: KnottedSideError) -> &'static str {
    match e {
        KnottedSideError::Neighbor(_) => "neighbor",
        KnottedSideError::NetworkBudget {
            cell: _,
            poles: _,
            limit: _,
        } => "network budget",
        KnottedSideError::NormalBudget { pairs: _, limit: _ } => "normal budget",
        KnottedSideError::CellLimit { cells: _, limit: _ } => "cell limit",
        KnottedSideError::TransverseKnots { side: _ } => "transverse knots",
        KnottedSideError::InteriorContinuity {
            fraction: _,
            required: _,
            available: _,
        } => "interior continuity",
    }
}

/// Takes the result apart and builds it again, naming every field.
pub fn rebuilt(r: CertifiedKnottedSides) -> CertifiedKnottedSides {
    let CertifiedKnottedSides {
        boundary,
        sides,
        eliminated,
        lines,
        network_poles,
    } = r;
    let (boundary, sides): (TrimMatchedBoundary, Vec<NeighborSideReport>) = (boundary, sides);
    let eliminated = eliminated
        .into_iter()
        .map(|e| EliminatedKnots {
            side: e.side,
            count: e.count,
            deviation_mm: e.deviation_mm,
        })
        .collect();
    let lines = lines
        .into_iter()
        .map(|l| InteriorLine {
            fraction: l.fraction,
            continuity: l.continuity,
        })
        .collect();
    CertifiedKnottedSides {
        boundary,
        sides,
        eliminated,
        lines,
        network_poles,
    }
}

#[test]
fn errors_keep_their_variants_and_conversions() {
    let e = KnottedSideError::from(NetworkError::Geometry(Error::Singular));
    assert_eq!(
        e,
        KnottedSideError::Neighbor(NeighborSideError::Match(TrimMatchError::Network(
            NetworkError::Geometry(Error::Singular)
        )))
    );
    assert_eq!(name(e), "neighbor");
    assert_eq!(
        name(KnottedSideError::TransverseKnots { side: Some(1) }),
        "transverse knots"
    );
}
