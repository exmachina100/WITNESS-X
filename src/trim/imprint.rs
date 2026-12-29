//! Imprint complete paired intersection branches on two existing faces.
//!
//! Consumes the certified paired spans of the intersection stage directly.
//! Each branch splits exactly one current face on each side, one after the
//! other, and every resulting arc keeps its lineage to the original outline
//! or to its exact branch span. All-or-nothing: no partial imprint escapes.
//! This is face topology only; nothing here classifies faces against a
//! solid or assembles a Boolean.
use super::{
    partition::validate_pair, partition_free_region_between_domain_edges,
    partition_free_region_by_closed_pcurves, Error, FreeTrimPartition, FreeTrimPartitionChild,
    FreeTrimPartitionError, FreeTrimRegion, PairedFreeTrimPartitionError, PartitionSide,
    TrimArcOrigin, TrimLocation, TrimSegment, UvCurve,
};
use crate::intersection::{PairedPcurveSegment, PcurveEvidence};

const MAX_BRANCHES: usize = 16;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ImprintArcOrigin {
    /// Arc of the region originally supplied for this side.
    Original(TrimSegment),
    /// Span of a supplied branch, shared with the other side's faces.
    Cut { branch: usize, segment: usize },
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ImprintArcUse {
    pub origin: ImprintArcOrigin,
    /// Native parameter interval kept from that origin.
    pub source_span: [f64; 2],
    pub target: TrimSegment,
    /// Traversed against the origin's own direction.
    pub reversed: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ImprintFace {
    pub(super) region: FreeTrimRegion,
    pub(super) arcs: Vec<ImprintArcUse>,
}
impl ImprintFace {
    pub fn region(&self) -> &FreeTrimRegion {
        &self.region
    }
    pub fn arcs(&self) -> &[ImprintArcUse] {
        &self.arcs
    }
    fn original(region: &FreeTrimRegion) -> Self {
        let arcs = region
            .loops()
            .iter()
            .enumerate()
            .flat_map(|(loop_index, ring)| {
                ring.iter().enumerate().map(move |(segment_index, c)| {
                    let target = TrimSegment {
                        loop_index,
                        segment_index,
                    };
                    ImprintArcUse {
                        origin: ImprintArcOrigin::Original(target),
                        source_span: c.axis().domain(),
                        target,
                        reversed: false,
                    }
                })
            })
            .collect();
        Self {
            region: region.clone(),
            arcs,
        }
    }
    /// Compose one partition step with this face's own lineage. A step
    /// subdivides only outline arcs, which are always used forward.
    fn child(&self, branch: usize, part: &FreeTrimPartitionChild) -> Option<Self> {
        let arcs = part
            .arc_uses()
            .iter()
            .map(|x| match x.origin {
                TrimArcOrigin::Cutter { segment_index } => Some(ImprintArcUse {
                    origin: ImprintArcOrigin::Cut {
                        branch,
                        segment: segment_index,
                    },
                    source_span: x.source_span,
                    target: x.target,
                    reversed: x.reversed,
                }),
                TrimArcOrigin::Original(at) => {
                    let old = self.arcs.iter().find(|a| a.target == at)?;
                    let whole = old.source_span == x.source_span;
                    (whole || !old.reversed).then_some(ImprintArcUse {
                        origin: old.origin,
                        source_span: x.source_span,
                        target: x.target,
                        reversed: old.reversed != x.reversed,
                    })
                }
            })
            .collect::<Option<_>>()?;
        Some(Self {
            region: part.region().clone(),
            arcs,
        })
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum ImprintError {
    InvalidInput,
    Geometry(Error),
    /// The paired spans failed their fresh certificate on these supports.
    Pair {
        branch: usize,
        source: PairedFreeTrimPartitionError,
    },
    /// No single current face strictly contains the start of this branch.
    NoOwningFace {
        branch: usize,
        side: usize,
    },
    Cut {
        branch: usize,
        side: usize,
        source: FreeTrimPartitionError,
    },
    StaleSource,
    ReplayMismatch,
}
impl std::fmt::Display for ImprintError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "paired branch imprint: {self:?}")
    }
}
impl std::error::Error for ImprintError {}

#[derive(Clone, Debug, PartialEq)]
pub struct PairedBranchImprint {
    sources: [FreeTrimRegion; 2],
    branches: Vec<Vec<PairedPcurveSegment>>,
    faces: [Vec<ImprintFace>; 2],
    tolerance_mm: f64,
}
impl PairedBranchImprint {
    /// Faces of A (0) or B (1), in deterministic split order.
    ///
    /// # Panics
    /// If side is not 0 or 1.
    pub fn faces(&self, side: usize) -> &[ImprintFace] {
        &self.faces[side]
    }
    /// Branch spans with evidence recomputed on the supplied supports.
    pub fn branches(&self) -> &[Vec<PairedPcurveSegment>] {
        &self.branches
    }
    pub fn max_lift_gap_bound_mm(&self) -> f64 {
        self.branches
            .iter()
            .flatten()
            .map(|s| s.evidence.lift_gap_bound_mm)
            .fold(0., f64::max)
    }
    /// Exact replay against the current immutable regions. The calling
    /// document still checks its own revision before committing.
    pub fn revalidate(&self, a: &FreeTrimRegion, b: &FreeTrimRegion) -> Result<Self, ImprintError> {
        if [a, b] != [&self.sources[0], &self.sources[1]] {
            return Err(ImprintError::StaleSource);
        }
        let cuts: Vec<_> = self.branches.iter().map(Vec::as_slice).collect();
        let next = imprint_paired_branches(a, b, &cuts, self.tolerance_mm)?;
        if &next != self {
            return Err(ImprintError::ReplayMismatch);
        }
        Ok(next)
    }
}

fn is_closed(cutter: &[UvCurve]) -> bool {
    cutter.len() > 2 && cutter[0].poles().first() == cutter[cutter.len() - 1].poles().last()
}

fn cut_side(
    faces: &mut Vec<ImprintFace>,
    cutter: &[UvCurve],
    branch: usize,
    side: usize,
) -> Result<(), ImprintError> {
    let [lo, hi] = cutter[0].axis().domain();
    let probe = cutter[0]
        .bezier_point(lo + (hi - lo) * 0.5)
        .map_err(ImprintError::Geometry)?;
    let mut owner = None;
    for (i, face) in faces.iter().enumerate() {
        if face
            .region
            .classify(probe)
            .map_err(ImprintError::Geometry)?
            == TrimLocation::Inside
            && owner.replace(i).is_some()
        {
            return Err(ImprintError::NoOwningFace { branch, side });
        }
    }
    let owner = owner.ok_or(ImprintError::NoOwningFace { branch, side })?;
    let face = &faces[owner];
    // Only the start decides ownership. Crossing into another face makes
    // the cutter leave this material, which the partition itself refuses.
    let parts: FreeTrimPartition = if is_closed(cutter) {
        partition_free_region_by_closed_pcurves(&face.region, cutter)
    } else {
        partition_free_region_between_domain_edges(&face.region, cutter)
    }
    .map_err(|source| ImprintError::Cut {
        branch,
        side,
        source,
    })?;
    let children = [PartitionSide::First, PartitionSide::Second]
        .into_iter()
        .map(|s| face.child(branch, parts.child(s)))
        .collect::<Option<Vec<_>>>()
        .ok_or(ImprintError::ReplayMismatch)?;
    faces.splice(owner..=owner, children);
    Ok(())
}

/// Imprint complete open or closed paired branches on both regions.
///
/// Every span is certified again on the actual supports, ignoring supplied
/// evidence. An open branch must reach straight domain-side outer edges on
/// both sides, and a loop must be interior on both; a branch that is closed
/// on one side only, dangles, crosses another branch or a hole, or repeats
/// is refused without a result.
pub fn imprint_paired_branches(
    a: &FreeTrimRegion,
    b: &FreeTrimRegion,
    branches: &[&[PairedPcurveSegment]],
    tolerance_mm: f64,
) -> Result<PairedBranchImprint, ImprintError> {
    if !(1..=MAX_BRANCHES).contains(&branches.len()) {
        return Err(ImprintError::InvalidInput);
    }
    let mut faces = [
        vec![ImprintFace::original(a)],
        vec![ImprintFace::original(b)],
    ];
    let mut certified = Vec::with_capacity(branches.len());
    for (branch, segments) in branches.iter().enumerate() {
        let cutters = [
            segments.iter().map(|s| s.a.clone()).collect::<Vec<_>>(),
            segments.iter().map(|s| s.b.clone()).collect::<Vec<_>>(),
        ];
        let evidence: Vec<PcurveEvidence> =
            validate_pair(a, b, &cutters[0], &cutters[1], tolerance_mm)
                .map_err(|source| ImprintError::Pair { branch, source })?;
        if is_closed(&cutters[0]) != is_closed(&cutters[1]) {
            return Err(ImprintError::InvalidInput);
        }
        for side in 0..2 {
            cut_side(&mut faces[side], &cutters[side], branch, side)?;
        }
        certified.push(
            segments
                .iter()
                .zip(evidence)
                .map(|(s, evidence)| PairedPcurveSegment {
                    evidence,
                    ..s.clone()
                })
                .collect(),
        );
    }
    Ok(PairedBranchImprint {
        sources: [a.clone(), b.clone()],
        branches: certified,
        faces,
        tolerance_mm,
    })
}
