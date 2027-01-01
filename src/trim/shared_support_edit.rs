//! Atomic edits on two complementary free trim regions that share one
//! original native support. The partition proves topology before editing;
//! this document never partitions, sews, refits or independently moves a face.
use super::{
    FreeTrimPartition, FreeTrimPartitionError, FreeTrimRegion, PartitionSide, TrimLocation,
    TrimPartitionArcUse,
};
use crate::{
    differential::{certify_rational_surface_normal, NormalCertificate},
    network::{Edit, NetworkError},
    nurbs::Surface,
    spline_network::SplineNetwork,
    Error, Point,
};
use std::{collections::BTreeSet, sync::atomic::Ordering};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct SharedSupportId(pub u64);

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct SharedRegionId(pub u64);

/// A pole edit explicitly targets the shared support, never one child.
/// A point edit explicitly names one original child and is admitted only
/// where that child owns material (including its boundary).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SharedFreeTrimEdit {
    SupportPole {
        support: SharedSupportId,
        u: usize,
        v: usize,
        target: Point,
    },
    RegionPoint {
        region: SharedRegionId,
        uv: [f64; 2],
        target: Point,
    },
}

#[derive(Clone, Debug, PartialEq)]
pub enum SharedFreeTrimError {
    InvalidIdentity,
    InvalidInput,
    UnknownSupport(SharedSupportId),
    UnknownRegion(SharedRegionId),
    OutsideRegion {
        region: SharedRegionId,
        location: TrimLocation,
    },
    InvalidPartition(FreeTrimPartitionError),
    Geometry(Error),
    Solver(NetworkError),
    ProtectedPole {
        u: usize,
        v: usize,
    },
    StaleProposal,
    ReplayMismatch,
    RevisionExhausted,
    NoUndo,
    NoRedo,
}
impl std::fmt::Display for SharedFreeTrimError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "shared free trim edit: {self:?}")
    }
}
impl std::error::Error for SharedFreeTrimError {}

/// A materialized read-only view; the document's current editable net is
/// stored only once. Child and arc identities remain original and stable.
#[derive(Clone, Debug, PartialEq)]
pub struct SharedFreeTrimRegionView {
    region_id: SharedRegionId,
    support_id: SharedSupportId,
    side: PartitionSide,
    region: FreeTrimRegion,
    arc_uses: Vec<TrimPartitionArcUse>,
}
impl SharedFreeTrimRegionView {
    pub fn id(&self) -> SharedRegionId {
        self.region_id
    }
    pub fn support_id(&self) -> SharedSupportId {
        self.support_id
    }
    pub fn side(&self) -> PartitionSide {
        self.side
    }
    pub fn region(&self) -> &FreeTrimRegion {
        &self.region
    }
    pub fn arc_uses(&self) -> &[TrimPartitionArcUse] {
        &self.arc_uses
    }
}

#[derive(Debug)]
pub struct SharedFreeTrimProposal {
    document_id: u64,
    revision: u64,
    edits: Vec<SharedFreeTrimEdit>,
    views: [SharedFreeTrimRegionView; 2],
    max_edit_residual: f64,
    normal_certificate: NormalCertificate,
}
impl SharedFreeTrimProposal {
    pub fn regions(&self) -> &[SharedFreeTrimRegionView; 2] {
        &self.views
    }
    pub fn support(&self) -> &Surface {
        self.views[0].region().surface()
    }
    pub fn max_edit_residual_mm(&self) -> f64 {
        self.max_edit_residual
    }
    pub fn normal_certificate(&self) -> &NormalCertificate {
        &self.normal_certificate
    }
}

/// One validated two-child partition, one canonical current support.
/// Source and partition are historical immutable provenance only. Undo
/// and redo retain exact accepted snapshots (at most 32 each).
#[derive(Debug)]
pub struct SharedFreeTrimDocument {
    document_id: u64,
    revision: u64,
    support_id: SharedSupportId,
    region_ids: [SharedRegionId; 2],
    source: FreeTrimRegion,
    partition: FreeTrimPartition,
    normal: Point,
    protected: Vec<(usize, usize, Point)>,
    support: Surface,
    undo: Vec<Surface>,
    redo: Vec<Surface>,
}
type R<T> = Result<T, SharedFreeTrimError>;
const HISTORY: usize = 32;
const MAX_EDIT_ROWS: usize = 4096; // Existing sparse hard-row budget.

fn equal_bits(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
}
fn same_support_chart(a: &Surface, b: &Surface) -> bool {
    let (au, av) = a.axes();
    let (bu, bv) = b.axes();
    au.degree() == bu.degree()
        && av.degree() == bv.degree()
        && equal_bits(au.knots(), bu.knots())
        && equal_bits(av.knots(), bv.knots())
        && equal_bits(a.weights(), b.weights())
}
fn same_surface_bits(a: &Surface, b: &Surface) -> bool {
    same_support_chart(a, b)
        && a.poles().len() == b.poles().len()
        && a.poles()
            .iter()
            .zip(b.poles())
            .all(|(x, y)| equal_bits(x, y))
}

impl SharedFreeTrimDocument {
    pub fn new(
        support_id: SharedSupportId,
        region_ids: [SharedRegionId; 2],
        source: FreeTrimRegion,
        partition: FreeTrimPartition,
        normal: Point,
        protected_poles: &[[usize; 2]],
    ) -> R<Self> {
        if support_id.0 == 0
            || region_ids.iter().any(|r| r.0 == 0)
            || region_ids[0] == region_ids[1]
        {
            return Err(SharedFreeTrimError::InvalidIdentity);
        }
        partition
            .revalidate(&source)
            .map_err(SharedFreeTrimError::InvalidPartition)?;
        let support = source.surface().clone();
        for side in [PartitionSide::First, PartitionSide::Second] {
            if !same_surface_bits(partition.child(side).region().surface(), &support) {
                return Err(SharedFreeTrimError::ReplayMismatch);
            }
        }
        let _ = Self::network(&support, normal)?;
        let (u, v) = support.axes();
        let mut seen = BTreeSet::new();
        let mut protected = Vec::new();
        if protected_poles.len() > MAX_EDIT_ROWS {
            return Err(SharedFreeTrimError::InvalidInput);
        }
        for &[i, j] in protected_poles {
            if i >= u.pole_count() || j >= v.pole_count() || !seen.insert((i, j)) {
                return Err(SharedFreeTrimError::InvalidInput);
            }
            protected.push((i, j, support.poles()[j * u.pole_count() + i]));
        }
        let document_id = crate::NEXT_DOCUMENT
            .try_update(Ordering::Relaxed, Ordering::Relaxed, |id| id.checked_add(1))
            .map_err(|_| SharedFreeTrimError::RevisionExhausted)?;
        Ok(Self {
            document_id,
            revision: 0,
            support_id,
            region_ids,
            source,
            partition,
            normal,
            protected,
            support,
            undo: vec![],
            redo: vec![],
        })
    }
    fn network(support: &Surface, normal: Point) -> R<SplineNetwork> {
        SplineNetwork::new_sparse(vec![support.clone()], vec![])
            .and_then(|n| n.with_projected_normals(vec![normal]))
            .map_err(SharedFreeTrimError::Solver)
    }
    pub fn revision(&self) -> u64 {
        self.revision
    }
    pub fn support_id(&self) -> SharedSupportId {
        self.support_id
    }
    pub fn support(&self) -> &Surface {
        &self.support
    }
    pub fn original_source(&self) -> &FreeTrimRegion {
        &self.source
    }
    pub fn original_partition(&self) -> &FreeTrimPartition {
        &self.partition
    }
    fn index(&self, id: SharedRegionId) -> R<usize> {
        self.region_ids
            .iter()
            .position(|&r| r == id)
            .ok_or(SharedFreeTrimError::UnknownRegion(id))
    }
    fn side(i: usize) -> PartitionSide {
        [PartitionSide::First, PartitionSide::Second][i]
    }
    fn view(&self, i: usize, support: &Surface) -> R<SharedFreeTrimRegionView> {
        let side = Self::side(i);
        let child = self.partition.child(side);
        let rings = child.region().loops();
        let region = FreeTrimRegion::new(support.clone(), rings[0].clone(), rings[1..].to_vec())
            .map_err(SharedFreeTrimError::Geometry)?;
        if region.loops() != rings {
            return Err(SharedFreeTrimError::ReplayMismatch);
        }
        Ok(SharedFreeTrimRegionView {
            region_id: self.region_ids[i],
            support_id: self.support_id,
            side,
            region,
            arc_uses: child.arc_uses().to_vec(),
        })
    }
    pub fn region(&self, id: SharedRegionId) -> R<SharedFreeTrimRegionView> {
        self.view(self.index(id)?, &self.support)
    }
    /// The original outer and inner loops remain on the same native chart.
    /// All shared support edits and hardpoint rows participate in one solve.
    pub fn preview(&self, edits: &[SharedFreeTrimEdit]) -> R<SharedFreeTrimProposal> {
        if edits.is_empty() || edits.len() > MAX_EDIT_ROWS - self.protected.len() {
            return Err(SharedFreeTrimError::InvalidInput);
        }
        let mut rows = Vec::with_capacity(edits.len() + self.protected.len());
        for &(u, v, target) in &self.protected {
            rows.push(Edit::Pole {
                patch: 0,
                u,
                v,
                target,
            });
        }
        for &edit in edits {
            rows.push(match edit {
                SharedFreeTrimEdit::SupportPole {
                    support,
                    u,
                    v,
                    target,
                } => {
                    if support != self.support_id {
                        return Err(SharedFreeTrimError::UnknownSupport(support));
                    }
                    if self
                        .protected
                        .iter()
                        .any(|&(i, j, p)| i == u && j == v && !equal_bits(&p, &target))
                    {
                        return Err(SharedFreeTrimError::ProtectedPole { u, v });
                    }
                    Edit::Pole {
                        patch: 0,
                        u,
                        v,
                        target,
                    }
                }
                SharedFreeTrimEdit::RegionPoint { region, uv, target } => {
                    let side = Self::side(self.index(region)?);
                    let location = self
                        .partition
                        .child(side)
                        .region()
                        .classify(uv)
                        .map_err(SharedFreeTrimError::Geometry)?;
                    if location == TrimLocation::Outside {
                        return Err(SharedFreeTrimError::OutsideRegion { region, location });
                    }
                    Edit::Point {
                        patch: 0,
                        uv,
                        target,
                    }
                }
            });
        }
        let result = Self::network(&self.support, self.normal)?
            .propose(&rows)
            .map_err(SharedFreeTrimError::Solver)?;
        let candidate = &result.surfaces[0];
        if !same_support_chart(candidate, &self.support) {
            return Err(SharedFreeTrimError::ReplayMismatch);
        }
        let width = candidate.axes().0.pole_count();
        // The original hardpoint must be exact, not merely within the solver's
        // residual. More difficult constrained layouts fail closed.
        for &(u, v, p) in &self.protected {
            if !equal_bits(&candidate.poles()[v * width + u], &p) {
                return Err(SharedFreeTrimError::ProtectedPole { u, v });
            }
        }
        let normal_certificate = certify_rational_surface_normal(candidate, self.normal)
            .map_err(SharedFreeTrimError::Geometry)?;
        let views = [self.view(0, candidate)?, self.view(1, candidate)?];
        Ok(SharedFreeTrimProposal {
            document_id: self.document_id,
            revision: self.revision,
            edits: edits.to_vec(),
            views,
            max_edit_residual: result.max_edit_residual,
            normal_certificate,
        })
    }
    fn next_revision(&self) -> R<u64> {
        self.revision
            .checked_add(1)
            .ok_or(SharedFreeTrimError::RevisionExhausted)
    }
    fn push(history: &mut Vec<Surface>, support: Surface) {
        if history.len() == HISTORY {
            history.remove(0);
        }
        history.push(support);
    }
    pub fn commit(&mut self, proposal: SharedFreeTrimProposal) -> R<()> {
        if proposal.document_id != self.document_id || proposal.revision != self.revision {
            return Err(SharedFreeTrimError::StaleProposal);
        }
        let revision = self.next_revision()?;
        let fresh = self.preview(&proposal.edits)?;
        if fresh.views != proposal.views
            || fresh.max_edit_residual.to_bits() != proposal.max_edit_residual.to_bits()
            || !same_surface_bits(fresh.support(), proposal.support())
            || fresh.normal_certificate != proposal.normal_certificate
        {
            return Err(SharedFreeTrimError::ReplayMismatch);
        }
        let previous = std::mem::replace(&mut self.support, fresh.support().clone());
        Self::push(&mut self.undo, previous);
        self.redo.clear();
        self.revision = revision;
        Ok(())
    }
    pub fn undo(&mut self) -> R<()> {
        let revision = self.next_revision()?;
        let previous = self.undo.pop().ok_or(SharedFreeTrimError::NoUndo)?;
        let current = std::mem::replace(&mut self.support, previous);
        Self::push(&mut self.redo, current);
        self.revision = revision;
        Ok(())
    }
    pub fn redo(&mut self) -> R<()> {
        let revision = self.next_revision()?;
        let next = self.redo.pop().ok_or(SharedFreeTrimError::NoRedo)?;
        let previous = std::mem::replace(&mut self.support, next);
        Self::push(&mut self.undo, previous);
        self.revision = revision;
        Ok(())
    }
}
