//! Revision-safe, bounded document for certified native graph-lens bodies.
//! This is not a general B-rep assembly/production adapter. The document
//! owns immutable independently certified solids; overlap between distinct
//! bodies is allowed, and contact flags are preserved rather than fused.
use super::{
    edit_graph_lens_height, graph_lens_boolean, EmbeddedGraphLens, GraphLensBooleanError,
    GraphLensBooleanOp, GraphLensHeightEdit, GraphLensHeightEditError, GraphLensHeightReport,
    GraphLensSourceFace,
};
use crate::sewing::NativeSewFace;
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::{
        atomic::{AtomicU64, Ordering},
        Arc,
    },
};

const MAX_BODIES: usize = 256;
const MAX_HISTORY: usize = 32;
static NEXT_DOCUMENT: AtomicU64 = AtomicU64::new(1);

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct GraphLensBodyRef {
    document_id: u64,
    revision: u64,
    body_id: u64,
}
impl GraphLensBodyRef {
    pub fn body_id(&self) -> u64 {
        self.body_id
    }
    pub fn revision(&self) -> u64 {
        self.revision
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct GraphLensFaceRef {
    body: GraphLensBodyRef,
    face_id: u64,
}
impl GraphLensFaceRef {
    pub fn body_id(&self) -> u64 {
        self.body.body_id
    }
    pub fn revision(&self) -> u64 {
        self.body.revision
    }
    pub fn face_id(&self) -> u64 {
        self.face_id
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GraphLensBooleanEdit {
    pub target: GraphLensBodyRef,
    pub tool: GraphLensBodyRef,
    pub op: GraphLensBooleanOp,
    /// Retain the original tool body. This is explicit even for union and
    /// intersection; separate overlapping document bodies are allowed.
    pub keep_tool: bool,
    pub tolerance_mm: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct GraphLensOutputFace {
    /// Historical operand reference at the transaction's base revision.
    /// It is not promised to resolve in the new live revision.
    pub source: GraphLensFaceRef,
    pub output_face_id: u64,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct GraphLensOutputBody {
    pub body_id: u64,
    pub lower: GraphLensOutputFace,
    pub upper: GraphLensOutputFace,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct GraphLensBodyProvenance {
    pub op: GraphLensBooleanOp,
    pub lower: GraphLensOutputFace,
    pub upper: GraphLensOutputFace,
    /// Conservative collection-level flag from the certified operation,
    /// not a geometric adjacency certificate for the whole document.
    pub boundary_contact_possible: bool,
}
#[derive(Clone, Debug, PartialEq)]
pub struct GraphLensBody {
    solid: Arc<EmbeddedGraphLens>,
    provenance: Option<GraphLensBodyProvenance>,
    last_height_edit: Option<GraphLensDocumentHeightReport>,
}
impl GraphLensBody {
    pub fn solid(&self) -> &EmbeddedGraphLens {
        &self.solid
    }
    /// Historical Boolean creation provenance, not an assertion that a later
    /// height-edited face still equals the original source surface.
    pub fn provenance(&self) -> Option<&GraphLensBodyProvenance> {
        self.provenance.as_ref()
    }
    pub fn last_height_edit(&self) -> Option<&GraphLensDocumentHeightReport> {
        self.last_height_edit.as_ref()
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct GraphLensBooleanReport {
    pub changed: bool,
    pub outputs: Vec<GraphLensOutputBody>,
    pub removed_body_ids: Vec<u64>,
    pub boundary_contact_possible: bool,
    /// Sum for the selected Boolean output, excluding unrelated/retained tool bodies.
    pub volume_bounds_mm3: [f64; 2],
}

#[derive(Clone, Debug, PartialEq)]
pub enum GraphLensTransactionError {
    InvalidInput,
    Limit,
    UnknownBody(u64),
    UnknownFace(u64),
    ProtectedBody(u64),
    StaleReference,
    StaleProposal,
    ReplayMismatch,
    RevisionExhausted,
    IdentityExhausted,
    NoUndo,
    NoRedo,
    Boolean(GraphLensBooleanError),
    Height(GraphLensHeightEditError),
}
impl From<GraphLensBooleanError> for GraphLensTransactionError {
    fn from(e: GraphLensBooleanError) -> Self {
        Self::Boolean(e)
    }
}
impl From<GraphLensHeightEditError> for GraphLensTransactionError {
    fn from(e: GraphLensHeightEditError) -> Self {
        Self::Height(e)
    }
}
type R<T> = Result<T, GraphLensTransactionError>;
type Bodies = BTreeMap<u64, GraphLensBody>;

#[derive(Debug)]
pub struct GraphLensProposal {
    document_id: u64,
    base_revision: u64,
    edit: GraphLensBooleanEdit,
    candidate: Bodies,
    report: GraphLensBooleanReport,
    next_body_id: u64,
}
impl GraphLensProposal {
    pub fn base_revision(&self) -> u64 {
        self.base_revision
    }
    pub fn candidate(&self) -> &BTreeMap<u64, GraphLensBody> {
        &self.candidate
    }
    pub fn report(&self) -> &GraphLensBooleanReport {
        &self.report
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GraphLensDocumentHeightEdit {
    pub target: GraphLensFaceRef,
    pub geometry: GraphLensHeightEdit,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GraphLensDocumentHeightReport {
    pub target: GraphLensFaceRef,
    pub geometry: GraphLensHeightReport,
}
#[derive(Debug)]
pub struct GraphLensHeightProposal {
    document_id: u64,
    base_revision: u64,
    edit: GraphLensDocumentHeightEdit,
    candidate: Bodies,
    report: GraphLensDocumentHeightReport,
}
impl GraphLensHeightProposal {
    pub fn base_revision(&self) -> u64 {
        self.base_revision
    }
    pub fn candidate(&self) -> &BTreeMap<u64, GraphLensBody> {
        &self.candidate
    }
    pub fn report(&self) -> &GraphLensDocumentHeightReport {
        &self.report
    }
}

/// Body IDs are stable within this document. New IDs are never recycled
/// after an undo/branch; undo restores the exact prior body identities.
/// Revision increments on every changed commit, undo and redo. A genuine
/// no-op retains revision, body identity and both history stacks.
#[derive(Debug)]
pub struct GraphLensDocument {
    id: u64,
    revision: u64,
    next_body_id: u64,
    bodies: Bodies,
    protected: BTreeSet<u64>,
    undo: Vec<Bodies>,
    redo: Vec<Bodies>,
}
fn push(history: &mut Vec<Bodies>, snapshot: Bodies) {
    if history.len() == MAX_HISTORY {
        history.remove(0);
    }
    history.push(snapshot);
}
impl GraphLensDocument {
    /// Assign initial IDs 1..=N in input order. Protected IDs cannot be
    /// replaced or consumed; use a protected tool only with keep_tool.
    /// Input certifies each body separately, not global disjointness.
    pub fn new(solids: Vec<EmbeddedGraphLens>, protected: &[u64]) -> R<Self> {
        if solids.len() > MAX_BODIES {
            return Err(GraphLensTransactionError::Limit);
        }
        let next_body_id = solids.len() as u64 + 1;
        let protected_set: BTreeSet<_> = protected.iter().copied().collect();
        if protected_set.len() != protected.len()
            || protected_set
                .iter()
                .any(|&id| id == 0 || id >= next_body_id)
        {
            return Err(GraphLensTransactionError::InvalidInput);
        }
        let id = NEXT_DOCUMENT
            .try_update(Ordering::Relaxed, Ordering::Relaxed, |x| x.checked_add(1))
            .map_err(|_| GraphLensTransactionError::IdentityExhausted)?;
        let bodies = solids
            .into_iter()
            .enumerate()
            .map(|(i, solid)| {
                (
                    i as u64 + 1,
                    GraphLensBody {
                        solid: Arc::new(solid),
                        provenance: None,
                        last_height_edit: None,
                    },
                )
            })
            .collect();
        Ok(Self {
            id,
            revision: 0,
            next_body_id,
            bodies,
            protected: protected_set,
            undo: vec![],
            redo: vec![],
        })
    }
    pub fn revision(&self) -> u64 {
        self.revision
    }
    pub fn bodies(&self) -> &BTreeMap<u64, GraphLensBody> {
        &self.bodies
    }
    pub fn body_ref(&self, id: u64) -> R<GraphLensBodyRef> {
        if !self.bodies.contains_key(&id) {
            return Err(GraphLensTransactionError::UnknownBody(id));
        }
        Ok(GraphLensBodyRef {
            document_id: self.id,
            revision: self.revision,
            body_id: id,
        })
    }
    pub fn resolve_body(&self, reference: GraphLensBodyRef) -> R<&GraphLensBody> {
        if reference.document_id != self.id || reference.revision != self.revision {
            return Err(GraphLensTransactionError::StaleReference);
        }
        self.bodies
            .get(&reference.body_id)
            .ok_or(GraphLensTransactionError::UnknownBody(reference.body_id))
    }
    pub fn face_ref(&self, body: GraphLensBodyRef, face_id: u64) -> R<GraphLensFaceRef> {
        let reference = GraphLensFaceRef { body, face_id };
        self.resolve_face(reference)?;
        Ok(reference)
    }
    pub fn resolve_face(&self, reference: GraphLensFaceRef) -> R<&NativeSewFace> {
        self.resolve_body(reference.body)?
            .solid
            .shell()
            .faces()
            .iter()
            .find(|f| f.id == reference.face_id)
            .ok_or(GraphLensTransactionError::UnknownFace(reference.face_id))
    }
    fn evaluate(&self, edit: GraphLensBooleanEdit) -> R<(Bodies, GraphLensBooleanReport, u64)> {
        let target = self.resolve_body(edit.target)?;
        let tool = self.resolve_body(edit.tool)?;
        let a = edit.target.body_id;
        let b = edit.tool.body_id;
        if a == b {
            return Err(GraphLensTransactionError::InvalidInput);
        }
        if self.protected.contains(&a) {
            return Err(GraphLensTransactionError::ProtectedBody(a));
        }
        if !edit.keep_tool && self.protected.contains(&b) {
            return Err(GraphLensTransactionError::ProtectedBody(b));
        }
        let result = graph_lens_boolean(&target.solid, &tool.solid, edit.op, edit.tolerance_mm)?;
        let src = |s: GraphLensSourceFace| {
            let body = match s.operand {
                0 => edit.target,
                1 => edit.tool,
                _ => return Err(GraphLensTransactionError::ReplayMismatch),
            };
            self.face_ref(body, s.face_id)
        };
        // If both source faces of the sole output are exactly the target's
        // lower/upper original faces, reuse that body's geometry and identity.
        // Otherwise every result receives a fresh body ID; never guess
        // persistent face names across changes in topology.
        let keep_target = result.components.len() == 1
            && result.components[0].lower.operand == 0
            && result.components[0].upper.operand == 0
            && result.components[0].lower.face_id == target.solid.lower_face_id()
            && result.components[0].upper.face_id == target.solid.upper_face_id();
        let mut candidate = self.bodies.clone();
        let mut removed_body_ids = Vec::new();
        if !keep_target {
            candidate.remove(&a);
            removed_body_ids.push(a);
        }
        if !edit.keep_tool {
            candidate.remove(&b);
            removed_body_ids.push(b);
        }
        removed_body_ids.sort_unstable();
        let mut next = self.next_body_id;
        let mut outputs = Vec::new();
        for c in result.components {
            let lower = src(c.lower)?;
            let upper = src(c.upper)?;
            let (body_id, lower_id, upper_id) = if keep_target {
                (
                    a,
                    target.solid.lower_face_id(),
                    target.solid.upper_face_id(),
                )
            } else {
                let id = next;
                next = next
                    .checked_add(1)
                    .ok_or(GraphLensTransactionError::IdentityExhausted)?;
                if candidate.contains_key(&id) {
                    return Err(GraphLensTransactionError::ReplayMismatch);
                }
                (id, c.solid.lower_face_id(), c.solid.upper_face_id())
            };
            let out = GraphLensOutputBody {
                body_id,
                lower: GraphLensOutputFace {
                    source: lower,
                    output_face_id: lower_id,
                },
                upper: GraphLensOutputFace {
                    source: upper,
                    output_face_id: upper_id,
                },
            };
            if !keep_target {
                candidate.insert(
                    body_id,
                    GraphLensBody {
                        solid: Arc::new(c.solid),
                        provenance: Some(GraphLensBodyProvenance {
                            op: edit.op,
                            lower: out.lower,
                            upper: out.upper,
                            boundary_contact_possible: result.boundary_contact_possible,
                        }),
                        last_height_edit: None,
                    },
                );
            }
            outputs.push(out);
        }
        if candidate.len() > MAX_BODIES {
            return Err(GraphLensTransactionError::Limit);
        }
        let changed = candidate != self.bodies;
        Ok((
            candidate,
            GraphLensBooleanReport {
                changed,
                outputs,
                removed_body_ids,
                boundary_contact_possible: result.boundary_contact_possible,
                volume_bounds_mm3: result.volume_bounds_mm3,
            },
            next,
        ))
    }
    /// Pure evaluation: no geometry, revision, ID allocator or history change.
    pub fn preview_boolean(&self, edit: GraphLensBooleanEdit) -> R<GraphLensProposal> {
        let (candidate, report, next_body_id) = self.evaluate(edit)?;
        Ok(GraphLensProposal {
            document_id: self.id,
            base_revision: self.revision,
            edit,
            candidate,
            report,
            next_body_id,
        })
    }
    /// Re-evaluate against the current immutable sources and compare complete
    /// candidate, report and allocator before any mutation. A wrong document
    /// or old revision refuses without touching the document.
    pub fn commit(&mut self, proposal: GraphLensProposal) -> R<GraphLensBooleanReport> {
        if proposal.document_id != self.id || proposal.base_revision != self.revision {
            return Err(GraphLensTransactionError::StaleProposal);
        }
        let (candidate, report, next) = self.evaluate(proposal.edit)?;
        if candidate != proposal.candidate
            || report != proposal.report
            || next != proposal.next_body_id
        {
            return Err(GraphLensTransactionError::ReplayMismatch);
        }
        if !report.changed {
            return Ok(report);
        }
        self.commit_snapshot(candidate, next)?;
        Ok(report)
    }
    fn commit_snapshot(&mut self, candidate: Bodies, next: u64) -> R<()> {
        let revision = self
            .revision
            .checked_add(1)
            .ok_or(GraphLensTransactionError::RevisionExhausted)?;
        push(
            &mut self.undo,
            std::mem::replace(&mut self.bodies, candidate),
        );
        self.redo.clear();
        self.next_body_id = next;
        self.revision = revision;
        Ok(())
    }
    fn evaluate_height(
        &self,
        edit: GraphLensDocumentHeightEdit,
    ) -> R<(Bodies, GraphLensDocumentHeightReport)> {
        self.resolve_face(edit.target)?;
        if edit.target.face_id != edit.geometry.face_id {
            return Err(GraphLensTransactionError::InvalidInput);
        }
        let body_id = edit.target.body.body_id;
        if self.protected.contains(&body_id) {
            return Err(GraphLensTransactionError::ProtectedBody(body_id));
        }
        let source = self.resolve_body(edit.target.body)?;
        let result = edit_graph_lens_height(&source.solid, edit.geometry)?;
        let report = GraphLensDocumentHeightReport {
            target: edit.target,
            geometry: result.report,
        };
        let mut candidate = self.bodies.clone();
        if report.geometry.changed {
            candidate.insert(
                body_id,
                GraphLensBody {
                    solid: Arc::new(result.solid),
                    provenance: source.provenance,
                    last_height_edit: Some(report),
                },
            );
        }
        Ok((candidate, report))
    }
    /// Immutable preview for an actual native height edit. Same topology,
    /// body/face identities, original untouched geometry and shared history.
    pub fn preview_height(&self, edit: GraphLensDocumentHeightEdit) -> R<GraphLensHeightProposal> {
        let (candidate, report) = self.evaluate_height(edit)?;
        Ok(GraphLensHeightProposal {
            document_id: self.id,
            base_revision: self.revision,
            edit,
            candidate,
            report,
        })
    }
    /// Replay the exact height recipe before replacing the live snapshot.
    pub fn commit_height(
        &mut self,
        proposal: GraphLensHeightProposal,
    ) -> R<GraphLensDocumentHeightReport> {
        if proposal.document_id != self.id || proposal.base_revision != self.revision {
            return Err(GraphLensTransactionError::StaleProposal);
        }
        let (candidate, report) = self.evaluate_height(proposal.edit)?;
        if candidate != proposal.candidate || report != proposal.report {
            return Err(GraphLensTransactionError::ReplayMismatch);
        }
        if report.geometry.changed {
            self.commit_snapshot(candidate, self.next_body_id)?;
        }
        Ok(report)
    }
    pub fn undo(&mut self) -> R<()> {
        let revision = self
            .revision
            .checked_add(1)
            .ok_or(GraphLensTransactionError::RevisionExhausted)?;
        let prior = self.undo.pop().ok_or(GraphLensTransactionError::NoUndo)?;
        push(&mut self.redo, std::mem::replace(&mut self.bodies, prior));
        self.revision = revision;
        Ok(())
    }
    pub fn redo(&mut self) -> R<()> {
        let revision = self
            .revision
            .checked_add(1)
            .ok_or(GraphLensTransactionError::RevisionExhausted)?;
        let future = self.redo.pop().ok_or(GraphLensTransactionError::NoRedo)?;
        push(&mut self.undo, std::mem::replace(&mut self.bodies, future));
        self.revision = revision;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        graph_lens::certify_graph_lens,
        nurbs::{Axis, Surface},
        sewing::{sew_closed_native_trim_shell, NativeSewArc},
        trim::{FreeTrimRegion, UvCurve},
    };
    fn lens(low: f64, high: f64) -> EmbeddedGraphLens {
        let axis = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let uv_axis = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
        let make = |upper: bool| {
            let mut poles = Vec::new();
            for j in 0..3 {
                for i in 0..3 {
                    poles.push([
                        i as f64,
                        j as f64,
                        if i == 1 && j == 1 {
                            if upper {
                                high
                            } else {
                                low
                            }
                        } else {
                            0.
                        },
                    ]);
                }
            }
            let surface = Surface::new(axis.clone(), axis.clone(), poles, vec![1.; 9]).unwrap();
            let points = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]];
            let mut curves = Vec::new();
            let mut arcs = Vec::new();
            for i in 0..4 {
                let j = (i + 1) % 4;
                curves.push(
                    UvCurve::new(uv_axis.clone(), vec![points[i], points[j]], vec![1.; 2]).unwrap(),
                );
                arcs.push(NativeSewArc {
                    edge_id: 10 + i as u64,
                    vertices: [100 + i as u64, 100 + j as u64],
                });
            }
            NativeSewFace {
                id: if upper { 2 } else { 1 },
                region: FreeTrimRegion::new(surface, curves, vec![]).unwrap(),
                reversed: !upper,
                arcs,
            }
        };
        certify_graph_lens(
            &sew_closed_native_trim_shell(&[make(false), make(true)], 0.001).unwrap(),
            [0, 1, 2],
        )
        .unwrap()
    }
    #[test]
    fn tampered_report_candidate_and_allocator_are_rejected_before_mutation() {
        let mut d = GraphLensDocument::new(vec![lens(0., 5.), lens(1., 3.)], &[]).unwrap();
        let before = d.bodies.clone();
        let edit = GraphLensBooleanEdit {
            target: d.body_ref(1).unwrap(),
            tool: d.body_ref(2).unwrap(),
            op: GraphLensBooleanOp::Difference,
            keep_tool: true,
            tolerance_mm: 0.001,
        };
        let mut p = d.preview_boolean(edit).unwrap();
        p.report.boundary_contact_possible = !p.report.boundary_contact_possible;
        assert_eq!(d.commit(p), Err(GraphLensTransactionError::ReplayMismatch));
        let mut p = d.preview_boolean(edit).unwrap();
        p.candidate.remove(&3);
        assert_eq!(d.commit(p), Err(GraphLensTransactionError::ReplayMismatch));
        let mut p = d.preview_boolean(edit).unwrap();
        p.next_body_id += 1;
        assert_eq!(d.commit(p), Err(GraphLensTransactionError::ReplayMismatch));
        assert_eq!(d.bodies, before);
        assert_eq!(d.revision, 0);
        assert_eq!(d.next_body_id, 3);
        assert!(d.undo.is_empty() && d.redo.is_empty());
    }
    #[test]
    fn revision_and_id_exhaustion_are_atomic() {
        let mut d = GraphLensDocument::new(vec![lens(0., 5.), lens(1., 3.)], &[]).unwrap();
        d.next_body_id = u64::MAX;
        let edit = |d: &GraphLensDocument| GraphLensBooleanEdit {
            target: d.body_ref(1).unwrap(),
            tool: d.body_ref(2).unwrap(),
            op: GraphLensBooleanOp::Difference,
            keep_tool: true,
            tolerance_mm: 0.001,
        };
        assert!(matches!(
            d.preview_boolean(edit(&d)),
            Err(GraphLensTransactionError::IdentityExhausted)
        ));
        d.next_body_id = 3;
        d.revision = u64::MAX;
        let p = d.preview_boolean(edit(&d)).unwrap();
        let before = d.bodies.clone();
        assert_eq!(
            d.commit(p),
            Err(GraphLensTransactionError::RevisionExhausted)
        );
        assert_eq!(d.bodies, before);
        assert_eq!(d.next_body_id, 3);
        assert!(d.undo.is_empty() && d.redo.is_empty());
    }
    #[test]
    fn history_limit_keeps_exact_recent_snapshots_and_protected_body() {
        let target = lens(0., 1.);
        let tool = lens(2., 3.);
        let mut solids = vec![target.clone()];
        solids.extend(std::iter::repeat_n(tool.clone(), MAX_HISTORY + 1));
        solids.push(tool.clone());
        let protected = solids.len() as u64;
        let mut d = GraphLensDocument::new(solids, &[protected]).unwrap();
        let shared = Arc::clone(&d.bodies[&protected].solid);
        for id in 2..=MAX_HISTORY as u64 + 2 {
            let p = d
                .preview_boolean(GraphLensBooleanEdit {
                    target: d.body_ref(1).unwrap(),
                    tool: d.body_ref(id).unwrap(),
                    op: GraphLensBooleanOp::Difference,
                    keep_tool: false,
                    tolerance_mm: 0.001,
                })
                .unwrap();
            d.commit(p).unwrap();
        }
        assert_eq!(d.bodies.len(), 2);
        assert_eq!(d.undo.len(), MAX_HISTORY);
        let final_state = d.bodies.clone();
        for _ in 0..MAX_HISTORY {
            d.undo().unwrap();
        }
        assert!(matches!(d.undo(), Err(GraphLensTransactionError::NoUndo)));
        assert!(!d.bodies.contains_key(&2));
        assert_eq!(d.bodies[&1].solid(), &target);
        assert_eq!(d.bodies[&protected].solid(), &tool);
        assert!(Arc::ptr_eq(&shared, &d.bodies[&protected].solid));
        for _ in 0..MAX_HISTORY {
            d.redo().unwrap();
        }
        assert_eq!(d.bodies, final_state);
        assert!(Arc::ptr_eq(&shared, &d.bodies[&protected].solid));
        assert!(matches!(d.redo(), Err(GraphLensTransactionError::NoRedo)));
    }
    #[test]
    fn height_tampered_report_candidate_and_revision_exhaustion_are_atomic() {
        let mut d = GraphLensDocument::new(vec![lens(0., 5.)], &[]).unwrap();
        let before = d.bodies.clone();
        let make = |doc: &GraphLensDocument| {
            let id = doc.bodies[&1].solid.upper_face_id();
            GraphLensDocumentHeightEdit {
                target: doc.face_ref(doc.body_ref(1).unwrap(), id).unwrap(),
                geometry: GraphLensHeightEdit {
                    face_id: id,
                    u: 1,
                    v: 1,
                    displacement_mm: 0.25,
                    locked_order: 0,
                    tolerance_mm: 0.001,
                },
            }
        };
        let mut p = d.preview_height(make(&d)).unwrap();
        p.report.geometry.actual_displacement_mm = 0.;
        assert_eq!(
            d.commit_height(p),
            Err(GraphLensTransactionError::ReplayMismatch)
        );
        let mut p = d.preview_height(make(&d)).unwrap();
        p.candidate.clear();
        assert_eq!(
            d.commit_height(p),
            Err(GraphLensTransactionError::ReplayMismatch)
        );
        assert_eq!(d.bodies, before);
        assert_eq!(d.revision, 0);
        d.revision = u64::MAX;
        let p = d.preview_height(make(&d)).unwrap();
        assert_eq!(
            d.commit_height(p),
            Err(GraphLensTransactionError::RevisionExhausted)
        );
        assert_eq!(d.bodies, before);
        assert_eq!(d.next_body_id, 2);
        assert!(d.undo.is_empty() && d.redo.is_empty());
    }
}
