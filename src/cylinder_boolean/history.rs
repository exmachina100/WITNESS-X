//! Disposable revision-safe native cylindrical edit document. Stable
//! document-local IDs are separate from native topology IDs and never
//! recycle on undo/branch. Actual native operation replay gates commits.
use super::*;
use std::sync::{
    atomic::{AtomicU64, Ordering},
    Arc,
};

const HISTORY_LIMIT: usize = 32;
static NEXT_DOC: AtomicU64 = AtomicU64::new(1);
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CylinderDocumentRef {
    document: u64,
    revision: u64,
}
impl CylinderDocumentRef {
    pub fn revision(self) -> u64 {
        self.revision
    }
}
#[derive(Clone, Debug, PartialEq)]
pub enum CylinderDocumentBody {
    Cylinder(EmbeddedNativeCylinder),
    Draft(EmbeddedDraftedCylinder),
    ThroughHole {
        body: EmbeddedCylinderDifference,
        original_target: EmbeddedNativeCylinder,
    },
}
impl CylinderDocumentBody {
    fn faces(&self) -> &[NativeSewFace] {
        match self {
            Self::Cylinder(s) => s.shell().faces(),
            Self::Draft(s) => s.shell().faces(),
            Self::ThroughHole { body, .. } => body.shell().faces(),
        }
    }
    fn edges(&self) -> &[crate::sewing::NativeSewEdge] {
        match self {
            Self::Cylinder(s) => s.shell().edges(),
            Self::Draft(s) => s.shell().edges(),
            Self::ThroughHole { body, .. } => body.shell().edges(),
        }
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct CylinderDocumentSnapshot {
    pub body: CylinderDocumentBody,
    /// Native role identity -> monotone document-stable identity.
    pub faces: BTreeMap<u64, u64>,
    pub edges: BTreeMap<u64, u64>,
    pub vertices: BTreeMap<u64, u64>,
}
#[derive(Clone, Debug, PartialEq)]
pub enum CylinderDocumentAction {
    MoveCap {
        stable_face: u64,
        offset_mm: f64,
        tolerance_mm: f64,
    },
    Draft {
        stable_faces: Vec<u64>,
        anchor: CylinderDraftAnchor,
        angle_deg: f64,
        angle_tolerance_deg: f64,
        tolerance_mm: f64,
    },
    ThroughCut {
        tool: EmbeddedNativeCylinder,
        tolerance_mm: f64,
    },
    RemoveThroughHole {
        tolerance_mm: f64,
    },
}
#[derive(Clone, Debug, PartialEq)]
pub struct CylinderDocumentEdit {
    pub target: CylinderDocumentRef,
    pub action: CylinderDocumentAction,
}
#[derive(Clone, Debug, PartialEq)]
pub enum CylinderDocumentError {
    StaleReference,
    StaleProposal,
    UnknownStableFace,
    UnsupportedState,
    ReplayMismatch,
    RevisionExhausted,
    IdentityExhausted,
    NoUndo,
    NoRedo,
    Native(CylinderBooleanError),
    Edit(CylinderEditError),
}
type DR<T> = Result<T, CylinderDocumentError>;
fn allocate(counter: &mut u64) -> DR<u64> {
    let id = *counter;
    *counter = counter
        .checked_add(1)
        .ok_or(CylinderDocumentError::IdentityExhausted)?;
    Ok(id)
}
fn retain(
    native: impl IntoIterator<Item = u64>,
    old: &BTreeMap<u64, u64>,
    counter: &mut u64,
) -> DR<BTreeMap<u64, u64>> {
    let mut out = BTreeMap::new();
    for native in native {
        if out.contains_key(&native) {
            continue;
        }
        let stable = if let Some(id) = old.get(&native) {
            *id
        } else {
            allocate(counter)?
        };
        out.insert(native, stable);
    }
    Ok(out)
}
fn snapshot(
    body: CylinderDocumentBody,
    previous: Option<&CylinderDocumentSnapshot>,
    counter: &mut u64,
) -> DR<CylinderDocumentSnapshot> {
    let empty = BTreeMap::new();
    let old = (
        previous.map_or(&empty, |s| &s.faces),
        previous.map_or(&empty, |s| &s.edges),
        previous.map_or(&empty, |s| &s.vertices),
    );
    let faces = retain(body.faces().iter().map(|f| f.id), old.0, counter)?;
    let edges = retain(body.edges().iter().map(|e| e.id), old.1, counter)?;
    let vertices = retain(
        body.edges().iter().flat_map(|e| e.uses[0].vertices),
        old.2,
        counter,
    )?;
    Ok(CylinderDocumentSnapshot {
        body,
        faces,
        edges,
        vertices,
    })
}
fn native_face(s: &CylinderDocumentSnapshot, stable: u64) -> DR<u64> {
    s.faces
        .iter()
        .find_map(|(native, id)| (*id == stable).then_some(*native))
        .ok_or(CylinderDocumentError::UnknownStableFace)
}
fn replay_body(
    s: &CylinderDocumentSnapshot,
    action: &CylinderDocumentAction,
) -> DR<CylinderDocumentBody> {
    use CylinderDocumentError::*;
    match (&s.body, action) {
        (
            CylinderDocumentBody::Cylinder(c),
            CylinderDocumentAction::MoveCap {
                stable_face,
                offset_mm,
                tolerance_mm,
            },
        ) => {
            let native = native_face(s, *stable_face)?;
            let moved =
                move_native_cylinder_cap(c, native, *offset_mm, *tolerance_mm).map_err(Edit)?;
            Ok(CylinderDocumentBody::Cylinder(moved.result().clone()))
        }
        (
            CylinderDocumentBody::Cylinder(c),
            CylinderDocumentAction::Draft {
                stable_faces,
                anchor,
                angle_deg,
                angle_tolerance_deg,
                tolerance_mm,
            },
        ) => {
            let ids = stable_faces
                .iter()
                .map(|id| native_face(s, *id))
                .collect::<DR<Vec<_>>>()?;
            Ok(CylinderDocumentBody::Draft(
                draft_native_cylinder(
                    c,
                    &ids,
                    *anchor,
                    *angle_deg,
                    *angle_tolerance_deg,
                    *tolerance_mm,
                )
                .map_err(Edit)?,
            ))
        }
        (
            CylinderDocumentBody::Cylinder(c),
            CylinderDocumentAction::ThroughCut { tool, tolerance_mm },
        ) => {
            let body = cylinder_boolean(c, tool, CylinderBooleanOp::Difference, *tolerance_mm)
                .map_err(Native)?;
            Ok(CylinderDocumentBody::ThroughHole {
                body,
                original_target: c.clone(),
            })
        }
        (
            CylinderDocumentBody::ThroughHole {
                body,
                original_target,
            },
            CylinderDocumentAction::RemoveThroughHole { tolerance_mm },
        ) => {
            let removal = remove_native_cylindrical_hole(body, original_target, *tolerance_mm)
                .map_err(Edit)?;
            Ok(CylinderDocumentBody::Cylinder(removal.result().clone()))
        }
        _ => Err(UnsupportedState),
    }
}
#[derive(Debug)]
pub struct CylinderDocumentProposal {
    edit: CylinderDocumentEdit,
    candidate: Arc<CylinderDocumentSnapshot>,
    next_id: u64,
}
impl CylinderDocumentProposal {
    pub fn candidate(&self) -> &CylinderDocumentSnapshot {
        &self.candidate
    }
}
#[derive(Debug)]
pub struct NativeCylinderDocument {
    id: u64,
    revision: u64,
    next_id: u64,
    original: EmbeddedNativeCylinder,
    current: Arc<CylinderDocumentSnapshot>,
    undo: Vec<Arc<CylinderDocumentSnapshot>>,
    redo: Vec<Arc<CylinderDocumentSnapshot>>,
}
impl NativeCylinderDocument {
    pub fn new(original: EmbeddedNativeCylinder) -> DR<Self> {
        let id = loop {
            let id = NEXT_DOC.load(Ordering::Relaxed);
            let next = id
                .checked_add(1)
                .ok_or(CylinderDocumentError::IdentityExhausted)?;
            if NEXT_DOC
                .compare_exchange_weak(id, next, Ordering::Relaxed, Ordering::Relaxed)
                .is_ok()
            {
                break id;
            }
        };
        let mut next_id = 1;
        let current = Arc::new(snapshot(
            CylinderDocumentBody::Cylinder(original.clone()),
            None,
            &mut next_id,
        )?);
        Ok(Self {
            id,
            revision: 0,
            next_id,
            original,
            current,
            undo: vec![],
            redo: vec![],
        })
    }
    pub fn original(&self) -> &EmbeddedNativeCylinder {
        &self.original
    }
    pub fn current(&self) -> &CylinderDocumentSnapshot {
        &self.current
    }
    pub fn selected(&self) -> CylinderDocumentRef {
        CylinderDocumentRef {
            document: self.id,
            revision: self.revision,
        }
    }
    fn replay(&self, action: &CylinderDocumentAction) -> DR<(Arc<CylinderDocumentSnapshot>, u64)> {
        let mut next = self.next_id;
        let body = replay_body(&self.current, action)?;
        Ok((
            Arc::new(snapshot(body, Some(&self.current), &mut next)?),
            next,
        ))
    }
    pub fn preview(&self, edit: CylinderDocumentEdit) -> DR<CylinderDocumentProposal> {
        if edit.target != self.selected() {
            return Err(CylinderDocumentError::StaleReference);
        }
        let (candidate, next_id) = self.replay(&edit.action)?;
        Ok(CylinderDocumentProposal {
            edit,
            candidate,
            next_id,
        })
    }
    pub fn commit(
        &mut self,
        p: CylinderDocumentProposal,
        correspondence: &CylinderDocumentSnapshot,
    ) -> DR<bool> {
        use CylinderDocumentError::*;
        if p.edit.target != self.selected() {
            return Err(StaleProposal);
        }
        let (candidate, next) = self.replay(&p.edit.action)?;
        if candidate != p.candidate || next != p.next_id || candidate.as_ref() != correspondence {
            return Err(ReplayMismatch);
        }
        if candidate == self.current {
            return Ok(false);
        }
        let revision = self.revision.checked_add(1).ok_or(RevisionExhausted)?;
        self.undo.push(self.current.clone());
        if self.undo.len() > HISTORY_LIMIT {
            self.undo.remove(0);
        }
        self.redo.clear();
        self.current = candidate;
        self.next_id = next;
        self.revision = revision;
        Ok(true)
    }
    pub fn undo(&mut self) -> DR<()> {
        use CylinderDocumentError::*;
        let revision = self.revision.checked_add(1).ok_or(RevisionExhausted)?;
        let old = self.undo.pop().ok_or(NoUndo)?;
        self.redo.push(std::mem::replace(&mut self.current, old));
        self.revision = revision;
        Ok(())
    }
    pub fn redo(&mut self) -> DR<()> {
        use CylinderDocumentError::*;
        let revision = self.revision.checked_add(1).ok_or(RevisionExhausted)?;
        let new = self.redo.pop().ok_or(NoRedo)?;
        self.undo.push(std::mem::replace(&mut self.current, new));
        self.revision = revision;
        Ok(())
    }
}
