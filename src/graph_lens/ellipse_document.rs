//! Disposable revision-safe editing of an actual certified annular curved
//! solid; a commit is gated by native replay and exact rational AP242
//! exchange. Original source slabs are retained immutably.
use super::{
    build_graph_slab, graph_slab_ellipse_boolean,
    slab_partial::{exact_add, exact_mul, exact_sub},
    EmbeddedEllipseSlabBoolean, EmbeddedGraphSlab, GraphEllipseSlabBooleanError, GraphEllipseSpec,
    GraphLensBooleanOp, GraphSlabError,
};
use crate::{
    nurbs::Surface,
    step::{
        export_graph_ellipse_slab_boolean, AnnularGraphStepExport, AnnularGraphStepImport,
        StepError, StepFile,
    },
};
use std::sync::{
    atomic::{AtomicU64, Ordering},
    Arc,
};

const MAX_HISTORY: usize = 32;
static NEXT_ID: AtomicU64 = AtomicU64::new(1);

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EllipseSolidRef {
    document: u64,
    revision: u64,
}
impl EllipseSolidRef {
    pub fn revision(self) -> u64 {
        self.revision
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EllipseSolidEdit {
    pub target: EllipseSolidRef,
    pub operation: GraphLensBooleanOp,
    /// Absolute positive power-of-two multiplier of original B-A height
    /// difference. A stays immutable; B's projected coordinates and parameter
    /// axes stay exact. One selects the untouched original operand.
    pub height_factor: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EllipseEditSource {
    pub output_face: u64,
    pub original_body: u64,
    pub original_face: u64,
    pub step_face: u64,
    /// Indicates a derived face, not an identical original support.
    pub derived: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub struct EllipseSolidSnapshot {
    solid: EmbeddedEllipseSlabBoolean,
    edited_tool: EmbeddedGraphSlab,
    export: AnnularGraphStepExport,
    imported: AnnularGraphStepImport,
    sources: Vec<EllipseEditSource>,
    factor: f64,
}
impl EllipseSolidSnapshot {
    pub fn solid(&self) -> &EmbeddedEllipseSlabBoolean {
        &self.solid
    }
    pub fn edited_tool(&self) -> &EmbeddedGraphSlab {
        &self.edited_tool
    }
    pub fn exchange(&self) -> &AnnularGraphStepExport {
        &self.export
    }
    pub fn imported(&self) -> &AnnularGraphStepImport {
        &self.imported
    }
    pub fn sources(&self) -> &[EllipseEditSource] {
        &self.sources
    }
    pub fn height_factor(&self) -> f64 {
        self.factor
    }
}

#[derive(Debug)]
pub struct EllipseSolidProposal {
    edit: EllipseSolidEdit,
    candidate: Arc<EllipseSolidSnapshot>,
}
impl EllipseSolidProposal {
    pub fn candidate(&self) -> &EllipseSolidSnapshot {
        &self.candidate
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum EllipseSolidEditError {
    InvalidInput,
    UnsupportedAlignment,
    InexactArithmetic,
    StaleReference,
    StaleProposal,
    ReplayMismatch,
    RevisionExhausted,
    IdentityExhausted,
    NoUndo,
    NoRedo,
    Boolean(GraphEllipseSlabBooleanError),
    Slab(GraphSlabError),
    Exchange(StepError),
    Geometry(crate::Error),
}
type R<T> = Result<T, EllipseSolidEditError>;

#[derive(Debug)]
pub struct EllipseSolidDocument {
    id: u64,
    revision: u64,
    original: [EmbeddedGraphSlab; 2],
    original_ids: [u64; 2],
    spec: GraphEllipseSpec,
    current: Arc<EllipseSolidSnapshot>,
    undo: Vec<Arc<EllipseSolidSnapshot>>,
    redo: Vec<Arc<EllipseSolidSnapshot>>,
}
fn support(s: &EmbeddedGraphSlab, id: u64) -> R<&Surface> {
    s.shell()
        .faces()
        .iter()
        .find(|f| f.id == id)
        .map(|f| f.region.surface())
        .ok_or(EllipseSolidEditError::InvalidInput)
}
fn exact_factor(f: f64) -> bool {
    // Finite bounded dyadic powers keep the editing profile deterministic;
    // every arithmetic operation is separately required to be exact.
    f.is_finite() && (1. / 16. ..=16.).contains(&f) && (f.to_bits() & ((1u64 << 52) - 1)) == 0
}
fn edited_tool(original: &[EmbeddedGraphSlab; 2], factor: f64) -> R<EmbeddedGraphSlab> {
    use EllipseSolidEditError::*;
    if factor == 1. {
        return Ok(original[1].clone());
    }
    let a = support(&original[0], 2)?;
    let b = support(&original[1], 2)?;
    let low = support(&original[1], 1)?;
    let axes = original[1].projection_axes();
    if a.axes() != b.axes() || a.weights() != b.weights() || a.poles().len() != b.poles().len() {
        return Err(UnsupportedAlignment);
    }
    let mut poles = b.poles().to_vec();
    for (p, q) in poles.iter_mut().zip(a.poles()) {
        if p[axes[0]] != q[axes[0]] || p[axes[1]] != q[axes[1]] {
            return Err(UnsupportedAlignment);
        }
        let z = axes[2];
        let d = exact_sub(p[z], q[z]).ok_or(InexactArithmetic)?;
        p[z] = exact_add(q[z], exact_mul(factor, d).ok_or(InexactArithmetic)?)
            .ok_or(InexactArithmetic)?;
    }
    let upper = Surface::new(
        b.axes().0.clone(),
        b.axes().1.clone(),
        poles,
        b.weights().to_vec(),
    )
    .map_err(Geometry)?;
    build_graph_slab(low, &upper, axes, 1e-8).map_err(Slab)
}
fn import(
    export: &AnnularGraphStepExport,
    axes: [usize; 3],
    artifact: &str,
) -> R<AnnularGraphStepImport> {
    use EllipseSolidEditError::*;
    StepFile::parse(artifact)
        .and_then(|f| {
            f.graph_ellipse_slab_boolean_solid(
                export.exchange.solid_id,
                axes,
                export.operation,
                export.spec,
            )
        })
        .map_err(Exchange)
}
fn make(
    original: &[EmbeddedGraphSlab; 2],
    ids: [u64; 2],
    mut spec: GraphEllipseSpec,
    operation: GraphLensBooleanOp,
    factor: f64,
) -> R<EllipseSolidSnapshot> {
    use EllipseSolidEditError::*;
    if !exact_factor(factor)
        || !matches!(
            operation,
            GraphLensBooleanOp::Union | GraphLensBooleanOp::Intersection
        )
    {
        return Err(InvalidInput);
    }
    spec.height_scale_mm = exact_mul(spec.height_scale_mm, factor).ok_or(InexactArithmetic)?;
    let tool = edited_tool(original, factor)?;
    let solid =
        graph_slab_ellipse_boolean(&original[0], &tool, operation, spec, 1e-6).map_err(Boolean)?;
    let export = export_graph_ellipse_slab_boolean(&solid, spec).map_err(Exchange)?;
    let imported = import(&export, solid.projection_axes(), &export.exchange.text)?;
    if imported.solid != solid
        || imported.faces != export.exchange.faces
        || imported.edges != export.exchange.edges
        || imported.vertices != export.exchange.vertices
        || imported.pcurves != export.exchange.pcurves
    {
        return Err(ReplayMismatch);
    }
    let sources = export
        .source_faces
        .iter()
        .map(|s| EllipseEditSource {
            output_face: s.native_id,
            original_body: ids[s.source.operand],
            original_face: s.source.face_id,
            step_face: s.step_id,
            derived: s.source.operand == 1 && s.source.face_id != 1 && factor != 1.,
        })
        .collect();
    Ok(EllipseSolidSnapshot {
        solid,
        edited_tool: tool,
        export,
        imported,
        sources,
        factor,
    })
}
impl EllipseSolidDocument {
    pub fn new(
        original: [EmbeddedGraphSlab; 2],
        original_ids: [u64; 2],
        spec: GraphEllipseSpec,
        operation: GraphLensBooleanOp,
    ) -> R<Self> {
        use EllipseSolidEditError::*;
        if original_ids.contains(&0) || original_ids[0] == original_ids[1] {
            return Err(InvalidInput);
        }
        let current = Arc::new(make(&original, original_ids, spec, operation, 1.)?);
        let id = loop {
            let id = NEXT_ID.load(Ordering::Relaxed);
            let next = id.checked_add(1).ok_or(IdentityExhausted)?;
            if NEXT_ID
                .compare_exchange_weak(id, next, Ordering::Relaxed, Ordering::Relaxed)
                .is_ok()
            {
                break id;
            }
        };
        Ok(Self {
            id,
            revision: 0,
            original,
            original_ids,
            spec,
            current,
            undo: vec![],
            redo: vec![],
        })
    }
    pub fn selected(&self) -> EllipseSolidRef {
        EllipseSolidRef {
            document: self.id,
            revision: self.revision,
        }
    }
    pub fn current(&self) -> &EllipseSolidSnapshot {
        &self.current
    }
    pub fn original(&self) -> &[EmbeddedGraphSlab; 2] {
        &self.original
    }
    pub fn preview(&self, edit: EllipseSolidEdit) -> R<EllipseSolidProposal> {
        if edit.target != self.selected() {
            return Err(EllipseSolidEditError::StaleReference);
        }
        let candidate = Arc::new(make(
            &self.original,
            self.original_ids,
            self.spec,
            edit.operation,
            edit.height_factor,
        )?);
        Ok(EllipseSolidProposal { edit, candidate })
    }
    /// Artifact bytes may pass through a disposable app/export pipeline.
    /// Recompute the complete native solution, independently import those
    /// actual bytes, and require exact canonical exchange identity before
    /// publishing any geometry or updating history; no silent healing.
    pub fn commit(&mut self, proposal: EllipseSolidProposal, artifact: &str) -> R<bool> {
        use EllipseSolidEditError::*;
        if proposal.edit.target != self.selected() {
            return Err(StaleProposal);
        }
        let c = make(
            &self.original,
            self.original_ids,
            self.spec,
            proposal.edit.operation,
            proposal.edit.height_factor,
        )?;
        if c != *proposal.candidate {
            return Err(ReplayMismatch);
        }
        if artifact.len() > c.export.exchange.text.len().saturating_mul(2) {
            return Err(ReplayMismatch);
        }
        let received = import(&c.export, c.solid.projection_axes(), artifact)?;
        if received != c.imported || artifact != c.export.exchange.text {
            return Err(ReplayMismatch);
        }
        if c == *self.current {
            return Ok(false);
        }
        let next = self.revision.checked_add(1).ok_or(RevisionExhausted)?;
        self.undo.push(self.current.clone());
        if self.undo.len() > MAX_HISTORY {
            self.undo.remove(0);
        }
        self.redo.clear();
        self.current = Arc::new(c);
        self.revision = next;
        Ok(true)
    }
    pub fn undo(&mut self) -> R<()> {
        use EllipseSolidEditError::*;
        let next = self.revision.checked_add(1).ok_or(RevisionExhausted)?;
        let previous = self.undo.pop().ok_or(NoUndo)?;
        self.redo
            .push(std::mem::replace(&mut self.current, previous));
        self.revision = next;
        Ok(())
    }
    pub fn redo(&mut self) -> R<()> {
        use EllipseSolidEditError::*;
        let next = self.revision.checked_add(1).ok_or(RevisionExhausted)?;
        let following = self.redo.pop().ok_or(NoRedo)?;
        self.undo
            .push(std::mem::replace(&mut self.current, following));
        self.revision = next;
        Ok(())
    }
}
