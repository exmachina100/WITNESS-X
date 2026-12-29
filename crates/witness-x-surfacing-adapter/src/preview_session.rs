//! Disposable typed native consumer of the surfacing adapter.
//! This is not an existing application document or UI integration.
use super::{
    audit, fill_surface, uv, BoundaryInput, Continuity, CurveData, Failure, FillMethod,
    FillOptions, FillRequest, FillResult, GridSide, GuideInput, NeighborData, OutputLocation,
    ProjectedGuideInput, Quality, SurfaceData, TrimArcData, SCHEMA_VERSION,
};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::atomic::{AtomicU64, Ordering},
};
use witness_x::{
    nurbs::Surface,
    trim::{FreeTrimRegion, UvCurve},
};

const MAX_SOURCES: usize = 1024;
const MAX_PENDING: usize = 16;
const MAX_BATCH_COMMANDS: usize = 8;
const MAX_ADJACENT_FACES: usize = 8;
const MAX_COMMITTED: usize = 64;
static NEXT_SESSION: AtomicU64 = AtomicU64::new(1);

/// One canonical immutable edge with multiple adjacent original face
/// candidates. Candidate IDs are unique within the edge and globally bind
/// the same exact retained support/trim snapshot wherever reused.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MultiFaceBoundarySource {
    pub source_id: String,
    pub curve: CurveData,
    pub adjacent_faces: Vec<NeighborData>,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NeighborFacePick {
    pub source_id: String,
    pub face_id: String,
}
/// Original untrimmed complete native surface, identified by its original face ID.
/// The solid operation will reject unsupported or inconsistent geometry.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NativeFaceSource {
    pub source_id: String,
    pub surface: SurfaceData,
}
/// Immutable source snapshot. Boundary continuity in the registered
/// record is not used as a hidden preference; each pick requests its order.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", content = "source", rename_all = "snake_case")]
pub enum SessionSource {
    Boundary(Box<BoundaryInput>),
    MultiFaceBoundary(Box<MultiFaceBoundarySource>),
    MappedGuide(GuideInput),
    ProjectedGuide(ProjectedGuideInput),
    NativeFace(Box<NativeFaceSource>),
}
impl SessionSource {
    pub fn boundary(source: BoundaryInput) -> Self {
        Self::Boundary(Box::new(source))
    }
    pub fn multi_face_boundary(source: MultiFaceBoundarySource) -> Self {
        Self::MultiFaceBoundary(Box::new(source))
    }
    pub fn native_face(source: NativeFaceSource) -> Self {
        Self::NativeFace(Box::new(source))
    }
    pub fn source_id(&self) -> &str {
        match self {
            Self::Boundary(x) => &x.source_id,
            Self::MultiFaceBoundary(x) => &x.source_id,
            Self::MappedGuide(x) => &x.source_id,
            Self::ProjectedGuide(x) => &x.source_id,
            Self::NativeFace(x) => &x.source_id,
        }
    }
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BoundaryPick {
    pub source_id: String,
    pub continuity: Continuity,
}
/// Select stable source IDs from the immutable registry. Source geometry
/// and pcurves are never submitted again by an untrusted preview client.
/// Options.guides / projected_guides must be empty: select them by IDs.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PreviewCommand {
    pub method: FillMethod,
    pub boundaries: Vec<BoundaryPick>,
    pub guides: Vec<String>,
    pub projected_guides: Vec<String>,
    pub options: FillOptions,
}
/// Roundtrippable untrusted preview payload. Private fields prevent
/// accidental mutation in native consumers; deserialization is not trusted.
/// All session, revision and issued proposal tokens are opaque strings.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PreviewProposal {
    session_id: String,
    proposal_id: String,
    base_revision: String,
    command: PreviewCommand,
    #[serde(default)]
    selected_faces: Vec<NeighborFacePick>,
    request: FillRequest,
    result: FillResult,
}
impl PreviewProposal {
    pub fn proposal_id(&self) -> &str {
        &self.proposal_id
    }
    pub fn base_revision(&self) -> &str {
        &self.base_revision
    }
    pub fn command(&self) -> &PreviewCommand {
        &self.command
    }
    pub fn selected_faces(&self) -> &[NeighborFacePick] {
        &self.selected_faces
    }
    pub fn request(&self) -> &FillRequest {
        &self.request
    }
    pub fn result(&self) -> &FillResult {
        &self.result
    }
}
/// One actual fill command in an ordered atomic preview batch. All
/// members resolve their original source registry at the same revision;
/// intermediate generated patches cannot be selected by another member.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BatchPreviewItem {
    pub command: PreviewCommand,
    #[serde(default)]
    pub selected_faces: Vec<NeighborFacePick>,
}

/// Batch ticket: issued as a unit, never as individually committable
/// children. The entire typed ticket, member order and geometry are replayed.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BatchPreviewProposal {
    session_id: String,
    batch_id: String,
    base_revision: String,
    items: Vec<PreviewProposal>,
}
impl BatchPreviewProposal {
    pub fn batch_id(&self) -> &str {
        &self.batch_id
    }
    pub fn base_revision(&self) -> &str {
        &self.base_revision
    }
    pub fn items(&self) -> &[PreviewProposal] {
        &self.items
    }
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BatchCommitReceipt {
    pub fill_ids: Vec<u64>,
    pub revision: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct NativePatchId {
    pub fill_id: u64,
    pub patch_index: usize,
}
/// Actual native geometry reconstructed from the verified replay output.
/// Trim arcs remain separate from their rectangular support. This harness
/// does not claim B-rep sewing or model-wide topological persistence.
#[derive(Clone, Debug, PartialEq)]
pub struct NativeCommittedPatch {
    id: NativePatchId,
    surface: Surface,
    trim_arcs: Vec<UvCurve>,
}
impl NativeCommittedPatch {
    pub fn id(&self) -> NativePatchId {
        self.id
    }
    pub fn surface(&self) -> &Surface {
        &self.surface
    }
    pub fn trim_arcs(&self) -> &[UvCurve] {
        &self.trim_arcs
    }
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum NativeLinkTarget {
    Grid {
        patch: NativePatchId,
        side: GridSide,
        native_span: [f64; 2],
    },
    Trim {
        patch: NativePatchId,
        arc: usize,
        native_span: [f64; 2],
    },
}
#[derive(Clone, Debug, PartialEq)]
pub struct SourceSegmentLink {
    pub source_id: String,
    pub source_span: [f64; 2],
    pub requested_continuity: Continuity,
    pub neighbor_face_id: Option<String>,
    pub target: NativeLinkTarget,
}
/// One fill is one history entry, even if it produces many patches.
#[derive(Clone, Debug, PartialEq)]
pub struct CommittedFill {
    id: u64,
    request: FillRequest,
    result: FillResult,
    patches: Vec<NativeCommittedPatch>,
    links: Vec<SourceSegmentLink>,
}
impl CommittedFill {
    pub fn id(&self) -> u64 {
        self.id
    }
    pub fn request(&self) -> &FillRequest {
        &self.request
    }
    pub fn result(&self) -> &FillResult {
        &self.result
    }
    pub fn patches(&self) -> &[NativeCommittedPatch] {
        &self.patches
    }
    pub fn links(&self) -> &[SourceSegmentLink] {
        &self.links
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CommitReceipt {
    pub fill_id: u64,
    pub revision: u64,
}

#[derive(Clone, Debug, PartialEq)]
pub enum SessionError {
    InvalidSourceId(String),
    DuplicateSourceId(String),
    MissingSourceId(String),
    WrongSourceKind(String),
    ConflictingFaceIdentity(String),
    DuplicateAdjacentFace {
        source_id: String,
        face_id: String,
    },
    MissingFaceSelection(String),
    DuplicateFaceSelection(String),
    UnknownAdjacentFace {
        source_id: String,
        face_id: String,
    },
    UnexpectedFaceSelection(String),
    InvalidSourceGeometry {
        source_id: String,
        failure: Box<Failure>,
    },
    InvalidCommand(String),
    Kernel(Box<Failure>),
    ForeignProposal,
    StaleProposal,
    UnknownProposal,
    TamperedProposal,
    ReplayMismatch,
    InvalidResult(String),
    NoUndo,
    NoRedo,
    /// A multi-fill top history item requires the transaction-aware API,
    /// so the single-fill receipt cannot hide other fill IDs.
    BatchHistoryRequired,
    RevisionExhausted,
    IdExhausted,
    Capacity,
}
impl std::fmt::Display for SessionError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "surfacing preview session: {self:?}")
    }
}
impl std::error::Error for SessionError {}

/// Session-local immutable source data and atomic native fill history.
/// No edit/undo action mutates the original registered sources. A new
/// source snapshot belongs to a new session; stale commands cannot silently
/// rebind to a different source. No implicit solver fallback is provided.
#[derive(Debug)]
pub struct PreviewSession {
    session_id: String,
    revision: u64,
    sources: BTreeMap<String, SessionSource>,
    issued: BTreeMap<String, PreviewProposal>,
    issued_batches: BTreeMap<String, BatchPreviewProposal>,
    next_proposal: u64,
    next_fill: u64,
    committed: Vec<CommittedFill>,
    /// Consecutive fill counts, one count per applied atomic transaction.
    history: Vec<usize>,
    redo: Vec<Vec<CommittedFill>>,
}

fn valid_id(id: &str) -> bool {
    !id.is_empty() && id.len() <= 256
}
fn invalid_source(id: &str, failure: Failure) -> SessionError {
    SessionError::InvalidSourceGeometry {
        source_id: id.into(),
        failure: Box::new(failure),
    }
}
fn kernel_error(failure: Failure) -> SessionError {
    SessionError::Kernel(Box::new(failure))
}
fn finite_span(x: [f64; 2]) -> bool {
    x.iter().all(|x| x.is_finite()) && x[1] > x[0]
}
fn valid_target_span(x: [f64; 2], d: [f64; 2]) -> bool {
    x.iter().all(|x| x.is_finite() && *x >= d[0] && *x <= d[1]) && x[0] != x[1]
}
fn validate_neighbor(id: &str, n: &NeighborData) -> Result<(), SessionError> {
    let (face, surface, span, mapping) = match n {
        NeighborData::Grid {
            face_id,
            surface,
            native_span,
            mapping,
            ..
        }
        | NeighborData::Trimmed {
            face_id,
            surface,
            native_span,
            mapping,
            ..
        } => (face_id, surface, *native_span, mapping),
    };
    if !valid_id(face) {
        return Err(SessionError::InvalidSourceId(face.clone()));
    }
    if !finite_span(span)
        || !mapping.widths.iter().all(|x| x.is_finite() && *x > 0.)
        || !mapping.scale.is_finite()
        || !mapping.acceleration.is_finite()
        || !mapping.shear.iter().all(|x| x.is_finite())
    {
        return Err(invalid_source(
            id,
            Failure::invalid("nonfinite or invalid native neighbor mapping"),
        ));
    }
    let s = surface.native().map_err(|e| invalid_source(id, e))?;
    match n {
        NeighborData::Grid { edge, .. } => {
            let domain = match edge {
                GridSide::UMin | GridSide::UMax => s.axes().1.domain(),
                _ => s.axes().0.domain(),
            };
            if !valid_target_span(span, domain) {
                return Err(invalid_source(
                    id,
                    Failure::invalid("selected grid span outside native support"),
                ));
            }
        }
        NeighborData::Trimmed {
            rings,
            ring,
            arc,
            uv_offset,
            ..
        } => {
            if !uv_offset.iter().all(|x| x.is_finite()) {
                return Err(invalid_source(
                    id,
                    Failure::invalid("invalid trim transverse offset"),
                ));
            }
            let mut loops = rings
                .iter()
                .map(|r| {
                    r.iter()
                        .map(TrimArcData::native)
                        .collect::<Result<Vec<_>, _>>()
                })
                .collect::<Result<Vec<_>, _>>()
                .map_err(|e| invalid_source(id, e))?;
            let selected = loops
                .get(*ring)
                .and_then(|r| r.get(*arc))
                .ok_or_else(|| invalid_source(id, Failure::invalid("selected trim arc missing")))?;
            if !valid_target_span(span, selected.axis().domain()) {
                return Err(invalid_source(
                    id,
                    Failure::invalid("selected trim span outside native arc"),
                ));
            }
            // Validate the immutable trimmed support, not a fitted replacement.
            if loops.is_empty() {
                return Err(invalid_source(
                    id,
                    Failure::invalid("missing native trim ring"),
                ));
            }
            let outer = loops.remove(0);
            FreeTrimRegion::new(s, outer, loops)
                .map_err(|e| invalid_source(id, Failure::kernel(e)))?;
        }
    }
    Ok(())
}
/// Register only actual native canonical-curve/neighbor correspondences
/// that meet the same strict positional target. This is sampled evidence,
/// including native knot spans and original pcurve lifts, not a global
/// rational equality certificate. The selected continuity solve is checked
/// again on the unchanged original source geometry at preview and replay.
fn validate_adjacent_geometry(
    id: &str,
    curve: &super::IsoCurve,
    n: &NeighborData,
    budget: &mut audit::AuditBudget,
) -> Result<(), SessionError> {
    let (face, side, trim, mut span, reverse) = match n {
        NeighborData::Grid {
            surface,
            edge,
            native_span,
            reverse,
            ..
        } => (
            surface.native().map_err(|e| invalid_source(id, e))?,
            Some(*edge),
            None,
            *native_span,
            *reverse,
        ),
        NeighborData::Trimmed {
            surface,
            rings,
            ring,
            arc,
            native_span,
            reverse,
            ..
        } => {
            let trim = rings
                .get(*ring)
                .and_then(|r| r.get(*arc))
                .ok_or_else(|| {
                    invalid_source(id, Failure::invalid("missing original adjacent trim arc"))
                })?
                .native()
                .map_err(|e| invalid_source(id, e))?;
            (
                surface.native().map_err(|e| invalid_source(id, e))?,
                None,
                Some(trim),
                *native_span,
                *reverse,
            )
        }
    };
    if reverse {
        span.reverse();
    }
    let axis = match (side, &trim) {
        (Some(e), None) => audit::grid_axis(&face, e),
        (None, Some(c)) => c.axis(),
        _ => {
            return Err(invalid_source(
                id,
                Failure::invalid("original adjacent face mapping"),
            ))
        }
    };
    let source_map = audit::SpanMap {
        axis: curve.axis(),
        span: curve.axis().domain(),
    };
    let neighbor_map = audit::SpanMap { axis, span };
    let stations = if let Some(c) = &trim {
        let events = super::audit_support::analyze(c, &face, neighbor_map);
        if !events.complete {
            return Err(invalid_source(id, Failure::unsupported("unresolved original trim/support crossing in immutable adjacent face registration")));
        }
        audit::stations_with_cuts(&[source_map, neighbor_map], Quality::Max, &events.cuts)
    } else {
        audit::stations(&[source_map, neighbor_map], Quality::Max)
    }.map_err(|e| invalid_source(id, e))?;
    let mut observed = 0.0_f64;
    audit::run(
        stations,
        budget,
        curve.poles().len() + face.poles().len() + trim.as_ref().map_or(0, |c| c.poles().len()),
        |station| {
            let a = curve
                .jet_ordered(source_map.parameter(station), 0)
                .map_err(Failure::kernel)?[0];
            let t = neighbor_map.parameter(station);
            let b = match (side, &trim) {
                (Some(e), None) => {
                    let [x, y] = uv(&face, e, t);
                    face.jet_ordered(x, y, 0).map_err(Failure::kernel)?[0][0]
                }
                (None, Some(c)) => c.lifted_jet(&face, t).map_err(Failure::kernel)?[0],
                _ => return Err(Failure::invalid("original adjacent face mapping")),
            };
            let gap = (a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2]);
            if !gap.is_finite() {
                return Err(Failure::kernel("nonfinite adjacent source gap"));
            }
            observed = observed.max(gap);
            Ok(gap / 1e-8)
        },
    )
    .map_err(|e| invalid_source(id, e))?;
    if observed > 1e-8 {
        let mut failure = Failure::tolerance(id, observed, 1e-8, "mm");
        failure.message=format!("Canonical edge does not match original adjacent face {} under its registered native correspondence.",n.face_id());
        return Err(invalid_source(id, failure));
    }
    Ok(())
}

fn validate_source(s: &SessionSource, budget: &mut audit::AuditBudget) -> Result<(), SessionError> {
    let id = s.source_id();
    if !valid_id(id) {
        return Err(SessionError::InvalidSourceId(id.into()));
    }
    match s {
        SessionSource::Boundary(b) => {
            b.curve.native().map_err(|e| invalid_source(id, e))?;
            if let Some(n) = &b.neighbor {
                validate_neighbor(id, n)?;
            }
        }
        SessionSource::MultiFaceBoundary(b) => {
            let curve = b.curve.native().map_err(|e| invalid_source(id, e))?;
            if !(2..=MAX_ADJACENT_FACES).contains(&b.adjacent_faces.len()) {
                return Err(SessionError::InvalidCommand(
                    "multi-face edge requires two to eight explicit adjacent faces".into(),
                ));
            }
            let mut ids = BTreeSet::new();
            for n in &b.adjacent_faces {
                validate_neighbor(id, n)?;
                if !ids.insert(n.face_id()) {
                    return Err(SessionError::DuplicateAdjacentFace {
                        source_id: id.into(),
                        face_id: n.face_id().into(),
                    });
                }
                validate_adjacent_geometry(id, &curve, n, budget)?;
            }
        }
        SessionSource::MappedGuide(g) => {
            g.curve.native().map_err(|e| invalid_source(id, e))?;
            if !g.fixed.is_finite() || !finite_span(g.span) {
                return Err(invalid_source(
                    id,
                    Failure::invalid("invalid mapped guide parameters"),
                ));
            }
        }
        SessionSource::ProjectedGuide(g) => {
            g.curve.native().map_err(|e| invalid_source(id, e))?;
        }
        SessionSource::NativeFace(f) => {
            f.surface.native().map_err(|e| invalid_source(id, e))?;
        }
    }
    Ok(())
}

type FaceSnapshot<'a> = (&'a SurfaceData, Option<&'a Vec<Vec<TrimArcData>>>);
fn validate_face_identities(sources: &BTreeMap<String, SessionSource>) -> Result<(), SessionError> {
    let mut faces: BTreeMap<&str, FaceSnapshot<'_>> = BTreeMap::new();
    for s in sources.values() {
        if let SessionSource::NativeFace(f) = s {
            faces.insert(&f.source_id, (&f.surface, None));
        }
    }
    for s in sources.values() {
        let neighbors: &[NeighborData] = match s {
            SessionSource::Boundary(b) => b.neighbor.as_slice(),
            SessionSource::MultiFaceBoundary(b) => &b.adjacent_faces,
            _ => &[],
        };
        for n in neighbors {
            let (face, snapshot) = match n {
                NeighborData::Grid {
                    face_id, surface, ..
                } => (face_id, (surface, None)),
                NeighborData::Trimmed {
                    face_id,
                    surface,
                    rings,
                    ..
                } => (face_id, (surface, Some(rings))),
            };
            if let Some(previous) = faces.get(face.as_str()) {
                if !exact_typed_eq(previous, &snapshot)? {
                    return Err(SessionError::ConflictingFaceIdentity(face.clone()));
                }
            } else {
                faces.insert(face.as_str(), snapshot);
            }
        }
    }
    Ok(())
}

fn allocate_session_id() -> Result<u64, SessionError> {
    let mut id = NEXT_SESSION.load(Ordering::Relaxed);
    loop {
        let next = id.checked_add(1).ok_or(SessionError::IdExhausted)?;
        match NEXT_SESSION.compare_exchange_weak(id, next, Ordering::Relaxed, Ordering::Relaxed) {
            Ok(_) => return Ok(id),
            Err(actual) => id = actual,
        }
    }
}

impl PreviewSession {
    pub fn new(sources: Vec<SessionSource>) -> Result<Self, SessionError> {
        if sources.is_empty() || sources.len() > MAX_SOURCES {
            return Err(SessionError::Capacity);
        }
        let mut registry = BTreeMap::new();
        let mut audit_budget = audit::AuditBudget::default();
        for s in sources {
            validate_source(&s, &mut audit_budget)?;
            let id = s.source_id().to_owned();
            if registry.contains_key(&id) {
                return Err(SessionError::DuplicateSourceId(id));
            }
            registry.insert(id, s);
        }
        validate_face_identities(&registry)?;
        let id = allocate_session_id()?;
        Ok(Self {
            session_id: format!("wx-session:{id}"),
            revision: 0,
            sources: registry,
            issued: BTreeMap::new(),
            issued_batches: BTreeMap::new(),
            next_proposal: 1,
            next_fill: 1,
            committed: vec![],
            history: vec![],
            redo: vec![],
        })
    }
    pub fn revision(&self) -> u64 {
        self.revision
    }
    pub fn revision_token(&self) -> String {
        format!("{}:rev:{}", self.session_id, self.revision)
    }
    pub fn sources(&self) -> &BTreeMap<String, SessionSource> {
        &self.sources
    }
    pub fn committed(&self) -> &[CommittedFill] {
        &self.committed
    }
    pub fn transaction_count(&self) -> usize {
        self.history.len()
    }
    fn pending_count(&self) -> usize {
        self.issued.len()
            + self
                .issued_batches
                .values()
                .map(|b| b.items.len())
                .sum::<usize>()
    }
    fn clear_issued(&mut self) {
        self.issued.clear();
        self.issued_batches.clear();
    }
    fn next_revision(&self) -> Result<u64, SessionError> {
        self.revision
            .checked_add(1)
            .ok_or(SessionError::RevisionExhausted)
    }
    fn source(&self, id: &str) -> Result<&SessionSource, SessionError> {
        self.sources
            .get(id)
            .ok_or_else(|| SessionError::MissingSourceId(id.into()))
    }
    fn request(
        &self,
        c: &PreviewCommand,
        selected_faces: &[NeighborFacePick],
    ) -> Result<FillRequest, SessionError> {
        if c.boundaries.is_empty()
            || c.boundaries.len() > 64
            || c.guides.len() > 64
            || c.projected_guides.len() > 64
            || selected_faces.len() > c.boundaries.len()
        {
            return Err(SessionError::InvalidCommand(
                "selection count outside admitted bounds".into(),
            ));
        }
        if !c.options.guides.is_empty() || !c.options.projected_guides.is_empty() {
            return Err(SessionError::InvalidCommand(
                "embedded guide geometry is forbidden; select stable guide IDs".into(),
            ));
        }
        let mut face_picks = BTreeMap::new();
        for pick in selected_faces {
            if !valid_id(&pick.source_id) || !valid_id(&pick.face_id) {
                return Err(SessionError::InvalidSourceId(pick.face_id.clone()));
            }
            if face_picks
                .insert(pick.source_id.as_str(), pick.face_id.as_str())
                .is_some()
            {
                return Err(SessionError::DuplicateFaceSelection(pick.source_id.clone()));
            }
        }
        let mut ids = BTreeSet::new();
        let mut boundary = Vec::with_capacity(c.boundaries.len());
        let mut options = c.options.clone();
        for pick in &c.boundaries {
            if !ids.insert(pick.source_id.as_str()) {
                return Err(SessionError::DuplicateSourceId(pick.source_id.clone()));
            }
            let face = face_picks.remove(pick.source_id.as_str());
            let b = match self.source(&pick.source_id)? {
                SessionSource::Boundary(b) => {
                    if let Some(face) = face {
                        if b.neighbor.as_ref().map(NeighborData::face_id) != Some(face) {
                            return Err(SessionError::UnknownAdjacentFace {
                                source_id: pick.source_id.clone(),
                                face_id: face.into(),
                            });
                        }
                    }
                    let mut b = (**b).clone();
                    b.continuity = pick.continuity;
                    b
                }
                SessionSource::MultiFaceBoundary(b) => {
                    let face = face.ok_or_else(|| {
                        SessionError::MissingFaceSelection(pick.source_id.clone())
                    })?;
                    let n = b
                        .adjacent_faces
                        .iter()
                        .find(|n| n.face_id() == face)
                        .ok_or_else(|| SessionError::UnknownAdjacentFace {
                            source_id: pick.source_id.clone(),
                            face_id: face.into(),
                        })?;
                    BoundaryInput {
                        source_id: b.source_id.clone(),
                        curve: b.curve.clone(),
                        continuity: pick.continuity,
                        neighbor: Some(n.clone()),
                    }
                }
                _ => return Err(SessionError::WrongSourceKind(pick.source_id.clone())),
            };
            boundary.push(b);
        }
        if let Some(id) = face_picks.keys().next() {
            return Err(SessionError::UnexpectedFaceSelection((*id).into()));
        }
        for id in &c.guides {
            if !ids.insert(id.as_str()) {
                return Err(SessionError::DuplicateSourceId(id.clone()));
            }
            let SessionSource::MappedGuide(g) = self.source(id)? else {
                return Err(SessionError::WrongSourceKind(id.clone()));
            };
            options.guides.push(g.clone());
        }
        for id in &c.projected_guides {
            if !ids.insert(id.as_str()) {
                return Err(SessionError::DuplicateSourceId(id.clone()));
            }
            let SessionSource::ProjectedGuide(g) = self.source(id)? else {
                return Err(SessionError::WrongSourceKind(id.clone()));
            };
            options.projected_guides.push(g.clone());
        }
        Ok(FillRequest {
            schema_version: SCHEMA_VERSION,
            base_revision: self.revision_token(),
            method: c.method,
            boundaries: boundary,
            options,
        })
    }
    /// Construct actual native geometry, without applying it or advancing
    /// the source/document revision. Issued previews are bounded and kept
    /// only so tampered wire payloads cannot become valid proposals.
    pub fn preview(&mut self, c: &PreviewCommand) -> Result<PreviewProposal, SessionError> {
        self.preview_with_faces(c, &[])
    }
    /// Explicit face IDs for edges with multiple registered adjacent
    /// supports. These selections are persisted in the issued ticket and
    /// resolved again from the immutable registry on commit replay.
    pub fn preview_with_faces(
        &mut self,
        c: &PreviewCommand,
        selected_faces: &[NeighborFacePick],
    ) -> Result<PreviewProposal, SessionError> {
        if self.pending_count() >= MAX_PENDING {
            return Err(SessionError::Capacity);
        }
        let next = self
            .next_proposal
            .checked_add(1)
            .ok_or(SessionError::IdExhausted)?;
        let request = self.request(c, selected_faces)?;
        let result = fill_surface(&request).map_err(kernel_error)?;
        // Validate response geometry/mapping even before issuing a preview.
        native_fill(0, request.clone(), result.clone())?;
        let p = PreviewProposal {
            session_id: self.session_id.clone(),
            proposal_id: format!("p:{}", self.next_proposal),
            base_revision: self.revision_token(),
            command: c.clone(),
            selected_faces: selected_faces.to_vec(),
            request,
            result,
        };
        self.issued.insert(p.proposal_id.clone(), p.clone());
        self.next_proposal = next;
        Ok(p)
    }
    /// Preview all actual fill commands at the same immutable revision.
    /// A refused member issues nothing and consumes no proposal ID.
    pub fn preview_batch(
        &mut self,
        commands: &[BatchPreviewItem],
    ) -> Result<BatchPreviewProposal, SessionError> {
        if !(2..=MAX_BATCH_COMMANDS).contains(&commands.len()) {
            return Err(SessionError::InvalidCommand(
                "batch requires two to eight actual fill commands".into(),
            ));
        }
        if self.pending_count().saturating_add(commands.len()) > MAX_PENDING {
            return Err(SessionError::Capacity);
        }
        let next = self
            .next_proposal
            .checked_add(1)
            .ok_or(SessionError::IdExhausted)?;
        let batch_id = format!("b:{}", self.next_proposal);
        let base_revision = self.revision_token();
        let mut items = Vec::with_capacity(commands.len());
        for (i, c) in commands.iter().enumerate() {
            let request = self.request(&c.command, &c.selected_faces)?;
            let result = fill_surface(&request).map_err(kernel_error)?;
            native_fill(0, request.clone(), result.clone())?;
            items.push(PreviewProposal {
                session_id: self.session_id.clone(),
                proposal_id: format!("{batch_id}:i:{i}"),
                base_revision: base_revision.clone(),
                command: c.command.clone(),
                selected_faces: c.selected_faces.clone(),
                request,
                result,
            });
        }
        let ticket = BatchPreviewProposal {
            session_id: self.session_id.clone(),
            batch_id: batch_id.clone(),
            base_revision,
            items,
        };
        self.issued_batches.insert(batch_id, ticket.clone());
        self.next_proposal = next;
        Ok(ticket)
    }
    fn verify_batch_ticket(&self, p: &BatchPreviewProposal) -> Result<(), SessionError> {
        if p.session_id != self.session_id {
            return Err(SessionError::ForeignProposal);
        }
        if p.base_revision != self.revision_token() {
            return Err(SessionError::StaleProposal);
        }
        let original = self
            .issued_batches
            .get(&p.batch_id)
            .ok_or(SessionError::UnknownProposal)?;
        if !exact_typed_eq(original, p)? {
            return Err(SessionError::TamperedProposal);
        }
        Ok(())
    }
    pub fn discard_batch(&mut self, p: &BatchPreviewProposal) -> Result<(), SessionError> {
        self.verify_batch_ticket(p)?;
        self.issued_batches.remove(&p.batch_id);
        Ok(())
    }
    fn verify_ticket(&self, p: &PreviewProposal) -> Result<(), SessionError> {
        if p.session_id != self.session_id {
            return Err(SessionError::ForeignProposal);
        }
        if p.base_revision != self.revision_token() {
            return Err(SessionError::StaleProposal);
        }
        let original = self
            .issued
            .get(&p.proposal_id)
            .ok_or(SessionError::UnknownProposal)?;
        if !exact_typed_eq(original, p)? {
            return Err(SessionError::TamperedProposal);
        }
        Ok(())
    }
    pub fn discard(&mut self, p: &PreviewProposal) -> Result<(), SessionError> {
        self.verify_ticket(p)?;
        self.issued.remove(&p.proposal_id);
        Ok(())
    }
    /// Verify issued payload, resolve same immutable source IDs, reproduce
    /// original request and exact geometry, then apply one history entry.
    /// No partial fill, source mutation, hidden tolerance or retry.
    pub fn commit(&mut self, p: PreviewProposal) -> Result<CommitReceipt, SessionError> {
        self.verify_ticket(&p)?;
        if self.committed.len() >= MAX_COMMITTED {
            return Err(SessionError::Capacity);
        }
        let revision = self.next_revision()?;
        let next_fill = self
            .next_fill
            .checked_add(1)
            .ok_or(SessionError::IdExhausted)?;
        let request = self.request(&p.command, &p.selected_faces)?;
        if !exact_typed_eq(&request, &p.request)? {
            return Err(SessionError::TamperedProposal);
        }
        let result = fill_surface(&request).map_err(kernel_error)?;
        if !exact_typed_eq(&result, &p.result)? {
            return Err(SessionError::ReplayMismatch);
        }
        let id = self.next_fill;
        let fill = native_fill(id, request, result)?;
        // Everything fallible has finished. Applying this fill, however
        // many native patches it contains, is one atomic history operation.
        self.committed.push(fill);
        self.history.push(1);
        self.redo.clear();
        self.clear_issued();
        self.revision = revision;
        self.next_fill = next_fill;
        Ok(CommitReceipt {
            fill_id: id,
            revision,
        })
    }
    /// Atomically apply an issued multi-fill batch. Every member is
    /// reconstructed from immutable sources, re-solved, compared against
    /// the exact issued native result, and converted before any mutation.
    pub fn commit_batch(
        &mut self,
        p: BatchPreviewProposal,
    ) -> Result<BatchCommitReceipt, SessionError> {
        self.verify_batch_ticket(&p)?;
        if self.committed.len().saturating_add(p.items.len()) > MAX_COMMITTED {
            return Err(SessionError::Capacity);
        }
        let revision = self.next_revision()?;
        let count = p.items.len();
        let next_fill = self
            .next_fill
            .checked_add(count as u64)
            .ok_or(SessionError::IdExhausted)?;
        let mut fills = Vec::with_capacity(count);
        let mut fill_ids = Vec::with_capacity(count);
        for (i, item) in p.items.into_iter().enumerate() {
            let request = self.request(&item.command, &item.selected_faces)?;
            if !exact_typed_eq(&request, &item.request)? {
                return Err(SessionError::TamperedProposal);
            }
            let result = fill_surface(&request).map_err(kernel_error)?;
            if !exact_typed_eq(&result, &item.result)? {
                return Err(SessionError::ReplayMismatch);
            }
            let id = self
                .next_fill
                .checked_add(i as u64)
                .ok_or(SessionError::IdExhausted)?;
            fills.push(native_fill(id, request, result)?);
            fill_ids.push(id);
        }
        // No fallible members remain. Apply one transaction containing all
        // native patches and per-fill source identities in original order.
        self.committed.extend(fills);
        self.history.push(count);
        self.redo.clear();
        self.clear_issued();
        self.revision = revision;
        self.next_fill = next_fill;
        Ok(BatchCommitReceipt { fill_ids, revision })
    }
    /// Undo a complete transaction with every original fill ID in order.
    pub fn undo_transaction(&mut self) -> Result<BatchCommitReceipt, SessionError> {
        let revision = self.next_revision()?;
        let count = *self.history.last().ok_or(SessionError::NoUndo)?;
        let start = self
            .committed
            .len()
            .checked_sub(count)
            .ok_or_else(|| invalid_result("invalid transaction history"))?;
        let fills = self.committed.split_off(start);
        self.history.pop();
        let fill_ids = fills.iter().map(CommittedFill::id).collect();
        self.redo.push(fills);
        self.clear_issued();
        self.revision = revision;
        Ok(BatchCommitReceipt { fill_ids, revision })
    }
    /// Restore the exact complete previously committed transaction,
    /// including its original per-fill IDs, geometry and source links.
    pub fn redo_transaction(&mut self) -> Result<BatchCommitReceipt, SessionError> {
        let revision = self.next_revision()?;
        let count = self.redo.last().ok_or(SessionError::NoRedo)?.len();
        if self.committed.len().saturating_add(count) > MAX_COMMITTED {
            return Err(SessionError::Capacity);
        }
        let fills = self.redo.pop().ok_or(SessionError::NoRedo)?;
        let fill_ids = fills.iter().map(CommittedFill::id).collect();
        self.committed.extend(fills);
        self.history.push(count);
        self.clear_issued();
        self.revision = revision;
        Ok(BatchCommitReceipt { fill_ids, revision })
    }
    /// Legacy single-fill receipt cannot represent multiple IDs: a batch
    /// must use the transaction-aware API. Nothing changes on refusal.
    pub fn undo(&mut self) -> Result<CommitReceipt, SessionError> {
        if self.history.last().is_some_and(|n| *n > 1) {
            return Err(SessionError::BatchHistoryRequired);
        }
        let r = self.undo_transaction()?;
        Ok(CommitReceipt {
            fill_id: r.fill_ids[0],
            revision: r.revision,
        })
    }
    pub fn redo(&mut self) -> Result<CommitReceipt, SessionError> {
        if self.redo.last().is_some_and(|f| f.len() > 1) {
            return Err(SessionError::BatchHistoryRequired);
        }
        let r = self.redo_transaction()?;
        Ok(CommitReceipt {
            fill_id: r.fill_ids[0],
            revision: r.revision,
        })
    }
}
// PartialEq alone equates +0 and -0. Canonical typed serialization
// preserves that distinction and the roundtrip float representation. Wire
// field order/whitespace is not part of a typed command's identity.
fn exact_typed_eq<T: PartialEq + Serialize>(a: &T, b: &T) -> Result<bool, SessionError> {
    if a != b {
        return Ok(false);
    }
    let encode = |x: &T| {
        serde_json::to_vec(x).map_err(|_| invalid_result("typed payload could not be serialized"))
    };
    Ok(encode(a)? == encode(b)?)
}
fn invalid_result(message: &str) -> SessionError {
    SessionError::InvalidResult(message.into())
}
fn native_fill(
    id: u64,
    request: FillRequest,
    result: FillResult,
) -> Result<CommittedFill, SessionError> {
    if result.schema_version != request.schema_version
        || result.base_revision != request.base_revision
        || result.boundaries.len() != request.boundaries.len()
        || result.patches.is_empty()
    {
        return Err(invalid_result("schema/revision/geometry count mismatch"));
    }
    let mut patches = Vec::with_capacity(result.patches.len());
    for (patch_index, p) in result.patches.iter().enumerate() {
        let surface = p.surface.native().map_err(kernel_error)?;
        let trim_arcs = p
            .trim_arcs
            .iter()
            .map(TrimArcData::native)
            .collect::<Result<Vec<_>, _>>()
            .map_err(kernel_error)?;
        patches.push(NativeCommittedPatch {
            id: NativePatchId {
                fill_id: id,
                patch_index,
            },
            surface,
            trim_arcs,
        });
    }
    let mut links = Vec::new();
    for (source, report) in request.boundaries.iter().zip(&result.boundaries) {
        if source.source_id != report.source_id
            || source.continuity != report.requested_continuity
            || source.neighbor.as_ref().map(|n| n.face_id()) != report.neighbor_face_id.as_deref()
            || report.segments.is_empty()
        {
            return Err(invalid_result(
                "source identity/continuity mapping mismatch",
            ));
        }
        let native = source.curve.native().map_err(kernel_error)?;
        let source_domain = native.axis().domain();
        let mut end = source_domain[0];
        for seg in &report.segments {
            if !finite_span(seg.source_span)
                || seg.source_span[0] != end
                || seg.source_span[1] > source_domain[1]
            {
                return Err(invalid_result("noncovering source segment mapping"));
            }
            end = seg.source_span[1];
            let target = match seg.output {
                OutputLocation::Grid {
                    patch,
                    side,
                    native_span,
                } => {
                    let p = patches
                        .get(patch)
                        .ok_or_else(|| invalid_result("mapped patch missing"))?;
                    let domain = match side {
                        GridSide::UMin | GridSide::UMax => p.surface.axes().1.domain(),
                        _ => p.surface.axes().0.domain(),
                    };
                    if !valid_target_span(native_span, domain) {
                        return Err(invalid_result("mapped grid span outside native domain"));
                    }
                    NativeLinkTarget::Grid {
                        patch: p.id,
                        side,
                        native_span,
                    }
                }
                OutputLocation::Trim {
                    patch,
                    arc,
                    native_span,
                } => {
                    let p = patches
                        .get(patch)
                        .ok_or_else(|| invalid_result("mapped trim patch missing"))?;
                    let c = p
                        .trim_arcs
                        .get(arc)
                        .ok_or_else(|| invalid_result("mapped trim arc missing"))?;
                    if !valid_target_span(native_span, c.axis().domain()) {
                        return Err(invalid_result("mapped trim span outside native arc"));
                    }
                    NativeLinkTarget::Trim {
                        patch: p.id,
                        arc,
                        native_span,
                    }
                }
            };
            links.push(SourceSegmentLink {
                source_id: source.source_id.clone(),
                source_span: seg.source_span,
                requested_continuity: source.continuity,
                neighbor_face_id: report.neighbor_face_id.clone(),
                target,
            });
        }
        if end != source_domain[1] {
            return Err(invalid_result("incomplete source segment coverage"));
        }
    }
    if !request
        .options
        .guides
        .iter()
        .map(|g| g.source_id.as_str())
        .eq(result.guides.iter().map(|g| g.source_id.as_str()))
        || !request
            .options
            .projected_guides
            .iter()
            .map(|g| g.source_id.as_str())
            .eq(result.projected_guides.iter().map(|g| g.source_id.as_str()))
    {
        return Err(invalid_result("guide source identity mapping mismatch"));
    }
    Ok(CommittedFill {
        id,
        request,
        result,
        patches,
        links,
    })
}

mod advanced_consumer;
pub use advanced_consumer::{
    Native3dxClosedTrimCommand, Native3dxClosedTrimCommit, Native3dxCommand,
    Native3dxGraphWedgeCommand, Native3dxGraphWedgeCommit, Native3dxGraphWedgeRequest,
    Native3dxGraphWedgeResult, Native3dxLoopPick, Native3dxMultiLoopCommit, Native3dxOffsetCutSeam,
    Native3dxOffsetDerivedFaceLink, Native3dxOperation, Native3dxPreview, Native3dxQuadCommit,
    Native3dxRankedQuadCommand, Native3dxReceipt, Native3dxRequest, Native3dxResult,
    Native3dxSession, Native3dxSolidArc, Native3dxSolidFace, Native3dxSourceFaceLink,
    Native3dxSpatialHolesCommand, Native3dxVariableOffsetCommand, Native3dxVariableOffsetCommit,
    Native3dxVariableOffsetRequest, Native3dxVariableOffsetResult,
};
