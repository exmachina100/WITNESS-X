//! Disposable native 3DX consumer of three actual kernel adapter contracts.
//! Keeps multi-loop topology, ranked selection, and network results distinct.
//! No production application, mutation outside this harness, or fallback.
use super::*;
use crate::{
    preview_ranked_quads, preview_spatial_holes, BoundarySegment, PlaneData,
    RankedQuadBoundaryInput, RankedQuadCandidate, RankedQuadPreviewOptions,
    RankedQuadPreviewRequest, RankedQuadPreviewResult, SpatialHoleCurveInput, SpatialHoleLoopInput,
    SpatialHoleSourceMap, SpatialHolesPreviewRequest, SpatialHolesPreviewResult,
};

mod closed_trim;
pub use closed_trim::*;
mod graph_wedge;
pub use graph_wedge::*;
mod variable_offset;
pub use variable_offset::*;

const MAX_OPS_PER_TRANSACTION: usize = 8;

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxLoopPick {
    pub loop_id: String,
    pub source_ids: Vec<String>,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxSpatialHolesCommand {
    /// Original registered outer curves ordered bottom/top/left/right,
    /// in increasing native U/V, as required by the native adapter.
    pub outer: [String; 4],
    pub holes: Vec<Native3dxLoopPick>,
    pub frame: PlaneData,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxRankedQuadCommand {
    pub boundaries: Vec<BoundaryPick>,
    pub options: RankedQuadPreviewOptions,
    /// Explicit preview-local rank. No implicit recommended or first rank.
    pub selected_rank: usize,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", content = "data", rename_all = "snake_case")]
pub enum Native3dxCommand {
    /// Existing strict fill/network request resolution from immutable IDs.
    Fill(BatchPreviewItem),
    SpatialHoles(Native3dxSpatialHolesCommand),
    RankedQuads(Native3dxRankedQuadCommand),
    GraphWedge(Native3dxGraphWedgeCommand),
    VariableOffset(Native3dxVariableOffsetCommand),
    ClosedTrim(Native3dxClosedTrimCommand),
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", content = "data", rename_all = "snake_case")]
pub enum Native3dxRequest {
    Fill(Box<FillRequest>),
    SpatialHoles(Box<SpatialHolesPreviewRequest>),
    GraphWedge(Box<Native3dxGraphWedgeRequest>),
    VariableOffset(Box<Native3dxVariableOffsetRequest>),
    ClosedTrim(Box<crate::ClosedTrimPreviewRequest>),
    RankedQuads {
        request: Box<RankedQuadPreviewRequest>,
        selected_rank: usize,
    },
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", content = "data", rename_all = "snake_case")]
pub enum Native3dxResult {
    Fill(Box<FillResult>),
    SpatialHoles(Box<SpatialHolesPreviewResult>),
    RankedQuads(Box<RankedQuadPreviewResult>),
    GraphWedge(Box<Native3dxGraphWedgeResult>),
    VariableOffset(Box<Native3dxVariableOffsetResult>),
    ClosedTrim(Box<crate::ClosedTrimPreviewResult>),
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxPreview {
    session_id: String,
    ticket_id: String,
    base_revision: String,
    commands: Vec<Native3dxCommand>,
    requests: Vec<Native3dxRequest>,
    results: Vec<Native3dxResult>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    replace_operation: Option<u64>,
}
impl Native3dxPreview {
    pub fn ticket_id(&self) -> &str {
        &self.ticket_id
    }
    pub fn base_revision(&self) -> &str {
        &self.base_revision
    }
    pub fn commands(&self) -> &[Native3dxCommand] {
        &self.commands
    }
    pub fn requests(&self) -> &[Native3dxRequest] {
        &self.requests
    }
    pub fn results(&self) -> &[Native3dxResult] {
        &self.results
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct Native3dxMultiLoopCommit {
    id: NativePatchId,
    region: FreeTrimRegion,
    request: SpatialHolesPreviewRequest,
    result: SpatialHolesPreviewResult,
}
impl Native3dxMultiLoopCommit {
    pub fn id(&self) -> NativePatchId {
        self.id
    }
    pub fn region(&self) -> &FreeTrimRegion {
        &self.region
    }
    pub fn request(&self) -> &SpatialHolesPreviewRequest {
        &self.request
    }
    pub fn result(&self) -> &SpatialHolesPreviewResult {
        &self.result
    }
    /// Ring/arc indices are actual native region references, not a
    /// flattened single trim loop. Source IDs and reversal are retained.
    pub fn links(&self) -> &[SpatialHoleSourceMap] {
        &self.result.source_maps
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct Native3dxQuadCommit {
    id: u64,
    selected_rank: usize,
    request: RankedQuadPreviewRequest,
    result: RankedQuadPreviewResult,
    patches: Vec<NativeCommittedPatch>,
    links: Vec<SourceSegmentLink>,
}
impl Native3dxQuadCommit {
    pub fn id(&self) -> u64 {
        self.id
    }
    pub fn selected_rank(&self) -> usize {
        self.selected_rank
    }
    pub fn request(&self) -> &RankedQuadPreviewRequest {
        &self.request
    }
    pub fn result(&self) -> &RankedQuadPreviewResult {
        &self.result
    }
    pub fn candidate(&self) -> &RankedQuadCandidate {
        &self.result.ranked[self.selected_rank]
    }
    pub fn patches(&self) -> &[NativeCommittedPatch] {
        &self.patches
    }
    pub fn links(&self) -> &[SourceSegmentLink] {
        &self.links
    }
}
#[derive(Clone, Debug, PartialEq)]
pub enum Native3dxOperation {
    Fill(Box<CommittedFill>),
    SpatialHoles(Box<Native3dxMultiLoopCommit>),
    RankedQuads(Box<Native3dxQuadCommit>),
    GraphWedge(Box<Native3dxGraphWedgeCommit>),
    VariableOffset(Box<Native3dxVariableOffsetCommit>),
    ClosedTrim(Box<Native3dxClosedTrimCommit>),
}
impl Native3dxOperation {
    pub fn id(&self) -> u64 {
        match self {
            Self::Fill(f) => f.id(),
            Self::SpatialHoles(h) => h.id.fill_id,
            Self::RankedQuads(q) => q.id(),
            Self::GraphWedge(w) => w.id(),
            Self::VariableOffset(v) => v.id(),
            Self::ClosedTrim(c) => c.id(),
        }
    }
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Native3dxReceipt {
    pub operation_ids: Vec<u64>,
    pub revision: u64,
}

#[derive(Debug)]
enum AppliedHistory {
    Append(usize),
    Replace {
        index: usize,
        before: Box<Native3dxOperation>,
    },
}
#[derive(Debug)]
enum RedoHistory {
    Append(Vec<Native3dxOperation>),
    Replace {
        index: usize,
        after: Box<Native3dxOperation>,
    },
}
/// Native heterogeneous consumer. The inner PreviewSession supplies its
/// existing immutable original source registry/typed request resolution;
/// no inner document mutation occurs. Operations have separate real native
/// geometry types and a common atomic preview/replay/history transaction.
#[derive(Debug)]
pub struct Native3dxSession {
    registry: PreviewSession,
    revision: u64,
    next_ticket: u64,
    next_operation: u64,
    issued: BTreeMap<String, Native3dxPreview>,
    applied: Vec<Native3dxOperation>,
    transactions: Vec<AppliedHistory>,
    redo: Vec<RedoHistory>,
}
impl Native3dxSession {
    pub fn new(sources: Vec<SessionSource>) -> Result<Self, SessionError> {
        Ok(Self {
            registry: PreviewSession::new(sources)?,
            revision: 0,
            next_ticket: 1,
            next_operation: 1,
            issued: BTreeMap::new(),
            applied: vec![],
            transactions: vec![],
            redo: vec![],
        })
    }
    pub fn sources(&self) -> &BTreeMap<String, SessionSource> {
        self.registry.sources()
    }
    pub fn revision(&self) -> u64 {
        self.revision
    }
    pub fn revision_token(&self) -> String {
        format!("{}:3dx:rev:{}", self.registry.session_id, self.revision)
    }
    pub fn committed(&self) -> &[Native3dxOperation] {
        &self.applied
    }
    pub fn transaction_count(&self) -> usize {
        self.transactions.len()
    }
    fn next_revision(&self) -> Result<u64, SessionError> {
        self.revision
            .checked_add(1)
            .ok_or(SessionError::RevisionExhausted)
    }
    fn curve(&self, id: &str) -> Result<CurveData, SessionError> {
        match self.registry.source(id)? {
            SessionSource::Boundary(b) => Ok(b.curve.clone()),
            SessionSource::MultiFaceBoundary(b) => Ok(b.curve.clone()),
            _ => Err(SessionError::WrongSourceKind(id.into())),
        }
    }
    fn resolve(&self, c: &Native3dxCommand) -> Result<Native3dxRequest, SessionError> {
        let revision = self.revision_token();
        match c {
            Native3dxCommand::ClosedTrim(c) => Ok(Native3dxRequest::ClosedTrim(Box::new(
                self.resolve_closed_trim(c)?,
            ))),
            Native3dxCommand::VariableOffset(v) => Ok(Native3dxRequest::VariableOffset(Box::new(
                self.resolve_variable_offset(v)?,
            ))),
            Native3dxCommand::GraphWedge(w) => Ok(Native3dxRequest::GraphWedge(Box::new(
                self.resolve_wedge(w)?,
            ))),
            Native3dxCommand::Fill(c) => {
                let mut req = self.registry.request(&c.command, &c.selected_faces)?;
                req.base_revision = revision;
                Ok(Native3dxRequest::Fill(Box::new(req)))
            }
            Native3dxCommand::SpatialHoles(c) => {
                let mut ids = BTreeSet::new();
                let mut source = |id: &str| -> Result<SpatialHoleCurveInput, SessionError> {
                    if !ids.insert(id.to_owned()) {
                        return Err(SessionError::DuplicateSourceId(id.into()));
                    }
                    Ok(SpatialHoleCurveInput {
                        source_id: id.into(),
                        curve: self.curve(id)?,
                    })
                };
                if c.holes.is_empty()
                    || c.holes.len() > 16
                    || c.holes.iter().any(|h| h.source_ids.is_empty())
                    || c.holes.iter().map(|h| h.source_ids.len()).sum::<usize>() > 64
                {
                    return Err(SessionError::InvalidCommand(
                        "native 3DX hole selection budget".into(),
                    ));
                }
                let outer = c
                    .outer
                    .iter()
                    .map(|id| source(id))
                    .collect::<Result<Vec<_>, _>>()?
                    .try_into()
                    .map_err(|_| invalid_result("native 3DX outer edge count"))?;
                let mut loop_ids = BTreeSet::new();
                let holes = c
                    .holes
                    .iter()
                    .map(|h| {
                        if !valid_id(&h.loop_id) || !loop_ids.insert(h.loop_id.clone()) {
                            return Err(SessionError::DuplicateSourceId(h.loop_id.clone()));
                        }
                        Ok(SpatialHoleLoopInput {
                            loop_id: h.loop_id.clone(),
                            curves: h
                                .source_ids
                                .iter()
                                .map(|id| source(id))
                                .collect::<Result<_, _>>()?,
                        })
                    })
                    .collect::<Result<Vec<_>, SessionError>>()?;
                Ok(Native3dxRequest::SpatialHoles(Box::new(
                    SpatialHolesPreviewRequest {
                        schema_version: SCHEMA_VERSION,
                        base_revision: revision,
                        outer,
                        holes,
                        frame: c.frame,
                    },
                )))
            }
            Native3dxCommand::RankedQuads(c) => {
                if !(3..=16).contains(&c.boundaries.len()) {
                    return Err(SessionError::InvalidCommand(
                        "native 3DX ranked quad selection budget".into(),
                    ));
                }
                let mut ids = BTreeSet::new();
                let boundaries = c
                    .boundaries
                    .iter()
                    .map(|b| {
                        if !ids.insert(&b.source_id) {
                            return Err(SessionError::DuplicateSourceId(b.source_id.clone()));
                        }
                        Ok(RankedQuadBoundaryInput {
                            source_id: b.source_id.clone(),
                            curve: self.curve(&b.source_id)?,
                            continuity: b.continuity,
                        })
                    })
                    .collect::<Result<Vec<_>, SessionError>>()?;
                Ok(Native3dxRequest::RankedQuads {
                    request: Box::new(RankedQuadPreviewRequest {
                        schema_version: SCHEMA_VERSION,
                        base_revision: revision,
                        boundaries,
                        options: c.options,
                    }),
                    selected_rank: c.selected_rank,
                })
            }
        }
    }
    fn pending(&self) -> usize {
        self.issued.values().map(|p| p.commands.len()).sum()
    }
    /// Non-mutating proposal against immutable original source IDs;
    /// the proposed lower order is never issued a commit token.
    pub fn propose_corner_approximation(
        &self,
        item: &BatchPreviewItem,
    ) -> Result<(crate::CornerApproximationProposal, BatchPreviewItem), SessionError> {
        let req = self.resolve(&Native3dxCommand::Fill(item.clone()))?;
        let Native3dxRequest::Fill(req) = req else {
            return Err(invalid_result("corner approximation fill command"));
        };
        let proposal = crate::propose_corner_approximation(&req)
            .map_err(|error| SessionError::Kernel(Box::new(error)))?;
        let mut revised = item.clone();
        for pick in &mut revised.command.boundaries {
            let edge = proposal
                .actual_edge_residuals
                .iter()
                .find(|edge| edge.source_id == pick.source_id)
                .ok_or_else(|| invalid_result("corner approximation source correspondence"))?;
            pick.continuity = edge.achieved;
        }
        Ok((proposal, revised))
    }
    pub fn preview(
        &mut self,
        commands: &[Native3dxCommand],
    ) -> Result<Native3dxPreview, SessionError> {
        self.issue_preview(commands, None)
    }
    /// Regenerate one admitted actual fill without changing original
    /// source identities or the existing output patch correspondence.
    pub fn preview_regenerate(
        &mut self,
        operation_id: u64,
        revised: Native3dxCommand,
    ) -> Result<Native3dxPreview, SessionError> {
        self.issue_preview(&[revised], Some(operation_id))
    }
    fn regeneration_index(
        &self,
        id: u64,
        req: &Native3dxRequest,
        result: &Native3dxResult,
    ) -> Result<usize, SessionError> {
        let index = self
            .applied
            .iter()
            .position(|op| op.id() == id)
            .ok_or_else(|| {
                SessionError::InvalidCommand("unknown original committed fill operation".into())
            })?;
        let (
            Native3dxOperation::Fill(before),
            Native3dxRequest::Fill(req),
            Native3dxResult::Fill(result),
        ) = (&self.applied[index], req, result)
        else {
            return Err(SessionError::InvalidCommand(
                "regeneration currently requires a committed native fill".into(),
            ));
        };
        let old = before.request();
        if req.method != old.method
            || req.boundaries.len() != old.boundaries.len()
            || req.boundaries.iter().zip(&old.boundaries).any(|(a, b)| {
                a.source_id != b.source_id || a.curve != b.curve || a.neighbor != b.neighbor
            })
        {
            return Err(SessionError::InvalidCommand("regeneration must keep original ordered native boundary identities and selected original faces".into()));
        }
        let previous = before.result();
        if result.patches.len() != previous.patches.len()
            || result.boundaries.len() != previous.boundaries.len()
            || result
                .boundaries
                .iter()
                .zip(&previous.boundaries)
                .any(|(a, b)| a.source_id != b.source_id || a.segments != b.segments)
            || result
                .patches
                .iter()
                .zip(&previous.patches)
                .any(|(a, b)| a.trim_arcs.len() != b.trim_arcs.len())
        {
            return Err(SessionError::InvalidCommand("regeneration would change native patch topology or source correspondence; create a new fill".into()));
        }
        Ok(index)
    }
    fn issue_preview(
        &mut self,
        commands: &[Native3dxCommand],
        replace_operation: Option<u64>,
    ) -> Result<Native3dxPreview, SessionError> {
        if commands.is_empty() || commands.len() > MAX_OPS_PER_TRANSACTION {
            return Err(SessionError::InvalidCommand(
                "native 3DX transaction requires one to eight operations".into(),
            ));
        }
        if self.pending().saturating_add(commands.len()) > MAX_PENDING
            || self.transactions.len() >= MAX_COMMITTED
        {
            return Err(SessionError::Capacity);
        }
        let next = self
            .next_ticket
            .checked_add(1)
            .ok_or(SessionError::IdExhausted)?;
        let mut requests = Vec::with_capacity(commands.len());
        let mut results = Vec::with_capacity(commands.len());
        for c in commands {
            let req = self.resolve(c)?;
            let result = solve(&req)?;
            if let Some(id) = replace_operation {
                self.regeneration_index(id, &req, &result)?;
            }
            reconstruct(replace_operation.unwrap_or(0), &req, &result)?;
            requests.push(req);
            results.push(result);
        }
        let p = Native3dxPreview {
            session_id: self.registry.session_id.clone(),
            ticket_id: format!("3dx:{}", self.next_ticket),
            base_revision: self.revision_token(),
            commands: commands.to_vec(),
            requests,
            results,
            replace_operation,
        };
        self.issued.insert(p.ticket_id.clone(), p.clone());
        self.next_ticket = next;
        Ok(p)
    }
    fn verify(&self, p: &Native3dxPreview) -> Result<(), SessionError> {
        if p.session_id != self.registry.session_id {
            return Err(SessionError::ForeignProposal);
        }
        if p.base_revision != self.revision_token() {
            return Err(SessionError::StaleProposal);
        }
        let original = self
            .issued
            .get(&p.ticket_id)
            .ok_or(SessionError::UnknownProposal)?;
        if !exact_typed_eq(original, p)? {
            return Err(SessionError::TamperedProposal);
        }
        Ok(())
    }
    pub fn discard(&mut self, p: &Native3dxPreview) -> Result<(), SessionError> {
        self.verify(p)?;
        self.issued.remove(&p.ticket_id);
        Ok(())
    }
    pub fn commit(&mut self, p: Native3dxPreview) -> Result<Native3dxReceipt, SessionError> {
        self.verify(&p)?;
        if let Some(id) = p.replace_operation {
            return self.commit_regeneration(p, id);
        }
        let count = p.commands.len();
        if self.applied.len().saturating_add(count) > MAX_COMMITTED {
            return Err(SessionError::Capacity);
        }
        let revision = self.next_revision()?;
        let next = self
            .next_operation
            .checked_add(count as u64)
            .ok_or(SessionError::IdExhausted)?;
        let mut operations = Vec::with_capacity(count);
        for (i, c) in p.commands.iter().enumerate() {
            let req = self.resolve(c)?;
            if !exact_typed_eq(&req, &p.requests[i])? {
                return Err(SessionError::TamperedProposal);
            }
            let result = solve(&req)?;
            if !exact_typed_eq(&result, &p.results[i])? {
                return Err(SessionError::ReplayMismatch);
            }
            let id = self
                .next_operation
                .checked_add(i as u64)
                .ok_or(SessionError::IdExhausted)?;
            operations.push(reconstruct(id, &req, &result)?);
        }
        let operation_ids = operations.iter().map(Native3dxOperation::id).collect();
        self.applied.extend(operations);
        self.transactions.push(AppliedHistory::Append(count));
        self.redo.clear();
        self.issued.clear();
        self.revision = revision;
        self.next_operation = next;
        Ok(Native3dxReceipt {
            operation_ids,
            revision,
        })
    }
    fn commit_regeneration(
        &mut self,
        p: Native3dxPreview,
        id: u64,
    ) -> Result<Native3dxReceipt, SessionError> {
        if p.commands.len() != 1
            || p.requests.len() != 1
            || p.results.len() != 1
            || self.transactions.len() >= MAX_COMMITTED
        {
            return Err(SessionError::Capacity);
        }
        let revision = self.next_revision()?;
        let req = self.resolve(&p.commands[0])?;
        if !exact_typed_eq(&req, &p.requests[0])? {
            return Err(SessionError::TamperedProposal);
        }
        let result = solve(&req)?;
        if !exact_typed_eq(&result, &p.results[0])? {
            return Err(SessionError::ReplayMismatch);
        }
        let index = self.regeneration_index(id, &req, &result)?;
        let replaced = reconstruct(id, &req, &result)?;
        let before = std::mem::replace(&mut self.applied[index], replaced);
        self.transactions.push(AppliedHistory::Replace {
            index,
            before: Box::new(before),
        });
        self.redo.clear();
        self.issued.clear();
        self.revision = revision;
        Ok(Native3dxReceipt {
            operation_ids: vec![id],
            revision,
        })
    }
    pub fn undo(&mut self) -> Result<Native3dxReceipt, SessionError> {
        let revision = self.next_revision()?;
        let action = self.transactions.last().ok_or(SessionError::NoUndo)?;
        match action {
            AppliedHistory::Append(count) if *count > self.applied.len() => {
                return Err(invalid_result("native 3DX transaction history"))
            }
            AppliedHistory::Replace { index, .. } if *index >= self.applied.len() => {
                return Err(invalid_result("native 3DX regeneration history"))
            }
            _ => {}
        }
        let operation_ids = match self.transactions.pop().ok_or(SessionError::NoUndo)? {
            AppliedHistory::Append(count) => {
                let operations = self.applied.split_off(self.applied.len() - count);
                let ids = operations.iter().map(Native3dxOperation::id).collect();
                self.redo.push(RedoHistory::Append(operations));
                ids
            }
            AppliedHistory::Replace { index, before } => {
                let id = before.id();
                let after = std::mem::replace(&mut self.applied[index], *before);
                self.redo.push(RedoHistory::Replace {
                    index,
                    after: Box::new(after),
                });
                vec![id]
            }
        };
        self.issued.clear();
        self.revision = revision;
        Ok(Native3dxReceipt {
            operation_ids,
            revision,
        })
    }
    pub fn redo(&mut self) -> Result<Native3dxReceipt, SessionError> {
        let revision = self.next_revision()?;
        let action = self.redo.last().ok_or(SessionError::NoRedo)?;
        match action {
            RedoHistory::Append(ops)
                if self.applied.len().saturating_add(ops.len()) > MAX_COMMITTED =>
            {
                return Err(SessionError::Capacity)
            }
            RedoHistory::Replace { index, .. } if *index >= self.applied.len() => {
                return Err(invalid_result("native 3DX regeneration redo history"))
            }
            _ => {}
        }
        let operation_ids = match self.redo.pop().ok_or(SessionError::NoRedo)? {
            RedoHistory::Append(ops) => {
                let count = ops.len();
                let ids = ops.iter().map(Native3dxOperation::id).collect();
                self.applied.extend(ops);
                self.transactions.push(AppliedHistory::Append(count));
                ids
            }
            RedoHistory::Replace { index, after } => {
                let id = after.id();
                let before = std::mem::replace(&mut self.applied[index], *after);
                self.transactions.push(AppliedHistory::Replace {
                    index,
                    before: Box::new(before),
                });
                vec![id]
            }
        };
        self.issued.clear();
        self.revision = revision;
        Ok(Native3dxReceipt {
            operation_ids,
            revision,
        })
    }
}
fn solve(req: &Native3dxRequest) -> Result<Native3dxResult, SessionError> {
    match req {
        Native3dxRequest::ClosedTrim(req) => Ok(Native3dxResult::ClosedTrim(Box::new(
            closed_trim::solve_closed_trim(req)?,
        ))),
        Native3dxRequest::VariableOffset(r) => Ok(Native3dxResult::VariableOffset(Box::new(
            solve_variable_offset(r)?.1,
        ))),
        Native3dxRequest::GraphWedge(r) => {
            Ok(Native3dxResult::GraphWedge(Box::new(solve_wedge(r)?.1)))
        }
        Native3dxRequest::Fill(r) => Ok(Native3dxResult::Fill(Box::new(
            fill_surface(r).map_err(kernel_error)?,
        ))),
        Native3dxRequest::SpatialHoles(r) => Ok(Native3dxResult::SpatialHoles(Box::new(
            preview_spatial_holes(r).map_err(kernel_error)?,
        ))),
        Native3dxRequest::RankedQuads {
            request,
            selected_rank,
        } => {
            let result = preview_ranked_quads(request).map_err(kernel_error)?;
            if result
                .ranked
                .get(*selected_rank)
                .is_none_or(|c| c.rank != *selected_rank)
            {
                return Err(SessionError::InvalidCommand(
                    "requested actual quad rank is not an admitted candidate".into(),
                ));
            }
            Ok(Native3dxResult::RankedQuads(Box::new(result)))
        }
    }
}
fn reconstruct(
    id: u64,
    req: &Native3dxRequest,
    result: &Native3dxResult,
) -> Result<Native3dxOperation, SessionError> {
    match (req, result) {
        (Native3dxRequest::ClosedTrim(req), Native3dxResult::ClosedTrim(r)) => Ok(
            Native3dxOperation::ClosedTrim(Box::new(closed_trim::native_closed_trim(id, req, r)?)),
        ),
        (Native3dxRequest::VariableOffset(req), Native3dxResult::VariableOffset(r)) => Ok(
            Native3dxOperation::VariableOffset(Box::new(native_variable_offset(id, req, r)?)),
        ),
        (Native3dxRequest::GraphWedge(req), Native3dxResult::GraphWedge(r)) => Ok(
            Native3dxOperation::GraphWedge(Box::new(native_wedge(id, req, r)?)),
        ),
        (Native3dxRequest::Fill(req), Native3dxResult::Fill(r)) => Ok(Native3dxOperation::Fill(
            Box::new(native_fill(id, (**req).clone(), (**r).clone())?),
        )),
        (Native3dxRequest::SpatialHoles(req), Native3dxResult::SpatialHoles(r)) => Ok(
            Native3dxOperation::SpatialHoles(Box::new(native_holes(id, req, r)?)),
        ),
        (
            Native3dxRequest::RankedQuads {
                request,
                selected_rank,
            },
            Native3dxResult::RankedQuads(r),
        ) => Ok(Native3dxOperation::RankedQuads(Box::new(native_quads(
            id,
            request,
            r,
            *selected_rank,
        )?))),
        _ => Err(invalid_result("native 3DX request/result kind mismatch")),
    }
}
fn t(span: [f64; 2], f: f64) -> f64 {
    if f == 0. {
        span[0]
    } else if f == 1. {
        span[1]
    } else {
        span[0] + (span[1] - span[0]) * f
    }
}
fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2])
}
fn checked_coverage(mut spans: Vec<[f64; 2]>, domain: [f64; 2]) -> Result<(), SessionError> {
    spans.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut end = domain[0];
    for s in spans {
        if !finite_span(s) || s[0] != end || s[1] > domain[1] {
            return Err(invalid_result(
                "native 3DX noncovering original source intervals",
            ));
        }
        end = s[1];
    }
    if end != domain[1] {
        return Err(invalid_result(
            "native 3DX incomplete original source domain",
        ));
    }
    Ok(())
}
fn native_holes(
    id: u64,
    req: &SpatialHolesPreviewRequest,
    r: &SpatialHolesPreviewResult,
) -> Result<Native3dxMultiLoopCommit, SessionError> {
    if r.schema_version != req.schema_version
        || r.base_revision != req.base_revision
        || r.rings.len() != req.holes.len() + 1
        || !(r.projected_normal_lower_bound.is_finite() && r.projected_normal_lower_bound > 0.)
        || !(r.max_lift_gap_bound_mm.is_finite() && r.max_lift_gap_bound_mm <= 1e-8)
    {
        return Err(invalid_result(
            "native 3DX multi-loop result identity or native proof",
        ));
    }
    let s = r.surface.native().map_err(kernel_error)?;
    let mut rings = r
        .rings
        .iter()
        .map(|ring| {
            ring.iter()
                .map(TrimArcData::native)
                .collect::<Result<Vec<_>, _>>()
        })
        .collect::<Result<Vec<_>, _>>()
        .map_err(kernel_error)?;
    if rings.is_empty() {
        return Err(invalid_result("native 3DX missing outer ring"));
    }
    let outer = rings.remove(0);
    let region =
        FreeTrimRegion::new(s, outer, rings).map_err(|e| kernel_error(Failure::kernel(e)))?;
    let mut seen = BTreeSet::new();
    let mut cover: BTreeMap<String, Vec<[f64; 2]>> = BTreeMap::new();
    for m in &r.source_maps {
        if !seen.insert((m.ring, m.arc)) {
            return Err(invalid_result("duplicate native multi-loop arc map"));
        }
        let (source, loop_id) = if m.ring == 0 {
            (req.outer.get(m.source_curve), None)
        } else {
            let h = req
                .holes
                .get(m.ring - 1)
                .ok_or_else(|| invalid_result("missing native original loop"))?;
            (h.curves.get(m.source_curve), Some(h.loop_id.as_str()))
        };
        let source = source.ok_or_else(|| invalid_result("missing native original curve"))?;
        if source.source_id != m.source_id
            || m.loop_id.as_deref() != loop_id
            || !m.lift_gap_bound_mm.is_finite()
            || m.lift_gap_bound_mm > 1e-8
            || !m.denominator_lower_bound.is_finite()
            || m.denominator_lower_bound <= 0.
        {
            return Err(invalid_result(
                "native multi-loop source identity or lift bound",
            ));
        }
        let c = source.curve.native().map_err(kernel_error)?;
        let pc = region
            .loops()
            .get(m.ring)
            .and_then(|l| l.get(m.arc))
            .ok_or_else(|| invalid_result("missing actual native pcurve"))?;
        if pc.axis().domain() != m.native_span
            || !finite_span(m.source_span)
            || m.source_span[0] < c.axis().domain()[0]
            || m.source_span[1] > c.axis().domain()[1]
        {
            return Err(invalid_result("native multi-loop source/pcurve span"));
        }
        cover
            .entry(m.source_id.clone())
            .or_default()
            .push(m.source_span);
        for f in [0., 0.17, 0.5, 0.83, 1.] {
            let q = pc
                .jet(t(m.native_span, f))
                .map_err(|e| kernel_error(Failure::kernel(e)))?[0];
            let a = region
                .surface()
                .jet_ordered(q[0], q[1], 0)
                .map_err(|e| kernel_error(Failure::kernel(e)))?[0][0];
            let b = c
                .jet_ordered(t(m.source_span, if m.reverse { 1. - f } else { f }), 0)
                .map_err(|e| kernel_error(Failure::kernel(e)))?[0];
            let gap = distance(a, b);
            if !gap.is_finite() || gap > 1e-8 {
                return Err(invalid_result("native multi-loop reconstructed source gap"));
            }
        }
    }
    if seen.len() != region.loops().iter().map(Vec::len).sum::<usize>() {
        return Err(invalid_result(
            "native multi-loop incomplete actual arc topology",
        ));
    }
    for source in req
        .outer
        .iter()
        .chain(req.holes.iter().flat_map(|h| &h.curves))
    {
        checked_coverage(
            cover
                .remove(&source.source_id)
                .ok_or_else(|| invalid_result("missing original multi-loop source coverage"))?,
            source.curve.native().map_err(kernel_error)?.axis().domain(),
        )?;
    }
    if !cover.is_empty() {
        return Err(invalid_result("unexpected native multi-loop source map"));
    }
    Ok(Native3dxMultiLoopCommit {
        id: NativePatchId {
            fill_id: id,
            patch_index: 0,
        },
        region,
        request: req.clone(),
        result: r.clone(),
    })
}
fn native_quad_target(
    patches: &[NativeCommittedPatch],
    out: &OutputLocation,
) -> Result<NativeLinkTarget, SessionError> {
    let OutputLocation::Grid {
        patch,
        side,
        native_span,
    } = *out
    else {
        return Err(invalid_result("ranked quad output is not a grid side"));
    };
    let p = patches
        .get(patch)
        .ok_or_else(|| invalid_result("ranked quad patch index"))?;
    let d = super::super::along(&p.surface, side);
    if !valid_target_span(native_span, d) {
        return Err(invalid_result("ranked quad native mapped span"));
    }
    Ok(NativeLinkTarget::Grid {
        patch: p.id,
        side,
        native_span,
    })
}
fn quad_point(
    patches: &[NativeCommittedPatch],
    out: &OutputLocation,
    f: f64,
) -> Result<[f64; 3], SessionError> {
    let NativeLinkTarget::Grid {
        patch,
        side,
        native_span,
    } = native_quad_target(patches, out)?
    else {
        return Err(invalid_result("ranked quad side"));
    };
    let s = &patches[patch.patch_index].surface;
    let [u, v] = uv(s, side, t(native_span, f));
    Ok(s.jet_ordered(u, v, 0)
        .map_err(|e| kernel_error(Failure::kernel(e)))?[0][0])
}
fn quad_at(
    patches: &[NativeCommittedPatch],
    segments: &[BoundarySegment],
    value: f64,
) -> Result<[f64; 3], SessionError> {
    let s = segments
        .iter()
        .find(|s| value >= s.source_span[0] && value <= s.source_span[1])
        .ok_or_else(|| invalid_result("ranked quad side coverage"))?;
    quad_point(
        patches,
        &s.output,
        (value - s.source_span[0]) / (s.source_span[1] - s.source_span[0]),
    )
}
fn check_gap(a: [f64; 3], b: [f64; 3], target: f64) -> Result<(), SessionError> {
    let g = distance(a, b);
    if g.is_finite() && g <= target {
        Ok(())
    } else {
        Err(invalid_result(
            "ranked quad reconstructed original source or seam gap",
        ))
    }
}
fn native_quads(
    id: u64,
    req: &RankedQuadPreviewRequest,
    r: &RankedQuadPreviewResult,
    rank: usize,
) -> Result<Native3dxQuadCommit, SessionError> {
    if r.schema_version != req.schema_version
        || r.base_revision != req.base_revision
        || r.options != req.options
        || r.original_source_ids
            != req
                .boundaries
                .iter()
                .map(|b| b.source_id.clone())
                .collect::<Vec<_>>()
    {
        return Err(invalid_result("ranked quad original request identity"));
    }
    let c = r
        .ranked
        .get(rank)
        .filter(|c| c.rank == rank)
        .ok_or_else(|| invalid_result("ranked quad selected rank"))?;
    let target = req.options.distance_tolerance_mm;
    if c.patches.is_empty()
        || c.patches.len() > req.options.max_patches
        || !c.max_sampled_gap_mm.is_finite()
        || c.max_sampled_gap_mm > target
        || !c.min_sampled_normalized_jacobian.is_finite()
        || c.min_sampled_normalized_jacobian < req.options.min_sampled_normalized_jacobian
    {
        return Err(invalid_result("ranked quad selected quality gate"));
    }
    let patches = c
        .patches
        .iter()
        .enumerate()
        .map(|(i, p)| {
            if !p.trim_arcs.is_empty()
                || !p.projected_normal_lower_bound.is_finite()
                || p.projected_normal_lower_bound <= 0.
            {
                return Err(invalid_result("ranked quad actual positive grid patch"));
            }
            Ok(NativeCommittedPatch {
                id: NativePatchId {
                    fill_id: id,
                    patch_index: i,
                },
                surface: p.surface.native().map_err(kernel_error)?,
                trim_arcs: vec![],
            })
        })
        .collect::<Result<Vec<_>, SessionError>>()?;
    let mut used = BTreeSet::new();
    for region in &c.regions {
        let end = region
            .first_patch
            .checked_add(region.patch_count)
            .ok_or_else(|| invalid_result("quad region range"))?;
        if end > patches.len()
            || region.patch_count == 0
            || (region.first_patch..end).any(|i| !used.insert(i))
        {
            return Err(invalid_result("quad region topology"));
        }
        let ids = region
            .vertices
            .iter()
            .map(|i| {
                req.boundaries
                    .get(*i)
                    .map(|s| s.source_id.clone())
                    .ok_or_else(|| invalid_result("quad original vertex identity"))
            })
            .collect::<Result<Vec<_>, _>>()?;
        if ids != region.vertex_source_ids {
            return Err(invalid_result("quad region original IDs"));
        }
    }
    if used.len() != patches.len() {
        return Err(invalid_result("quad region missing actual patch"));
    }
    let mut links = vec![];
    let mut seen = BTreeSet::new();
    for source in &c.boundaries {
        let original = req
            .boundaries
            .get(source.source_curve_index)
            .ok_or_else(|| invalid_result("ranked quad source index"))?;
        if !seen.insert(source.source_curve_index)
            || source.source_id != original.source_id
            || original.continuity != Continuity::G0
            || source.requested_continuity != Continuity::G0
            || source.achieved_continuity != Continuity::G0
        {
            return Err(invalid_result("ranked quad original source continuity"));
        }
        let curve = original.curve.native().map_err(kernel_error)?;
        checked_coverage(
            source.segments.iter().map(|s| s.source_span).collect(),
            curve.axis().domain(),
        )?;
        for seg in &source.segments {
            let native_target = native_quad_target(&patches, &seg.output)?;
            for f in [0., 0.17, 0.5, 0.83, 1.] {
                let a = curve
                    .jet_ordered(t(seg.source_span, f), 0)
                    .map_err(|e| kernel_error(Failure::kernel(e)))?[0];
                check_gap(a, quad_point(&patches, &seg.output, f)?, target)?;
            }
            links.push(SourceSegmentLink {
                source_id: source.source_id.clone(),
                source_span: seg.source_span,
                requested_continuity: Continuity::G0,
                neighbor_face_id: None,
                target: native_target,
            });
        }
    }
    if seen.len() != req.boundaries.len() {
        return Err(invalid_result("ranked quad missing original source"));
    }
    for diag in &c.diagonals {
        let [a, b] = diag.vertices;
        let x = req
            .boundaries
            .get(a)
            .ok_or_else(|| invalid_result("quad diagonal original vertex"))?;
        let y = req
            .boundaries
            .get(b)
            .ok_or_else(|| invalid_result("quad diagonal original vertex"))?;
        if a >= b
            || diag.vertex_source_ids != [x.source_id.clone(), y.source_id.clone()]
            || diag.achieved_continuity != Continuity::G0
        {
            return Err(invalid_result("quad diagonal original identity"));
        }
        for side in &diag.sides {
            checked_coverage(side.iter().map(|s| s.source_span).collect(), [0., 1.])?;
        }
        let x = x.curve.poles_mm[0];
        let y = y.curve.poles_mm[0];
        for f in [0., 0.25, 0.5, 0.75, 1.] {
            let expected = std::array::from_fn(|i| x[i] + (y[i] - x[i]) * f);
            let a = quad_at(&patches, &diag.sides[0], f)?;
            let b = quad_at(&patches, &diag.sides[1], f)?;
            check_gap(a, b, target)?;
            check_gap(a, expected, target)?;
            check_gap(b, expected, target)?;
        }
    }
    for spoke in &c.spokes {
        if spoke.achieved_continuity != Continuity::G0 {
            return Err(invalid_result("quad spoke requested continuity"));
        }
        for f in [0., 0.25, 0.5, 0.75, 1.] {
            check_gap(
                quad_point(&patches, &spoke.sides[0], f)?,
                quad_point(&patches, &spoke.sides[1], f)?,
                target,
            )?;
        }
    }
    Ok(Native3dxQuadCommit {
        id,
        selected_rank: rank,
        request: req.clone(),
        result: r.clone(),
        patches,
        links,
    })
}
