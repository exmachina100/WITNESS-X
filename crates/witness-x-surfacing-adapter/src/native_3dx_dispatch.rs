//! Disposable stateful 3DX command transport backed by the existing
//! actual native consumer. Separate from the production document and UI.
//! Preview tokens are preserved verbatim by clients, not reserialized
//! JavaScript floating-point/model IDs. Native replay remains authoritative.
use crate::{
    BatchPreviewItem, Continuity, CornerApproximationProposal, Failure, GridSide, Native3dxCommand,
    Native3dxOperation, Native3dxPreview, Native3dxReceipt, Native3dxRequest, Native3dxResult,
    Native3dxSession, NativeLinkTarget, NativePatchId, SessionError, SessionSource,
    SourceSegmentLink,
};
use serde::{Deserialize, Serialize};

pub const NATIVE_3DX_DISPATCH_VERSION: u32 = 1;
const MAX_WIRE_BYTES: usize = 8_000_000;
const MAX_TOKEN_BYTES: usize = 4_000_000;

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxOpenRequest {
    pub schema_version: u32,
    pub sources: Vec<SessionSource>,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxDispatchRequest {
    pub schema_version: u32,
    pub command: Native3dxDispatchCommand,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(
    tag = "kind",
    content = "data",
    rename_all = "snake_case",
    deny_unknown_fields
)]
pub enum Native3dxDispatchCommand {
    Snapshot,
    Preview {
        base_revision: String,
        commands: Vec<Native3dxCommand>,
    },
    /// Regenerate one existing original-ID fill, preserving its patch topology.
    Regenerate {
        base_revision: String,
        operation_id: String,
        command: Box<Native3dxCommand>,
    },
    /// Preview-only; caller must explicitly issue a revised strict fill.
    ProposeCornerApproximation {
        base_revision: String,
        item: Box<BatchPreviewItem>,
    },
    Commit {
        token: String,
    },
    Discard {
        token: String,
    },
    Undo {
        base_revision: String,
    },
    Redo {
        base_revision: String,
    },
    GetOperation {
        operation_id: String,
    },
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Native3dxDispatchCode {
    InvalidJson,
    UnsupportedSchema,
    WireBudget,
    InvalidSource,
    DuplicateSource,
    MissingSource,
    WrongSourceKind,
    ConflictingFace,
    InvalidFaceSelection,
    InvalidCommand,
    KernelRefusal,
    ForeignProposal,
    StaleProposal,
    UnknownProposal,
    TamperedProposal,
    ReplayMismatch,
    InvalidResult,
    NoUndo,
    NoRedo,
    Capacity,
    Exhausted,
    UnknownCommittedOperation,
    Serialization,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxDispatchFailure {
    pub code: Native3dxDispatchCode,
    pub message: String,
    /// Preserve actual adapter numerical refusal, if available.
    pub kernel_failure: Option<Box<Failure>>,
}
impl Native3dxDispatchFailure {
    fn new(code: Native3dxDispatchCode, message: impl Into<String>) -> Self {
        Self {
            code,
            message: message.into(),
            kernel_failure: None,
        }
    }
}
impl From<SessionError> for Native3dxDispatchFailure {
    fn from(e: SessionError) -> Self {
        use Native3dxDispatchCode as C;
        use SessionError as S;
        let code = match &e {
            S::InvalidSourceId(_) | S::InvalidSourceGeometry { .. } => C::InvalidSource,
            S::DuplicateSourceId(_) => C::DuplicateSource,
            S::MissingSourceId(_) => C::MissingSource,
            S::WrongSourceKind(_) => C::WrongSourceKind,
            S::ConflictingFaceIdentity(_) => C::ConflictingFace,
            S::DuplicateAdjacentFace { .. }
            | S::MissingFaceSelection(_)
            | S::DuplicateFaceSelection(_)
            | S::UnknownAdjacentFace { .. }
            | S::UnexpectedFaceSelection(_) => C::InvalidFaceSelection,
            S::InvalidCommand(_) | S::BatchHistoryRequired => C::InvalidCommand,
            S::Kernel(_) => C::KernelRefusal,
            S::ForeignProposal => C::ForeignProposal,
            S::StaleProposal => C::StaleProposal,
            S::UnknownProposal => C::UnknownProposal,
            S::TamperedProposal => C::TamperedProposal,
            S::ReplayMismatch => C::ReplayMismatch,
            S::InvalidResult(_) => C::InvalidResult,
            S::NoUndo => C::NoUndo,
            S::NoRedo => C::NoRedo,
            S::Capacity => C::Capacity,
            S::RevisionExhausted | S::IdExhausted => C::Exhausted,
        };
        let message = e.to_string();
        let kernel_failure = match e {
            S::Kernel(f) | S::InvalidSourceGeometry { failure: f, .. } => Some(f),
            _ => None,
        };
        Self {
            code,
            message,
            kernel_failure,
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Native3dxOperationKind {
    Fill,
    SpatialHoles,
    RankedQuads,
    GraphWedge,
    VariableOffset,
    ClosedTrim,
}
fn kind(op: &Native3dxOperation) -> Native3dxOperationKind {
    match op {
        Native3dxOperation::Fill(_) => Native3dxOperationKind::Fill,
        Native3dxOperation::SpatialHoles(_) => Native3dxOperationKind::SpatialHoles,
        Native3dxOperation::RankedQuads(_) => Native3dxOperationKind::RankedQuads,
        Native3dxOperation::GraphWedge(_) => Native3dxOperationKind::GraphWedge,
        Native3dxOperation::VariableOffset(_) => Native3dxOperationKind::VariableOffset,
        Native3dxOperation::ClosedTrim(_) => Native3dxOperationKind::ClosedTrim,
    }
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxOperationSummary {
    pub operation_id: String,
    pub kind: Native3dxOperationKind,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxDispatchSnapshot {
    /// Decimal string avoids JS integer range truncation.
    pub revision: String,
    pub revision_token: String,
    pub transaction_count: usize,
    pub original_source_ids: Vec<String>,
    pub committed: Vec<Native3dxOperationSummary>,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxDispatchReceipt {
    pub operation_ids: Vec<String>,
    pub revision: String,
}
impl From<Native3dxReceipt> for Native3dxDispatchReceipt {
    fn from(r: Native3dxReceipt) -> Self {
        Self {
            operation_ids: r
                .operation_ids
                .into_iter()
                .map(|id| id.to_string())
                .collect(),
            revision: r.revision.to_string(),
        }
    }
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxWirePatchId {
    pub operation_id: String,
    pub patch_index: usize,
}
impl From<NativePatchId> for Native3dxWirePatchId {
    fn from(id: NativePatchId) -> Self {
        Self {
            operation_id: id.fill_id.to_string(),
            patch_index: id.patch_index,
        }
    }
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", content = "data", rename_all = "snake_case")]
pub enum Native3dxWireLinkTarget {
    Grid {
        patch: Native3dxWirePatchId,
        side: GridSide,
        native_span: [f64; 2],
    },
    Trim {
        patch: Native3dxWirePatchId,
        arc: usize,
        native_span: [f64; 2],
    },
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxWireLink {
    pub source_id: String,
    pub source_span: [f64; 2],
    pub requested_continuity: Continuity,
    pub neighbor_face_id: Option<String>,
    pub target: Native3dxWireLinkTarget,
}
impl From<&SourceSegmentLink> for Native3dxWireLink {
    fn from(l: &SourceSegmentLink) -> Self {
        let target = match l.target {
            NativeLinkTarget::Grid {
                patch,
                side,
                native_span,
            } => Native3dxWireLinkTarget::Grid {
                patch: patch.into(),
                side,
                native_span,
            },
            NativeLinkTarget::Trim {
                patch,
                arc,
                native_span,
            } => Native3dxWireLinkTarget::Trim {
                patch: patch.into(),
                arc,
                native_span,
            },
        };
        Self {
            source_id: l.source_id.clone(),
            source_span: l.source_span,
            requested_continuity: l.requested_continuity,
            neighbor_face_id: l.neighbor_face_id.clone(),
            target,
        }
    }
}
/// Actual committed, verified native request and result. The multi-loop
/// and solid variants retain their own native mappings inside the result;
/// fill/ranked quad links additionally identify committed native patch IDs.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxDispatchOperation {
    pub operation_id: String,
    pub request: Native3dxRequest,
    pub result: Native3dxResult,
    pub native_patch_ids: Vec<Native3dxWirePatchId>,
    pub native_patch_links: Vec<Native3dxWireLink>,
}
fn operation(op: &Native3dxOperation) -> Native3dxDispatchOperation {
    let (request, result, native_patch_ids, native_patch_links) = match op {
        Native3dxOperation::Fill(f) => (
            Native3dxRequest::Fill(Box::new(f.request().clone())),
            Native3dxResult::Fill(Box::new(f.result().clone())),
            f.patches().iter().map(|p| p.id().into()).collect(),
            f.links().iter().map(Into::into).collect(),
        ),
        Native3dxOperation::SpatialHoles(h) => (
            Native3dxRequest::SpatialHoles(Box::new(h.request().clone())),
            Native3dxResult::SpatialHoles(Box::new(h.result().clone())),
            vec![h.id().into()],
            vec![],
        ),
        Native3dxOperation::RankedQuads(q) => (
            Native3dxRequest::RankedQuads {
                request: Box::new(q.request().clone()),
                selected_rank: q.selected_rank(),
            },
            Native3dxResult::RankedQuads(Box::new(q.result().clone())),
            q.patches().iter().map(|p| p.id().into()).collect(),
            q.links().iter().map(Into::into).collect(),
        ),
        Native3dxOperation::GraphWedge(w) => (
            Native3dxRequest::GraphWedge(Box::new(w.request().clone())),
            Native3dxResult::GraphWedge(Box::new(w.result().clone())),
            vec![],
            vec![],
        ),
        Native3dxOperation::ClosedTrim(c) => (
            Native3dxRequest::ClosedTrim(Box::new(c.request().clone())),
            Native3dxResult::ClosedTrim(Box::new(c.result().clone())),
            c.patches().iter().map(|p| p.id().into()).collect(),
            c.links().iter().map(Into::into).collect(),
        ),
        Native3dxOperation::VariableOffset(v) => (
            Native3dxRequest::VariableOffset(Box::new(v.request().clone())),
            Native3dxResult::VariableOffset(Box::new(v.result().clone())),
            vec![],
            vec![],
        ),
    };
    Native3dxDispatchOperation {
        operation_id: op.id().to_string(),
        request,
        result,
        native_patch_ids,
        native_patch_links,
    }
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", content = "data", rename_all = "snake_case")]
pub enum Native3dxDispatchResult {
    Snapshot,
    Preview {
        proposal: Box<Native3dxPreview>,
        token: String,
    },
    CornerApproximation {
        proposal: Box<CornerApproximationProposal>,
        revised_command: Box<BatchPreviewItem>,
    },
    Discarded,
    Receipt(Native3dxDispatchReceipt),
    Operation(Box<Native3dxDispatchOperation>),
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "status", rename_all = "snake_case")]
pub enum Native3dxDispatchReply {
    Success {
        schema_version: u32,
        snapshot: Native3dxDispatchSnapshot,
        result: Native3dxDispatchResult,
    },
    Refused {
        schema_version: u32,
        snapshot: Native3dxDispatchSnapshot,
        error: Box<Native3dxDispatchFailure>,
    },
}
#[derive(Debug)]
pub struct Native3dxDispatcher {
    session: Native3dxSession,
}
impl Native3dxDispatcher {
    pub fn open(r: Native3dxOpenRequest) -> Result<Self, Native3dxDispatchFailure> {
        if r.schema_version != NATIVE_3DX_DISPATCH_VERSION {
            return Err(Native3dxDispatchFailure::new(
                Native3dxDispatchCode::UnsupportedSchema,
                "unsupported disposable 3DX protocol version",
            ));
        }
        Ok(Self {
            session: Native3dxSession::new(r.sources)?,
        })
    }
    pub fn open_json(input: &str) -> Result<Self, Native3dxDispatchFailure> {
        if input.len() > MAX_WIRE_BYTES {
            return Err(Native3dxDispatchFailure::new(
                Native3dxDispatchCode::WireBudget,
                "source registry message exceeds wire budget",
            ));
        }
        let r = serde_json::from_str(input).map_err(|e| {
            Native3dxDispatchFailure::new(Native3dxDispatchCode::InvalidJson, e.to_string())
        })?;
        Self::open(r)
    }
    pub fn snapshot(&self) -> Native3dxDispatchSnapshot {
        Native3dxDispatchSnapshot {
            revision: self.session.revision().to_string(),
            revision_token: self.session.revision_token(),
            transaction_count: self.session.transaction_count(),
            original_source_ids: self.session.sources().keys().cloned().collect(),
            committed: self
                .session
                .committed()
                .iter()
                .map(|o| Native3dxOperationSummary {
                    operation_id: o.id().to_string(),
                    kind: kind(o),
                })
                .collect(),
        }
    }
    fn current(&self, r: &str) -> Result<(), Native3dxDispatchFailure> {
        if r != self.session.revision_token() {
            return Err(Native3dxDispatchFailure::new(
                Native3dxDispatchCode::StaleProposal,
                "command revision does not match this disposable session",
            ));
        }
        Ok(())
    }
    fn token(input: &str) -> Result<Native3dxPreview, Native3dxDispatchFailure> {
        if input.len() > MAX_TOKEN_BYTES {
            return Err(Native3dxDispatchFailure::new(
                Native3dxDispatchCode::WireBudget,
                "preview token exceeds wire budget",
            ));
        }
        serde_json::from_str(input).map_err(|e| {
            Native3dxDispatchFailure::new(Native3dxDispatchCode::InvalidJson, e.to_string())
        })
    }
    fn issue_result(
        &mut self,
        p: Native3dxPreview,
    ) -> Result<Native3dxDispatchResult, Native3dxDispatchFailure> {
        let token = match serde_json::to_string(&p) {
            Ok(token) if token.len() <= MAX_TOKEN_BYTES => token,
            Ok(_) | Err(_) => {
                self.session.discard(&p)?;
                return Err(Native3dxDispatchFailure::new(
                    Native3dxDispatchCode::WireBudget,
                    "issued native preview exceeds token transport budget",
                ));
            }
        };
        Ok(Native3dxDispatchResult::Preview {
            proposal: Box::new(p),
            token,
        })
    }
    fn execute(
        &mut self,
        c: Native3dxDispatchCommand,
    ) -> Result<Native3dxDispatchResult, Native3dxDispatchFailure> {
        use Native3dxDispatchCommand as C;
        match c {
            C::Snapshot => Ok(Native3dxDispatchResult::Snapshot),
            C::Preview {
                base_revision,
                commands,
            } => {
                self.current(&base_revision)?;
                let p = self.session.preview(&commands)?;
                self.issue_result(p)
            }
            C::Regenerate {
                base_revision,
                operation_id,
                command,
            } => {
                self.current(&base_revision)?;
                let id = operation_id.parse::<u64>().map_err(|_| {
                    Native3dxDispatchFailure::new(
                        Native3dxDispatchCode::InvalidCommand,
                        "invalid original operation ID",
                    )
                })?;
                if id.to_string() != operation_id {
                    return Err(Native3dxDispatchFailure::new(
                        Native3dxDispatchCode::InvalidCommand,
                        "noncanonical original operation ID",
                    ));
                }
                let p = self.session.preview_regenerate(id, *command)?;
                self.issue_result(p)
            }
            C::ProposeCornerApproximation {
                base_revision,
                item,
            } => {
                self.current(&base_revision)?;
                let (proposal, revised_command) =
                    self.session.propose_corner_approximation(&item)?;
                Ok(Native3dxDispatchResult::CornerApproximation {
                    proposal: Box::new(proposal),
                    revised_command: Box::new(revised_command),
                })
            }
            C::Commit { token } => Ok(Native3dxDispatchResult::Receipt(
                self.session.commit(Self::token(&token)?)?.into(),
            )),
            C::Discard { token } => {
                self.session.discard(&Self::token(&token)?)?;
                Ok(Native3dxDispatchResult::Discarded)
            }
            C::Undo { base_revision } => {
                self.current(&base_revision)?;
                Ok(Native3dxDispatchResult::Receipt(
                    self.session.undo()?.into(),
                ))
            }
            C::Redo { base_revision } => {
                self.current(&base_revision)?;
                Ok(Native3dxDispatchResult::Receipt(
                    self.session.redo()?.into(),
                ))
            }
            C::GetOperation { operation_id } => {
                let op = self
                    .session
                    .committed()
                    .iter()
                    .find(|x| x.id().to_string() == operation_id)
                    .ok_or_else(|| {
                        Native3dxDispatchFailure::new(
                            Native3dxDispatchCode::UnknownCommittedOperation,
                            "operation is not in current committed history",
                        )
                    })?;
                Ok(Native3dxDispatchResult::Operation(Box::new(operation(op))))
            }
        }
    }
    fn reply(
        &self,
        r: Result<Native3dxDispatchResult, Native3dxDispatchFailure>,
    ) -> Native3dxDispatchReply {
        let snapshot = self.snapshot();
        match r {
            Ok(result) => Native3dxDispatchReply::Success {
                schema_version: NATIVE_3DX_DISPATCH_VERSION,
                snapshot,
                result,
            },
            Err(error) => Native3dxDispatchReply::Refused {
                schema_version: NATIVE_3DX_DISPATCH_VERSION,
                snapshot,
                error: Box::new(error),
            },
        }
    }
    pub fn dispatch(&mut self, r: Native3dxDispatchRequest) -> Native3dxDispatchReply {
        let result = if r.schema_version == NATIVE_3DX_DISPATCH_VERSION {
            self.execute(r.command)
        } else {
            Err(Native3dxDispatchFailure::new(
                Native3dxDispatchCode::UnsupportedSchema,
                "unsupported disposable 3DX protocol version",
            ))
        };
        self.reply(result)
    }
    /// Same typed dispatch used by the standalone CLI and actual WASM handle.
    pub fn dispatch_json(&mut self, input: &str) -> String {
        let reply = if input.len() > MAX_WIRE_BYTES {
            self.reply(Err(Native3dxDispatchFailure::new(
                Native3dxDispatchCode::WireBudget,
                "dispatch message exceeds wire budget",
            )))
        } else {
            match serde_json::from_str(input) {
                Ok(r) => self.dispatch(r),
                Err(e) => self.reply(Err(Native3dxDispatchFailure::new(
                    Native3dxDispatchCode::InvalidJson,
                    e.to_string(),
                ))),
            }
        };
        serde_json::to_string(&reply).unwrap_or_else(|_|r#"{"status":"refused","schema_version":1,"error":{"code":"serialization","message":"response serialization failed","kernel_failure":null}}"#.into())
    }
}
#[cfg(target_arch = "wasm32")]
#[wasm_bindgen::prelude::wasm_bindgen]
pub struct Disposable3dxSession {
    inner: Native3dxDispatcher,
}
#[cfg(target_arch = "wasm32")]
#[wasm_bindgen::prelude::wasm_bindgen]
impl Disposable3dxSession {
    #[wasm_bindgen::prelude::wasm_bindgen(constructor)]
    pub fn new(open_json: &str) -> Result<Disposable3dxSession, wasm_bindgen::JsValue> {
        Native3dxDispatcher::open_json(open_json)
            .map(|inner| Self { inner })
            .map_err(|e| {
                wasm_bindgen::JsValue::from_str(
                    &serde_json::to_string(&e).unwrap_or_else(|_| "invalid source registry".into()),
                )
            })
    }
    #[wasm_bindgen::prelude::wasm_bindgen(js_name=dispatchJson)]
    pub fn dispatch_json(&mut self, input: &str) -> String {
        self.inner.dispatch_json(input)
    }
}
