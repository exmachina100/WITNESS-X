# Disposable typed Rust surfacing consumer

This module is a native integration proof, **not** a replacement document
engine, current WITNESS 3DX binding, release or browser session API. It calls
the same real `fill_surface` entry point, with no implicit lower continuity,
fallback algorithm or geometry import.

1. Load immutable `SessionSource` records into `PreviewSession::new`.
   Stable boundary IDs carry original native curves and optional immutable
   source-neighbor geometry, native spans, orientation and map. A repeated
   face ID must resolve to exactly the same native face snapshot. Separate
   mapped/projected guide records have their own stable IDs.
2. Build `PreviewCommand` with method, ordered `BoundaryPick` IDs and
   requested continuity, guide/projected-guide IDs, and ordinary
   `FillOptions`. Embedded guide geometry in options is refused:
   source records are resolved from the registry, not from client copies.
3. Call `preview(&command)`. It builds a typed `FillRequest` carrying an
   opaque session revision token, calls the real adapter, validates native
   geometry and source coverage, and returns a `PreviewProposal`.
   Preview does not change model revision, original sources or committed
   fills. The issued preview ledger is bounded to 16; discard unused
   previews via `discard(&proposal)`. Proposal may roundtrip through
   Serde JSON, but deserializing does not grant authority to commit.
4. `commit(proposal)` checks session identity, current revision, exact
   issued payload, reconstructed request, and exact deterministic replay.
   It reconstructs native `Surface` and `UvCurve` outputs into immutable
   `CommittedFill` with stable session-local fill/patch IDs and explicit
   native source-segment links. Any refusal is atomic: no source/new fill,
   revision, committed history or redo state changes.
5. One fill is one undoable history entry even with many patches.
   `undo` removes the full committed fill and `redo` restores exact
   prior geometry/link identities. Revision increments on each mutation;
   stale previews are refused. New commit after undo clears redo. IDs
   are monotonic, never reused. Checked counters refuse overflow.

Source registry is fixed for this disposable session (up to 1024 entries);
a changed source snapshot belongs to a new session; no hidden rebinding.
Committed native patch trim arcs remain separate from rectangular support,
not a general sewn B-rep. The transaction does not claim a full production
app, generic CAD edit/split identity handling, cross-process session
persistence, browser runtime state, or unrestricted surface parity.

## Immutable multi-face edge selection

A registered `SessionSource::MultiFaceBoundary` contains one canonical
`source_id` and native spatial curve, with 2–8 original adjacent grid or
trimmed face candidates. Candidate face IDs are unique on that edge and
must resolve to exactly identical retained support/trim snapshots wherever
reused in the registry. Each candidate's actual source span and reversal are
validated against the canonical edge using the original native surface
or lifted original pcurve at knot-aware, endpoint-inclusive G0 stations;
unresolved nonlinear trim/support crossings refuse registration. This is
sampled positional evidence, not a global rational equality certificate.
The unchanged strict native fill still verifies the selected support and
requested continuity at preview and commit replay.

Use `preview_with_faces(&PreviewCommand, &[NeighborFacePick])` to explicitly
associate each selected multi-face edge's canonical source ID with one
registered original adjacent face ID. Missing, duplicate, unknown and
extraneous picks refuse. Existing single-face `preview` callers are unchanged.
No geometry may be embedded in the face pick. The issued preview ticket
stores both the original command and the explicit face selections;
commit resolves the same immutable registry and reproduces the exact
request and result before one atomic history entry. A tampered selection,
foreign/stale ticket, or inconsistent face identity cannot commit.
Committed native source-segment links keep the canonical edge source ID
and the selected retained face ID through undo/redo. This is a disposable
native consumer contract, not production app wiring or topological sewing.

## Atomic multi-command transaction

`preview_batch(&[BatchPreviewItem])` issues an ordered ticket for two to
eight actual fill commands at one immutable source revision. Each member
uses the same typed command and explicit optional adjacent face picks.
All must solve and verify actual native geometry before issuance. A refused
member issues nothing and consumes no proposal token. Capacity counts
individual members; intermediate generated geometry is not a source for
another member. Batch children are not independently issued, and cannot
be committed or discarded through the legacy single-fill API.

`commit_batch(BatchPreviewProposal)` validates the complete ordered ticket,
resolves each original command and selected face from the immutable
registry, re-solves each exact native request and verifies every result
and native source mapping before any mutation. A foreign, stale, unknown,
tampered, reordered, duplicated or omitted member refuses the whole batch.
Only after all members succeed are consecutive per-fill native IDs assigned
to one atomic transaction, and the revision advances once.

`undo_transaction` / `redo_transaction` return every fill ID and restore or
remove the complete transaction in one revision step, preserving exact
native geometry, selected face IDs and original source links. The legacy
single-fill receipt is unchanged; its undo/redo functions explicitly refuse
a multi-fill top transaction rather than conceal other fill IDs. Both
single and multi-fill history entries can coexist. This bounded session
does not claim model-wide B-rep collision avoidance or production UI wiring.

## Disposable heterogeneous native 3DX consumer

`Native3dxSession` is a separate native-only consumer profile of the same
immutable registry and exact typed request/replay helpers. An ordered
transaction of one to eight ID-only `Native3dxCommand` operations can mix:

- Existing strict fill or matched multi-patch fan/network commands,
  including explicit retained face picks and requested per-edge/spoke order.
- Original multi-loop curve selections with stable loop IDs and four
  ordered outer source IDs, returning a real native FreeTrimRegion with
  all original ring/arc references and source-span/reversal/loop mappings.
- Ranked quad boundary source IDs and an explicit candidate rank. The
  selected actual native patch count, original links and both diagonal/
  spoke sides are preserved. No implicit first-rank or continuity fallback.

All requests are resolved from the same immutable source snapshot. Each
native adapter solves and its actual geometry/topology is reconstructed
before preview issuance; all requests and results are exactly replayed
and reconstructed before a single mixed transaction is applied. Separate
result/operation types preserve multi-loop topology instead of flattening
or coercing it into FillResult. Undo/redo preserves every operation ID,
actual native surfaces, native hole topology, selected rank and original
source links. Missing sources, unsupported orders, unavailable rank,
modified result/selection and foreign or stale tickets refuse without
partial application. This profile is an isolated native consumer, not
a production 3DX application integration or model-wide sewing claim.

### Exact graph wedge native consumer

Register complete original untrimmed face snapshots under `NativeFaceSource`
IDs (also checked against any existing neighbor face identity in the same
registry). Select immutable lower and upper IDs explicitly using
`Native3dxCommand::GraphWedge`, with projected axes and tolerance. The
strict bounded native graph-wedge kernel requires compatible polynomial
surfaces and exactly one collapsed common boundary, positive remaining
separation and a certified embedded solid; it never swaps inputs or
silently returns a sheet. The typed preview returns actual surface
coefficients, oriented trim pcurves, linked native edge/vertex IDs, the
two original source-face mappings and native topology/volume certificate.
Commit replays the exact original request and checks the returned native
geometry and source links before atomic mixed-operation mutation. Undo
and redo preserve the real `EmbeddedGraphWedge`, original IDs and revision
semantics. This is a disposable native application consumer, not a
production UI or a general solid operation.

### Variable directional clipped solid

Register the complete original quadratic graph and diagonal cut-side
supports as immutable `NativeFaceSource` records, then choose their IDs
using `Native3dxCommand::VariableOffset`. The cut and two degree-two
Bernstein coefficient arrays define an explicitly signed separable world
+Z displacement, **not** a surface-normal offset. The strict native
solver admits only its proven clipped directional family: incompatible
side geometry, sign crossings, constant displacement and unsupported
profiles refuse rather than downgrade. The result returns the actual
seven-face shell with oriented ring/pcurve/edge/vertex identities, both
unchanged original support mappings, a separate generated-face
provenance link, exact paired diagonal-side cap seam mappings,
thickness/volume and native tracing/sewing evidence. Positive and
negative fields retain the original source graph in the correct lower
or upper role. Commit replays and validates the exact request/output
before any mixed native transaction mutates; undo/redo retain the real
`VariableClippedOffsetShell`. No production app integration is implied.

## Versioned disposable 3DX application dispatch (C32 / G15)

This is a separate native Rust application protocol, not a change to the existing Witness 3D or Witness 3DX production pin/UI. `Native3dxDispatcher` opens immutable source records through schema version 1 and delegates every operation to the real Native3dxSession kernel/replay logic. The same typed command model is exposed by the native stdin/stdout executable `witness-3dx-disposable` (first JSON line opens the registry; subsequent JSON lines dispatch) and a separate stateful browser/Node WASM handle `Disposable3dxSession`.

Commands: snapshot; revision-bound preview of one to eight supported heterogeneous original-ID operations; commit/discard of the exact issued verbatim opaque JSON token; revision-bound undo/redo; get_operation for actual current committed native request/result, source references and patch identity links. The preview displays typed geometry and provides a separate token string. Clients must not parse/reserialize that token, which would risk loss of exact floating representation or revision IDs in JavaScript. The authority is the existing session ledger and exact replay, not the token text. Revision and operation IDs use decimal strings on the dispatcher wire; stale/foreign/tampered/unknown tokens, unsupported/invalid source or operation, malformed input, wire size, history and capacity errors receive stable refusal codes and a model snapshot. Kernel refusals retain their underlying typed numerical evidence where available.

The browser handle keeps one disposable session instance; no global app state, cross-process persistence, production repository changes, or model-wide collision/sewing claim. Full native and actual Node+Chromium tests exercise the same real mixed surface and graph-wedge solid commands, preview refusal without mutation, stale/foreign/tampered token refusal, actual committed native operation geometry/source links and undo/redo. The separate CLI is tested through real process stdin/stdout. Runtime evidence pending exact CI.
