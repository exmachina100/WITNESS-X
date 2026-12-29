# X0.4 revision-safe native certified curved-solid document

The kernel now owns editable certified graph-lens bodies, not merely an
isolated Boolean result. The contract is deliberately bounded and pure
Rust; it is not the X0.5 production Witness 3DX connector.

## API and semantics

- `GraphLensDocument::new(solids, protected_ids)` assigns deterministic
  initial body IDs 1..N, retains immutable `EmbeddedGraphLens` bodies and
  an immutable protected-ID set. Body/face references carry process-local
  document identity, revision, body ID and (for faces) original native
  face ID. Cross-document/stale and unknown references return typed errors.
- `preview_boolean(GraphLensBooleanEdit { target, tool, op, keep_tool,
  tolerance_mm })` evaluates the actual existing certified curved-solid
  union/intersection/difference. The candidate and report are read-only
  and the source document, revision, ID counter and history stay unchanged.
  Explicit `keep_tool` choice is honored; protected bodies cannot be
  consumed or replaced (a protected tool can be retained).
- Output components have independently certified original curved faces
  and body/face-level source provenance (including source revision).
  Contact-flagged components remain independent, with conservative
  collection-level contact flag retained in their historical provenance.
  If the sole result is exactly bounded by the original target's lower and
  upper faces, retain its original body and face IDs; otherwise assign
  fresh IDs to changed result bodies. Do not guess persistent face names.
  Unrelated bodies and the retained tool remain byte-value unchanged.
  Empty regularized result consumes the target; both operands are
  consumed unless keep_tool is true. Separate document bodies may overlap.
- `commit(proposal)` first verifies document/revision, re-evaluates the
  exact recipe, and checks the complete candidate, report and predicted
  ID allocator for equality. Refuses wrong-document, stale or tampered
  proposals before mutation. A changed commit replaces the snapshot
  atomically, increments revision and creates one undo step. A genuine
  no-op does not consume IDs, invalidate references, or clear redo.
- Undo/redo restore exact historic body IDs, immutable solid and
  provenance snapshots, increment revision and never rewind the ID
  allocator. New branches after undo cannot recycle committed output
  body IDs; IDs predicted by uncommitted previews are not reserved.
  Immutable certified geometry is shared across snapshots via reference-counted ownership, so retaining history does not copy unchanged surface/pcurve arrays.
  Limit: 256 bodies, 32 snapshots each for undo/redo; old history evicted
  deterministically. Revision/ID overflow fail atomically.
- A committed body can be exported through the existing native graph-lens
  AP242 function and independently re-imported. The document itself is
  not a file format; reference identities are not promised durable across
  process restarts, and no production adapter or permissions transport
  is implemented.

## Acceptance

SOLID-TXN001: 40 curved Boolean transaction cases, including deliberate
no-ops with retained tool, empty/intersection, multi-component subtraction,
outward volume proof, original face equality, protected and unrelated-body
preservation, source provenance, duplicate preview rejection, stale face
references and exact undo/redo. Additional tests exercise cross-document
references/proposals, same operand, unsupported projection, bad tolerance,
history eviction, no-op preserving redo, monotonic identity allocator,
tampered candidate/report/allocator, revision/ID exhaustion, and export of
the actual committed component. Preview and commit times are tracked
separately, not interpreted as universal frame rate or competitive score.

The X0.4 graph-lens Boolean admission limits remain unchanged. No general
crossing arbitrary B-rep, persistent topological naming, document-wide
collision/interference validation, automatic manifold fusion, or X0.5
production hookup claim.
