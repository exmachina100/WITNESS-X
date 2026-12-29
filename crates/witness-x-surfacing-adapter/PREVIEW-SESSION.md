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
