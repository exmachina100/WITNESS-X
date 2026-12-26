# X0.4bd — prepared sparse drag sessions

A fixed set of edit locations defines the same hard-row matrix throughout a drag.
Only the XYZ right-hand sides change. The minimum-displacement reference remains
the original revision, not the previous preview, so there is no accumulated drift.

`SplineDocument::prepare_drag(&edits)` validates the edit layout and computes
the existing sparse rank-aware factorization, with the existing bounded pivoted
fallback. `PreparedDrag::preview(&targets)` changes targets in edit order. Keep
protected pole/point targets unchanged; this API does not infer which edits are
locks. The immutable borrow prevents changing the document during preparation
and preview. Drop the session before committing a proposal.

Each preview retains full original residual, regularity, and seam validation.
If the sparse projection reports ill-conditioning, the ordinary cold solve
handles its existing fallback. Commit independently recomputes the cold proposal
and rejects foreign/stale proposals or discrepancies; undo semantics unchanged.
No dense-network support, moving UV handles, changing knot layout or weights
within a session. No new dependencies or changed tolerances.

Regression: tests/prepared_drag.rs compares warm and cold candidates, checks
nonmutation, stale rejection, undo, invalid targets and conflicting hard rows.
The release example examples/trim_benchmark.rs compares the same 20-patch
protected graph, records preparation separately, and checks exact equality
against cold previews for each warm sample. This measures kernel preview only,
not UI frame rate. Performance claims require actual benchmark output.

## X0.4be — bounded reuse across sessions

The document retains one factorization keyed by the full ordered hard-row
coefficients and pole count (not a hash or a revision number). Equal layouts
can reuse factors after commit and undo, but reference poles, targets and
revision metadata are always taken from the current document. A changed
layout replaces the one cached entry; separate documents share no cache.
Active sessions own an immutable reference-counted factor handle, and
ordinary cold commit validation remains independent. The cache does not
store geometry, proposals or targets. Initial preparation on a cache miss
still costs a factorization; performance evidence must distinguish it from
reopening the same layout.
