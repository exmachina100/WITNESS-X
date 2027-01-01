# C07 — shared-support native free trim editing

## Original gap

The original free-trim partition preserves original rational trim maps and
returns exact complementary child regions, but each child carries a separate
value copy of the native support. Constructing two legacy
`FreeTrimDocument` instances does not establish shared-source editing.
The exact original two-hole nonplanar fixture from
`tests/free_trim_partition.rs` is reproduced without changing its native
knots, weights, control points or cutter. The historical test-only commit
`08755b183efd0effbd5332408b04f749c6fdc9db` (tree
`614e874722ae750f7b11094982a6137a2a08ff92`) failed on the actual legacy
pair: a 0.3 mm center-pole Z edit separated siblings at the shared cutter by
**0.08618063112078334 mm**, beyond the original 1e-8 mm positional gate.
The legacy independent-document behavior is intentionally unchanged; the new
API has explicit shared-support semantics.

## Contract and mathematical scope

- `SharedFreeTrimDocument` admits one already-validated complementary
  `FreeTrimPartition` and its exact original `FreeTrimRegion`. It replays
  the original partition against the supplied source, requires two stable
  distinct caller region identities and one stable caller support identity,
  and rejects mismatched source support bits.
- The current editable native support is stored once. Region views are
  materialized read-only values with a stable support/region ID, side, and
  exact original source-arc/cutter origin, source span, target arc and
  traversal sense. Original hole assignment remains in the immutable
  partition. A named-region point edit checks that region's actual native UV
  material; an explicit support-pole edit is deliberately shared.
- One original fixed-weight sparse support solve includes all requested
  rows and exact protected original pole positions. Original knots and
  weights and protected pole bits are checked, not rebuilt. The existing
  projected-normal guard is mandatory; the actual candidate certificate is
  exposed. Both child views are freshly admitted from the same candidate net
  and unmodified original UV maps. The shared cutter therefore evaluates
  on one exact support for both sides, not on independently fitted surfaces.
- Commit uses document identity, current revision and a deterministic replay
  of the exact proposed edits and actual candidate. Stale/foreign,
  invalid/duplicate identities, hole/outside picks, conflicting hard rows,
  protected-pole violations, folds and budget violations return errors, not
  a partial result. Undo and redo restore exact canonical accepted support
  snapshots, compose with the same original trim provenance and advance
  revision; a new edit clears redo.
- The bounded source operation is two complementary children of an admitted
  original open or closed free-trim partition. It preserves UV-domain
  complementarity and original trim identity, not a new topology operation.
  This does not add arbitrary overlapping-region admission, trimming,
  sewing, closed solids, general global surface injectivity, or arbitrary
  linked support groups. The existing normal certificate establishes the
  documented projected-normal guard, not a global theorem of injectivity.
  Neither the legacy free-trim nor the original partition APIs are changed.

## Acceptance

The native test covers the original open two-hole partition and original closed
rational retrim enclosing one existing hole; verifies the exact original trim
map and arc provenance, complementary membership and unchanged source data,
the shared-surface identity and signed cutter derivative on each original
native span, exact protected poles, revision safety and undo/redo, and the
adverse cases. Existing 1e-8 mm positional and 1e-7 derivative thresholds
are retained.

`occt_shared_free_trim_edit` exports actual original/edited binary64 support
and UV pcurve records and native evaluation/classification evidence.
`tools/c07_shared_free_trim_reference.py` independently reconstructs
rational control nets and each rational pcurve on its original native knot
domain, independently evaluates exact Fraction rational Bezier values and
first jets, verifies full reversed cutter control polygons (not only
stations), and reconstructs actual OCCT trimmed faces, classifies UV
membership and measures area conservation for the two children versus their
original whole material on the same edited support. OCCT builds its own
3D edge representations only for this independent verifier; the native
operation never fits or alters original source UV trims.
