# J04: explicit tolerance-aware flush Boolean of closed native shells

`shell_boolean::boolean_shells_flush(a, b, operation, options)` computes the union,
intersection or difference of two closed shells made of arbitrary admitted
trimmed NURBS faces. The caller supplies no seed, cut, correspondence or
classification. Operands are not modified, and results are valid operands.

This document retains Claude's exact source design and original evidence
from `17eced45b5e2aefb6945174fd28dd33546a3874a`, incorporated as the
second parent of the C39 reconciliation. Unlike the original Claude
branch, this is an explicit **opt-in** tolerance-aware API. The strict
transverse `boolean_shells` and exact admitted `boolean_shells_regularized`
APIs retain their existing independent contracts and refusal semantics.
Original strict and exact contact tests, independent workloads and
source histories remain in place.

The reconciliation keeps the old strict arrangement traversal intact;
the new contact-only arrangement has its own shared-end vertex proof
and pinched-region reporting. The legacy trim crossing caller passes
zero endpoint slack; contact callers use their bounded extension.
An explicit result guard refuses impossible empty Union or Difference,
invalid/NaN measure and inconsistent operand-volume bounds. The
algorithm otherwise retains Claude's original support/trim construction
and whole-lift sewing. `SolidShellDocument::preview_flush` adds an
explicit revision-safe edit mode; `preview` stays strict.


## Stages

1. **Find.** Every face pair goes through the existing multi-knot discovery.
   A separate coverage check then subdivides both supports until each region
   is certified apart, certified outside the trimmed material, or next to a
   certified branch. Unexplained regions are searched again directly for short
   branches. If any remain, the operation is refused.
2. **Clip** each branch to both trimmed faces, with ends solved on the original
   outline arcs.
3. **Unify vertices.** An operand edge crossing is solved on both of its faces.
   The pair is matched by edge identity and order along the edge, checked in
   space, and given one vertex. Affected spans are certified again.
4. **Divide** every face by its complete set of cuts, using the exact-vertex
   arrangement at one common refinement for all faces, so both sides of an
   operand edge split into matching pieces.
5. **Classify.** At three stations on every cut span, the direction into the
   piece is compared with the other body's outward normal. All spans of a piece
   must agree. The answer spreads across original edges, which never cross the
   other body, and any conflict is refused.
6. **Assemble and sew** the selected pieces. Each connected component must be a
   closed, oriented manifold with whole-edge lift bounds, checked by the
   existing sewing kernel through the new `sew_closed_native_region_shell`.
7. **Measure.** The result volume must be consistent with the operand volumes.

Bodies certified apart are disjoint or nested, decided by total solid angle.
A nested difference returns the outer shell and a reversed cavity shell.

`measure_shell` gives volume, area and centroid from boundary integrals on the
original supports, without a mesh. `SolidShellDocument` adds preview, commit,
undo, redo and stale refusal via the explicit `preview_flush` method. `NativeSolid::face_source` names the original
face under every output face. The strict transverse and exact regularized APIs are unchanged.

## Contact (J04)

If a vertex, edge or face of one body lies on the other within the sewing
tolerance (1e-6 mm by default), `shell_boolean/flush_contact.rs` replaces stages 2
to 5. It is also tried when an edge merely lies in the extension of a face.

- **Coincident faces** are pairs whose poles all lie within half the tolerance
  of one plane, or that share the identical native surface. The second kind
  lets a removed piece be added back. No other overlap is admitted.
- **Shared vertices first.** Corners on edges, edges crossing edges and edges
  crossing faces become one vertex list. Edge pieces of both bodies between
  the same vertices and along the same path become one shared span.
- **One parametrization.** Each span is written in the UV of every face it
  bounds or crosses, exactly for affine planes and by certified cubics
  otherwise. Spans split wherever a certificate needs it, for all faces at once.
- **Tracing past the outline.** Branches along a face outline are traced on
  supports continued by 5 or 7 percent, then cut back to the native domains.
- **Four answers.** A piece is inside, outside, or on the other body with equal
  or opposite normals, judged from the other body's face or edge wedge.
- **Pinched faces** that touch themselves at a corner are parted by one
  straight native line, which can remain as an extra edge in the result.

A result touching itself along an edge or at a corner is refused as
`NonManifoldContact`. If nothing changes, the original shell is returned.

Two supporting changes: knot-cell screening now also separates along surface
normals, and `trim::Refinement` lets a shell coordinate exact edge halving.

## Original source evidence (Claude exact verified history)

Exact volumes come from closed forms or one-dimensional integrals that never
evaluate a surface. The block has a multi-knot top with real second-derivative
jumps. Tools are boxes and exact rational cylinders. Cases run in an axis
frame and in a skew frame.

| Case | Largest volume error |
|---|---:|
| Skew plane through a cube corner, exact tetrahedron | 4.3e-14 mm3 |
| Pocket, through hole (genus 1), overlapping corner | 5.6e-9 mm3 |
| Round pocket and bore in the curved top | 5.9e-9 mm3 |
| Three chained operations, the last crossing earlier cut edges | 4.4e-10 mm3 |
| 600 random box placements and frames | 6.5e-9 mm3 |
| 200 random round tools, radii, frames and seams | 1.3e-8 mm3 |

All 800 random crossing cases were accepted, with no wrong result. The committed gate
runs 48 and 16 of them; set `WX_RANDOM_CASES=600` for the full run. The flush
gate runs 24 grid boxes, 8 chains and 8 round tools. Its full runs used the
same variable with 3000 (grid) and 1500 (chains, round tools); round tools now
need 3000 for the same 500 placements.

Flush contact, in `tests/flush_shell_boolean.rs` and
`tests/flush_shell_geometry.rs`. Grid boxes are checked by counting cells.

| Case | Accepted | Largest volume error |
|---|---:|---:|
| 3000 random boxes on a shared grid, all contact kinds | 2887 | below 1e-9 mm3 |
| 1500 random chains, each result the next operand | 5127 steps | below 1e-9 mm3 |
| 500 random flush bosses, bores and refills of a curved block, 4 operations each | 2000 | 3.5e-9 mm3 |

The 113 refused grid operations and 343 refused chain steps are exactly those
whose true result touches itself along an edge or at a corner. No other
operation was refused.

Faces that are nearly flush were swept from 1e-15 to 1e-3 mm and the same in
radians of tilt. Up to 3e-7 all are accepted. From there to about 1e-5, and for
larger tilts, some are refused. No accepted volume was wrong by more than the
gap itself plus 2e-6 mm3.

**Independent kernel.** `tools/occt_general_shell_boolean_reference.py` rebuilds
the same operand surfaces and outlines in OCCT 7.8.1.1 and runs its own
Boolean. All 66 operations match, 36 of them flush: largest gaps 1.1e-8 mm3 in
volume, 8.9e-8 mm2 in area, 1.1e-8 mm in centroid.
[Report](evidence/general-shell-boolean-occt-v2.json),
[earlier 30 operations](evidence/general-shell-boolean-occt-v1.json).
This is not a timing comparison, a WX-K100 score, or a Parasolid comparison.

**Refused by type**, never guessed: smooth tangency such as a tool grazing a
wall from inside or outside, results that are not solids, near contact that
cannot be decided within tolerance, and an inside-out operand.

Native time on the evidence machine was 41 to 335 ms per operation. It is
unoptimized and single threaded.

## Limits

- Smooth tangency is refused. So are overlapping curved faces unless they are
  the identical native surface, for example two equal cylinders with different
  seams.
- Coplanar neighbours in a result stay separate faces. Nothing merges them.
- Contact is searched numerically. A miss cannot pass the arrangement contact
  check and sewing, so it costs a refusal, but this is tested, not proven.
- Coverage is a bounded search with stated resolution (`COVER_DEPTH`), not a
  completeness theorem. Volume error estimates are observed, not intervals.
- Operands must be embedded. Orientation is checked; self-intersection is not.
- Cut edges are certified cubic UV curves within 1e-7 mm by default, not exact
  algebraic curves. Edges are sewn within 1e-6 mm.
- At most 256 arcs per face, 256 faces per shell, and 16 holes per face, from
  the existing native limits.
- General blends, healing, unrestricted edited STEP or app integration are not established by this source evidence.

## Actual C39 reconciliation evidence

The exact two-parent C39 merge retains the strict and exact regularized lanes,
not just the original Claude history. Its separate opt-in example was executed
again using pinned Rust 1.101.0, rebuilding original operand surfaces and trim
outlines in OCCT 7.8.1.1. All 66 operations matched and were OCCT-valid: maximum
volume gap 1.0147648277225585e-8 mm³, area gap 8.856416311431303e-8 mm²,
and centroid gap 1.0185441486146705e-8 mm. These include the 36 flush cases.
[Actual native input/results](evidence/general-shell-boolean-flush-native-v1.json)
and [new independent matched report](evidence/general-shell-boolean-flush-reconciled-v1.json).
The original Claude report is retained separately. Test-profile runtime data
is not a performance comparison.

The explicit document preview additionally passes stale revision refusal,
undo and redo. A curved flush through-bore creates a single native genus-one
solid, preserves original face/edge/vertex lineage and paired pcurves, and
round-trips through emitted 320847-byte STEP. Independent OCCT readback gives
one valid solid, volume gap 1.1437895075516735e-9 mm³, area gap
4.8844697175809415e-9 mm², and maximum centroid coordinate gap
7.444543870249731e-10 mm. [Actual STEP readback report](evidence/flush-edited-shell-step-occt-v1.json).
Both independent workloads extend existing workflows without replacing or
loosening their earlier cases. This verifies admitted families only, not
universal tangent/contact or production integration.
