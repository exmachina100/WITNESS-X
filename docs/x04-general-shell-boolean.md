# J07 to J10: general Boolean of closed native shells

`shell_boolean::boolean_shells(a, b, operation, options)` computes the union,
intersection or difference of two closed shells made of arbitrary admitted
trimmed NURBS faces. The caller supplies no seed, cut, correspondence or
classification. Operands are not modified, and results are valid operands.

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
undo, redo and stale refusal. `NativeSolid::face_source` names the original
face under every output face.

Two supporting changes: knot-cell screening now also separates along surface
normals, and `trim::Refinement` lets a shell coordinate exact edge halving.

## Evidence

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

All 800 random cases were accepted, with no wrong result. The committed gate
runs 48 and 16 of them; set `WX_RANDOM_CASES=600` for the full run.

**Independent kernel.** `tools/occt_general_shell_boolean_reference.py` rebuilds
the same operand surfaces and outlines in OCCT 7.8.1.1 and runs its own
Boolean. All 30 operations match: largest gaps 1.0e-8 mm3 in volume, 5.2e-8 mm2
in area, 1.0e-8 mm in centroid. [Report](evidence/general-shell-boolean-occt-v1.json).
This is not a timing comparison, a WX-K100 score, or a Parasolid comparison.

**Refused by type**, never guessed: shared or partly shared faces, shared edge
or corner, identical bodies, flush overlap, edges meeting edges, a tool grazing
a wall from inside or outside, and an inside-out operand.

Native time on the evidence machine was 70 to 335 ms per operation. It is
unoptimized and single threaded.

## Limits

- Coplanar, tangent, overlapping and edge-to-edge contacts are refused. Common
  modelling steps such as flush faces therefore still need J04.
- Coverage is a bounded search with stated resolution (`COVER_DEPTH`), not a
  completeness theorem. Volume error estimates are observed, not intervals.
- Operands must be embedded. Orientation is checked; self-intersection is not.
- Cut edges are certified cubic UV curves within 1e-7 mm by default, not exact
  algebraic curves. Edges are sewn within 1e-6 mm.
- At most 256 arcs per face, 256 faces per shell, and 16 holes per face, from
  the existing native limits.
- No blends, healing, STEP export of results, or app integration here.
