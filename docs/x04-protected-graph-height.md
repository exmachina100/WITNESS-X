# X0.4 protected native curved-body surface design edit

`edit_graph_lens_height(&EmbeddedGraphLens, GraphLensHeightEdit)` moves
one original interior control pole in mm along the certified graph's
world height axis. The native face ID and UV control row/column select
the pole; the displacement is signed, finite and bounded to 1000 mm.
No in-plane displacement, change of degree, knot, weight, native trim
or topology is made.

With the source's constant weights and single polynomial Bezier cell,
the edited basis function vanishes with its first k derivatives at the
four boundaries when the first and last k+1 rows/columns are locked.
We explicitly admit order k = 0, 1 or 2 only; no feasible pole on a
degree <=6 support remains when all four boundaries are locked through
order 3. Insufficient locks/invalid pole/order fail closed. This proves
preservation of existing native boundary jets through order k, **not**
that the original neighboring faces were already G1/G2. The other
original face, all shared edge/vertex IDs, orientation, exact original
UV pcurves, and separable world projection are preserved. Rebuild the
edited native region, re-sew the actual two faces with the requested
existing tolerance, rerun the independent embedded positive-volume
proof. A crossing, inverted enclosure or lost face identity is refused.
No sample-only safety check, geometric snapping or tolerance relaxation.

## Revision-safe document edit

`GraphLensDocument::preview_height(GraphLensDocumentHeightEdit)`
takes a live revision-scoped face reference and the native edit. The
reference and edit face must agree; protected bodies refuse. Candidate
and report are immutable. Stable body/face IDs are retained because this
operation cannot change topology. Existing Boolean creation provenance
is historical, not a guarantee of unchanged face geometry; latest
height-edit report records the base revision/face and actual edit.
`commit_height` replays the exact native edit and compares complete
candidate/report before applying the same atomic snapshot/undo/redo
path as Boolean commits. The identifier allocator is unchanged, stale
and foreign proposals fail, and zero actual displacement is a no-op
that preserves revision/history/redo. Unrelated bodies share unchanged
immutable geometry. Prior history and protected-object semantics remain
intact.

## SOLID-EDIT001

40 distinct certified graph lenses, degrees 2–6, mixed locked orders
through two, six projection permutations, reversing signs and original
unequal native parameter domains. Each moves an actual selected upper
or lower interior control height, checks exactly unchanged locked
boundary jets at 36 stations on the edited face, verifies independent
linear-projection analytic volume delta, unchanged other region and
trim/identity, immutable preview, atomic commit, undo/redo, then exports
and reimports the **edited** body. Both faces' native UV points are
evaluated at 49 positions per face. Additional tests for locked rows,
crossing, G3, invalid delta, foreign and stale proposals, tampered
candidate/report, mismatched face, protected body and overflow; edit
of a Boolean output retains historical provenance and stable IDs.

Optional independent OCCT reference run (not a kernel runtime
dependency):

```sh
cargo run --release --example wx_k100_graph_lens_height -- --emit /tmp/wx-height-edit
python3 tools/occt_graph_lens_reference.py /tmp/wx-height-edit --height-edit
```

No arbitrary solid topology change, generalized rational NURBS, coupled
surface seam solver, arbitrary G3, full industrial external certification
or production Witness 3DX adapter claim.

## Actual local independent reference result

SOLID-EDIT-OCCT001: OCP 7.8.1.1 read all 40 edited-body STEP files; all
40 closed and BRepCheck_Analyzer valid with exact topology
(1 solid/1 shell/2 faces/4 edges/4 vertices). 3,920 original UV stations
on one-to-one matched external faces: max surface gap
9.566618574882216e-15 mm. All adaptive analytic external volumes inside
the native certified intervals; zero maximum interval exceedance. Native
checks found zero changed boundary jet components at 1,440 stations,
maximum analytic volume delta discrepancy 4.218847493576e-15 mm³,
and zero native STEP sample gap. [Per-file local evidence](evidence/solid-edit-occt001.json).
This is isolated synthetic cross-kernel verification, not a hosted CI
external test or competitive score.
