# Native split-part Boolean reconstruction stage

The existing exact surface intersection and trim producers retain original
native supports and paired parameter correspondences. This increment adds a
reusable third-stage reconstruction boundary in `brep_boolean`, rather
than another special solid or hole operation. Its first actual proof producer
is an exact ordered curved graph-lens profile. This is **not** a general
surface-intersection-to-Boolean pipeline or arbitrary curved-body
classifier.

## Lower-level contract

- A `NativeBooleanSplitPart` supplies an original operand/source-face
  identity, actual original-support `FreeTrimRegion`, outward source
  orientation and explicit stable `NativeSewArc` edge/vertex IDs.
- `ClassifiedNativeBooleanParts` is an opaque, immutable validated result,
  not a public bag of trust-only membership flags. A proof producer is
  responsible for independently proven source coverage, original boundary
  and cut lineage, and whole-part membership against the other operand.
  The first producer, `classify_ordered_graph_lens_parts`, verifies all of
  these for its bounded profile. Neither a mesh, a face centroid nor an
  arbitrary nearest-point query constitutes membership evidence.
- `reconstruct_native_boolean_shell` applies a generic regularized
  selection truth table to the classified parts:

| Operation | A inside other | A outside other | B inside other | B outside other |
|---|---|---|---|---|
| Union | discard | retain original sense | discard | retain original sense |
| Intersection | retain original sense | discard | retain original sense | discard |
| A−B | discard | retain original sense | retain reversed sense | discard |

Whole-face coincident/unresolved classification refuses rather than guessing
ownership; empty or non-single-manifold selections are not relabeled solids.
The output retains each actual original source support, exact UV trim, stable
part ID, output face source and per-edge source/cut correspondence. Native
opposite oriented paired edge validation and vertex-link/manifold checks
are mandatory. The lower-level result is an abstract native sewn shell,
**not** a general embedding or volume certificate.

## Actual certified curved graph-lens producer and adapter

`make_ordered_graph_lens_parts(a,b,[u_divs,v_divs])` constructs exact dyadic
rectangular UV subdivisions on the original full NURBS supports (no refit
or replacement). Grid dimensions are powers of two no larger than eight
in each axis. The external-input entry point accepts already supplied
rectangular split regions, provided they pass the same proof:

1. Verify unchanged original full source surface and exact native linear
   UV rings. Every source face must be completely covered by its parts;
   the resulting positive coordinate cells must be covered exactly once.
   This is a coordinate partition proof, not a surface sample test.
2. Verify exact original line-pcurve native parameter subintervals and
   retained original corner identities. Adjacent part-edge uses must
   either reference the same original edge ID on that operand or carry
   opposite exact UV intervals on the same original source cut. Re-sew
   both **entire split original operands** independently, preserving
   their genus and Euler characteristic. No proximity weld or accidental
   aliasing of unrelated original edges.
3. Verify same-degree constant-weight native Bezier height supports with
   the same normalized projected control coordinates, exact shared
   original perimeter and strict Bernstein coefficient order against the
   opposing lower/upper fields. Reject mixed sign/unproved and coincident
   support classification. The exact shared lower-dimensional curved
   perimeter is explicit topology, not coincident-face ownership.
4. Select parts through the reusable truth table and sew the actual
   subdivided native body. A separate established full-graph Boolean
   certificate independently proves the expected original lower/upper
   source ownership, orientation and exact positive volume interval.
   Complete verified selected-source coverage plus actual shell sewing
   proves equivalence of the reconstructed multi-face boundary to that
   certified original geometry. Only the graph-specific
   `EmbeddedReconstructedGraphBoolean` exposes the enclosure certificate
   and positive volume; the generic reconstructed shell does not.

The actual noncylindrical curved fixture has four distinct original
bicubic native graph supports, curved world perimeter, different
original native parameter domains, and strictly overlapping heights.
It supplies 2×2 and 4×2 actual original UV subdivisions and exercises
union, intersection and difference, including reversal of the selected B
source for the difference.

## Verification

```sh
cargo +1.101.0 test --test native_boolean_reconstruction -- --nocapture
```

Tests independently recover original source ownership, parameter lineage,
native source support/corner and paired world-lift evaluations, orientable
closed Euler/genus and analytic/reference exact volume intervals. Missing
or overlapping source coverage, changed source/orientation, broken
lineage, loosened tolerance, coincident/mixed-sign supports, incompatible
projection/perimeter, and empty or multi-component reconstruction refuse.

## Remaining general pipeline

The current proof producer deliberately admits only full-rectangle,
constant-weight native graph surfaces with exact shared perimeter and
strict whole-support height order. It does not trace general transverse
intersections, solve disjoint or nested multicomponent outputs, accept
arbitrary nonrectangular/holed source partitions, resolve coincident faces,
or infer membership of freeform curved shells.

Future producers can pass exact verified general SSI-to-trim correspondence
(source IDs, native UV intervals, cutter lineage and paired edge mapping)
to the reconstruction contract after implementing a complete source-region
cover proof and certified whole-part inside/outside classification. They
must make explicit all intersection-edge/vertex ownership and ambiguity
handling; every generic sewn result still needs independent embedding
and volume certification. Existing native graph, trim, Boolean and
sewing criteria remain unchanged; no production pins are changed.
