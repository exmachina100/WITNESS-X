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

## Measured actual curved reconstruction (Rust 1.101.0, Linux)

The focused native tests exercised six actual positive-volume curved
multi-face Boolean bodies. For each exact source-cover grid the generic
selection output shell and independently volume-certified adapter shell
are identical native geometry and topology.

| Source grid | Actual selected F/E/V | Union / Intersection / A−B volume (mm³) | Euler |
|---|---:|---:|---:|
| 2×2 | 8/16/10 | 11.25 / 2.25 / 4.5 | 2 |
| 4×2 | 16/32/18 | 29.53125 / 5.90625 / 11.8125 | 2 |

The actual original native supports retain all source control nets,
different original native domains and curved world boundaries. The
independent volume intervals agree with the established exact full
graph certificate and separately computed analytic volumes (interval
width below 1e-10 mm³ for these bounded fixtures). Across all six
operations: 648 original source surface/first-jet checks and 1008 paired
native edge lift stations. Independent original pcurve parameter lineage
checks: 160 stations for 2×2 and 240 for 4×2. Maximum original source
UV interval error 1.7763568394002505e-15 native units. Maximum paired world
sample gap 3.7155169009665e-15 mm; maximum whole-span paired lift bound
9.79866909833761e-10 mm under the unchanged 0.001 mm tolerance.
The actual abstract native shells are closed, orientable and genus zero.
These are native geometry/provenance checks, not proxy mesh metrics.

Focused invalid inputs also refuse missing/overlapping source cover,
altered source/orientation, broken explicit lineage, looser reconstruction
tolerance, whole-face coincidence, unresolved mixed-sign support order,
different projection/perimeter, empty intersection and multi-component
union/difference.

### Local verification gates

Exact final focused reconstruction tests passed **3/3**, covering the six
actual curved Boolean outputs and refusal suites above. Existing embedded
graph lens, graph ellipse slab Boolean, graph-lens ownership/regularization,
STEP invalid-input and direct native sewing tests passed **13 observed
regressions**. The separate unchanged forty-pair full STEP export/reimport
stress test was still running at publication and is not counted as a
verified local pass. Strict pinned `cargo +1.101.0 fmt --check` and
`cargo +1.101.0 clippy --all-targets -- -D warnings` passed on the exact
final source (all-target lint completed in 1m28s). Full consolidated exact
CI remains mandatory.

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
and volume certification. The separate general trim development's
`FreeTrimPartition` child regions and `TrimPartitionArcUse` records
(original `TrimSegment` or cutter origin, original source span,
target ring/arc and reversal) are a concrete future producer boundary:
replay/verify them, prove complete coverage of the source trim including
hole ownership, classify the whole actual part by a certified native
inside/outside argument, then map proven paired cutter correspondences
to shared output edge and vertex IDs. This rectangular proof implementation
does not yet consume that broader trim producer.
Existing native graph, trim, Boolean and sewing criteria remain unchanged;
no production pins are changed.
