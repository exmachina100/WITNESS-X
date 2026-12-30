# J04 — exact oblique convex polygon partial-cap Boolean

C38 advances the explicit regularized solid Boolean beyond the earlier
rectangular crossing-cap profile. It admits coordinate-planar original
caps with simple strictly convex **oblique straight-line** polygons
(3–12 sides), including rectangle/polygon and polygon/polygon contact.
The actual side supports may be curved. The earlier full, contained and
crossed rectangular paths are tried first. Strict transverse
`shell_boolean::boolean_shells` remains unchanged.

## Certified partition

- Admit exact coordinate-affine original cap charts with unit-weight
  bilinear support/corner identity, as in C36/C37. Every original planar
  chart endpoint, UV vertex and original side cap world endpoint used
  by this lane must be on the bounded binary lattice (at most 20
  fractional bits, absolute extent <=2^24). **No input is rounded** to
  this lattice. Reduced checked i128 rational arithmetic maps original
  native chart coordinates to world plane coordinates; overflow and
  nonadmitted input are refused rather than approximated.
- Preserve the previous positive-weight original supporting-face
  halfspace and exact zero-domain-row proof; require opposing outward
  cap orientation and a single strict convex outer ring. Exact signed
  determinant tests, not fuzzy geometric classification, determine
  halfspaces and intersections.
- Sequentially split each certified convex ring against the other
  ring's directed boundary lines. Retain the exterior piece at each
  split and carry its interior to the next line. Intersection nodes
  are checked rational line intersections, including **non-dyadic**
  fractions. Exact signed area checks prove each remainder partition
  plus its overlap covers the original polygon; both operand overlap
  areas must agree exactly and be positive. Zero-area contact does not
  become a fabricated volume union.
- Canonical rational world-coordinate node identity unifies all
  collinear subdivisions on exterior and internal trim edges, avoiding
  T junctions. Only after topology classification, transform the exact
  rational points back to each original native UV chart; preserve any
  exact domain endpoints. Distinct tiny/unrepresentable segments and
  unsupported arithmetic refuse; no topology snapping.
- Split each adjoining **original side pcurve** using its exact rational
  edge fractions. A degree-one free native boundary axis, two equal
  boundary weights and exact matching original world endpoints certify
  the affine trace of each original side cap edge. Every other original
  side curve, surface pole, weight and knot survives verbatim. The
  original planar cap remainders become exact trims of their
  corresponding original support; their computational partition seams
  are retained. Output face lineage points to the original operands.
- Use native ring-aware sewing with unchanged manifold/incidence,
  vertex-link and whole paired edge-lift checks; verify positive
  source volume and output conservation. All operands immutable.
  Embeddedness remains the original caller precondition.

## Acceptance fixtures

Baseline C37 positive oblique diamond failed at runtime, returning
typed Unresolved contact under pinned Rust 1.101.0. New fixtures:
an oblique diamond crossing the plate perimeter and a genuinely
curved quadratic-sheared triangular prism, both operand orders.
The triangle overlap contains exact rational non-dyadic intersections
at (4,11/6), (13/5,3) and (13/7,3). The actual-output reference example
requires these lifted native vertices. Analytical mass targets are
computed independently via explicit clipped-corner subtraction and
polygon side arc-length integrals. New and prior native tests check
source support/trim identities, actual side pcurve splitting, sewn
Euler/genus, immutable input, whole lift, unsupported original
lattice input, edge-only/corner contact, disjoint fallback, and old
strict API refusal. The independent OCCT comparison reconstructs both
original NURBS supports and trims and invokes Fuse, without reading
native output geometry.

Limits: no general concave polygon crossing, curved rational crossing
curves, arbitrary tilted or nonplanar interface, independently
nonaffine side cap traces, unrestricted arithmetic or general
commercial parity. Earlier bounded circular contained contact remains.
No new modeler dependencies, tolerance or benchmark criteria changes.

## Verified local evidence

Pinned Rust 1.101.0 **11/11** focused and retained native tests passed:
3 new polygon tests and all 8 C37/C36/C35 contact tests. Strict
targeted test/example Clippy (-D warnings), rustfmt and diff checks
passed. Native diamond closed 17F/38E/23V, V28.000000000000046 mm³,
A63.627416997969576 mm²; native quadratic-sheared triangle closed
14F/30E/18V, V25.000000000000036 mm³, A62.89911438427883 mm².
Both orders Euler 2, genus zero, independent analytic mass within
1e-8 in their units, max whole paired edge lift 2.339675398e-10 mm.
Actual lifted non-dyadic intersection nodes checked to <1e-10 mm,
all original side-support lineage and immutable snapshots verified.
Nonadmitted exact input lattice and point-only contact remained
strict refusals; disjoint result two separate shells.

Independent actual OCCT 7.8.1.1 Fuse of the reconstructed original
NURBS operands **4/4 matched** valid single solid (both cases and
orders), max volume gap 4.263256415e-14 mm³, max area gap
1.847411113e-13 mm², max centroid gap 1.369900047e-15 mm. Actual
native source geometry/results and independent measured report:

- [native original operands and polygon result evidence](evidence/j04-polygon-shell-contact-native-v1.json)
- [independent OCCT report](evidence/j04-polygon-shell-contact-occt-v1.json)

Reproduce:

```sh
cargo +1.101.0 run --example wx_polygon_shell_contacts > polygon-cases.json
python tools/occt_polygon_shell_contacts.py polygon-cases.json polygon-report.json
```

The pre-existing independent general-shell Boolean workflow adds
this distinct operator example and report after its previous general,
contained and crossed rectangular contact evidence. Original
workloads, match tolerances and artifact path are retained. Exact
source CI remains required before integrating this candidate.
