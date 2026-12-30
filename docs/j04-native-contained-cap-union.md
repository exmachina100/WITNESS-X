# J04 — contained partial shared planar cap union

C35 supports fully matching shared cap charts. This C36 extension admits
strictly contained unequal coplanar cap trims on original native solid
shells. It is exposed through the existing explicit
`shell_boolean::boolean_shells_regularized` API; the strict transverse
`boolean_shells` implementation and its prior refusal tests are unchanged.

This is an actual solid-contact operation:

1. Recognize affine, regularly parameterized coordinate-plane cap supports
   by exact bilinear pole identities and unit weights, rather than fitting
   sampled geometry. Admit unequal native intervals and physical extents,
   with coordinate axis permutations and directions.
2. Certify opposing halfspaces using the unchanged positive-weight control
   hull / unique zero boundary row or column proof. All noncap support
   poles are strictly one side, except the original full domain edge
   paired to a cap arc. Verify opposite outward orientation.
3. Require the larger cap to be an entire rectangular native domain
   (four distinct complete straight boundary sides). The smaller cap
   may have a single arbitrary admitted simple rational trim loop. Map
   its original pcurve control points into the larger native UV chart
   by the affine coordinate transform, preserving curve basis/weights.
   Require every world control point to be strictly interior with a
   model-space seam-budget and scale-aware roundoff guard. The
   positive-weight convex hull makes this a whole-boundary containment
   certificate. Independently validate the new native trim ring nesting
   and orientation using the existing FreeTrimRegion constructor.
4. Remove the smaller contact face and insert its mapped loop as an
   oriented **hole in the larger original support**. Preserve every other
   original support, trim loop and face orientation. Assign new topology
   IDs using the smaller original ring's actual edge/vertex lineage,
   not nearest-point or sampled correspondence. Existing ring-aware
   native sewing checks incidence, vertex links and whole parametric
   paired lift in world space before constructing the closed solid.
   Check positive input volumes and output volume conservation. Output
   face provenance remains mapped to the original operands, including
   the re-trimmed larger cap. No input mutation or mesh replacement.

The original C35 native rectangular boss union failed at runtime on
`Unresolved` face contact (baseline red, Rust 1.101.0). New positive
regressions use genuinely curved rational cylinder bosses with offset
centres and rotated seams, unequal rectangular caps, operand-order
reversal and coordinate-plane permutation. Expected analytic volume
and exterior area are evaluated separately from the native shell.
Required errors <=1e-8 mm³ and mm². New shell incidence expected
11F/24E/16V, Euler 2 and genus 0, including one actual holed cap,
and every paired lift <= existing default sewing budget 1e-6 mm.
Original strict transverse rejection, cross-perimeter noncontained
partial union refusal and previous contact capability tests are retained.

Limits: no intersecting-perimeter coplanar trim arrangement, arbitrary
nonrectangular containing cap, tilted coordinate-plane charts, general
curved shared interfaces or general tangency proof. Input embeddedness
is the existing caller precondition. No tolerance/benchmark score,
dependencies or production application changes.

## Verified local native and independent operator results

Pinned Rust 1.101.0 native focused tests: **5/5** (two new, three retained
C35 contact tests). Strict focused Clippy and rustfmt passed, including
the actual-output reference example. All four round-boss variants
(XY/YZ planes and both operand orders) and the rectangular positive
matched analytic volume/area; the old typed contact refusal and unsupported
cross-perimeter contact remained refused. Maximum whole matched lift
4.011614639e-10 mm; genuine 11F/24E/16V, Euler 2, genus zero.

Separate actual-output native runtime and independently constructed
OCCT 7.8.1.1 primitive input Fuse operators (both orders for circle and
rectangle) matched **4/4** valid single solids: maximum volume gap
5.666578318e-13 mm³, area gap 2.820854661e-12 mm², centroid gap
4.809998812e-14 mm. This is an actual operator comparison, not STEP
readback or a comparison to hardcoded expected output.

Reproduce:

```sh
cargo +1.101.0 run --example wx_contained_shell_contacts > contained-cases.json
python tools/occt_contained_shell_contacts.py contained-cases.json contained-report.json
```

The two local JSON evidence files
[j04-contained-shell-contact-native-v1.json](evidence/j04-contained-shell-contact-native-v1.json)
and [j04-contained-shell-contact-occt-v1.json](evidence/j04-contained-shell-contact-occt-v1.json)
record measured native and independent outputs. The pre-existing independent
general-shell Boolean workflow runs and uploads this separate case/report
alongside all prior evidence, without changing its original workload or
acceptance thresholds. Exact successor source CI remains required.
