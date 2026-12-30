# J04 — native true-mm axis section retry

Exact C41 ef0901ab5e8e54c81e68a10bbc7f88c7667526f4.
The app's 0475ce3 KERNEL-REQUIREMENTS.md reports raw default Boolean
refusals for its box (450,180,140), radius36 cylinder from
(90,50,10) along −Y for 50, and box (1000,600,400), radius120
cylinder from (500,300,100) along Z for 900; the tenth-size axial
case also had an arrangement refusal. We reconstructed its actual
orthogonal face sequence, rational RING control net, 1.25r affine
cap and .5+.4 UV ring, not proxy meshes or scaled operands.

The raw C41 baseline reproduces both size refusals, Unresolved
face pairs [3,1] and [6,1], coverage depth40. These are perpendicular
sections of original rational extrusion surfaces, where the relative
trace/coverage approach cannot explain the whole quarter curve.
The original conventional homogeneous pullback can also refuse even
a constructed analytic segment: whole bound 1.002903737e-7 mm at
1e-7 mm target, despite independent sampled discrepancy 1.705303e-13
mm. Its conservative absolute-coordinate and elevated-degree guard,
not a demonstrated millimetre-sized geometric error, is the blocker.

## Structural native retry

The existing public boolean_shells_flush signature and successful
original path are unchanged. Only an original Unresolved or Arrangement
refusal triggers a separate native contact arrangement retry. A retry
must actually use an admitted nonempty analytic section. Unsupported
or failed retry retains the original refusal; no change to thresholds,
source supports, classification, arrangement, manifold sewing, volume
sanity or Boolean document transactions.

Axis-aligned original degree-(1,1) affine rectangles are recognized
by exact pole coordinate equalities and unit weights. Original
degree-(2,1) axial extrusion needs a single quadratic U cell,
single linear V cell, equal weights over the axial rows, equal
transverse coordinates, exact row-constant axial coordinate, and
regular monotone interior profile with nondegenerate endpoint
tangents. A perpendicular plane selects a constant original native
V point; its actual rational profile lifts to the matching original
affine plane pcurve. Partial rectangular cuts use only monotone
rational coordinates with unique boundary roots, bisection on actual
native support, and exact rational Bézier restriction of the plane
pcurve. An axis-parallel plane selects a unique monotone native U
root and an affine axial interval. A genuinely transverse pair of
axis planes has one straight line clipped by their original rectangle
domains. Coplanar, tangent, nonmonotone, unsupported or ambiguous
cases continue through the original discovery. Explicit separated
pairs require the original sewing tolerance clearance.

No geometric source snapping or normalization: only roundoff-sized
new pcurve boundary adjustments (bounded by 1% of the unchanged
curve tolerance) are admitted, and the actual final original-source
lift must prove the original curve tolerance. The ordinary paired
validator remains preferred. For this restricted structural class
an additional rigorous outward interval fallback evaluates the
actual affine plane pcurve homogeneous controls, or the original
extrusion profile restricted by interval de Casteljau and the
axis-affine coordinate. The Bernstein product cross-numerator
and positive denominator lower bound enclose the whole paired
curve; interval arithmetic rounds outward at every operation.
L1 bounds the physical Euclidean residual and independent native
evaluation at 17 stations remains included. No reduction of the
original generic guard or threshold and no scaled mm. Complete
structural branch enumeration can then replace sampled unexplained
box coverage for those original sections; existing trim crossings,
classification, paired spans and final physical sewing still apply.

This is a bounded analytic fallback for original axis-aligned planar
rectangles and native rational quadratic axial extrusion supports,
not arbitrary skew cylinder/cone intersection, all-branch proof
for general freeform pairs, or a new enclosure certification.

## Native acceptance

Exact app construction, actual pinned C41 red first, final both
regression targets green: 12 raw calls, all Union, Difference,
Intersection at true size and one tenth. Independent circle-segment
overlap for the edge-crossing cylinder and exact circle-area times
height overlap for the axial cylinder. Every output kept its original
surface support identity via face_source, one connected genus-zero
shell, immutable input snapshots and every actual paired whole edge
<=1e-6 mm. No app-side normalization.

| Actual model | Union abs error mm³ | Difference | Intersection |
|---|---:|---:|---:|
| Edge crossing true size | 4.210e-7 | 4.712e-7 | 4.789e-7 |
| Axial boss true size | 7.212e-6 | 2.801e-6 | 3.336e-6 |
| Edge crossing 1/10 | 4.202e-10 | 4.711e-10 | 4.785e-10 |
| Axial boss 1/10 | 7.160e-9 | 2.794e-9 | 3.351e-9 |

Pinned Rust1.101 all-target Clippy -D warnings and fmt green.
