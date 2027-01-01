# PHOTON-023 — independent per-support ordered coordinate projections (test-first proposal)

Actual verified Photon022 source `518ad573ec25d9712089c41af4a6b8dc076d03e0`,
tree `22a61638cd435e84fe86465e56d4609f664d6b14`. This proposal is source-only:
no implementation, build, publication or score claim yet.

## Distinct gap

The existing secondary `Chart` and both polynomial/multispan exact affine chart
admission paths are fixed to world X/Y for native U/V, world Z for height.
A valid original graph facing another coordinate plane therefore returns
`UnsupportedSupport`. The earlier `ExactOpticalChartFrame` concerns a
single common signed-permutation frame in the separate protected oriented
three-panel G2 preview. It does not admit mixed per-panel projections for
finite secondary light segments.

Important scope: the existing primary `camera_support_hits` admits every
panel into canonical XY affine or monotone rational graph before testing any
ray. It does not currently support independently oriented primary panels.
Therefore this new API is **secondary visibility only**, deliberately separate
from `audit_light_paths` and original G2/G3 shadow-safe transactions. Never
skip a primary occluder or infer a supported full-scene transaction from a
secondary proof. The old primary and protected APIs remain unchanged and
must continue to refuse unsupported scene geometry.

## Proposed explicit interface

`SecondaryCoordinateProjection::{Xy,Xz,Yx,Yz,Zx,Zy}`: ordered world axis
for native U and V, remaining axis is the scalar height. Both orientation
orders are allowed because native parameter directions differ; the sign of
each admitted affine extent remains part of the existing chart certificate.
No arbitrary affine transform, translation, rotation matrix, guessed chart,
new trim profile or weighting family.

`certify_light_segment_with_coordinate_projections(panels, projections:
&[(&str, SecondaryCoordinateProjection)], source_id, native_uv, light_mm)`
requires an explicit mapping for each unique exact source ID, without extra,
missing or duplicate entries. Existing <=8 panels, original UV/admission,
trim, degree, weight, coordinate and subdivision bounds apply.

## Bounded proof strategy

1. Reindex the original stored support coordinate bits exactly into the local
   `(U-projection,V-projection,height)` coordinate order. Same native knots,
   weights, pole indexing, original trim maps and source ID. This is only
   a coordinate permutation, never resampling or geometric fitting. If
   materializing a private chart view, require exact bitwise inverse identity;
   keep actual native source immutable.
2. Reuse existing exact polynomial/multispan homogeneous affine projection
   proof and original cell extraction for that ordered view. Require the
   same rectangular outer / one exact bounded circular aperture admission.
   Every source must be admitted before considering visibility; wrong or
   non-affine projection refuses, not skipped.
3. Compute the actual selected native material point as an outward interval
   in its chart and inverse-permute to one true world origin. Construct one
   finite world segment enclosure. For each independently admitted chart,
   reorder segment `p,d` interval components exactly; reuse unchanged physical
   segment-length upper bound. Existing monotonicity, `clip`, both-child field
   exclusion, strict sign bracket, endpoint/grazing/trim refusal and
   subdivision remain the same. Reuse/retain legacy algorithm, not duplicate
   a ray solver. Source self-contact is excluded with its existing strict
   monotonicity requirement; do not broaden the G3-specific fallback.
4. Native UV, finite segment fraction and actual source ID remain unchanged.
   Inverse-permute every returned world interval box exactly to original
   world axis order. Physical bracket retains unchanged 1e-7 mm limit and
   actual original root proof. No arbitrary epsilon, missed endpoint or
   unresolved chart treated clear.

## Test-first targets

Retain all original Photon020–022 tests and proofs. The new test-only
candidate calls the proposed API (not yet implemented), uses the actual
existing rational and polynomial four-cell screen and original aperture
fixture, all six ordered planes (24 actual source cases), and the genuinely
mixed canonical XY source / ZY-projected screen (two actual cases). The latter
axis swap preserves physical root (1,0,1) and emitter (2,0,2), but the old
secondary and primary source profiles refuse that screen. It is not one
common global frame. The new route must produce the original opaque or
one-aperture result, exact native knot-root inclusion and inverse-mapped
world root box. Reuse original boundary and signed +/-2e-10 direction
perturbations, grazing and coincident self-ray adverse cases under each
permutation, wrong/missing/duplicate/foreign projection refusal and retained
primary typed refusal. Add a rotated existing non-affine rational adversary
as implementation evidence. Independently replay actual emitted binary64
native controls/weights/knots and world root/UV boxes with Fraction; exact
permutation insensitivity, physical bracket and original aperture conic
classification are the proof. No general surface/ray/radiance or G3
scene support claim.
