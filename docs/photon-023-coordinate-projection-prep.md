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

## Actual exact implementation and observed evidence

- Historical test-only `a967d27bde8c6b4636fc3ccc556b2522ce8436a4` failed
  with E0432 (missing opt-in public API) in a fresh checked-release Rust1.101
  cache. A separate test probe linked against that exact untouched original
  library executed the same mixed rotated screen and produced
  `Err(UnsupportedSupport { source_id: "screen" })`, rather than the
  requested material blocker, exit101. The new native test also retains the
  actual historical API's typed refusal and the old unsupported primary
  camera result.
- Exact native successor `0e9f31c9ceb99212406edf310d0143f811c2bc71`:
  focused 8/8 (all original three and five additional tests). The original
  single-occluder tracing proof is factored unchanged and reused by both
  entries. Private coordinate views are exact index permutations of the
  stored original controls; inverse support bits and original trim storage
  are checked. One world interval source/emitter segment supplies every
  ordered chart. All panel IDs are validated, all charts admitted before
  a blocker is returned, no unsupported geometry skipped.
- Actual test records: 24 original globally permuted screen cases, two
  genuinely mixed XY/ZY cases, six original rational selected-source cases,
  18 exact/signed aperture boundary cases, six true grazing refusals,
  coincident source paths, wrong/duplicate/missing/foreign mapping and
  correctly mapped non-affine third support refused before an earlier
  possible blocker. The ordinary XY opt-in case returns the exact old
  result. Old primary and G2/G3 APIs and scope retained.
- Independent actual binary64/Fraction verifier
  `tools/photon_coordinate_projection_reference.py`: exact source chart
  cell polynomial identities by tensor unisolvence, exact original
  positive-weight circle conic polynomial and quadrant coverage, actual
  selected native source and physical root, native/world directed boxes,
  aperture-edge signs and tangential zero without crossing. 32 actual
  positive records, 18 actual edge and six actual grazing records passed.
  Maximum directed physical bracket 5.9604644331301415e-8 mm at unchanged
  1e-7 mm threshold. The evidence-reader's original label-only assertion
  failed for the additional rational selected-source fixture; classification
  now uses actual stored source knots, keeping all numerical and geometry
  checks unchanged. No general affine-matrix projection, arbitrary rotated
  primary scene, protected G3 scene admission, radiance or score claim.
- Full exact native, locked adapter, WASM, frozen and remote isolated CI
  remain mandatory before promotion.
