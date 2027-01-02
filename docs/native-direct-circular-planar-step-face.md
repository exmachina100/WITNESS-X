# Native opt-in rectangular planar STEP face with direct circular hole

Read-only `StepFile::direct_circular_planar_face` admits exactly one
straight chart-axis-aligned rectangular outer boundary and one direct
CIRCLE hole (one same-vertex full turn or two complementary original
circular edges). The existing polygon `advanced_face`, strict planar
face/shell, rational face, explicit pcurve, external analytic solid and
editable shell profiles remain unchanged. No arbitrary circular face,
solid import, pcurve reconstruction or SSI claim.

Both original `FACE_BOUND` and explicit outer marker are accepted only
when one structurally proved rectangle contains the circle. Duplicate
bounds, edges, vertices, contradictory outer marker, extra/missing
bound, unsupported wrapped geometry, or source orientation contradiction
refuse. Apply the original oriented edge flags and FACE_BOUND sense to
material traversal. Canonical UV region uses original plane support
chart +orientation; reverse both traversals when ADVANCED_FACE same_sense
is false, preserve outward normal and explicitly record source material
face direction separately from directed region-span interval. The
original circle hole must wind oppositely to the validated rectangle.

The affine support is a unit-weight bilinear rectangle on the original
native millimetre U/V chart. Admission requires an exact signed-axis
permutation frame, exact original source endpoint bit identity, exact
circle/plane coplanarity, and exact TwoSum subtraction and inverse lift
at every stored direct line and rational conic control. Therefore the
positive-weight rational curve's whole control lift agrees algebraically
with the stored original 3D rational curve, not just a point sample;
no endpoint welding or coordinate refit. Native quadratic circle spans
are split at their exact stored knot intervals; each arc retains source
bound, oriented edge, original edge ID, face direction and directed
native rational span (not equal-angle analytic fraction). Positive weights
and original control bits remain unchanged. Existing direct-circle
outward stored locus proof <=1e-8 mm and its numerical conditioning
policy retained; conservative conditioning applies to complete rectangle
and its chart. Strict outward circle/rectangle clearance beyond the
unchanged endpoint gate and the original `FreeTrimRegion` complete
validation, arc cap and exact cyclic identity all remain mandatory.
Analytic source face area is rectangle minus πr², not a polygon estimate.

Actual independently generated public STEP block fixture (51×43×13,
radius7 bore centered at 23,19) already checked in by the direct-circle
lane. Actual face 88 (normal +Z) bound89/107, actual face156 (normal −Z)
both source FACE_BOUND senses false and original face sense false;
canonical UV arc order restored while material traversal directions
remain recorded. Each cap maps four straight and four positive quadratic
arcs to original source edge IDs, including both semicircle sources.
Independent OCCT 7.8.1.1 actual original STEP readback verifies both
cap areas 2039.0619599741003 mm² matching analytic2039.0619599741,
normal signs, 200 independent face membership comparisons, 16 actual
native arc records, eight exact line and eight Fraction whole circular
span proofs, max exact radial bound2.51214793389404e-15 mm. Additional
single full turn and exact axis-exchanged chart positives; duplicate,
wrong orientation/outer marker, off-plane/non-axis source, mismatched
vertex, tangent/crossing circle even with valid original loop, wrapped
SURFACE_CURVE refusal. Original polygon reader still refuses actual caps.
No private inputs, dependencies, tolerances, caps or benchmark changes.

Test-only red on exact b613 source `a1ecaed` (E0599 missing opt-in API).
Focused final three new tests and 116 retained source tests green;
independent original OCCT and exact Fraction evidence above, strict
release lint/format passed. Full local and source CI remain mandatory
before integration. Public fixture and oracle only; no score claim.
