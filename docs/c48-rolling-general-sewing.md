# Request 18 — bounded direct native rolling boundary re-sewing

Base: actual isolated C48 `ee6d6014a05032f5a83701cf3090c9b90237113c`, whose first parent is actual C47. This is a distinct seam proof and exact STEP edge route. It does not modify the existing nonlinear rolling law, construction limit, source-law guard, public tolerance values, frozen workload, or the Boolean retry optimization.

## Red

Pinned Rust 1.101 release on the actual same C47 rolling source: two tests failed at native edge 100101 with `PcurveError::UnsupportedDegree`; a perturbed-boundary test retained refusal. The standard C47 `verify_sewing` diagnostic continues to exercise the historical low-degree-only profile. The private source-law path continues to validate the original unmodified snapshot and its four original contacts before a closed rolling solid can be constructed. Its old tests and numerical expectations are preserved.

## Proof admission

The regular region shell sewer expands only a degree-refused original seam where exactly one incident source is a complete single-clamped degree-(9,2) native tensor support boundary with unit-linear original pcurve. Its actual corresponding original control points and positive weights are selected directly, in native pcurve direction; there is no Bezier extraction, sampling reconstruction or fitted edge.

The other source is a single-clamped unit-weight bilinear native support with a complete original unit-domain degree-2 or degree-5 rational Bezier UV path and all UV controls inside its chart. Let its homogeneous UV numerator functions be U,V, denominator W>0. The bilinear lift, including any genuine binary64 corner non-affinity after a frame change, has Bernstein numerator
`P00(W-U)(W-V) + P10 U(W-V) + P01 (W-U)V + P11 UV`
and denominator W². Each coefficient is formed with outward-rounded interval Bernstein products; a common stored world origin reduces cancellation. No planar tolerance, snapping or approximate correspondence assumption is needed.

For lifted homogeneous polynomials A=(Xa,Wa), B=(Xb,Wb), the full rational lift gap is bounded by the maximum Bernstein coefficient-wise L1 upper bound of `Xa*Wb-Xb*Wa` divided by the strictly positive lower bound of the corresponding `Wa*Wb` coefficient. Every arithmetic operation rounds outward, using exact bounded integer binomial values. The independently sampled finite evaluator is diagnostic only; the mathematical whole-interval coefficient enclosure is the primary bound. Longitudinal and end contacts preserve the exact pcurve direction through existing orientation/vertex incidence. All existing face, vertex, link, connectivity, ordinary seam and manifold checks execute; no enclosure or outward volume flag is granted by seam evidence alone. Unsupported partial boundaries, nonadmitted chart/path degrees, nonfinite or inadequate denominators, and tolerance failures refuse.

## STEP

A qualifying complete degree-9 or degree-2 boundary is written as the native rational 3D B-spline with original boundary poles and normalized positive weights, in the canonical shared edge direction. Both actual source lifts are independently certified against its stored representation at the existing default 1e-6 mm tolerance. The reader requires actual native owning full tensor geometry, exact control/weight identity with that extraction, closed shell incidence, and the same two-source lift verification. No rational fallback for other direct curves, and the existing ordinary cubic edge path and thresholds stay intact.

This proof does not generalize the rolling law to every arbitrary face/edge, establish global embedding or grant arbitrary high-degree intersection or rotationally transformed Boolean parity. Native results and independent actual STEP reader evidence are recorded below only after running.

## First native successor replay

Pinned Rust 1.101 optimized first successor: original re-sew and proper
3-4-5 rotated frame, reversed physical direction, and cyclic axis
permutation passed. A perturbed actual high-order boundary failed with
typed tolerance, as required. The harmless 5×5×5 mm blind box cut away
from the rolling face passed its original 125 mm³ loss, genus zero,
unchanged retained rolling region and original source face identity
assertions before STEP. Both STEP tests then failed in the existing
`uv_spline` reader with `UnsupportedEntity(85)`: the actual longitudinal
source pcurve is degree 5, while the public reader is intentionally
limited to degree 3. The successor retains that public limit, with a
separate internal single-unit-span degree-5 parser only for an actual
direct degree-9 shared edge. The existing exact owning tensor and both
whole-lift checks still apply. An unrelated high-degree UV record remains
unsupported. This scoped reader successor was then tested below.

## Final focused native replay

Pinned Rust 1.101.0 optimized on the complete scoped source: **4/4**
integration tests pass, zero failing or ignored. Four re-sews (original,
proper 3-4-5 frame rotation/translation, reversed physical direction,
proper cyclic axis permutation) retain 7 faces /15 edges /10 vertices,
Euler 2 and genus 0, with exact source faces/control nets and the original
unenclosed-shell flag. Whole seam bound worst across these frames
1.023e-9 mm, unchanged 1e-7 mm sewing tolerance. Original native volume
23927.342333300108 mm³ and area 5150.027658713601 mm² match the
original independent closed-form/quadrature rolling figures.

An actual 5×5×5 mm material removal clear of the rolling strip yields
12F/51E/42V, genus 0, V23802.342333300123 mm³. The original rolling
surface, UV region and source operand-face identity are unchanged. Native
AP242 writer and parser round-trip both physical shells, preserving
original supports, pcurves, topology and native measure at original
1e-6 mm explicit/default edge tolerance. Source STEP 36,377 bytes,
max shared edge lift bound 1.783e-9 mm; cut STEP 105,663 bytes,
max shared edge bound 4.402e-9 mm. The public old UV parser refuses
each of the two actual degree-five source pcurve entities in both
exports. Changing one actual shared degree-nine world edge interior
pole by 0.001 mm is refused on readback. All original low-degree
admission and source-law tests remain unchanged; retained checks and
independent actual provider comparison follow.

## Actual independent OCCT STEP readback

The unmodified existing `tools/occt_edited_shell_step_reference.py` ran
on both exact generated STEP files with OCCT 7.8.1.1 and the original
native measures, both exit 0 at the existing limits (volume 1e-5 mm³,
area 1e-4 mm², centroid 1e-5 mm). Both imports are valid, one-solid B-reps.
Tight-comparator volume errors are 3.274181e-11/4.365575e-11 mm³;
area errors 5.456968e-12/3.728928e-11 mm²; max centroid component
error 8.348877e-14 mm. Independent default provider integration
also yields valid same topology (7F15E10V and 12F51E42V), volume
errors approximately 6.22e-8/7.06e-8 mm³. See the
[actual linked evidence](evidence/c48-rolling-general-step-occt.json)
for full native/actual measurements, existing comparator results,
raw default results and file hashes. No formal score or competitor
parity is inferred.

Reproduce with `mkdir -p /tmp/rolling-general-step`,
`WX_NONLINEAR_GENERAL_STEP_DIR=/tmp/rolling-general-step cargo test --release --test nonlinear_general_sewing -- --nocapture`,
then use the two printed `NATIVE_STEP` rows as arguments to the
unchanged comparator: file path, original volume, original area and
three centroid coordinates. The test also independently parses the
native exact STEP, checks the old public UV parser refusal, and
perturbs a shared high-degree world curve interior pole to confirm rejection.


Final bounded local checks: pinned optimized **16/16** distinct native
identities (4 new + 12 previously committed across seven suites),
zero failures or ignored, all-target strict Clippy `-D warnings`,
rustfmt and diff checks pass. Retained suites: original three C47
nonlinear integration suites, original edited STEP, explicit strict
default/part-size STEP tolerance, compact blind fillet, and all five
true-scale flush Boolean tests including the 4500 mm arch and 32-hole
two-scale sequences. Full root release/CI and a reviewed actual
integration pin remain separate requirements; no formal score change.

