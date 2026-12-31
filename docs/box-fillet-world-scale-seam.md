# Bounded existing native box fillet world-scale seam proof

Public synthetic direct calls to the existing exact native box operators reproduced a false numerical refusal, not bad physical geometry. Untouched C44/C46 base at the original 1e-7 mm fillet seam target:

| Native existing operation | Legacy whole bound (mm) | Original sampled gap (mm) |
|---|---:|---:|
| Top chain of 8×6×4, r1, origin (100,50,20) | 1.3564910284960237e-7 | 3.197442310920451e-14 |
| Top chain of 160×100×14, r3 | 2.009616364203987e-7 | 2.225997164373439e-14 |
| Top chain of 400×300×80, r20 | 5.024040872908381e-7 | 3.580637074893865e-14 |
| All twelve edges of 400×300×80, r10 | 1.1562965378461179e-7 | 1.7053025658242404e-13 |

All four actual pre-fix calls refused at the whole seam numerical bound; original oversized radius refusal remained green.

## Narrow independent interval rescue

The existing whole-seam validator remains the first and authoritative ordinary attempt. The private disk-face sewing profile used only by native `OrthogonalBoxSolid::fillet_top_edges` and `fillet_all_edges` considers an independent outward interval bound **only** after the old validator returns a tolerance error with observed original-surface station gap no larger than the same caller target. The old constructor, parallel rounds, cylinder rounds, Boolean/public generic seam validator and other private profiles do not change.

This additional certificate admits only full original single-cell rational Bezier supports of degree≤2 in each direction, and a full positive-weight rational Bezier pcurve of degree1–3. Each original pcurve pole is independently verified in the source cell; coordinate normalization and all arithmetic are outward-enclosed. Let (U,V,W) be the original homogeneous pcurve Bernstein polynomials, and p,q the source degrees. Composition of the original homogeneous surface uses the exact binomial bases U^i(W−U)^(p−i) and V^j(W−V)^(q−j) scaled by their binomial coefficients. Their polynomial products are accumulated in the exact degree-elevated Bernstein basis by outward rounded scalar interval operations. XYZ uses one exact stored original source pole as common origin, with the subtraction itself outward-enclosed. No changed source weights/knots/poles, geometric reparameterization, normalized model or tolerance widening.

For two actual original homogeneous lifts H=(Xa,Wa), G=(Xb,Wb), assemble the Bernstein interval polynomials of X_a W_b−X_b W_a and W_a W_b. Every denominator coefficient must have strictly positive finite lower bound. Divide each numerator interval by its actual denominator interval and bound the entire rational difference by the maximum outward L1 coefficient hull (an upper bound on Euclidean distance). Independent evaluations on the real original supports at 17 stations must also lie within the same unchanged target. All exact stored controls and finite arithmetic are enclosed; ambiguous/nonpositive denominators, other degrees/cells, genuinely over-target sample or bound, nonfinite value or any original non-tolerance error refuse. There is no arbitrary coordinate snapping or near-coincidence assumption.

The same native sewing topology, orientation, vertex-cycle, original physical rank and degeneracy checks all run unchanged. Additional source interval unit guard rejects a true 1.1e-7 mm separation at 1e-7 mm. Source tests require all original plane support identities and actual physical translation/centroid retained; independent same-input actual OCCT reference retains historic absolute volume/area and landmark thresholds.

This addresses only bounded existing box fillet seam certification. Reversed rational cylinder physical support chart orientation is a distinct exact reindexing problem; a physically shifted cylinder, even by 1e-15, is not declared identical by this proof. No benchmark score, criteria, public API or production app change.

## Actual seam correction and separate mass diagnosis

Final native new five tests green (all four historical positive refusals recovered plus oversized radius still refused), and 13 retained top/12/parallel/trimmed fillet tests green. The exact old failing edge's new whole bounds are translated1.0247358517290329e-13 mm, mid3.526068326209543e-13 mm, large2.2026824808563397e-12 mm, and all12 5.101071994156362e-13 mm. Maximum actual whole sewn edge per result3.536116326984904e-9/5.23870394070922e-9/1.3096780674144934e-8/9.313225848028557e-8 mm, all under unchanged1e-7. Actual original support identities retained, translated centroid/area/volume match same local geometry. Independent actual OCCT direct translated/mid/large top chains pass historic absolute mass and native actual 64-landmark per case bounds; max gaps below6.36e-14mm.

The large all12 is physically correct under the original native relative measurement gate but reveals a separate old integration resolution limitation at the independent historic absolute mass target. Actual native V9534383.46131336mm³ vs analytic9534383.46126325, difference5.01e-5mm³. Existing default measure estimated rough-to-fine error0.05139014. Independent high-order integration of the actual stored native original solved surface and trim controls (optional native JSON fixture, not reconstructed ideal shape) reproduces:
- 6×1 error0.05144024mm³, 9×2 error5.007e-5mm³.
- 12×2 residual9.313e-9mm³, 16×2 residual0 to displayed precision, 20×3 residual1.863e-9mm³.
Thus the discrepancy is truncation of the old native mass rule, not a failed fillet seam or changed shape. Independent provider direct all12 reference valid and analytic mass within3.73e-9mm³. The independent strict absolute native all12 comparator is **not green in this seam-only source**; the follow-on separate bounded measurement source must solve it. The actual native large box default STEP export also refused `Geometry(ConstraintViolation)`; separate unsupported exchange is explicitly not solved or claimed by this seam/measurement lane.

## Separate bounded measurement successor

The first seam commit keeps the legacy 6×1/9×2 Green quadrature. This successor
does not alter the fillet construction arithmetic or public API. It factors the
same original support generation into pure routines, screens only an existing
large rough/fine absolute discrepancy, and reconstructs the exact admitted
26-face rounded-box profile from the six original affine supports and a bounded
set of candidate radii. Candidate planar rectangles must match first, then every
rational support's complete pole/weight/knot data and directed trim curves must
match uniquely, up to cyclic ring start. It revalidates every original paired
world seam at the unchanged 1e-7 mm tolerance and requires at least one actual
ordinary-certificate failure successfully proved by the bounded interval method.
No serialized or transient provenance flag is needed. The canonical integration
view is exactly equal to those stored supports and directed trims; no original
geometry is replaced or mutated. It uses the measured 12×2/16×2 quadrature pair
with a floating-point scale floor (64 eps × the larger absolute volume) added
to the observed difference, not a rigorous interval integration bound. The
resolution-selection threshold is not a validity or benchmark threshold.
The ordinary estimator is retained outside the exact admitted profile.
The large native default STEP export remains a separately diagnosed typed
refusal; the measurement does not fix or hide exchange limitations.

Actual pinned Rust1.101 native fixture: 5/5. The large all12 physical native
volume is 9534383.46126323938369751 mm³, original source/trim topology unchanged,
against actual direct OCCT 9534383.461263254 mm³ (absolute 1.4901161e-8 mm³);
area gap 9.8953024e-10 mm² and 296 native physical-landmark max distance
1.1782014e-13 mm. All four original independent comparators pass the unchanged
absolute volume1e-5 / area1e-4 gates. Old observed estimate 0.05139014124870300
mm³ becomes 0.00000014294231876 mm³. Exact clone and native re-sew with renamed
face/edge/vertex IDs, reversed face enumeration and rotated directed trim start
return bitwise-identical measurement; retained small rounded box and ordinary
prism agree bitwise with the original 6×1/9×2 implementation. The new focused
determinism unit passes and the prior hidden-interior-seam adversarial unit
still passes. Local unoptimized isolated timing one run: old186.65 ms and
refined784.32 ms for the admitted large profile; this additional cost is
intentional for the unresolved precision path, not a performance improvement.
