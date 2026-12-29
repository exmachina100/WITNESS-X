# Distinct original rational denominator profiles in selected trimmed bridges

The accepted C27 adapter's original partial trim bridge was positively
verified with the same original normalized rational Bezier weight profile
on both faces. A test-first native Rust 1.101.0 red run with two genuinely
different profiles [1,0.8,1] and [1,0.55,1] reproduced the actual G2/G2
refusal at the original solver: KernelRefusal, "native kernel rejected
candidate: Network(Unsupported)".

An ordinary degree-elevated ruled seed interpolates the two different
rational denominators transversely. Its nonzero transverse denominator
jet cannot meet the fixed-weight seam equations of an exact original
trim collar whose denominator is stationary transversely. The new
explicit native bridge seed keeps each original along-edge denominator
profile and uses a degree-five transverse axis. The first three weight
rows repeat the first boundary's denominator, and the last three rows
repeat the second boundary's denominator. Its endpoint first and second
transverse denominator derivatives therefore vanish. Interior seed poles
are interpolated from the aligned original boundary control poles
and the two actual boundary curves are preserved. This is not a
common-denominator replacement, sampled trim fit, or source change.

The existing exact selected-trim normal certificate is mandatory at
seed admission; the original fixed-weight network seam equations and
actual original-source seam residual checks remain authoritative at final
admission. No denominator tolerance has been changed. The same
coefficient envelope already used in the native equations determines
only whether the original ruled path is retained; proportional profiles
execute the previous ruled constructor unchanged. The new app route
requires two explicitly auto-mapped original trimmed G1/G2 neighbors,
no guides and the existing Natural/Normal free-rail options. The returned
warning identifies the distinct-denominator seed when actually used.

## Actual native original-source verification

Two distinct original nonplanar quadratic graph faces carry curved
positive-weight original pcurves, with whole source domain [-3,5] and
selected spans [-2,2.5], [-0.5,4]. The second along direction is reversed.
Because the two rational parameterizations differ, corresponding original
midpoint world x is genuinely different; no snap or reparameterization
is used. Each operation is independently compared to the original native
pcurve and full original support at 129 stations per edge (258 total).
The chosen source-leg map and boundary clearance are independently
recomputed from original midpoint support jets.

| Distinct original rational partial orders | Max position (mm) | Max normal angle (deg) | Max shape operator gap (1/mm) |
|---|---:|---:|---:|
| G1/G1 | 3.997e-15 | 2.859e-13 | not requested |
| G1/G2 | 4.028e-15 | 7.072e-13 | 2.630e-14 |
| G2/G2 | 4.500e-15 | 9.493e-13 | 1.755e-13 |

The **actual returned patch** retains two visibly nonproportional
along-edge weight profiles (coefficient difference above 1e-3);
each of its nearest three weight rows is exactly equal to that original
side's endpoint denominator row. G2/G2 actual returned physical interior
midpoint [5.664483130159723,4.0472494930038385,0.7616017705212983] mm.
The prior equal-profile suite shows unchanged previous numerical
residuals and does not report use of the new seed.

The negative cases still refuse: a genuinely nonstationary original
rational transverse denominator (varying original carrier weights)
produces KernelRefusal / Network(Unsupported), rather than weakening
the seam equations; wrong retained side gives Unsupported /
TransverseSide; a 0.001 mm displacement of a supplied selected boundary
produces ToleranceExceeded against the unchanged 1e-8 mm target.
Exact partially selected mixed G1/G2 preview and serialized commit still
preserve immutable original face/edge identity and original selected
spans. Forged interval and stale proposals are refused.

Focused native adapter 20/20 tests passed, including all previous
whole/partial trim tests. This materially broadens the admitted
geometry from compatible to genuinely distinct along-edge rational
denominator profiles with stationary original transverse denominator
jets. It is not a claim of unrestricted rational cross-denominator
matching, arbitrary multispan pcurves or industrial parity. Original
benchmark and release thresholds, integration/main and production
pins remain unchanged.
