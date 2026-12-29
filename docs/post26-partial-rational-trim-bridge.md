# Partial original rational trim bridge (post-C26 bounded capability)

The prior automatic free-rail map admitted only an entire original trim arc.
A pinned Rust 1.101.0 red test against the unmodified C26 adapter
reproduced the explicit Unsupported refusal for G2 on two original partial
trim intervals: "free trimmed bridge inference requires G1 or G2 and an
entire original trim arc".

The native disposable adapter now accepts an explicitly selected finite
positive subinterval of an original trim arc for G1/G2 map inference. The
midpoint must be strictly representable within the selected interval, both
ends must lie inside the immutable original source pcurve domain, and the
underlying exact original homogeneous pcurve restriction, retained-side
check, regularity and strict seam solve must still pass. Original pcurve
point/tangent and original support jets are evaluated at the selected
native midpoint, not at an artificial or refitted trim; the UV offset
retains its established original source meaning. Full original native
domain remains explicit in the bridge evidence, separately from the
selected original native span and original normalized pcurve weight range.
Legacy grid behavior and old whole-trim semantics are preserved. No
threshold, weight compatibility tolerance or geometric gate is changed.

## Actual original paired source evidence

Two distinct nonplanar quadratic original graph supports supplied whole
original curved Bezier pcurves (original domain [-3,5]). Opposing partial
selections were asymmetric [-2,2.5] and [-0.5,4] (the second direction
reversed). The original source UVs line up physically in x at paired
midpoints; each test checks the selected interval, exact original weight
range, original immutable source identity, actual native map ratio from
original midpoint jets and transverse boundary clearance. The returned
native patch is independently evaluated against the original selected
pcurve lift and full original support at 129 stations per edge (258 per
row); max residuals below:

| Selected profile and requested order | Position (mm) | Normal angle (deg) | G2 shape operator gap (1/mm) |
|---|---:|---:|---:|
| Partial polynomial G2/G2 | 3.301e-15 | 1.501e-12 | 1.271e-13 |
| Partial nonunit rational G1/G1 | 4.529e-15 | 1.180e-13 | not requested |
| Partial nonunit rational G1/G2 | 4.464e-15 | 1.931e-13 | 2.403e-14 |
| Partial nonunit rational G2/G2 | 4.166e-15 | 1.083e-12 | 6.448e-14 |
| Whole nonunit rational G2/G2 (additional coverage) | 3.723e-15 | 9.077e-13 | 1.452e-13 |

Nonunit means actual original weights [1,0.8,1], not a polynomial or
reweighted proxy. Partial rational G2/G2 returned interior midpoint
[5.622568093385218,4.154058566999531,0.7909367207036946] mm. Incorrect
retained side gives Unsupported/TransverseSide, an out-of-domain interval
gives InvalidInput, and a supplied boundary displaced 0.001 mm from its
original source gives ToleranceExceeded with original 1e-8 mm target.

A real immutable-source PreviewSession mixed partial rational request
round-trips through serialized preview and commit. Tampering with the
reported partial span to falsely claim the full source domain is refused;
exact replay commits, records both original partial physical source
intervals with original IDs and continuity orders, and rejects the stale
proposal. The immutable source registry stays unchanged.

Focused 14/14 actual adapter tests pass, including previous whole-profile
G1/G2 and shape control cases. This is a bounded geometry and selection
admission extension, not arbitrary rational pcurves, global industrial
surfacing parity or a changed benchmark score. No integration/main or
production pin mutations.
