# C27 — exact native multi-section rational C2 loft

`loft_native_rational_sections(&[NativeLoftSection], NativeRationalLoftSpec)`
creates an actual native rational tensor-product surface across 3–16
original rational section curves. This is not a sweep alias: the original
control-net shape variations must be nontranslational, and every original
curve and section station is retained immutable. Translate-only requests
are explicitly refused and belong to a separate sweep operation.

Admitted original section profile: single native clamped degree 1–6 cells
with exactly identical original U axis and normalized positive weights,
strictly monotone signed projection in parallel source planes. The original
station parameter must match each actual signed world-axis gauge position.
Source curves may vary in shape across different planes. Unmatched axes/
weights, nonplanarity, inconsistent station positions, projection folds,
translate-only requests, nonrepresentable interpolation gauge steps and
invalid numeric requests refuse. No general transported, closed,
mixed-weight, arbitrary source-frame, or solid loft claim.

## Actual native interpolation and continuity proof

Native V is a piecewise degree-5 axis with each original station preserved
and exactly representable linear axial gauge rows at fifth intervals.
Each cell uses three transverse copies of left source control coordinates
and three copies of right source coordinates. With identical U weights
repeated along every V row, V is polynomial and U factorization exact.
For local cell parameter t∈[0,1], transverse coordinates are
(1−h(t))C_left(u)+h(t)C_right(u),
h(t)=10t³−15t⁴+6t⁵. Axial coordinate varies exactly linearly.
At each original station h equals 0 or 1; h' and h'' vanish at both
ends of every cell. Hence original source curve positions and through-
order-2 native jets agree at all interior stations, including all mixed
derivatives. This is actual C2, not only sampled continuity. Conservative
native basis multiplicity is five at interior V stations; no claim of
nominal C2 knot multiplicity reduction. The higher-multiplicity control
representation exactly satisfies the stronger actual coefficient identities.

Exact arithmetic verifies representable station fifths, source plane
coordinates and actual stored weights. Every original section row is
interpolated, never least-squares approximated. Returned original sections,
actual start and terminal curves, both native multispan lateral rail
curves and full native rectangular trim ring retain their geometric
correspondence.

## Whole-support regularity/injectivity

All actual source projected control gaps are strictly positive.
The quintic h is in [0,1], so blended transverse rational U control gaps
remain at least the global original minimum d>0. With same positive
weights and degree n the projected rational derivative numerator has
Bernstein pair terms
(i−j) wi wj Δp_ij binom(n,i) binom(n,j) / binom(2n−2,i+j−1)
for i>j. Every coefficient has at least one positive term. A conservative
whole derivative lower bound d·min(w)^2/(2^(2n−2)·original_U_span) follows
with outward rounding and native denominator W≤1. Signed axial derivative
is exactly ±1. It uniquely recovers V; strictly monotone section projection
then recovers U, proving chart injectivity. Jacobian norm≥projected
derivative/2, yielding positive whole-support bound. No sampled-only
self-intersection/rank guarantee.

## Actual observed native evidence

`cargo test --test native_rational_loft -- --nocapture`

Three tests pass: two genuine signed-gauge 3-original-section cases, one
4-original-section case covering 3 native V cells and 2 C2 interior joins,
plus typed adversarial refusals in the negative test.

| Case | Independent off-grid positions | Original station comparisons | Max original section gap mm | Max original through-order-2 station jet gap | Max interpolation gap mm |
|---|---:|---:|---:|---:|---:|
| 3 original sections, increasing gauge | 714 | 63 | 0.0 | 2.692765e-15 | 6.420123e-15 |
| 3 original sections, reversed gauge | 714 | 63 | 0.0 | 2.068810e-15 | 1.069739e-14 |
| 4 original sections, 3 native cells | 51 | 68 | 0.0 | 5.551632e-15 | 7.259874e-15 |

Totals 1479 independent between-section positions and 194 exact original
station comparisons. Independent evaluation uses original section curves
and quintic Bernstein-tail reference, not the implementation's polynomial
expression. First/second/mixed jet gaps on 3-section cases ≤2.096135e-15,
1.589535e-15 and 4.016638e-16 in their respective native parameter units.
At original interior station, near-left/right through-order-2 jet approach
at ±1e-7 native parameter ≤6.788225e-8. Observed area minima 0.3000022 /
0.3001112 versus conservative whole-support lower 0.00625 mm²/native UV.
Actual source basis/weight identity, original section positions, retained
region classification and exact station joins separately checked.
All incompatible weights, wrong gauge station, nonplanar section, folded
section, translation-only and inexact station interval refusals pass.
No claim of industrial competitor parity.
