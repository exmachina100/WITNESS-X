# C26 — exact native rational fixed-frame rail/section sweep

`sweep_native_rational_section(&IsoCurve, &IsoCurve, NativeRationalSweepSpec)`
forms actual native trimmed rational support
S(u,v)=C(u)+R(v)−R(v0). These are original source curves, not reconstructed
samples or an extrusion surrogate. Original native single-cell clamped axes
and all original weights are retained mathematically through exact tensor
products. Surface poles are C_i+R_j−R_0, weights c_i·r_j, stored normalized
max 1. Every displacement, translation and product must be exactly
representable. Input curves immutable and retained as source provenance.
The exact start section equals original C; terminal section displaced by
R(v1)−R(v0); both lateral boundary curves are original R translated to the
original section endpoints. Four actual native trim arcs and boundary
curve orientation correspondence returned.

This is **fixed-frame translation**, not Frenet frame, rotation-minimizing
frame, turning/singular tangent transport, general loft, or closed solid
sweep. Effect of choosing unsupported frame is explicit refusal, never a
silent reflection or different operation. Admitted source curves are positive
rational native single Bézier cells, section degree 1–6 in plane of constant
rail-gauge coordinate; rail degree 2–6, nonlinear and strictly monotone in
declared signed rail-axis gauge. The section must be strictly monotone in a
declared signed scalar projection in its plane. The tests use an actual
rational quarter-circle section and original nonstraight cubic polynomial
and rational 3D rails on nonunit native parameter domains. Multispan and
closed/nonmonotone profiles are explicitly outside this bounded admission.

## Whole-domain certificate

For each original rational Bézier projection P(t)/W(t) with degree n and
positive weights, its derivative numerator factors algebraically into
sum over i>j of
(i−j) w_i w_j (p_i−p_j) binom(n,i) binom(n,j)
t^(i+j−1) (1−t)^(2n−i−j−1).
This degree-(2n−2) Bernstein numerator has strictly positive coefficients
when the original projected control positions strictly increase. The kernel
calculates outward-rounded positive interval bounds on every coefficient,
with W≤1 under actual native stored weight normalization. It divides
the smallest positive numerator lower bound by the original native span.
No sampling-only monotonicity claim. Exact noncollinear original rail
control differences independently establish a nonlinear rail witness.

The gauge coordinate of S identifies v uniquely since original C has
constant gauge coordinate; after recovering v the strict section projection
identifies u uniquely. This proves global injectivity within the admitted
chart. dC/du lies in gauge plane, so
||S_u × S_v||≥||C'||·|R'_gauge|. The signed section projection vector
has norm≤2, giving conservative strictly positive area lower bound equal
to product of certified projected derivatives divided by two.
Invalid/uncertified folds, potential self-intersections outside this
profile, nonplanar original section, unsupported orientation, wrong gauge,
straight rail, and inexact coefficient arithmetic refuse.

## Observed native results

`cargo test --test native_rational_sweep -- --nocapture`

Both actual positive cases and negative test passed, with 483 independently
evaluated positions/first/second/mixed jets per case and 88 boundary
evaluations per case (corner incidences counted on both corresponding arcs).

| Original rail | Position gap mm | First jet gap | Second jet gap | Mixed jet /native UV | Boundary gap mm | Observed min area | Certified whole lower |
|---|---:|---:|---:|---:|---:|---:|---:|
| Cubic polynomial | 3.896867e-15 | 1.734224e-15 | 1.198642e-15 | 2.262202e-16 | 2.551098e-15 | 0.3110152 | 0.045 |
| Cubic rational, reversed | 2.286089e-15 | 1.443290e-15 | 9.506031e-16 | 1.806553e-16 | 0.0 | 0.2012461 | 0.0225 |

First/second jet gaps respectively use mm/native parameter and mm/native
parameter²; area uses mm²/native UV. The independent native third derivative
of the original rail establishes genuine nonplanarity: measured max
absolute scalar triple product (R'×R'')·R''' 0.186624 and 0.2730751
mm³/native parameter^6, not claimed actual torsion values. Original rail
curvature numerators max 3.716205 and 1.850605. Observed section/rail
projection derivative minima 0.3/0.6 and 0.3/0.3 against certified whole
lower bounds 0.15/0.6 and 0.15/0.3 respectively.
966 independent original-domain comparison positions total. Original curves
and parameters, actual boundary positions and native region classification,
positive analytic determinant bounds, and explicit fold/nonstraight/
transport/nonplanar/multispan/inexact weight product refusals all verified.
No general sweep, transport, or industrial parity claim.
