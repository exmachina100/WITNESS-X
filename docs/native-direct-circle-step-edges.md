# Bounded canonical STEP direct CIRCLE edge and short loop admission

This is a read-only edge/topology admission, not new STEP face or solid
import, pcurve reconstruction, analytic shell editing, or a second parser.
`StepFile::edge` uses the original CIRCLE placement and positive radius,
mm normalization, original vertex identities, and EDGE_CURVE same_sense.
Distinct validated endpoints define a single directed principal-angle
sweep across the 0/2π seam; the same vertex ID denotes exactly one full
turn. Distinct coincident vertices, off-circle vertices, zero radius,
invalid line/spline closure, ambiguous or unadmitted geometry retain
refusal. Original mismatched direct-circle test is preserved unchanged.
`StepEdge::jet` retains analytic angle parameterization and correct
signed derivatives. The optional new `StepEdge::rational_circle` yields
an exact mathematical quadratic conic representation with clamped local
spline fractions, not equal-angle parameterization. Each admitted span
has positive weights (middle weight cos(half sweep)) and tangent-line
intersection control, with at most four spans. No native cap changes.

For stored control data, set H=sum(w_i(P_i-C) B_i²), W=sum(w_i B_i²).
Outward arithmetic bounds all quartic Bernstein coefficients of
H·H-r²W² and all quadratic plane height coefficients. Divide by the
positive minimum weight squared and radius for radial deviation, plus
twice the plane height, requiring the unchanged 1e-8 mm bound. Strict
signs of all three pairwise angular cross coefficients guarantee
monotone orientation. Separate conservative Cartesian world evaluation
conditioning bound `64 eps max(abs(pole),r) <= 1e-8 mm` prevents
indefensible large world offsets even when stored conic data are exact.
This is a conservative admission restriction, not a general theorem
about runtime roundoff. Overflow, indeterminate orientation or any
unproved quantity rejects. No tolerance has been enlarged.

`StepFile::edge_loop` accepts one direct full-turn edge with the exact
shared vertex or two complementary directed circular arcs on the same
exact analytic frame and radius, with distinct IDs and exact matching
vertices. Reversed coincident traversal, duplicate edge identity and
nonmatching circle frames refuse. Existing 3–256 combinatorial loop
policy retained; still no geometric simplicity or face validity claim.
Existing strict planar/rational face and pcurve profiles remain
unsupported for direct circles rather than silently treating them as
lines or parameter-compatible splines. CIRCLE wrapped by SURFACE_CURVE,
SEAM_CURVE and other analytic face/edge classes remain separate future
proof obligations; no claim of editable physical through-hole import.

## Independent public fixture and proof

`tests/fixtures/direct-circle-two-semicircles.stp` is generated from
scratch by `tools/native_direct_circle_step_reference.py` using OCCT
7.8.1.1 only as independent external fixture producer/reference. A
51×43×13 mm block is cut by a radius7 prism built from **two** explicit
semicircles at (23,19); STEP export disables surface-curve/pcurve mode.
Actual OCCT readback independently verifies one valid closed solid,
four unique circular edges radius7 and sweep π, volume
26507.8054796633 mm³ and area 7093.893782901543 mm² matching analytic
formulas. Native actual cap edge loops 108/169 have two arcs each with
original IDs, senses and exact vertex chaining; cylinder face edge
loops 207/229 have four oriented arcs/lines each; strict planar face
88 still refuses. Synthetic standalone one-turn, opposite orientation,
wrap, long/short sweep, mismatched endpoint and unsafe-scale cases are
separate. No private downstream inputs.

On exact public c23 tree 8717f088 the two initial test-only cases both
failed with InvalidEntity108/9. Native final six focused tests, original
110 retained STEP/compat/orthogonal tests pass on the same final
production bytes. Strict release lint and rustfmt pass. Native dump
contains 11 actual rational curves with round-trip control bits; the
independent Fraction oracle verifies 29 exact whole-span coefficient
and orientation certificates, worst stored locus bound
1.822882308709846e-14 mm. Independent ordinary Cartesian Bernstein
quarter-circle evaluation at 1e9 mm translation exhibits radius error
1.7308208377642131e-7 mm (> unchanged gate), while actual native 700000
mm coordinate passes and 710000 mm refuses the conservative admission
limit. Scope is bounded read-only circular edge/loop support, not full
shell parity or a score claim. Full inherited local and exact source CI
remain required before any integration.
