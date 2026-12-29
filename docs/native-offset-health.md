# Native rational surface local offset health and conditioning audit

This stage fills the gap between the existing pointwise normal-offset
operator and broad-phase control-hull / projected-normal checks. The new
`differential::offset_health::audit_surface_offset_health` accepts the
actual stored positive-weight rational B-spline surface, a signed
constant offset distance, an optional original native UV rectangle,
and bounded refinement limits. A rectangle containing a trimmed domain
can be audited conservatively; the algorithm does not recreate or edit
the trim.

## Mathematical certificate

The original U and V knot vectors define all nonzero native rectangles.
Within a fixed span, outward homogeneous derivative controls use the
exact B-spline degree-reduction differences and original knot denominators.
The derivative basis uses the original knot vector trimmed by its
derivative order on each end, and direct interval Cox-de Boor from the
corresponding fixed degree-zero span. Every active derivative-control
denominator spans the original positive native rectangle, including at
repeated knots. Nonnegative derivative-basis control combinations
intersect the direct interval sums with convex hull bounds, avoiding
unnecessary signed derivative-basis cancellation. For example, in U after a derivatives, the next homogeneous control
difference is (p-a)(D[i+1] - D[i]) / (U[i+p+1] - U[i+a+1]).
On original nonzero span k the active derivative indices are k-p through
k-a. Thus the active difference denominator spans that positive source
interval; no undefined knot-boundary derivative is silently averaged.
Repeated-knot zero denominators in the basis recurrence are omitted
exactly as on native support. All finite operations use
outward rounded intervals (one adjacent representable float on either
side of each rounded result), with exact-zero operations preserved;
overflow, a nonpositive divisor or inconsistent interval refuses proof.
The basis partition of unity gives an independent positive control-weight
hull and native rational control-position hull. The homogeneous numerator
is translated by an actual local source pole to reduce large-coordinate
cancellation; the translation does not change differential jets.

The interval homogeneous sums yield S, Su, Sv, Suu, Suv and Svv through
the quotient rule, directly on the stored original knots and weights.
No rounded knot extraction, fitted surface, sampled normal approximation
or B-rep simplification enters this certificate. The exact real geometry
of the stored float controls and knots is enclosed; the independent
native evaluator still checks the actual midpoint whenever representable.

Let J=[Su,Sv] and n=Su×Sv. A strictly positive interval lower bound on
|n| proves local rank two. The larger Jacobian singular value is bounded
above by the Frobenius norm; the product of the singular values is |n|,
so the ratio gives a lower bound on the smaller singular value and an
upper bound on native-coordinate conditioning. The original local
normal-sine gate is retained.

For the oriented unit normal, let E,F,G be the first fundamental form
and L,M,N the second. Interval fundamental forms give the actual signed
mean and Gaussian curvature through

- det(I)=|Su×Sv|²;
- H=(G L - 2 F M + E N)/(2 det(I));
- K=(L N - M²)/det(I);
- principal curvatures k1,2 = H ± sqrt(H²-K).

The nonnegative discriminant and positive metric denominator are explicit
mathematical enclosures. A second independent signed Rayleigh quotient
bound uses second fundamental form Gershgorin eigenvalue bounds and the
positive lower metric eigenvalue (sigma_min²). After widening each signed
side toward zero, division by the lower metric eigenvalue is conservative
for both signs. Intersect the two principal ranges to avoid exaggerated
positive curvature at parabolic directions. For signed constant normal distance d, the local
offset Jacobian is (I-d shape operator) J. A strict lower bound on both
factors 1-d k greater than the original pointwise 1e-10 focal threshold
certifies local orientation and a positive offset area scale. The
source-normal sine floor is likewise unchanged (strictly positive
certification above 1e-10). Signed curvature matters: an outward distance
larger than the curvature radius need not be rejected when the opposite
direction would cross a focal singularity.

Every certified leaf retains its native rectangle, outward component-wise
original first/second jet ranges, source area/singular bounds, condition
upper bound, signed principal curvature range, focal factor lower bound
and offset area lower bound.

## Coverage and limits

Uncertified rectangles are bisected within their original knot span,
choosing the larger relative span width. The deterministic traversal
records every terminal rectangle. Depth/precision/numeric exhaustion
is explicitly unresolved; work-budget exhaustion records every
unvisited rectangle. An actual pointwise original native refusal gives
its actual UV and unchanged evaluator/operator error; this is a refusal
witness, not necessarily a proof of exact physical singularity.
Success requires every requested rectangle to be certified. No sampled
success, unresolved cell, omitted rectangle or unvisited budget item is
credited.

At repeated knots, each adjacent span is certified using its original
one-sided polynomial extension. The report states nominal minimum
interior knot continuity p-m in each axis. A locally regular cell does
not imply a globally smooth offset at low-continuity knot seams.

**This is local differential/focal safety only**. It is not a proof of
global offset injectivity, clearance, no self-interference, rolling-ball
solid filleting, exact NURBS offset representability, or a watertight
Boolean. It accepts bounded degree <=6 original supports with explicit
cell/refinement limits and may conservatively refuse otherwise safe
surfaces; no original tolerances or benchmark weights are changed.

## Remaining geometry pipeline

1. Use this source-conditioning/focal certificate to admit candidate
   local normal-offset evaluators. Add global offset pair
   self-interference and clearance interval screening, including
   nonadjacent native cells and original trim containment.
2. Build adaptive offset approximation with an independently certified
   position, normal and continuity error against the actual normal
   offset evaluator. An arbitrary normal offset need not be exact NURBS.
3. Solve and certify intersections between the actual offset supports
   to recover rolling-ball centers and paired original trim contacts;
   isolate tangencies, multiple roots and branch ambiguity.
4. Independently trim/rebuild native blend faces, reblend mixed
   continuity corners, and assemble the original oriented source/offset
   topology. Verify watertightness, manifold validity, source trim
   preservation and independent Boolean/mass evidence.

## Verified original native profiles

The following are actual positive-weight original B-spline source
surfaces; tests independently lift first/second native jets and
pointwise offsets inside every represented original knot region. They
check containing interval leaf component ranges, source area, both
singular-value bounds, conditioning, signed principal curvature, focal
factor and offset area. The original controls, native domains and weights
are unchanged. The source geometry is not re-created from these samples.

- Two-span rational half-cylinder of radius 4 mm in a translated frame,
  original native U [-3,1,5], V [2,6], with nominal C0 at the repeated
  native U knot: inward -1 mm gives 5,630 checked boxes / 2,816 certified
  leaves, minimum source area bound 1.302074 native units, maximum
  conditioning bound 4.768486, and minimum local focal factor 0.007425669.
  Outward +8 mm (beyond the radius in the safe signed direction) gives
  1,118 checked boxes / 560 leaves, area bound 0.7885919, condition bound
  13.72740, focal factor lower 0.09715434. Both independently evaluate
  273 actual original differential/offset stations, with measured
  principal magnitude 0.25/mm. The unchanged original pointwise inward
  -5 mm offset is refused at an actual native witness.
- Restricted native polynomial paraboloid: one certified leaf,
  187 actual original differential/offset stations, minimum actual
  source area 0.7509063 and maximum actual curvature 0.1596865/mm,
  whole local focal factor lower 0.8102453 at +0.8 mm.
- Original nonseparable bivariate rational four-knot-cell surface,
  nominal C1/C1 with positive independently varying U/V weights,
  curved translated 3D control net and a native rectangle crossing
  both original interior knot lines: 652 checked / 328 certified
  leaves, 437 actual original first/second jet/offset checks, minimum
  actual source area 0.8976174 and maximum actual curvature
  0.04630198/mm, minimum local-cell focal factor lower 0.0001642503
  at +0.3 mm.

The maximum **numerical evaluator** component excursion outside the
exact-stored-geometry derivative intervals was zero on the polynomial
and four-cell rational profiles, and 3.528896e-16 on near-zero cylinder
components. Tests allow ordinary numerical evaluator roundoff, not a
change to the mathematical certificate or original local safety gates.
No sample rescues an uncertified leaf.

A polynomial interior derivative-collapse fixture is explicitly
unresolved at depth zero when a midpoint alone would miss the collapse;
a genuine midpoint singularity produces the actual native Singular
witness. A one-box budget on a two-span source records every remaining
rectangle and refuses success. Terminal coverage areas are checked
against the exact requested native rectangles. The final four focused
tests pass without increasing the configured proof budget or relaxing
the original local gates. The 25 unchanged differential, ordered
continuity, normal-certificate and native torus/cylinder offset
regression tests also pass.
