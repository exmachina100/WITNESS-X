# C22 — exact true radial normal offset on a curved native support

`offset_circular_extrusion_normal` is a bounded genuine signed normal
offset, distinct from graph projection-axis displacement. It takes an
actual original rational quadratic circular extrusion (one angular U Bezier
cell, one linear axial V cell), explicit radial world coordinate pair,
extrusion axis and claimed center/radius. Native U/V domains may be
nonunit/reversed in traversal; the two actual axial rows must have the same
radial control coordinates and positive angular weights, differing only in
constant world axial coordinate. A signed positive-radius offset preserves
all native parameters, rational weights and original angular correspondence.

The original radius is independently proven, not trusted. Five exact
unnormalized homogeneous Bernstein coefficients of `X²+Y²-r²W²` must vanish.
Exact binary64 arithmetic is used; positive integer binomial factors avoid
non-dyadic coefficient divisions. Four signed homogeneous coefficients of
`X Y'−Y X'` must have a strict common sign, and an exact open-half-plane
radial control-hull witness proves the angular arc is injective, not a wrap.
Positive outward-rounded bounds on angular speed, axial speed and surface
Jacobian area prove regularity over both whole admitted source cells.
Checked exact radial scaling constructs the actual offset control net;
all other coordinates, weights and parameter domains are retained. A fresh
circle/regularity proof is run on the resulting native surface. The
mathematical homogeneous control relation establishes the whole-profile
signed normal correspondence, not merely agreement at sampled points.

Independent original and offset surface jets are evaluated at the same
native endpoints and off-grid parameters. Signed outward radial orientation
is independent of reversed native angular/axial traversal. The report
measures original/offset radius errors, signed original normal position and
distance errors, radial-normal angle and actual normal-change angle, plus
whole-profile coefficient/regularity witnesses. Radius collapse, stalled
angular derivative, nonextrusion, noncircle, wrap or inexact arithmetic fail
closed. No arbitrary curved NURBS normal-offset or STEP claim.

A genuinely exact rational quarter-circle can be represented with control
points `(r,0),(r,r),(0,r)` and weights `(1,1,2)`: the stereographic form
`(r(1-t²)/(1+t²), 2rt/(1+t²))`, `0≤t≤1`. This avoids pretending the rounded
binary64 irrational `sqrt(1/2)` cosine weight is an exact circle. A shorter
rational arc uses radius 5, controls `(5,0),(5,2.5),(3,4)`, weights
`(1,1,1.25)`. Both actual curved inputs are independently certified. The
rounded approximate-circle form is explicitly refused by this exact profile;
a future certified approximation path must not be mislabeled exact.
