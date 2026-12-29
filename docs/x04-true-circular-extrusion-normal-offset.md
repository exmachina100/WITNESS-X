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
binary64 irrational `sqrt(1/2)` cosine weight is an exact circle. A genuinely shorter exact stored arc uses radius 25, controls
`(25,0),(25,18.75),(7,24)` and already normalized dyadic weights
`(25/64,1/2,1)`. Its endpoint direction is `(7/25,24/25)` and its span is
about 73.74 degrees. Both actual stored curved inputs are independently
certified. The analytical radius-five arc with weights `(1,1,1.25)` is
also explicitly rejected after native `Surface::new` stores rounded
normalized `(0.8,0.8,1)`; the actual stored support must pass the exact
identity, not be silently reinterpreted as the intended ideal circle.
Rounded approximate-circle forms are refused; a future certified
approximation path must not be mislabeled exact.

## Measured native evidence

Pinned Rust 1.101.0, three actual native rational circular extrusions,
including reversed native U, reversed native V and permuted world axes.
Each operation checked 55 endpoint-inclusive original/offset jet pairs;
133 additional independent original-derivative normal observations per
fixture verified the signed geometric offset at the unchanged native UV.

| Actual radii (mm) | Whole source/offset angular lower bound (rad/native-U) | Whole source/offset Jacobian area lower bound (mm²/native-UV) | Independent normal-position gap (mm) |
|---|---|---|---|
| 3 → 3.75 | ≥0.04999999999999994 / ≥0.04999999999999995 | ≥0.20999999999999958 / ≥0.2624999999999995 | 1.511e-15 |
| 25 → 12.5 | ≥0.02929687499999997 / ≥0.02929687499999997 | ≥1.0253906249999982 / ≥0.5126953124999991 | 9.771e-15 |
| 3 → 1.75 | ≥0.04999999999999994 / ≥0.04999999999999995 | ≥0.20999999999999958 / ≥0.12249999999999979 | 2.687e-15 |

Worst independent signed normal-distance error 8.882e-15 mm; maximum
observed original/offset radius error 7.106e-15 mm; maximum observed
original/output normal angle 5.730e-14 degrees, actual normal change
4.389e-14 degrees. The conservative axial speed lower bound is approximately
1.4 mm/native-V and all area lower bounds are strictly positive. Actual exact
homogeneous identities and input/output U,V,weights were retained. Radius
collapse, noncircle, stalled angular motion, nonextrusion, nonrepresentable
exact scaling, rounded cosine weights, and rounded normalized near-circle
all refused. No approximation or generic curved normal-offset guarantee.
