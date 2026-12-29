# C28 — exact native full rational revolve, closed periodic torus

`revolve_native_closed_rational_meridian(&IsoCurve, NativeRationalRevolveSpec)`
uses the actual original native four-quadrant closed rational circular
meridian. It admits a bounded embedded ring torus only: major radius
strictly greater than positive minor radius, exact original circular
profile poles and alternating dyadic weights, native source degree 2,
four clamped knot spans. Arbitrary/partial/open/noncircular meridians,
incompatible/rounded weights, wrong traversal, axis-collapse/
horn/spindle/overlap and inexact original coordinate arithmetic refuse.
This is not generic revolve, an extrusion, or a sampled swept proxy.

## Exact source and angular charts

The original meridian curve and all original span domains and control
weights are retained. Its four original exact circular meridian cells
(three original controls and three original weights per cell) are used
directly, multiplying each by an exact rational angular quarter-cell.
Alternating [1/2,1/2,1] and [1,1/2,1/2] gauges are exact rational circle
charts; shared endpoints and geometric tangent/curvature match.
Angular chart intervals [0,1], [1,2], [2,3], [3,4] are rational native
coordinates, not radians. All control rotations and product weights
checked exact on actual native inputs. Surface patch degree-(2,2).
Original profile at angles 0 and 4 traced against actual full original
native curve, with original one-sided cell derivatives used at knots in
the independent jet audit. No missing profile substituted.

## Whole-geometry proof and topology

For meridian angle phi and azimuth theta the actual exact surface
corresponds to the analytic torus:
radial distance rho=R+r cos(phi)>0, axial z=z0+r sin(phi).
Positive rho recovers azimuth uniquely modulo wrap and the original
meridian circle determines phi modulo wrap. Embedded surface therefore
has no self intersections or collapse within admitted profile.
Actual rational angular speed magnitude on each quarter in normalized
native parameter is at least 1; original meridian speed in each native
span at least 1/span. Jacobian magnitude
r*(R+r cos(phi))*|phi'|*|theta'| has conservative positive whole bound
r*(R−r)/(2*max original span), outward rounded.
Signed meridian/angular orientation and world axis parity determine
outward-oriented face traversal; independently compared with analytic
torus outward normal.

Sixteen genuine native disk faces (4 original meridian spans × 4 angular
quarters) have exact original trim pcurves and stable vertex/edge IDs.
Existing native sewing verifies every paired lift interval, opposite edge
uses, vertex links, connected manifold and Euler characteristic.
Actual complete doubly periodic quotient: 16 faces, 32 edges (two uses
each), 16 vertices, Euler 0, genus 1, four wrap edges per direction.
Source map identifies each face's original native meridian span/angle
chart and all eight real wrap edges. Actual smooth analytic torus geometry
has G2 at all joins; normal/shape operators independently measured.
No periodic control-basis or generic volume/enclosure-validator claim.
The native shell's abstract enclosure flag remains false; the exact
admitted torus embedding proof is separate.

## Actual native observed evidence

`cargo test --test native_rational_revolve -- --nocapture`

Two true closed tori with different dimensions, signed original meridian
and angular traversal and world axis parity; positive and typed negative
tests pass.

| Major/minor radii mm | Independent torus positions | Max torus implicit radius gap mm | Original meridian gap mm | Independent seam pairs | Max seam gap mm | Max normal angle deg | Max G2 shape gap /mm | Full paired lift bound mm |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 5/1.5 | 2288 | 4.440892e-15 | 0.0 | 608 | 6.056569e-15 | 1.696699e-13 | 5.439290e-15 | 2.504749e-9 |
| 7/2 | 2288 | 5.551115e-15 | 0.0 | 608 | 8.200634e-15 | 8.457939e-14 | 3.990051e-15 | 3.241439e-9 |

4576 independent original torus positions and 1216 all-seam comparisons
including both periodic closures. Independent source/analytic angular
evaluation additionally measures 1936 native first/second/mixed jet
positions per torus, worst first 1.195207e-14 mm/native parameter,
second 2.783638e-14 mm/native parameter², mixed 5.062395e-15 mm/native UV,
outward normal difference 1.413275e-13 degrees. Observed area minima
1.561157 / 2.915403 versus whole positive analytic lower 0.525 / 1.0
mm²/native UV. Actual original curve identity and full doubly periodic
native incidence are independently validated in both cases.
No unrestricted revolve or industrial competitor parity claim.
