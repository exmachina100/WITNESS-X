# G29 — true normal offset and closed nested material layer of native torus

`offset_native_torus_normal` accepts the actual original C28 sewn native
ring torus and its exact original source spec. It revalidates the complete
original input meridian, source face/edge/wrap mapping, shell and certificate
against actual native source geometry. No arbitrary supplied torus label
or mutated source shell is accepted.

For embedded ring torus radius R>r>0 and same original native angular
and meridian parameters, exact outward normal offset d changes tube
minor radius r→r+d while major radius remains R: the centerline-to-point
vector is r times actual geometric outward unit normal. The operation
moves actual verified original meridian control coordinates by signed
d along their exact radial/axial directions, preserving original native
knots, weights and orientation. All arithmetic exact; output actual
native revolve topology revalidated. Input source retained immutable,
stable periodic face/edge/vertex/wrap topology preserved. Strict
0<r+d<R prevents circle collapse, horn/spindle/self-intersection.
This is genuinely true normal displacement on an admitted curved torus,
not directional projection or an arbitrary curved-surface offset solver.

`thicken_native_torus_layer` accepts two ordered signed distances yielding
nested regular ring tori. Two actual native genus-one shells sewn separately,
inner material boundary orientation explicitly reversed, outer kept.
The material region has toroidal tube radius between the exact positive
inner and outer minor radii. Positive normal thickness is constant
through original native chart. Exact analytic material volume
2*pi²*R*(r_outer²−r_inner²) with outward positive interval. The result
is an embedded two-component boundary shell body, not one falsely
connected shell; generic hollowing/variable thickness remains unsupported.

## Actual verified native evidence

`cargo test --test native_torus_normal_offset --test native_rational_revolve -- --nocapture`
passes 4/4 (two new G29 and two C28 regressions), strict Clippy, native
format and diff checks green.

Two actual original doubly periodic input tori:
| R/r mm | Signed true normal offset mm | Independent original native positions | Max true normal position gap mm | Max signed normal distance error mm | Native outward-normal difference deg |
|---|---:|---:|---:|---:|---:|
| 5/1.5 | +0.5 | 1584 | 3.058439e-15 | 2.775558e-15 | 8.189966e-14 |
| 7/2, reversed signed pose | -0.25 | 1584 | 4.100229e-15 | 3.080869e-15 | 8.750322e-14 |

3168 independent original derivative-based position comparisons,
and 1296 additional native endpoint-inclusive original-normal evidence
stations per operation. Original and output actual 16F32E16V doubly
periodic topology, original meridian source axes and native stable IDs
verified. True output seam recertification via actual revolve.

G29 two-shell layer on R=5 original r=1.5, signed inner offset -0.25,
outer +0.5, true uniform normal material thickness 0.75 mm. 784 actual
paired thickness positions; maximum normal thickness gap 2.710400e-15 mm.
Analytic material volume 240.571607276553 mm³ inside outward interval
[240.5716072765529,240.57160727655335]. Two native closed genus-one shell
components, every inner material face orientation reversed relative to
outward original offset. Explicit source mismatch, collapse, horn/spindle,
inverted layer order refusals. No arbitrary curved offset, generic
thickening or industrial parity claim; existing benchmark gates unchanged.
