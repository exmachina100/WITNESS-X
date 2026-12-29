# G24 and G28 — direct native curved circular rim fillet and chamfer

`edit_native_circular_terminal_rim(&EmbeddedNativePlanarExtrusion,
CircularRimEditSpec)` edits the explicitly selected four native edge IDs
of the complete original terminal circular rim. It works on an actual G20
closed native circular extrusion, not a synthetic surface demonstration.

The original lower cap is immutable verbatim. The original terminal
cap and four cylindrical side supports are retained exactly unchanged,
with new native cap ring/shortened wall trim regions. The four selected
old terminal edge identities are removed, two new circular rim edge sets
and four new transition patches get distinct stable IDs. Unaffected
original lower edges and trimmed original vertical seam IDs retained.
Closed native topology 10F/20E/12V, Euler2 genus0 independently sewn.
Caller wrong edge set, noncircular source, unsupported radius/setback or
overlap refuse. Complete circular rim only, no arbitrary partial/branch
edge network or general fillet/chamfer parity claim.

## G24 actual cylinder/plane constant-radius rolling-ball fillet

Given actual positive cylinder radius R and length L, radius f with
0<f<min(R,L), the local fillet meridian has control coordinates
(R,L−f),(R,L),(R−f,L), exact positive rational quarter-circle weights
[1/2,1/2,1]. Tensor product with actual circular source arc controls/
weights produces four true toroidal patches. The sphere-center locus is
the circle of radius R−f at axial station L−f; the interior ball is
tangent to the actual original cylinder and cap, so this is the genuine
rolling-ball circular rim solution. Original source G1 exactly, nonzero
shape-operator jump 1/f measured (not falsely G2). Patch meridian joins
G2 as pieces of the same torus. Native side and terminal cap trims retain
their original supports behind the new tangent circles.

Embedded positive-radius disk stack from base through L, with reduced
radius in fillet band; no self-overlap. Exact analytic volume
pi [R²(L−f)+(R−f)²f+(R−f)pi f²/2+2 f³/3],
outward rounded positive interval. No generic volume approximation.

## G28 actual conical chamfer

Distinct independent meridian line (R,L−h) to (R−d,L), with original
circle rational parameterization, creates four exact ruled conical
frustum patches; h axial and d radial setbacks explicitly distinct and
positive, h<L and d<R. Retained cylinder and planar cap supports unchanged
behind exact native trims. Intended sharp G0 seams are not misreported
as G1: shoulder normal angle atan(d/h), cap normal angle atan(h/d).
Positive embedded disk-stack volume
pi [R²(L−h)+h(R²+R(R−d)+(R−d)²)/3],
outward rounded. Patch meridian joins are the same native conical geometry.
No arbitrary oblique source/partial-edge chamfer claim.

## Actual measured native evidence

Source actual G20 circular extrusion radius4,length6. Native focused
`cargo test --test native_circular_rim_edit --test native_planar_extrusion -- --nocapture`
passed 5/5 (3 direct-edit tests and 2 original extrusion regressions).
Independent CI repeated actual geometry tests.

- G24 radius1: 1292 independent torus-band positions, max rolling-ball
  radius deviation 5.329071e-15 mm. G1 original source seam max normal
  2.974118e-13 degrees; shape jump error vs 1/f 1.199041e-14 /mm.
  Full paired lift 8.250936e-9 mm. Independent analytic edited volume
  296.500547873519 mm³ enclosed [296.50054787351854,296.5005478735191].
- G28 radial 0.75, axial 1.25 on reversed signed axis source: 1292
  independent conical points, setback-law residual 5.329071e-15 mm.
  Intended actual sharp angles 30.96376 / 59.03624 degrees, measured
  max angle error 1.278977e-13 degrees. Full paired lift 6.519259e-9 mm.
  Analytic volume 290.548233071844 enclosed
  [290.54823307184324,290.5482330718438] mm³.

Each operation includes 676 actual patch positions and 340 independent
all-seam comparisons in its internal acceptance certificate, in addition
to the independent fixture observations. All six original native
supports and untouched lower cap exactly equal source object. Wrong
selected rim IDs, zero/excessive cutoff or overlapping setbacks explicitly
refuse. Native source operations are bounded, not general commercial
fillet/chamfer scope or app acceptance.
