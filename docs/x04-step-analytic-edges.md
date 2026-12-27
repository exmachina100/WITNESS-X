# X0.4hs–il — twenty STEP elementary geometry and edge topology slices
Continue approved native STEP priority. ISO 10303-42 elementary parameterizations
and topology attribute ordering: https://www.steptools.com/stds/smrl/data/resource_docs/geometric_and_topological_representation/sys/4_schema.htm
and /5_schema.htm. Original native implementation, no third-party code.
1 plane; 2 cylinder; 3 cone (explicit radian assignment); 4 sphere;
5 ring torus; 6 transformed local axes; 7 ordered analytic jets through 3;
8 invalid radii/degenerate parameter rejection; 9 SI length normalization;
10 vector magnitude and line parameterization; 11 circle; 12 ellipse;
13 analytic curve derivative validation; 14 vertex identity and mm position;
15 line edge endpoint inversion and same_sense; 16 full-domain spline
edge admission with endpoint checks; 17 oriented edge identity and reversal;
18 closed edge loop with exact vertex connectivity; 19 reject unsupported,
ambiguous and malformed edge uses; 20 deterministic analytic release fixture.
Use radians and mm for analytic surface API, native STEP dimensionless line
parameter; no pcurve translation yet. Cone semi-angle requires explicit
uniform unprefixed SI radian context, reject degree or ambiguous declarations.
Admit positive-radius cone regular region and ring torus only; sphere poles
not admitted for differential evaluation. Circle/ellipse support is untrimmed;
no ambiguous periodic edge inference. Edge curves admitted only line or full
clamped spline support (not proof of injectivity). Fixed 1e-8 mm endpoint
residual; no healing. Loops are combinatorial, not face validity or geometric
self-intersection proof. No full AP conformance or external CAD claim.
