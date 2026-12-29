# G37 extension — true native original rational circular arc to line fillet

The original orthogonal and arbitrary-angle affine fillets remain unchanged.
This operation accepts a **non-affine original rational quadratic circle
arc** followed by an original affine line in its plane, with an exact
first-end/second-start shared corner. The single original rational span
must be a monotone minor arc of less than 180 degrees; its caller-declared
circle center and radius are checked across the entire stored curve.
Both conventional and nonuniform projective rational weights are admitted.

The desired fillet center must lie on the source circle's oriented offset
circle (radius R-r or R+r) and on the outgoing line's signed normal-offset
locus. The actual candidate intersections are filtered by strict interior
line parameters and the original rational source's certified monotone chord
projection. The source is retained as the actual homogeneous left de
Casteljau restriction on its original knot domain, not refit. The returned
fillet is a positive-weight rational quadratic using the actual source
contacts, their oriented tangent intersection and the requested radius.

An outward degree-four Bernstein bound compares the entire retained curve
against the actual original rational restriction by cross-multiplication of
their homogeneous numerators and denominators. The same whole-curve circle
radius, plane distance and projected-speed gates already used by the affine
fillet certify the new arc; both original and retained source joins are
lifted and checked for position and G1 tangent. The actual source curve is
kept unchanged in the result. Near-degenerate turns, inconsistent circle
declarations, noncoincident/noncoplanar input, incompatible radius,
non-interior contacts, opposite-side contact and multiple certifiable
centers explicitly refuse rather than returning a bad fillet.

This is bounded single-span minor rational circle-to-line filleting, not a
generic NURBS curve–curve, trimmed multi-span, or solid rolling-ball fillet.
No benchmark targets or scoring criteria are changed.

## Native source evidence

Three original radius-5 mm tilted rational quarter arcs use both normalized
[1,sqrt(1/2),1] and projectively reparameterized [0.5,0.5,1] weights, with
inside, outside and reversed source-plane orientation. The physical
radius-1.1 mm fillet contacts agree with an independent closed form for
the two offset loci. Original native domains [-3.5,8.75] and [2.25,11] are
retained to the actual cut values. The original source weights and poles
are unchanged, and the retained rational normalized weights agree with
the independent homogeneous de Casteljau oracle.

Across 387 new arc radius/planarity/curvature stations and 390 retained
native arc-plus-line stations:
- actual original source radius gap 3.552714e-15 mm; outward entire
  original-circle radius bound 2.557954e-14 mm;
- retained source gap 5.687117e-15 mm and first/second native jet difference
  8.694409e-16; outward entire rational restriction bound 1.350710e-13 mm;
- new arc radius gap 4.662937e-15 mm; outward entire new arc radius bound
  1.405802e-14 mm;
- plane gap 2.997602e-15 mm, curvature error 7.771561e-15/mm, original and
  retained join gap 1.831027e-15 mm, G1 angle 1.179488e-13 degrees,
  minimum certified projected speed 1.055339 mm per unit arc parameter.

A separate radius-0.4 mm tilted source test has **two strict interior
geometric offset-locus intersections**. The correctly oriented contact is
at line distance 1.154027476 mm; the farther center 5.917040336 mm requires
the opposite tangent turn, and is not selected. The two centers are
4.763012860 mm apart; independent oriented tangent signs distinguish them.
Profile, noncoplanarity, noncoincidence, unavailable interior cut, radius
collapse, straight tangent and excessively tight certificate refusal cases
also pass.

Targeted native suite: 3 new tests and all 5 previous G37 regressions
passed, preserving the orthogonal and arbitrary-angle affine fillets,
true circular offset and original curve-line intersections.
