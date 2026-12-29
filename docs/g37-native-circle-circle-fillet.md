# G37 extension — true original rational circular arc to arc radius fillet

Two actual original single-span rational quadratic circular minor arcs
share their exact first-end/second-start corner in an arbitrary common
3D plane. Each has an independently declared source circle center/radius
and native parameter domain, and can have its own traversal orientation
and projective weight parameterization. Both source circles are verified
across the entire stored rational curves, with regular monotone chord
projections and source endpoint tangent checks.

The sought fillet center is a transverse intersection of the two oriented
source-circle offset loci, with radii R_i minus or plus the requested
fillet radius according to the original corner turn and each source's
orientation. Both candidate centers must be tested on the actual original
native curve domains. Each candidate contact is recovered by the original
circle's radial projection and certified monotone native source bisection.
Strict interior contacts are required, and the actual tangent-turn sign
and signed center displacement must agree at both original contacts.
The returned positive-weight rational quadratic uses both actual original
source contacts and their oriented tangent intersection.

Both original rational sources remain unchanged. The retained first
and second arcs are homogeneous left/right de Casteljau restrictions on
their original knot intervals, with original projective weights preserved
up to common normalization. Outward degree-four Bernstein bounds compare
the entire two retained rational curves against their corresponding
original restrictions using cross-multiplied homogeneous numerators and
positive denominator lower bounds. The actual new fillet has a whole-arc
circle radius bound, positive projected-speed certificate, plane bound,
and measured G1 joins to both independently evaluated original and retained
sources.

Degenerate, tangent or nonintersecting offset loci, collapsed radius,
non-interior source contacts, noncoincident or noncoplanar source profiles,
unverified circular sources, near-collinear original corner turns and
wrong-side contacts explicitly refuse. Multiple distinct certifiable
centers also refuse rather than silently guessing an intended branch.
Geometry is represented by rational curves; finite numerical storage and
evaluation error are bounded, not claimed exactly zero.

This is a bounded original circular minor-arc pair fillet, not arbitrary
NURBS curve-pair, multispan or rolling-ball solid fillet coverage. The
existing affine and circle-line fillets, benchmark thresholds and scoring
criteria are unchanged.

## Actual native evidence

Three tilted source pairs with independent radii 5 mm and 7 mm cover
both inward, mixed inward/outward (opposite source curvature), and both
outward fillets in a reversed tilted orientation. Source native domains
[-4,8] and [3,14.5] and original poles/weights remain unchanged; the
retained original left/right domains and weights match independent
homogeneous restriction calculations. A separate analytic oracle
subtracts the two squared circle equations and solves the resulting
quadratic in the original independent 2D frame, rather than reusing
the production center-axis algorithm.

Across 387 independent new arc radius/plane/curvature stations and
390 retained native original rational source stations:
- original whole radius certificate 4.060244e-14 mm;
- retained actual source position gap 5.402578e-15 mm, whole outward
  source-restriction bound 1.708125e-13 mm, native first/second jet
  difference 9.550500e-16;
- new radius error 2.886580e-15 mm, whole rational arc radius bound
  3.745152e-14 mm, plane error 3.441691e-15 mm, curvature error
  6.439294e-15/mm;
- center offset gap 8.881784e-16 mm, original and retained join gap
  2.175584e-15 mm, G1 tangent gap 8.769626e-14 degrees,
  positive projected derivative lower bound 0.8624394 mm/t.

The first pair has two actual offset centers **both strictly interior
to both independent original source arcs**. The selected center in the
original design frame is (-2.061137802,-1.900812716) mm; the alternate
(-4.155078415,-3.396484582) mm is strictly interior but requires the
opposite tangent turn. The independently verified center separation is
2.573251177 mm, and the incorrect branch is rejected.

An additional genuine **120-degree and 60-degree original rational arc
pair**, with distinct nonuniform projective weights, verifies admission
is not limited to quarter arcs. Across 98 retained actual source stations
and 97 fillet radius stations, source gap is 4.351168e-15 mm, source native
jet gap 9.650802e-16, radius gap 2.664535e-15 mm, whole new radius bound
4.396483e-14 mm, and G1 tangent gap 5.231021e-14 degrees.

The actual source-profile, center/radius, absent offset intersection,
noncoincident corner, noncoplanar plane, straight/smooth turn and
over-tight radius certification refusal fixtures also pass. Three new
tests and all eight previous native G37 regression tests pass, including
the unchanged original circle-line, arbitrary-angle and orthogonal
affine fillets, circular offsets and curve-line intersections.
