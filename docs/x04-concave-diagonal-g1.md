# Joint G1 smoothing of non-star-shaped spatial diagonals

The existing concave spatial closure is a collection of native rational
radial strips with trimmed planar caps and G0 shared ear diagonals. This
increment uses that actual admitted geometry and its projected hull proof,
then jointly removes compatible internal diagonal creases.

The bounded native profile uses a coordinate-aligned plane frame, 2–8
ear regions, polynomial unit weights, one unsplit native Bezier strip
per local edge, and the original linear shared diagonals. The radial
strips are elevated exactly from transverse cubic to quintic. All
original outer and diagonal VMin control rows are hard locked as well
as each strip's final three transverse rows at VMax; this preserves
its native cap trim curve and its first and second transverse derivatives.
Every original trimmed cap is kept unchanged.

For a shared diagonal the projected curve is linear and the projected
transverse derivative of each radial strip is affine along that curve.
Derive the two endpoint transverse maps under the explicit projection,
require the same positive scale (within existing numerical admission),
and retain an affine tangential shear. Reversed source traversal is
explicit. Every radial spoke is a native G0 constraint; every shared
ear diagonal requests G1, simultaneously in one canonical sparse spline
network. No per-region or per-patch solves are performed.

The existing fixed-pole elimination substitutes all locked rows.
Additionally, the two projected world components are locked exactly
in the elevated native control net. Since the canonical seam equations
and minimum-displacement objective are separable by coordinate, retain
only the solved normal-height component. Independently check the
complete original coefficient-space seam residual at the unchanged
1e-8 tolerance, then run the canonical candidate validator. Any need
to move the projection is refused. Keeping those projected coefficients
preserves the original separated radial/convex hull partition in real
arithmetic; the original admission uses floating-point margins and is
not an interval-arithmetic certificate.

Each final patch additionally passes the existing projected-normal
certificate. Independently audit source/diagonal/spoke position,
ring-to-cap position/normal/shape operator, and every diagonal's input
and output normal angle at 33 stations. Original boundary gap and
diagonal gap targets are 1e-8 mm, G1 angle <= 0.1 degree, and G2 cap
shape-operator gap <= 1e-7. Independent native-grid projection checks
compare the elevated output to the original radial strips. The
original cap surface and UV trim topology are never replaced.

Rational, subdivided, non-coordinate projection, unproved map and
infeasible extraordinary cases explicitly refuse. No G2 across
diagonal, G1 across all radial spokes, arbitrary trimmed-neighbor
smoothing, arbitrary Class-A fairness or commercial parity claim.

## Local evidence

Expected missing API E0432 observed before implementation. Two focused
tests passed: actual U-shaped non-star spatial closures with inward/outward
curves, separate input edges and one native closed spline, both winding
directions and XY/YZ coordinate planes; independent off-grid G1 checks,
exact unchanged cap objects, source and projected-grid evidence; explicit
rational and non-coordinate projection refusal. Across 110 independently
sampled diagonal stations the worst input angle was 121.085758 degrees and
the worst final angle 1.969309e-12 degrees; maximum original boundary gap
0 mm, projected native-grid gap 5.329071e-15 mm, cap shape-operator gap
5.623894e-14. A private canonical coordinate-lock test separately verifies
height-only seam editing with bit-identical projected coordinates and
rejects a seam requiring lateral movement. Strict Clippy and formatting
checks passed locally. This is not matched benchmark or industrial
Class-A evidence; exact integrated CI remains mandatory.
