# Compact complete transverse plane / rational ruled section

This source-only increment is confined to axis-aligned affine rectangle
against positive single-span quadratic×linear ruled supports with identical
weights between axial rows. It augments the existing analytic retry's
plane/extrusion selector only after an older selector declines. No general
SSI solver, cut/trim thresholds, MAX_VERTICES, public API, source points,
or caller tolerance changes. Existing accepted original results and
compact-equivalence veto, topology, clipping, orientation and sewing
remain mandatory.

Let normalized chart S(u,v)=(A(u)+v D(u))/W(u), with A,D,W homogeneous
degree≤2 Bernstein polynomials from original stored controls and weights.
A transverse coordinate plane k=c gives the exact rational graph
v=N(u)/E(u), where E is the signed weighted D_k and N the signed weighted
(c W−A_k), using a common sign direction. Directed interval positivity
of every coefficient of E,N,E−N proves unique strict interior root for
every u, including endpoints. No cap-clipped, tangent, coincident or
partially outside charts enter this branch.

The actual world section has denominator W E and numerator A E+D N,
degree≤4. Outward Bernstein products prove its full Cartesian control
hull strictly inside the original planar support rectangle and strictly
ordered along one of a finite family of projected directions. Positive
weights and strict monotone actual controls prove a regular injective
section. All original plane/ruled patch geometry stays unchanged.

Construct the bounded degree-two planar conic from original row
intersections and weights, and the corresponding degree-three ruled UV
curve by exact homogeneous degree elevation/product formulas for the
rational v function and affine u. Stored source row displacements can
differ by rounding; never assume a perfect cylinder or force them equal.
The actual degree-four original-root curve and emitted conic are
compared by outward homogeneous Bernstein cross-products, including
positive denominator proof. The existing paired lift validator is first
attempted, then a narrow independent outward polynomial pullback of
the actual stored cubic UV curve on the original quadratic×linear
support and original affine plane is permitted when generic arithmetic
does not certify it. The upper bound on Euclidean norm is a directed
L1 bound, not sampled accuracy. The sum of the original-root error
bound and entire paired-lift bound must remain below the unchanged
physical paired tolerance. No endpoint snapping or unproved root
inference. Actual samples are additional diagnostics, not acceptance.

## Test-first proof and measured scope

Independent public synthetic 450×300×200 mm box with radius80 oblique
cylinder from (55,150,−100), direction (3,0,4), length500. Both cap disks
entirely outside slab planes, all section quarters fit the original
plane rectangle. Baseline test-only red commit 9acd88d/tree62baef4
returns Unresolved for Union, Difference and Intersection, while the
separate independently selected cap-clipped case remains a genuine raw
refusal. Native complete section proof resolves all three through the
real raw boolean_shells_flush API at default 1e−6 mm, output source
surface identity verified on every face, fewer than32 arcs per face,
same global MAX_VERTICES and actual whole seam≤2.233e−7 mm.
Union 16F36E24V genus0; Difference10F24E16V genus1;
Intersection6F12E8V genus0. Direct paired proof unit checks actual
source root and both lifts over 33 stations, plus perturbed pair,
partial and outside refusal. Independent actual OCCT constructs the
same original primitives and runs its own Fuse/Cut/Common; 3/3 valid
one-solid, V discrepancy≤1.573e−6 mm³ and A≤6.729e−8 mm².

The current scope does not admit partial/cap-clipped or off-stock
sections; do not infer that arbitrary oblique Booleans or any private
application case (including body87) are solved. Next bounded extension
requires exhaustive simple root isolation of N=0, E−N=0 and each of the
four planar support-boundary homogeneous degree≤4 polynomials. Prove
sign on all intervening intervals, restrict original source pcurves
with outward De Casteljau and bound exact endpoint ownership/error
before existing whole-lift/sewing validation. A tangent, repeated,
coincident or unresolved root declines. This remains an analytic
plane/ruled lane distinct from the general trimmed SSI work.
