# J14 follow-on: original nonlinear circular meridian shoulder
Status: source staged; actual integrated Rust tests and strict lint pending.
This extends the separate C50 two-linear-span shoulder operator with an
additive native call, not an altered existing contract.

The admitted original is the G37 two-span degree-2 capped revolution: a
uniform-weight exact degree-elevated line, followed by a positive rational
circular arc whose meridian center lies on the rotation axis. It must retain
original support poles, weights, chart domains, cap faces and protected IDs.
No arbitrary conic, refit, mesh fallback, self-intersecting transition,
multiple corner chain or reverse span-order claim.

For actual upper span (homogeneous coordinates X,Z,W), recover an axial
center z0 from its two endpoints, and radius R from the first endpoint.
The five degree-four Bernstein coefficients of
X²+(Z-z0 W)²-R²W² must all have a roundoff-sized outward interval bound;
divide by the positive denominator lower bound and R to bound a radial
deviation. Refuse a materially noncircular or ill-conditioned stored curve.
This is a numerical certificate of the original chart, not symbolic exact
arithmetic on arbitrary binary approximations to a circle. Endpoint tangent
checks and G37 positive axial derivative prove the admitted orientation.

For outward unit lower-line normal n, original joint P and circle origin O,
a rolling center C must satisfy |C-O|=R-rho and n·(C-P)=-rho. Compute both
line/circle intersections, admit exactly one whose two original contact
stations lie strictly inside their respective source spans, with positive
radius and convex turn. The contact points are C+rho*n and
O+R*(C-O)/(R-rho). The fillet meridian is a rational quadratic with tangent
intersection middle point C+rho*(n+ns)/(1+n·ns), weight
sqrt((1+n·ns)/2). The entire rolling disk lies inside the original circle
and lower halfplane by the internal offset construction. Positive product
weights and strict axial controls, inherited original quadrant support
and disjoint axial station intervals establish a bounded embedded closed
shell; actual source paired lift and measured G1 guards remain unchanged.
The spherical upper original parameter is inverted using a bracketed
monotone solve on its actual chart, never reconstructed from a sample fit.
The same C50 exact four-quadrant emission, protected IDs, whole-seam bound,
normal lower bound and analytic native mass checks are retained.

Canonical independent fixture: cylinder radius 4, z from 0 to 3; actual
R=5 meridian circle from (4,3) to (3,4), quadratic middle (25/7,25/7),
weight sqrt(.98). Fillet radius .25. Independent actual OCCT original
line+arc wire revolution / selected native shoulder circle validated
before the Rust test run: genuine valid one solid, default volume
190.570787058863 mm³ and area185.19812644670949 mm² versus independent
physical analytic190.57079068758941 mm³ and185.19812805020371 mm².
The separately explicit tight provider call yields absolute mass gaps
4.81861661683e-10 mm³ and1.76783032657e-10 mm². This is fixture-only
evidence with zero native landmarks, not native parity.

Native tests staged: actual canonical closed solid with independent Simpson
volume/area, original supports, rolling section and 64 provider landmarks;
permuted translated larger original cone+same spherical meridian with
reversed selection; materially perturbed original rational weight,
collapsed radius, concave orientation and wrong rim refuse. Existing
C50 tests remain unchanged. No formal benchmark criteria changed.

## Actual focused checkpoint
Pinned Rust 1.101.0 actual exact-C50 copied test baseline cargo check
fails E0432 (the previous native API does not exist). Actual C51 focused
native test target passed 4/4 serial, including original translated
cone/sphere and canonical cylinder/sphere solid, no ignored tests.
Canonical native V=190.57079068751431805 mm³,
A=185.19812805015158119 mm²; analytic gaps7.51e-11 and5.21e-11.
Both closed shells 14 faces,28 edges,16 vertices, genus0. All native
whole-seam, original surface identity and G1 guards passed; actual
64 canonical native rolling landmarks were emitted.

Actual provider on the same original line plus arc and selected shoulder:
ordinary default result **RED** at unchanged prospective1e-6 mm boundary
target: max landmark gap1.72951518964e-5 mm; mass V/A gaps3.62865131365e-6
mm³ and1.60344208666e-6 mm². Raw mode exits1.
Separately explicit tighter provider parameters
(Tang,Tesp,T2d,TApp3d,TolApp2d,Fleche)=(1e-8,1e-8,1e-8,1e-8,1e-8,1e-6),
same original geometry and selected radius: **PASS** genuine valid solid,
all64 landmarks max3.98787531909e-10 mm, V/A gaps4.06771505368e-10 mm³/
1.24657617562e-10 mm². Tight mode reports both raw and tight evidence;
this does not close ordinary provider parity. Existing C50 or frozen
comparison criteria not changed. Retained C50 tests and full strict
all-target lint remain pending on this exact source checkpoint.

## Final local retained and strict checkpoint
Actual eight retained targets (original C50, G37 capped and rational
revolves, cylinder/frustum, circular rim, solid fillet, box corner, linear
rolling) all18/18 passed on pinned1.101. Focused4 + retained18 =22/22;
cargo fmt --check and cargo clippy --all-targets -- -D warnings passed.
Evidence logs: focused, retained, strict, raw default, explicit tight.
The dedicated source gate extends the original C50 workflow with a separate
nonlinear job and retains the old C50 job unchanged. No new scoring rule.
