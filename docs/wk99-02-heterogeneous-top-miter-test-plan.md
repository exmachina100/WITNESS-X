# WK99-02 — bounded two unequal-radius intersecting top edges

**Test-only; not compiled or implemented.** Exact parent
1236ead2d3f775addf35924c8bb53b5710438af9, tree
f94cfc9a0a0069d5d11234711cbd19e8e37e1bf5. Owner-approved issue #6.
The existing equal-radius top-chain route remains unchanged.

## Scope and physical model

South and east, respectively radius s and e, on the original axis-aligned
40 x 30 x 20 mm closed box. Two independently selected constant radii, not a
continuously variable law, spherical corner or smooth inter-band join. The
two rolling quarter-cylinder supports each meet their original planes G1;
their mutual miter is deliberately G0. All six original planar supports and
face IDs are immutable, bottom face and bottom edge IDs exact. Cover (2,3),
(3,2), a translated (2,3), equal-radius fallback, and invalid atomic refusal.

At local height z, let d(r,z) = 0 for z <= H-r, otherwise
r-sqrt(r^2-(z-H+r)^2). The retained material's horizontal cross-section
is the rectangle [0,A-d(e,z)] x [d(s,z),B], for 0<=z<=H.
This provides an independent exact embedding/positive volume construction:
each rectangle has positive dimensions under radius bounds and is nested
as z increases. Below each respective onset, original side planes are
unchanged. A shared miter curve exists only over H-min(s,e)<=z<=H;
the larger-radius band meets the neighboring unrounded original side
below that height. Include the exact split vertex at smaller-band onset.
No invented additional rounding at the unselected vertical edge.

## Bounded mathematical construction (not yet verified)

Use w=sqrt(H-z), w in [0,sqrt(min(s,e))] for the shared curve. Its world
coordinates are x=A-e+w*sqrt(2e-w^2), y=s-w*sqrt(2s-w^2),
z=H-w^2. This removes the square-root endpoint derivative singularity
at the top. The analytic map is regular along this compact interval:
both radicands >= min(s,e)>0, and at w=0 the x/y derivatives are
nonzero. At lower endpoint w=sqrt(min(s,e)), the z derivative is
nonzero.

Use the existing rational quarter-cylinder support orientation from
src/solid_fillet/box_fillet/top_chain.rs. At each radius r and angle
theta, sin(theta)=(r-w^2)/r, cos(theta)=w*sqrt(2r-w^2)/r and
q=tan(theta/2)=(r-w^2)/(r+w*sqrt(2r-w^2)). Native quarter parameter
t=q/(W+(1-W)q), where W=sqrt(1/2). Axial coordinate is x/A for the
south support and y/B for the east support. Do not reuse the
equal-radius rational cubic miter: in general unequal circles lead
to an intersection not represented by that exact cubic.

If bounded approximation is needed, construct paired trim arcs using
the same subdivided w intervals; certify both UV approximations against
the independent analytic map, directed outward arithmetic including
coefficient roundoff, positive Jacobian bounds and whole-world
lift <= 1e-7 mm using existing source/pcurve validator. Use a fixed
budget, split deterministically, and refuse if unsatisfied. Both
trim approximations must match the actual physical curve, not merely
each other. Preserve monotone parameter order and complete interval
coverage, exact shared endpoint ownership, correct orientation, curve
nonintersection and positive retained widths. Native trim/sewing
predicate remains unchanged. Exact source/trim correspondence and
global region embedding must be proven for admitted bounded family;
sampled stations in the test are diagnostic, not proof.

Potential reusable code: src/solid_fillet/box_fillet/top_chain.rs
(existing supports/topology/equal route), src/intersection (paired native
pcurve certificate), src/trim/free.rs (real retained loop validation),
src/sewing.rs (oriented manifold), src/shell_boolean/measure.rs
(actual boundary mass integration), existing exact interval modules.
No substitute general SSI engine, no third-party runtime dependency.

## Independent mass and surface area

Cross section V=integral_0^H (A-d(e,z))*(B-d(s,z)) dz.
Area is AB+(A-e)(B-s) plus four planar side integrals (south/east
terminate at H-s/H-e), plus two circular band integrals
r*integral_0^(pi/2) (L-d(other,H-r+r*sin(theta))) dtheta.
Split at both onset heights/angular onset. tools/wk99_02_top_miter_reference.py
uses 65-decimal quadrature; diagnostic oracle only, not formal interval
arithmetic. Reference V/A for (2,3): 23909.0966900121160663630888924 /
5123.20157417798060810848661323; (3,2): 23898.3665981819884818438719347 /
5118.90953744592957430079983015. Equal-radius analytic V/A should
also match the original closed-form formulas. Continue original native
strict mass/refusal gates; test absolute residual <1e-6 as previous
top-chain fixture, unchanged native 1e-7 paired lift and 0.1-degree G1.

Compare an actual same-input OCCT variable-per-edge-radius operator
only after native fixture passes. If OCCT differs in corner law/region,
report that instead of labeling the two implementations performance
or geometry peers. External provider is not required to run for this
staged source-only task, and no score or criteria change is implied.

## Test status and future gates

tests/native_heterogeneous_top_miter.rs expects one new bounded native
method fillet_south_east_top_edges_unequal(s,e). It is genuinely absent
at parent; red is pending Rust execution (source absence only). No
production implementation or compile executed. The independent Python
analytic oracle ran; it has no runtime kernel dependency. On future
implementation, proceed red-first, record actual failure, then add
bounded method and prove all restrictions. Preserve existing
native_top_chain_fillet, native_parallel_edge_fillet and native
solid-fillet/STEP handoff, strict Clippy/fmt, all full exact native,
adapter, frozen, Windows/Linux and independent comparison gates before
candidate review. No publication, integration or score until verified.

## Actual isolated local red/first-green checkpoint

The above describes the red-pending preparation; since then, the exact
source-parent release test was executed with Rust1.101 guarded optimized
release and failed exit101, three E0599 missing-method errors. The
additive local module was then implemented and registered. The first
focused release test passed 2/2, 0 failed/ignored, in 0.31 seconds,
including all three admitted radius/translation cases and the old
equal-radius bit-identical result and atomic invalid requests. This is
not full integration or the final strengthened source proof.

The implemented regular common parameter is normalized by sqrt(min radius).
The native UV trim is constructed as paired common-interval cubic Hermite
arcs. Taylor coefficients f^(k)/k! through k=4 are enclosed over each
complete dyadic interval with directed binary64 arithmetic and product,
positive quotient, positive square-root recurrences. The whole error
between analytic UV map and actual cubic is bounded by Hermite's
remainder h^4 sup|f^(4)/4!|/16 plus a rigorous upper bound on the
difference of each actual stored control from the ideal enclosed Hermite
control. Bernstein convexity supplies the latter whole-curve bound.
Each UV control interval remains in [0,1], the control polygons
monotonic in the required coordinates, and shared endpoints deterministic.
The maximum analytic physical bound permitted per accepted side is
2e-8 mm, with conservative world derivative bound L and 16r; the
native original paired pcurve validator independently requires its
unchanged 1e-7 mm bound. Fixed subdivision depth 9, at most 240 arcs.
Separate exact rational partial termination arc meets the original
plane under the smaller band's onset. Actual native trim validation
and closed oriented shell sewing remain unmodified.

A subsequent local proof-hardening revision adds an exact binary64
source-coordinate shift/dimension guard, outward stored rational weight
difference in the true-map physical bound, and explicit invalid/nonfinite
interval rejection. This revision is undergoing independent retained
native checks; the first green above does not certify these later bytes.

Actual OCCT7.8.1.1 comparison ran on the same original box and selected
geometric south/east top edges with independent radii. All three cases
returned one valid solid. Compared with the independent analytic
section oracle, volume residual <=1.415e-7 mm^3, area residual
<=3.331e-8 mm^2 and 195 analytic miter stations maximum provider distance
4.581e-8 mm. This is bounded numerical agreement of the measured
operation, not general commercial kernel parity, scoring, or a proof
that all provider geometry is identical. The provider script and
raw JSON are separate from native runtime.

The hardened native revision passed **12/12 actual tests** across six
release targets (new native heterogeneous case, original top-chain,
parallel-edge, trihedral box corner, native rim and STEP handoff).
Three actual oriented closed outputs each 8F/151E/145V Euler2/genus0,
134 paired native miter arcs per output (bounded original trim cap
retained). Max whole native paired lift 2.0863544360424504e-8 mm;
actual independent sampled paired station gap 1.706880217897879e-9 mm;
analytic section-law station residual 9.20451270758349e-10 mm;
original tangent plane normal angle 2.878709482492758e-13 degrees.
Maximum native volume discrepancy 6.402842700481415e-9 mm^3 and area
6.939444574527442e-10 mm^2 against 65-decimal reference. Old complete
15-mask equal-chain and 15-mask variable parallel-corner results as
well as the previous direct filleted-native STEP roundtrip remain green.
No unverified generic case, broad variable radius, G1/G2/G3 between
the two bands, production deployment, public branch or score claim.
Strict formatting and targeted lint pending; full cumulative gates
and review still mandatory before publication.

Final checkpoint: Rust1.101 strict targeted release Clippy
`--lib --test native_heterogeneous_top_miter -- -D warnings` and native
`cargo fmt --all -- --check` both exit0. All exact source hashes and
native/independent logs retained. Parked local only; cumulative full
native/adapter/WASM/frozen and exact remote Windows/Linux gates have
not been run for this candidate. Do not publish or integrate until the
current exact integration base and cumulative gate schedule permit.
