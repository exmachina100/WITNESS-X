# WX-K100 benchmark protocol v0.1

Scope and category weights are fixed by PLAN.md owner-approved commit
14ecf124ffa8360177a16afcde417c3cb3ecb773. This is an initial harness,
not the complete acceptance suite. No aggregate score is assigned.

| Category | Weight | Initial native evidence | Comparative status |
|---|---:|---|---|
| Mathematical accuracy | 10 | ACC-001 rational cylinder; analytic radius, axial, tangency and curvature residuals | untested |
| Surface continuity/fairness | 15 | existing sampled G0–G3 regressions | untested |
| Topology | 15 | bounded trim and hole validation | untested |
| Booleans | 10 | general solid Boolean suite not implemented | unsupported |
| Blending/offsetting/trimming | 10 | admitted trim fixtures; blending and offsets untested | untested |
| Performance | 10 | ACC-001 latency; existing connected graph benchmarks | untested |
| Numerical stability | 10 | typed rejection and regression tests | untested |
| Design intent/constraints | 10 | protected poles, seam residuals, revision-safe edits | untested |
| Interoperability | 5 | WXNS; STEP not implemented | untested |
| Memory/scalability | 5 | process peak RSS for ACC-001; bounded graph tests | untested |

## ACC-001 fixed public fixture
Exact rational quarter cylinder, radius 100 mm, axial length 200 mm,
degree (2,1), native domains [0,1] x [0,1], clamped knots, row-major poles
at each axial endpoint: (100,0,z), (100,100,z), (0,100,z). Weights
(1,1/sqrt(2),1) at both rows. Evaluate 32 x 32 uniform parameter samples
including boundaries. Verify radial and axial error <= 1e-8 mm,
radial dot angular tangent magnitude <= 1e-8 mm^2 per unit parameter,
absolute principal curvature magnitudes {0,0.01} within 1e-8 inverse mm.
All 13 trials must be correct; report median/p95 of 10 measured batches
after three warmups. Each batch includes evaluation through order 3,
differential analysis and correctness checks. Compare only identical
operations and sampling, with matched hardware and version. Linux process
peak RSS is whole-process memory, not allocation-only kernel memory.
No speed credit for failed geometry. The synthetic case is not an
automotive Class-A benchmark or a representative commercial kernel workload.

Run cargo run --release --example wx_k100. CI records commit, rustc,
CPU, native residuals and timing, and /usr/bin/time -v process RSS.
Competitor adapters need identical fixtures and legally authorized access.
No scoring, ranking, or claim of Parasolid superiority before matched
comparative runs. Preserve all fifteen design-intelligence objectives;
WX-D100 requires a separate frozen measurable suite and weights.

## TOP-001 fixed public topology fixture

Unit native UV domain. Outer boundary is the concave U polygon with vertices
(0.125,0.125), (0.875,0.125), (0.875,0.875), (0.625,0.875),
(0.625,0.375), (0.375,0.375), (0.375,0.875), (0.125,0.875).
Subtract a circular hole centered at (0.25,0.5625), radius 0.0625, represented
by four rational quadratic quarter circles with weights (1,1/sqrt(2),1).
Classification is on the actual rational curves, not a tessellated polygon.
Compare every point of a 64 x 64 midpoint grid against the independent
rectangle/notch/disk analytic predicate; separately check four circle
cardinal points are on the boundary. All trials must pass, with no
mismatches. Measure admission and classification separately using three
warmups and ten measured trials; report median/p95 and whole-process RSS.
Run cargo run --release --example wx_k100_topology.
This is a restricted planar UV topology fixture, not a 3D B-rep Boolean
or general curved intersection benchmark. Competitor results remain untested.

## PERF-001 fixed guarded connected editing fixture

Use the existing public planar graph fixture from examples/trim_benchmark.rs:
5 x 4 bicubic patches, each 100 x 100 mm, 320 poles, 31 C2 edge joins and 68
protected perimeter poles. For each of 13 trials (3 warmups, 10 measured),
lift the shared interior-edge midpoint on patch 7 by 2, 3 or 4 mm, in cyclic
order. Require projected-normal bounds in the +Z direction on all 20
supports throughout preview and commit. Assert the transferred point and
every protected pole are within 1e-8 mm, seam/edit residuals <= 1e-8,
nonmutating preview, identical prepared/cold candidates, exact undo, and
factor reuse for the identical ordered layout. Report cold preview, commit,
undo, warm preview and repeated preparation separately, median/p95, with
whole-process peak RSS and hardware/toolchain identity. A failed assertion
invalidates timing credit. Run cargo run --release --example trim_benchmark
-- --guarded-graph. The unguarded original fixture remains available;
compare only the same guard semantics on matched hardware. This is a
native-kernel fixture, not measured application frame rate, and not a
competitive ranking.

## INT-001 fixed public rational intersection fixture

Quadratic rational Bezier curve with native unit domain, poles (0,0.59375),
(0.5,0.1875),(1,0.59375), weights (1,0.5,1). The infinite horizontal UV
lines have height h = 0.475 + 0.09*i/63 for i=0..63. Independently,
the rational ordinate is (0.59375-t+t^2)/(1-t+t^2), so two simple
roots are (1 +/- sqrt(1-4*(0.59375-h)/(1-h)))/2.
Require exactly two ordered brackets per line containing the analytic
roots, each width <= 1e-10 in normalized parameter. Separately validate
strict opposite endpoint signs on the original rational curve in the
solver; reject coincidence, endpoint ambiguity and unresolved tangency.
Report 64 lines/128 roots per trial, max bracket width and midpoint
parameter error, median/p95 across ten trials after three warmups,
hardware/toolchain and whole-process RSS. Timing includes reference
validation. Run cargo run --release --example wx_k100_intersections.
This is a bounded floating-point simple curve-line intersection fixture,
not general curve-curve or surface-surface intersection, exact interval
arithmetic, Boolean topology construction, or competitive ranking.

## INT-002 fixed public matched curve-pair and finite-edge fixture

Both rational graphs use degree 2, unit native domain, X control coordinates
(0,0.5,1) and weights (1,0.5,1). A has ordinates
(0.71875,0.4375,0.96875); B has ordinates (0.125+h,0.25+h,0.375+h)
where h=0.46875+i/1024 for i=0..63. The homogeneous difference reduces to
the INT-001 analytic root formula. Require two ordered brackets containing
both analytic roots with width <=1e-10. Separately evaluate the INT-001
curve against finite segments from (0.0625+i/4096,0.5) to
(0.375+i/4096,0.5). Require exactly one hit, containing curve parameter
0.25 and segment parameter (5/26-lo)/(hi-lo), segment width <=1e-8.
Measure graph pairs and edge pairs separately, each 64 per trial, three
warmups and ten measured trials. Report median/p95, maximum widths,
whole-process RSS, hardware and toolchain. No speed credit for failure.
Run cargo run --release --example wx_k100_curve_pairs.
This measures matched monotone rational graphs and finite UV line
segments only; no general curve-curve intersection or Boolean topology
construction, no certified interval arithmetic, no comparative ranking.

## INT-003 fixed public rational iso-plane fixture

Use the ACC-001 cylinder (radius 100 mm, length 200 mm), but with native
U domain [2,4], V domain [-3,5], and insert one U knot at 2.5 without
changing shape. For i=0..63 fix v=-3+8*(i+0.5)/64 and intersect the
U-isoparametric curve with the plane x=10+70*i/63. Require exactly one
native parameter bracket of width <=2e-10. Its midpoint evaluated on
the original surface must agree componentwise to 1e-8 mm with
(x,sqrt(10000-x*x),25*(v+3)). The solver independently checks opposite
signs at the native bracket endpoints. Timing includes extraction,
refinement, isolation and independent midpoint validation. Report
median/p95 of ten trials after three warmups, maximum residual,
bracket width, hardware/toolchain and process RSS. Run
cargo run --release --example wx_k100_surface_plane.
This is isoparametric curve-plane isolation, not complete surface-plane
intersection tracing, arbitrary surface-surface intersection or Boolean
construction. Roots at knot/endpoint contacts, coincidences and
unresolved tangencies fail closed. Competitor comparison remains untested.

## INT-004 fixed continuous plane-section fixture

Bilinear surface S(u,v)=(10u,10v,10u+5v+5uv), unit domains and weights.
Plane z=8 mm, varying U, projected-normal guard +Z. Strict edge signs
and monotone homogeneous plane numerator establish a unique root for
every v. Evaluate at v=i/128 for i=0..128, including endpoints.
Independent section x=10(8-5v)/(10+5v), y=10v, z=8. Its first three
x derivatives are -900/d^2, 9000/d^3 and -135000/d^4, d=10+5v;
all z derivatives vanish and only the first y derivative is nonzero.
Require componentwise XYZ jet residual <=1e-8 in the native unit
parameter and plane residual <=1e-8 mm. Report per-order maximum
residual, median/p95 over ten trials after three warmups, and process RSS.
Timing includes evaluation and reference validation, excludes admission.
Run cargo run --release --example wx_k100_plane_section.
The admitted graph is continuous across the full fixed domain, with
C1 support knots; higher derivatives at interior knots are one-sided.
Admission is conservative floating-point, not interval certification.
No closed loops, branching, tangential or arbitrary surface-plane
intersection construction, no competitor comparison.

## INT-005 fixed public matched nonplanar surface fixture

Unit domains and weights. A(u,v)=(10u,10v,10u+5v+5uv);
B(u,v)=(10u,10v,8+2v+2uv). Common UV section u=(8-3v)/(10+3v).
For v=i/128, i=0..128, require matching XYZ jets through order three,
maximum position gap, maximum native jet gap and independent x-jet
and z-position error <=1e-8. Analytic u derivatives are
-54/d^2, 324/d^3, -2916/d^4 with d=10+3v.
Report median/p95 across ten trials after three warmups, process RSS,
hardware/toolchain and residuals; timing excludes admission.
Run cargo run --release --example wx_k100_surface_pair.
Restricted common-UV graphs, not arbitrary surface intersections.

## TOP-002 fixed public affine face partition fixture

Use INT-005 surfaces with B reparameterized to native axes [-3,5],
[2,4], so B UV=(5-8v,2+2u). Preserve the same geometric supports.
For a 32x32 midpoint grid in A, compare both original surface
classifications against analytic u=(8-3v)/(10+3v). The lower/upper
orientation is A's varying parameter for both faces. Boundary band
is 1e-12 normalized parameter and must independently agree with the
world-space section to 1e-8 mm. Independently test 33 section boundary
samples, accepted and rejected side evaluations on original supports.
Require zero classification mismatches; measure 2048 classifications
per trial, three warmups and ten measured trials, excluding admission
and the separate boundary tests from timing. Report median/p95,
maximum boundary gap, RSS and hardware/toolchain.
Run cargo run --release --example wx_k100_face_partition.
This is an implicit logical face partition, not exported trim topology,
closed B-rep, general Boolean operation or competitor ranking.

## BOOL-001 fixed orthogonal solid Boolean fixture

For i=0..63 translate all boxes by (4i,0,0) mm. Use cubes A=[0,2]^3
and B=[1,3]^3 mm before translation. Require regularized union volume
15 mm^3, area 42 mm^2; intersection volume 1, area 6; A minus B volume
7, area 24. Each result has one connected material body and one closed
boundary shell. Test classification at translated (1.5,1.5,1.5).
Separately subtract [1,2]^3 from [0,3]^3: volume 26, area 60,
one material body, two boundary shells, cavity center outside.
All 256 Boolean operations per trial must satisfy independent analytic
references with zero mismatches. Timing includes input construction,
Boolean grid construction, oriented boundary extraction, manifold
validation and reference checks. Report median/p95, three warmups,
ten measured trials, whole-process RSS and hardware/toolchain.
Run cargo run --release --example wx_k100_orthogonal_boolean.
Exact-coordinate orthogonal regularized cells, not arbitrary curved
B-rep operations or interval-certified measure arithmetic. No speed
credit for invalid geometry. Competitor comparison untested.

## TOP-003 fixed native solid topology and exchange fixture

Translate a 3 mm cube by (4i,0,0), i=0..63, and subtract the concentric
1 mm cube. Compact redundant cuts, extract indexed boundary topology,
validate two genus-zero shells with signed volumes -1 and 27 mm^3,
volume 26 mm^3, area 60 mm^2, centroid (4i+1.5,1.5,1.5) mm, and occupied
bounds. Encode the exact native WXOS v1 cell representation and decode;
require identical solid, encoded bytes and topology. Also union a
contained [0.5,2.5]^3 cube with the outer cube and require exact equality
after compaction. All 64 fixtures per trial must pass; ten measured
trials after three warmups. Measure full construction, compaction,
topology, centroid, exchange and independent checks, not isolated
encoding throughput. Report median/p95, total exchange bytes, peak RSS
and hardware/toolchain. Run cargo run --release --example
wx_k100_solid_topology. WXOS is a bounded native research format,
not STEP. No competitor results.

## INTENT-001 fixed guarded solid editing fixture

For i=0..31 translate by (8i,0,0) mm. Initial solid [0,4]^3 minus
[1,2]^3 clearance; protect [0,1]^3 material and [1,2]^3 empty volume.
Preview subtracting [2.5,3.5]^3, independently require original volume
63 and candidate 62 mm^3, three closed shells, exact nonmutating preview.
Create a competing proposal and a revision-bound face reference; commit
must cold-replay identical geometry and reject the stale proposal and
face reference. Attempt protected-material removal and clearance filling;
both must fail without mutation. Undo restores initial snapshot; redo
restores candidate; revision 3. Require zero mismatches and violations.
Measure 32 complete document workflows including construction, validation,
two previews, commit, rejected operations, undo and redo per trial,
ten measured trials after three warmups. Report median/p95, RSS and
hardware/toolchain. Run cargo run --release --example wx_k100_guarded_solid.
Protection is exact regularized orthogonal material containment and
positive-volume clearance exclusion, not a general curved collision or
production adapter. Contact-only clearance is allowed. No competitor runs.

## CONT-001 fixed local continuity and offset fixture
ACC-001 cylinder radius 100 mm, length 200 mm; 128 evenly spaced U
samples at v=0.5. Compare each exact jet to itself at orders 0–3,
require zero requested residuals and absent higher metrics. Evaluate
normal offsets -20 and +25 mm, radius 80/125 mm, principal curvatures
-1/radius and zero, z=100 mm. Radial and axial residual <=1e-8 mm,
principal error <=1e-12 inverse mm. Three warmups, ten timed trials;
timing includes evaluation/reference checks. Report median/p95/RSS.
Local offsets only; no offset reconstruction or competitor scores.

## EVAL-001 ordered evaluation and exact rational extraction fixture
Use quadratic axes U knots [2,2,2,3,4,4,4], V knots [-3,-3,-3,1,5,5,5],
poles (10i,5j,ij), weights 1+0.125(i+j), i,j=0..3. Extract four
native Bezier cells, split at U=2.75, restrict to [2.25,3.75] x [-1,3],
and contract U-isocurve at V=0.5. For i=0..127 sample
u=2.25+1.5(i+0.5)/128, v=-1+4((37i mod 128)+0.5)/128.
Require identical requested-order entries and zero unrequested entries;
each extracted surface and isocurve jet must agree with original
native surface jet through total order 3 to 1e-8 per component
(in native parameter derivative units). This is an invariance
reference, not an independent external kernel or analytic ground truth.
Measure extraction and all evaluations/reference comparisons together
over ten trials after three warmups. Record median/p95, maximum error
and RSS. No fitting, no claim of global regularity, no competitor score.
Run cargo run --release --example wx_k100_ordered_extraction.

## REFINE-001 affine correspondence and reconstructible rational simplification fixture
Quadratic single-span U [2,4], V [-3,5], poles (10i,5j,ij), weights
1+0.125(i+j), i,j=0..2. Insert U=3 twice and V=1 once, then remove
in reverse order. Validate cumulative reinserted coefficient-space world
bound <=1e-8 mm and the simplified support against original compatible
basis. Map to [10,14] x [20,24] for all eight signed permutations. Sample
u=2+2(i+0.5)/16, v=-3+8((7i mod 16)+0.5)/16, i=0..15; pull back mapped
jets to native source coordinates, require each component error <=1e-8.
Check positive-weight hull bounds and directional range. Three warmups,
ten measured trials; report maximum world bound, native jet error,
median/p95 and RSS. Includes construction, removal, mapping, evaluations
and comparisons. Reference is original surface, not another kernel.
Floating-point sufficient bounds, not interval certification. No competitor score.
Run cargo run --release --example wx_k100_parameter_simplification.

## MAP-001 fixed nonlinear rational graph correspondence fixture
Both unit-domain bilinear supports have poles (10i,10j,10i+20j),
i,j=0..1. A has unit weights, B weights 0.5 at i=0 and 1 at i=1.
The exact map from A to B is (u/(2-u),v). The first three u derivatives
of target U are 2/(2-u)^2, 4/(2-u)^3, 12/(2-u)^4. Evaluate at
u=(i+0.5)/64, v=((37i mod 64)+0.5)/64, i=0..63. Require map
derivative component errors <=1e-8, original and composed target
XYZ jets through total order 3 within 1e-8 per component, projected
position residual <=1e-8 mm. Measure 64 full mapped-jet evaluations
and analytic comparisons per trial, excluding graph admission.
Ten measured trials after three warmups; report median/p95, maximum
map and jet deviations, projected residual, process RSS and toolchain.
Run cargo run --release --example wx_k100_nonlinear_correspondence.
This tests a sufficient rectangular graph class and sampled local
correspondence, not arbitrary nonlinear mapping, global XYZ equality,
interval certification or a production seam-constraint solver.

## INT-006 nonlinear world-graph section fixture
Use two unit-domain bilinear supports with corners at X,Y in {0,10} mm.
A height is z=x+0.1y+0.05xy, weights all one; B height is z=4+0.2y,
weights 0.5 on the low X edge, 1 on the high X edge. The world
intersection is x=(4+0.1y)/(1+0.05y), z=4+0.2y. For d=1+0.05y,
the first three x derivatives are -0.1/d^2, 0.01/d^3, -0.0015/d^4.
At 17 evenly spaced y points including both endpoints require
analytic XYZ jet component residual and independently lifted pair
jet norm gap <=1e-8 through order 3. Measure section evaluations,
native inverse maps, derivative composition and comparisons together,
excluding admission. Three warmups and ten measured trials; report
median/p95, residuals, RSS, hardware and toolchain.
Run cargo run --release --example wx_k100_graph_section.
Admission requires conservative whole-domain slope separation and
opposite edge height hull signs. No arbitrary curved B-rep, global
interval proof, exported trim topology or competitor comparison.

## EXCHANGE-001 fixed native STEP geometry fixture
For i=0..31 use exact rational quarter-cylinder radius r=100+i mm,
length 200 mm, U quadratic clamped [0,1], V linear clamped [-3,5],
poles (r,0,z), (r,r,z), (0,r,z) for z=0,200; weights 1,1/sqrt(2),1.
Export selected geometry-level AP242 Part 21 data, parse, validate
dependencies and assigned mm units, re-import the native surface.
Require exact native knot/control/normalized-weight equality and
byte-identical deterministic re-export. At 33 evenly spaced U points
including endpoints, V=1, require identical native jets, analytic radial
and axial residual <=1e-8 mm, principal curvature error <=1e-12/mm.
32 round trips and 1056 analytic samples per trial, three warmups and
ten measured trials, timing includes construction/export/parse/import
and comparisons; record median/p95, bytes, peak RSS and toolchain.
Run cargo run --release --example wx_k100_step_geometry.
The geometry-only exporter uses a fixed epoch header timestamp for
reproducibility, unknown closure/self-intersection flags rather than
guessed classifications, and explicit mm context. ASCII string escapes
other than doubled apostrophes are retained as raw text, not decoded.
Part 21 and schema names are a restricted profile, not AP conformance.
No B-rep topology, pcurves, colours/layers, assemblies, external CAD
round-trip or authorized automotive fixture claim. No competitor score.

## EXCHANGE-002 elementary STEP geometry and oriented edge fixture
32 synthetic Part 21 files, i=0..31, mm units, analytic cylinder radius
100+i mm with identity placement, and a closed 6/8/10 mm triangular
edge loop with original shared vertex IDs. The last edge uses a reversed
ORIENTED_EDGE. Parse, translate, validate edge endpoint geometry against
1e-8 mm, check ID closure and evaluate the three normalized oriented
edge jets at s=0.5, requiring second derivatives zero and analytic
perimeter 24 mm within 1e-8. Evaluate the cylinder at 33 evenly spaced
angles [0,2pi] at z=15 mm, require radial error <=1e-8 mm and principal
curvature error <=1e-12 inverse mm. 1056 cylinder samples and 96 edge
evaluations per trial, 3 warmups/10 measured. Timing includes fixture
construction, parsing, translation, topology admission and reference
checks. Report median/p95, residuals, memory and hardware/toolchain.
Run cargo run --release --example wx_k100_step_analytic_edges.
Native analytic API uses mm and radians; STEP LINE keeps dimensionless
parameter relative to VECTOR magnitude. Cone semi-angle import requires
unambiguous SI radians. Full-domain spline edges and nonperiodic lines
only; periodic conic edges are unsupported. Closed loops here are
combinatorial, not trimmed faces or geometric self-intersection proof.
No external CAD or competitor comparison.

## EXCHANGE-003 deterministic native box B-rep fixture
32 boxes i=0..31, bounds [4i,-1,2] to [4i+2,2,6] mm.
Export the native box as STEP advanced faces with exact straight
edges and shared vertex identities, closed shell and manifold solid
B-rep; validate the generated document by native reimport. Separately
parse the result, require 6 faces, 12 edges, 8 vertices, exact canonical
solid equality, byte-identical deterministic re-export, analytic
area 52 mm^2, volume 24 mm^3 and correct interior/exterior point
classification. Fixed area and volume absolute residual <=1e-8
in their respective units. 32 round trips per trial, 3 warmups/10
measured trials; timing includes exporter self-validation, separate
import, shell checks and re-export. Report mismatches, bytes,
median/p95, residuals, RSS, toolchain and hardware.
Run cargo run --release --example wx_k100_step_boxes.
This is an axis-aligned box-only B-rep profile and same-kernel
round-trip, not general embedded closed-shell validation or
external CAD interoperability. No product metadata or AP conformance
claim, no proximity welding or healing. Explicit pcurves are admitted
only for planar affine LINE correspondence (tested separately).

## EXCHANGE-004 orthogonal solid boundary exchange
Eight translations x=10i, i=0..7, of three exact orthogonal solids:
L-section union of [x,0,0]–[x+4,2,2] and [x,2,0]–[x+2,4,2];
through-hole difference of a 4 mm cube and [x+1,1,-1]–[x+3,3,5];
enclosed cavity difference of the same cube and [x+1,1,1]–[x+3,3,3].
Analytic area/volume pairs: (56 mm^2,24 mm^3), (120,48), (120,56).
Require one body, shell counts 1/1/2, summed genus 0/1/0, respectively.
Export native canonical rectangular faces with shared edge/vertex IDs,
parse, reconstruct signed grid occupancy, independently verify complete
oriented boundary tiles and native manifold topology, compare exact
canonical native geometry, and re-export byte-identically. Require
analytic area/volume residuals <=1e-8 in respective units and interior/
exterior classification. 24 solid round trips per trial, three warmups/
ten measured trials. Includes Boolean construction, export self-validation,
separate import and re-export. Report faces, bytes, median/p95, RSS,
area/volume residuals, hardware/toolchain. Run:
cargo run --release --example wx_k100_step_orthogonal
Bounded axis-aligned rectangle-patch profile only; enclosed voids use
BREP_WITH_VOIDS and ORIENTED_CLOSED_SHELL(.F.). No curved/oblique solid
claim, no external CAD or competitor comparison.

## EXCHANGE-005 rational STEP pcurve composition
Single bilinear nonplanar support S(u,v)=(10u,10v,4uv) mm on [0,1]^2.
Explicit rational linear pcurve with UV poles (0,0),(1,1), weights
(0.5,1), native domain [2,4]. Independent STEP 3D rational quadratic
edge with poles (0,0,0),(5,5,0),(10,10,4), weights (0.25,0.5,1),
native domain [-3,5]. Normalized topological fraction t in [0,1];
analytic r=2t/(1+t), world curve (10r,10r,4r^2). Compare derivatives
through order three at 33 evenly spaced points, including endpoints.
Require full-interval homogeneous Bernstein positional bound <=1e-8 mm,
individual jet components and independently lifted curve gaps <=1e-8
in the respective derivative units. Preserve original support and edge
IDs and verify composed degree two. 16 parses/admissions and 528
analytic evaluations per trial; three warmups/ten measured trials.
Report maximum positional bound, jet residual, median/p95 and RSS,
hardware/toolchain. Run cargo run --release --example
wx_k100_step_rational_pcurve.
Bounded positive-weight single-span rational profile, sufficient
rectangular graph admission and floating-point (not outward-rounded
interval) composition. Derivative correspondence is checked on requested
evaluations rather than globally bounded. Trimmed faces and hole
admission have separate regressions. No curved solid, general STEP
conformance or external CAD/competitor claim.

## EXCHANGE-006 multi-span STEP pcurve composition
Single nonplanar graph S(u,v)=(10u,10v,4uv) mm, represented by
quadratic U and V axes with simple interior knot 0.5 and Greville
coordinates [0,0.25,0.75,1]. Native UV linear spline with one
interior knot at normalized 0.25, domain [2,4]; independent XYZ
quadratic spline with simple knot at normalized 0.75, domain [-3,5].
Both describe the diagonal u=v=t in normalized topological fraction.
Require exact four-interval inventory [0,0.25,0.5,0.75,1], composed
degree four, whole-interval guarded Bernstein position bound <=1e-8 mm,
and independent analytic third-order jet components of
(10t,10t,4t^2) within 1e-8 in respective units. 16 imports,
64 intervals and 528 evaluations per trial; three warmups and ten
measured trials. Report maximum bound/error, median/p95, peak RSS,
hardware/toolchain. Run cargo run --release --example
wx_k100_step_multispan_pcurve.
Bounded C1 projected graph, clamped nonperiodic UV degree <=3 and
world spline degree <=12, exact knot roundtrip and representable
monotone crossing splits. No approximate snapping or general
interval certificate; original native one-sided derivative convention.
No curved shell/solid or external CAD/competitor claim.

## EXCHANGE-007 mixed planar/NURBS STEP shell and seam diagnostics
Use the fixed synthetic fixture tests/fixtures/mixed_shell.stp, with
two nonplanar graph faces S1=(10u,10v,4uv), S2=(10u,10v,4uv+2(u-v))
and one adjoining planar face z=0. The shared diagonal rational curve
u=v=2t/(1+t) is represented independently in 3D and on both supports.
The second shared edge is straight from (0,0,0) to (10,0,0) and has
both planar 2D LINE and NURBS UV spline pcurves. Require 3 faces,
8 unique edges, 6 vertices, one directed six-edge boundary cycle,
Euler characteristic 1 and genus 0; enclosure explicitly unverified.
For each of two shared edges, evaluate 33 normalized fractions including
endpoints, compare independent original-support jets through order 3,
and compare normal angle to analytic references: atan(0.4t) on the
straight seam, angle between (-4r,-4r,10) and (-4r-2,-4r+2,10) on
the rational diagonal, r=2t/(1+t). Require summed positional bounds,
sampled position and jet residuals <=2e-8 in respective units, with
individual edge admission unchanged at <=1e-8 mm. Normal angle error
<=1e-8 degrees. Sharp creases are intentionally permitted; no claim of
global G1/G2/G3 continuity or derivative certification.
16 parses/admissions, 48 faces, 32 shared edges, 1056 seam reports per
trial; 3 warmups/10 measured trials. Record maximum bounds, gaps,
normal-angle error, median/p95, peak RSS, hardware/toolchain.
Run cargo run --release --example wx_k100_step_mixed_shell.
Combinatorial orientable shell validation, not an embedded-manifold
or solid enclosure proof. No external CAD or competitor comparison.

## EXCHANGE-008 — selected mixed STEP geometry round trip

Use tests/fixtures/mixed_shell.stp. Per trial parse 16 times and export
the source shell #122 and a two-face selection (#121 and #108) separately.
Reparse both outputs, re-export in reverse selection order and require
byte identity. Require shell and individual face equality, omission of
the unselected shell and face #114 in the subset, and exact retained
entity equality. Compare 33 samples on each shared seam through order
three against the original and require zero change in measured jet gaps
and angles. Require absolute position gap <=2e-8 mm. Report bytes per
trial, median and nearest-rank p95 over ten trials after three warmups,
process peak RSS, CPU and toolchain. Run cargo run --release --example
wx_k100_step_selection. This measures same-kernel selected source
geometry exchange. External CAD, edited geometry, product metadata
and solid enclosure are outside this fixture.

## BOUNDARY-MIX001 mixed continuity on one native patch

Forty polynomial panel fills from one analytic quadratic height field and
an interior seed perturbation. Four immutable neighboring panels per fill;
cyclic permutation of orders G2/G1/G0/G1, including all four edge
orientations. Require order-specific reported residuals at 33 stations per
edge, no silent order change, distance <=1e-8 mm, G1 <=0.1 degrees,
G2 shape operator gap <=1e-7. Forty simultaneous solves, 160 edges/5280
station evaluations per trial, three warmups and ten measured trials.
Report only actual test scope, no arbitrary trim/parity claim.

## BOUNDARY-SP001 native spatial closed-loop construction

Forty rational spatial closed outlines with varying radii and height profiles,
nonuniform native knot spans and alternating source orientation. Real rational
ring supports preserve each native boundary span; exact radially trimmed
planar cap joins the ring G2 where admitted. Independently sample original
curve and native patch positions, ring-to-cap continuity and cap containment.
Report regular ring count, samples, maximum gaps, angle, curvature residual,
median and p95; three warmups and ten trials. General non-star-shaped
projections and ring-spoke G2 are outside this fixture.

## BOUNDARY-V001 protected interior curve constraints

Native protected tensor patches, full/partial mapped U/V source guides
and independent coefficient-bound/point/tangent validation. Actual guide
data and options are documented in [native guides](x04-native-guides.md).
Report observed distance, angle, protected displacement and time for the
documented release example. This is not arbitrary guide projection.

## BOUNDARY-T001 trimmed-edge native neighbor continuity

Forty actual G1/G2 edge matches, 1,320 original source trim stations per
trial, three warmups and ten measured trials. Exact native rational pcurve
pullback supports an admitted single knot rectangle with a constant UV
transverse offset; source geometry is immutable, candidate boundary is
locked, and original pcurve/source jets are evaluated independently.
Record maximum position, angle and shape-operator errors. No general
multi-cell curved pcurve or automatic nonlinear correspondence claim.

## INT-TRACE001 paired native surface intersection tracing
Forty native positive-weight rational curved sheet / transverse plane
pairs, arbitrary axis orientation rotations, unequal native domains,
swaps and reversals. Starting from admitted nearby seeds, correct and
trace in both original UV domains at fixed normalized gauge progression.
At every output station independently re-evaluate originals with
distance <=1e-8 mm and analytic transverse coordinate. Report stations,
maximum residual and minimum column-normalized gauge determinant, median
and p95 of ten measured trials after three warmups. This is a local
known-seed station trace, not guaranteed all branches, closed loops,
continuous trim curve approximation or global intersection certification.

## INT-SEED001 automatic native paired UV seed discovery

40 analytic paraboloid/plane intersection circles of varying radii,
different native domains and three world orientations. No source UV
seed is supplied. Use exact subdivision for conservative candidates,
then bounded local native corrector per candidate. Independently
re-evaluate both supports; require valid regular seeds in each quadrant,
distance <=1e-8 mm and analytic circle equation <=1e-8. Report actual
seed count, candidate/unresolved leaves, corrective attempts, maximum
gap and minimum acute crossing angle; three warmups/ten timed trials.
No all-branch or closed-loop continuation claim.

## INT-LOOP001 regular closed paired UV intersection continuation
Forty analytic paraboloid/plane intersection circles of varying radii,
different native domains and three world-axis orientations, no user
supplied UV seed. Invoke actual automatic seed discovery and subsequent
four-dimensional pseudo-arclength continuation across native parameter
turns, with independent native residual and oriented winding check.
Require numerical full loop: maximum normalized paired UV closure gap
<=1e-7, world closure <=1e-8 mm on both supports, matching tangent
orientation and source point gap <=1e-8 mm. Report stations, residual,
closure and median/p95 including discovery and native trace, 3 warmups
10 trials. This is a regular numerical loop fixture, not continuous
trim curve certification, all-root discovery or Boolean reconstruction.

## INT-PCURVE001 continuous paired native UV intersection curves
Forty regular analytic closed outlines from actual automatic seeds and
native closed-loop tracing. Construct cubic paired UV Bezier spans with
explicit periodic endpoint selection. Exact homogeneous Bernstein pullback
and positive-denominator coefficient difference bound on source cells,
plus floating margin and independent evaluation of both original supports
at 21 stations per pair. Require exact consecutive endpoint matching and
admitted whole-interval paired lift gap <=0.01 mm. Report span count,
independent stations, bound, sampled residual, closure adjustment, median
and p95 over 10 trials after 3 warmups. Not global all-branch discovery,
Hausdorff error to a true root, arbitrary knot crossing or trim topology.
