# X0.4 surface-first construction workstream (owner approved 2026-12-29)

Objective: create a genuine automotive-quality native NURBS panel from
selected boundary edges and guide curves, then constrain and trim it without
moving its neighbours. This is the immediate surface-first priority within
X0.4, not an exit or a replacement of the remaining B-rep and STEP gates.
Keep the existing pure Rust kernel, tests, tolerance rules, research branches,
and production Witness 3D unchanged. Use a distinct temporary feature
candidate, then integrate with the current core lane on exact-SHA evidence.

## Dependency-ordered increments

| Slice | Native result | Exit evidence |
| --- | --- | --- |
| S01 | Four ordered compatible rational edges -> Coons patch in homogeneous coordinates | All four boundaries exact in the admitted representation; 40 rational input fixtures; corner/weight/domain rejection; projected normal guard |
| S02 | Arbitrary admissible knot vectors, degree and orientation, mixed edge directions and rational scaling | Exact refinement/reversal, independent parametric residuals, no implicit resampling |
| S03 | Per-edge G0/G1 against immutable neighboring surfaces | Native seam correspondence (including reversed edges and partial domains), angle <=0.1 deg; exact protected neighbour, infeasible corners rejected |
| S04 | Per-edge G2 then G3 where physically feasible | Curvature and derivative residuals, independent geometric tests, fair result; distinguish C and G continuity; no silent downgrade |
| S05 | Interior guide/section curves and Gordon network | Hard guide adherence <=0.01 mm, compatible intersections, fair free interior, reject incompatible guides |
| S06 | Three-sided and N-sided fills with explicit patch topology | Boundary gap <=0.01 mm, regular multi-patch construction and independently verified seam/corner behavior |
| S07 | Curve projection and surface-surface intersection, paired UV curves, valid arbitrary trimmed loops/holes | Trace both native surfaces <=0.01 mm, explicit tangencies/unresolved branches, trim/untrim/retrim preserving original support |
| S08 | Atomic native creation/edit transaction, independent automotive fixture and app adapter | Stable IDs, source immutability and stale rejection; measured quality, undo/redo, independent edited STEP round trip <=0.001 mm; disposable app proof before production |

For every slice: test-first red, minimal native implementation, strict
Clippy/fmt, Windows/Linux native and independent references, 25 existing
release fixtures plus relevant new fixture. Existing acceptance tolerances
are not relaxed. Forty cases are verified cases, not forty unique features.
Report unsupported cases, no invented Class-A certification or WX-K100
score. Keep general curved intersection and B-rep work coordinated rather
than starting a competing geometry engine.

## S01 mathematical contract

Use four clamped native IsoCurve inputs bottom(vmin), top(vmax),
left(umin), right(umax), with both u curves traveling in +u and both v
curves in +v. Opposite axes must be identical. Corners must coincide
exactly and their homogeneous weights must be compatible under a positive
constant scaling per curve. Build the tensor-product homogeneous Coons
blend H = (1-v)B+vT+(1-u)L+uR - bilinear(corners).
Represent linear blending in the native spline bases by normalized
Greville abscissae. Copy the four boundary control rows/columns exactly
in compatible homogeneous coordinates. Reject nonpositive/nonfinite
result weights and incompatible corners or parameterizations; never
silently substitute a mesh or fitted curve. Use the kernel's conservative
projected-normal guard with an explicit direction; its bounded admission
may reject otherwise regular shapes, and it does not certify all possible
self-intersections. First proof is not general G1/G2 matching, guide fitting,
N-sided fill, or trimmed topology. Use rational arithmetic evaluation with
independent reference fixtures, not sampled reconstruction.

### S01 evidence checkpoint
Expected test-first E0432 (missing boundary module) observed locally on
Rust 1.101.0. Seven focused native tests now pass: forty independent
homogeneous rational cases across five weight patterns and eight scale/
translation combinations, nonuniform multispan boundary preservation,
compatible nonunit corner weight scaling, incompatible cycle rejection,
wrong corner and domain rejection, nonpositive weight rejection and
wrong-normal/collapsed-panel rejection. Original curves remain immutable.
Full suite and release fixture checks pending. BOUNDARY-001 will measure
40 constructions and 3,360 boundary samples per trial using the existing
WX-K100 release workflow. No general exactness claim outside admitted
scope and no G1/G2, guides or trimmed fill yet.

## Owner refinement: prioritize multi-edge fills
User requires more than four selected edges. Bring the S06 multi-patch
foundation forward in parallel with S02, before calling the surfacing
workflow complete. First bounded N-sided proof: 3–32 ordered closed
positive-weight rational curves with convex, straight projected sides
(in 3D the edges may curve out of the projection plane), independently
preserved native parameter halves and shared midpoint-to-center spokes.
Construct one regular tensor-product quadrilateral Coons patch per
corner, no collapsed apex and no mesh. The center is an average of
the original vertices; interior spoke geometry is straight. Every
patch must pass the existing projected-normal guard. Explicitly reject
nonconvex projected loops, gaps, inconsistent orientations, invalid
weights, or unsupported general projected curvature. Spokes are G0
geometrically, not a G1/G2 or general N-sided fairness claim.
A later slice must generalize loop decomposition, arbitrary curved
projected boundaries, neighboring-face continuity and guide constraints.

### S01 exact remote evidence
Candidate c240c1da606c0d3b37c962041c06ad2b177051d5 passed
[Geometry CI](https://github.com/exmachina100/WITNESS-X/actions/runs/52435046847)
and [26 release fixtures](https://github.com/exmachina100/WITNESS-X/actions/runs/52435046823);
promoted without force to the integration lane. BOUNDARY-001: 40 patches,
3,360 boundary samples, max gap 3.580361673049e-15 mm, minimum projected
normal bound 27.53422222219, median 1.373012 ms, p95 1.445067 ms on the
documented synthetic runner.

### S06a bounded multi-edge corner fan
Expected E0432 on the missing fill_n_sided API observed locally. Five
focused tests pass, including forty rational nonplanar boundary loops
(3, 5, 6, 8, 12 edges), 32-edge case, mixed degree and native domains,
source immutability, original half-edge evaluation, shared spokes,
open/wrong-orientation/self-crossing/nonstraight-projection rejection.
The new BOUNDARY-N001 release example measures 40 loops, 272 patches,
17,136 native boundary/spoke checks per trial. Full CI pending.
No general concave or curved projected boundary, G1/G2 junction, trim
or fairness claim. Retain precise per-patch topology and no source
mutation. Next generalize the side admission and smooth internal seams
without replacing the exact native boundaries.

## Owner refinement: hole closure first, optional usable quad layouts
Keep boundary closure independent of the optional topology suggestion.
A base fill should try the admitted convex fan first and fall back to a
native concave simple-loop decomposition when the convex fan is not
applicable. For the current projected-straight rational edge scope,
triangulate the simple projected polygon, retain exact original edge
curves, create shared native diagonal curves and turn each triangle
into three regular NURBS quads. Report region/patch mapping. Never
pretend a self-crossing, open, degenerate, nonfinite or otherwise
unsupported boundary is a valid hole. General curved projected loops,
holes within holes, and arbitrary nonplanar loops remain further scope.

Optional quad candidates use fewer patches when an even convex loop
admits a non-crossing quadrilateral decomposition and each actual native
four-edge fill validates. Align degrees/knots and normalized domains
with exact kernel refinement rather than resampling. Report patch count,
maximum corner-chord ratio and projected-normal lower bound; these are
layout indicators, not Class-A continuity/fairness scores. Users can retain
the base fill even when no lower-count alternative is admitted. Keep
sources immutable, G0 only until per-edge G1/G2 and guides are tested.

### Base closure + optional layout evidence checkpoint
Expected E0432 (missing close_boundary_loop and QuadLayoutKind) observed
locally. Five focused test functions pass: eight concave L-shaped
rational loop transforms with external boundary checks and decomposition
area equality; forty convex 4/6/8/10-edge layouts with actual reduced
patch counts 1/2/3/4; mixed degree/domain external edges and diagonal
agreement; odd-loop independent base; invalid open and crossing loops.
Source curves unchanged. Region indices and contiguous patch ranges
are supplied for later topology and per-seam continuity work. Base
closure is returned independently of an optional suggestion. Suggested
quad quality uses measured corner-chord ratio and projected-normal
admission; it does not certify G1/G2 or fairness. Explicit persistent
seam identities, general curved projected boundary admission, arbitrary
trim and neighbor matching remain next. BOUNDARY-Q001 release fixture
compares 40 convex and eight concave loops. Full exact CI pending.

## Owner acceptance priority: xNURBS-like surface workflow, native WITNESS X
1. G1/G2 against fixed neighboring faces (S03/S04, highest priority).
2. Smooth internal joins of N-sided fills; avoid G0-only visible creases.
3. Concave and curved boundary outlines, two-sided fills from opposite
   edges, and one closed curve where a regular patch decomposition exists.
4. Interior guide curves (S05).
5. Designer flatness, tension, quad-sided layout options and quality settings.
   Express these in measurable native objectives, constraints and tolerances;
   never sacrifice hard continuity or protected geometry silently.
6. App adapter and a separate Rust kernel WASM build (S08). The WITNESS 3DX
   desktop stays pure native Rust; a separate WASM target does not change
   that architecture. Keep the same math, validation and serialized evidence.

First S03 increment: a two-sided bridge with explicit native tangent scales,
immutable full neighboring faces, compatible aligned rational weight profiles,
exact edge rows and a cubic Hermite transverse basis. G1 is independently
sampled at both seams (<=0.1 degrees), plus <=1e-8 mm position gap and
projected-normal guard. Subsequent increments generalize per-edge and
trimmed correspondence, G2, corner compatibility, and guide objectives.
This is an original mathematical implementation toward the functional target,
not third-party source reuse or a claim of commercial parity.

### S03/S04 first two-sided native G1/G2 evidence
Red E0432 observed for missing bridge_g1/bridge_two_curves and bridge_g2.
Six focused test functions now pass. Forty rational G1 bridges use
compatible full boundary axes/weight profiles and exact cubic Hermite
transverse derivatives, including reversed and swapped source axes.
Forty G2 bridges use quintic Hermite with exact second transverse
derivatives and invariant rational cross-row weights. Both source
surfaces remain immutable. Independent native seam tests at 33 stations
per edge check 1e-8 mm position, 0.1-degree normal angle and (G2)
1e-7 shape-operator gap in the admitted synthetic scope; projected normal
guard rejects folded/wrong direction or infeasible solutions. Mixed
degree two-curve ruled fill implemented via native exact alignment,
with no smooth-neighbor claim for standalone curves. Reject nonpositive
tangent scales, incompatible profiles, unsupported cross-row weight
variation. BOUNDARY-G12 measures 80 bridges/5,280 seam stations per
trial. Full cross-platform and release CI pending. Next generalize
G1/G2 across arbitrary selected full and partial boundary edges, then
smooth internal N-sided seams; no guide, closed curve, arbitrary trim,
or xNURBS parity claim.

### S03/S04 internal corner-fan smoothing (first admitted scope)
Use the canonical spline network's variable-shear constraints rather
than a separate solver. Elevate polynomial patches to at least quintic,
derive constant transverse scale and affine tangential shear from the
projected geometry, lock original outer control rows and center, and
solve all seams simultaneously. Independently check seam position,
normal angle, G2 shape operator where requested, protected boundaries
and projected normal regularity on every resulting patch.

Expected missing-API red observed. Five focused tests passed locally:
40 nonplanar G1 fans (3/4/5/6/8 sided), 40 nonplanar G2 fans (4/5/6/8
sided), planar G2, unchanged input and explicit nonplanar three-way
G2 rejection while G1 succeeds. Original boundary and center retained
within existing 1e-8 mm numerical tolerance; each G1 fixture reduces
initial sampled crease by at least 99%. No hidden fallback. Scope is
unit-weight polynomial corner fans with compatible projected seam maps;
rational weight variation, general extraordinary vertices, arbitrary
quad-region networks and trimmed joins remain open. BOUNDARY-S001
measures 8 G1 and 8 G2 fan solves. Full CI pending. See the owner-requested
[industrial capability gap audit](industrial-capability-gap-audit.md).

### S03/S04 selected native edge matching
Add native match_boundary_neighbors for a candidate patch and up to
four distinct neighbor edges, each with its own G0/G1/G2 order, original
native along-edge span, reversal, transverse map and optional shear.
Restrict the original neighbor support to the selected interval exactly,
elevate/refine shared bases with canonical native operations, hold every
neighbor pole and all unselected candidate boundary rows fixed, then
jointly solve and independently audit the actual original source seams.
Report per-edge position/normal/shape operator residuals and protected
edge deviation; reject infeasible corners and denominator profiles.
No source face mutation and no silent downgrade. Free-form trimmed
pcurve boundary matching and automatic nonlinear map inference are still
open; this release handles full and partial isoparametric edges.

Observed missing-api E0432 locally. Five focused tests pass: forty
partial matches (20 G1, 20 G2), varied domain, degree, reversal and
swapped orientation, opposing matches and a four-neighbor G2 solve,
compatible rational source subedge, invalid interval/duplicate edge/
incompatible-corner rejection. BOUNDARY-M001 measures 40 partial matches
and 1,320 seam stations per trial. Full exact CI pending. App adapter
should send candidate edge type, independently chosen order, original
source surface identity and native range, source orientation and
explicit solve settings; return per-edge evidence and protected geometry.
A picked arbitrary trim pcurve is not silently treated as a native edge.

### S06 planar curved and one-closed-curve fill
Add fill_planar_closed_curve and fill_planar_boundary_curves. Given an
explicit orthonormal plane frame, conservatively check all source poles
for <=1e-8 mm plane reconstruction error (positive weights bound the
source curve in real arithmetic). Apply exact affine UV projection and
native rational Bezier span extraction. Build an exact plane support;
existing monotone simple-loop or radial trim domain checks admit the
closed curve. Return actual trimmed support, boundary arcs with native
parameter domains and original curve indices, inside/outside classification
and lifted analytic boundary jets. Support rectangle is inflated only
outward for floating-point roundoff; the trims, not the box, define the face.
Reject open, self-crossing, off-plane or unresolved loops. Not a flat
tessellation, not an arbitrary nonplanar surface fill or hole-within-hole
claim. Five tests locally pass including forty closed rational ellipses
on two world-plane orientations, concave single closed loop, rotated
radial loop, separate curved boundaries, invalid input. BOUNDARY-C001
measures 40 closed rational loops and 3,360 native boundary samples.
Candidate full CI pending. Next general nonplanar curved outlines,
interior guide curves and arbitrary trim-edge continuity.
