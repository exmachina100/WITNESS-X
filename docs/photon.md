# PHOTON — branch research contract

Owner-approved parallel research, 2026-12-28. Scope: research/photon only. Base: f9ac783dd9e6b3469b8e2bd9d463c90c203c8b9f. PLAN.md, AGENTS.md and CONSTRAINTS.md remain authoritative. WX-D100 target 100/100, WX-K100 target 99/100 independently; this branch is not an X0.6 exit or authorization to release. No production Witness 3D changes.

## Design intent
Sculpt real native rational NURBS geometry by directing reflected studio highlights, rather than manually moving poles. The first useful automotive demonstration is a bonnet/fender network with protected wheel arch, shutlines and hardpoints. Fixed camera and light eliminate ambiguity; later multiple views, light bars and linked panels. The first proof is deliberately smaller: one admitted regular patch, analytic forward reflection, deterministic samples. No image-space trick, mesh substitution or simulated score.

## Implementation sequence
| Slice | Observable output |
| --- | --- |
| P01 | Analytic forward reflection, planar/curved/rational fixtures, degenerate rejection |
| P02 | Fixed camera and finite studio light bar; ray-to-source correspondence and visibility limitations |
| P03 | Reflection target representation and weighted angular/positional residuals |
| P04 | Analytic optical Jacobian against finite differences |
| P05 | Bounded inverse NURBS optimization with convergence/conditioning diagnostics |
| P06 | Hard constraints, protected geometry, seam and fairness validation |
| P07 | Immutable preview, revision-safe commit, exact undo; disposable adapter only after gate |
| P08 | Reproducible independent optical benchmark and visual evidence |

P01 kickoff: native module, point source and camera positions in mm, analytic normal, incident/reflected ray, ordered grid samples, independent planar and curved fixtures, then benchmark. P02 extends the point-source primitive into a finite light bar. P03 adds target error metric, not a claim of inverse solving. No external runtime or paid dependency.

## Mathematical contract
S(u,v) is the existing native Surface, with its actual parameter domains. N = normalize(Su cross Sv). Incident I = normalize(S - light), reflection R = I - 2(I dot N)N, outgoing view V = normalize(camera - S). Point-source mismatch is ||R - V|| (dimensionless chord residual, 0 to 2). Orientation follows Su cross Sv; ideal reflection is invariant under N reversal. This is not radiance, visibility, finite-area highlight tracing or camera image projection. Reject nonfinite inputs, coincident light/view, singular derivatives and near-parallel normalized tangent directions; do not invent normals. Samples deterministic in v-major, u-minor order; grid bounded. Later inverse optimization minimizes optical error + fairness + shape deviation while enforcing hard constraints separately.

## Evidence and acceptance
PHOTON-001 forward: plane analytic normal/reflection, curved analytic normals, mirror law, unit vectors, deterministic grid, invalid/singular input rejection. Proposed vector error <= 1e-12 on well-conditioned synthetic fixtures. No latency target claimed before release measurements. Later inverse benchmark: >=95% optical target residual reduction on admitted feasible cases; preserve existing stricter seam/perimeter tolerances (CONSTRAINTS.md), not relax to 0.01 mm; report G1 <=0.1 degrees and explicit G2/G3 where applicable, no general certification. Aspirational 30–60 FPS preview, <1 s commit, zero mutation on rejection. Measure actual residuals, latency, hardware, scope, failed/unsupported cases and exact SHA. No points for scaffolding. External CAD/competitor comparison not assumed.

## Branch workflow
Read branch instructions before edits. Test-first red, smallest green, strict Clippy/rustfmt, Windows/Linux tests and independent references. Record actual commit and CI evidence in STATUS.md. Avoid parallel changes to shared modules. Merge only after reviewed exact-SHA validation and original gate. All original 15 objectives preserved. No background execution claim.

## P01 measured evidence
Exact candidate baccd2fb44870b9ed99508643384562307810ea4 passed Linux/Windows all-target tests, strict Clippy, rustfmt and Python reference CI 52306110385. PHOTON-001 release CI 52306110520: AMD EPYC 7763, Rust 1.101.0, 2145 samples per trial, 3 warmups and 10 trials. Maximum radius deviation 2.842170943040e-14 mm, normal vector error 4.448441614648e-16, reflection vector error 1.267141584289e-15; median 1.121279 ms, nearest-rank p95 1.156629 ms. Synthetic quarter-cylinder only; not rendering frame time or industrial optical certification. Documentation checkpoint 438c0892 also passed both workflows.

## P02 finite light-bar sub-slice
From surface point S and unit outgoing camera direction V, trace the reciprocal mirror ray D = reflect(-V,N) toward the studio light. Find the minimum Euclidean distance between the forward ray S+tD (t >= 0) and the finite light centerline A+s(B-A), 0 <= s <= 1. Return closest points, ray distance, bar fraction and gap in mm. Solve perpendicular projection onto the ray, clamp to the bar endpoints, then if the ray parameter would be negative minimize on the ray origin boundary. Reject degenerate bars, coincident camera, nonfinite coordinates and near-parallel ray/bar (sine <= 1e-12, ambiguous/ill-conditioned correspondence). Bound world-space input components to 1e100 mm for this research primitive to avoid intermediate overflow; no changes to core geometry admission. This is centerline correspondence, not a finite-width emitter, radiance, pixel projection, occlusion or guaranteed physical visibility. Tests cover exact middle hit, endpoint clamp, behind-origin clamp, parallel rejection and invalid inputs. No mutation or inverse solving.

## P03/P04 — fixed-point target and derivative prototype (2026-12-29)
P02 candidate 910fa51d passed geometry CI 52368513791; checkpoint 977848f6 passed geometry 52368574284 and release optics 52368574437. P03 fixed UV target specifies a point light, camera and strictly positive finite weight. Each residual is the vector R-V, its chord norm and atan2(||R cross V||, R dot V) angle in radians. The batch objective is weighted mean squared chord, with RMS and maximum diagnostics; weights scaled by their maximum before summation. Reject empty/oversize batches, invalid UV, coincident rays, nonfinite data and weights whose normalized ratio underflows to zero. No partial report. This is not an image-space or moving highlight correspondence. P04 analytic sparse Jacobian at fixed weights/knots: use native pole_sensitivities_ordered at order one; each column is d(R-V)/d pole coordinate in 1/mm. Differentiate normalized vectors by (dx - n(n dot dx))/||x||, then the cross product and mirror law; reject singular or nonfinite derivatives. Independent central difference checks on a nonuniform-weight rational fixture. No general inverse or hard constraint certification yet.

## P05 restricted inverse prototype
Immutable preview for one Cartesian coordinate of a single interior pole of an open-clamped native surface. Knots/weights and all other poles (including boundary poles) remain exactly unchanged; this proves boundary position invariance analytically, not G1/G2/G3 across adjoining panels. Objective is P03 weighted squared chord; use P04 columns to compute scalar Gauss-Newton step, clamp the total coordinate displacement to the requested positive limit (<=1000 mm), backtrack until strictly improved, bounded 32 iterations and 16 trials per iteration. Reject invalid requests, unsupported large target batches (>256) and singular starting samples; candidate sampled regularity on 9x9 native parameter grid must pass. This sampled check is not global regularity certification. If initially satisfied (RMS <=1e-12), return unchanged preview. Otherwise require actual improvement, return before/after diagnostics and accepted step count; not a guarantee of reaching target or a committed edit. No generalized fairness, multipatch solver, hardpoints other than locked poles, or visibility. This is the first bounded inverse research proof and is never release-gate credit by itself.

## P06 conservative protected-pole sub-slice
Before invoking P05, require requested boundary jet order 0–3; in each clamped axis lock the first/last (order+1) pole layers. For fixed weights/knots this ensures the moved basis coefficient and derivatives through the requested order vanish at the corresponding boundary. This is exact same-parameter boundary-jet preservation for admitted edits, not a certification of the original seam or of general G3. Protected world positions are specified by valid native UV hardpoints: accept boundary points covered by the position lock or points strictly outside the edited pole's closed tensor-product basis support; reject all other hardpoints conservatively, even if particular cancellations might be feasible. Max 256 hardpoints. No relaxing locks; no solving arbitrary simultaneous hardpoint equations. Multi-pole and multipatch constraints remain open. Independent fixture samples evaluate all boundary derivatives through order three, exact hardpoint preservation and rejection paths. PHOTON-002 release CI 52434067024 measured on AMD EPYC 9V45 / rustc 1.101.0: 3 same-kernel-generated point targets, 3 warmups, 10 trials, RMS 0.1202454059245 to 3.925231146709e-17, 30 mm edit, zero sampled perimeter error, 3 accepted steps, median 0.140790 ms and p95 0.159498 ms. Synthetic feasibility recovery only; not independent vehicle validation or interactive frame time.

## P03 finite-bar target extension
Fixed UV and camera, finite light centerline, desired normalized bar fraction in [0,1], explicit gap normalization scale in [1e-12,1e100] mm, positive finite weight. Residual components are actual fraction minus desired fraction and ray/segment gap divided by the gap scale; objective is the normalized weighted mean of their squared sum. Report each correspondence, RMS combined error and separate maximum gap in mm and absolute fraction error. Reject invalid targets, empty or oversized batches, weight-ratio underflow and singular correspondence; no partial reports. Reversed bar and mirrored desired fraction yield equal objective. This is a piecewise geometric target metric only; differentiating active endpoint/ray constraints and inverse finite-bar optimization remain open. No radiance, visibility, image-space target or claim of physical highlight tracking.

## P05–P07 next 40 acceptance cases (2026-12-29)
Previous 45 Photon test functions at 4b5a5bba passed geometry CI 52434792883 and release optics 52434792864. New batch: 14 multi-coordinate, 12 finite-bar derivative, 14 transaction cases. Multi-coordinate solve: max 16 unique (pole,axis) variables with individual absolute mm bounds <=1000; all other poles fixed; boundary order 0–3 locked and protected UV points conservatively outside each edited support, using existing proof rules. Damped simultaneous Gauss-Newton with monotonic backtracking, 32 iterations, 16 trials, <=256 fixed-point targets, sampled regularity; no hardpoint cancellation or global fairness certificate. Return immutable before/after and actual displacement vector. Finite-bar Jacobian: interior closest pair only, positive ray distance and strict bar interior, reject near parallel and active-set switch/endpoint/origin; residual vector [fraction error, (ray point-light point)/gap scale xyz], squared norm equals prior objective. Differentiate reciprocal ray and interior two-line closest pair at fixed UV and weights/knots; compare with central differences. Transactions: standalone research document with unique identity, revision, private proposals, bounded 32-entry undo/redo history, reject stale/cross-document/no-op commits, atomic validated transitions, clear redo on new commit. No application integration or multi-patch seam claim. Exact-SHA CI required; no score credit for unverified cases.

## PHOTON-003 — connected fixed-seam panel inverse
The next research step accepts a **connected** graph of 2–8 native
polynomial single-span Bezier panels (degree through twelve), explicit
full-edge affine seams, and per-panel fixed-point optical targets with
up to 64 unique coordinate variables / 1,024 targets across the graph
(existing per-panel limits remain). Every declared seam must have
compatible along-edge basis degree, declared transverse widths
1e-3..1e3 mm, unique edge use and matching polynomial inward-derivative
control coefficients through order 0–3, under the prescribed reverse
orientation and opposite inward direction. Whole-edge control residual
<=1e-8; no sampled-only admission and no seam repair. Original source
weights/knots, hardpoints and all required boundary pole layers remain
locked. The candidate repeats the whole-edge coefficient test and
requires identical residual arrays, verifying exact locked data.

Optical targets are solved using the existing bounded simultaneous
multi-coordinate optimizer in each panel. Since seams are fixed, the
joint objective is block diagonal; combining these separately solved
blocks is the admitted separable connected-panel inverse, not a coupled
moving-seam/nullspace solver. Each panel has to decrease or already
satisfy its own objective; report weighted joint RMS, individual
previews, and before/after seam residuals. Return no partial result
when any panel cannot meet its admission/optimization conditions.
Current regularity check is sampled, not global; no rational or
multi-span connected admission, generalized moving seam, global
fairness/visibility, multipanel transaction or application integration.

PHOTON-003 fixture: 40 distinct connected graphs of two/three panels,
100 panels and 60 seams, orders 0–3 with sufficient interior degree
2/4/6/8, varying widths, UV domains and reversed edge orientations.
Independent mirror-law target construction on known feasible desired
surfaces uses original native derivatives and explicit reciprocal
ray formula (not the PHOTON forward function). All 40 recovered
>=95% joint RMS reduction; minimum actual joint RMS reduction
9.999999999804e-1, maximum final RMS 6.686672652659e-13. Maximum
whole-edge seam coefficient gap, 4,400 before/after native boundary
jet stations and protected hardpoint position discrepancy all zero.
Local release 3 warmups/10 trials: whole 40-case batch median
178.757273 ms, nearest-rank p95 832.108501 ms (shared machine, not
frame time). Rejections: bad original seam, disconnected graph,
insufficient locks, duplicate edges, rational support and wrong
orientation. Four new tests and previous 40-case tests passed; strict
focused Clippy/rustfmt clean. Exact branch CI remains mandatory.

## PHOTON-004 — projected hardpoint and finite-bar inverse (40 acceptance cases)
Base 4053a0adc8477b505995bdb9ba061e2c88ce281f passed exact geometry 52481412986 and optics 52481413178. Extend the next incomplete P05/P06 research slice, without modifying existing APIs: fixed weights/knots, up to 16 pole coordinates, boundary layers locked through requested order 0–3, up to 256 hardpoints and 256 optical targets. Use the native constraints::Factorization to project normalized displacement vectors into the nullspace of exact linear rational position constraints at protected UVs. A simultaneous step is globally scaled to remain inside individual bounds; never independently clip projected coordinates. Recheck actual rounded candidate positions against originals (<=1e-8 mm). No arbitrary moving seams or nonlinear constraint certification. Point and finite-bar targets have separate normalized weighted objectives, combined by explicit positive target weights; bar residual uses signed Cartesian gap components and fraction error. Admit only interior closest-pair active sets throughout bar optimization, reject singular or switching cases. Damped Gauss–Newton, bounded iterations/backtracking, monotonic accepted objective and sampled regularity; immutable candidate. Reuse native pole sensitivities, analytic optical derivatives and existing linear factorization. No production integration. Acceptance: 20 feasible hardpoint-cancellation cases, 12 feasible finite-bar recovery cases (including combined point/bar targets), 8 invalid or blocked cases. Test synthetic rational/polynomial surfaces with independent target construction, >=95% RMS reduction and <=1e-8 mm hardpoint drift; record actual exact-SHA CI. No formal WX-D100 score or industrial certification.

## PHOTON-005 — moving-seam coupled inverse, edit fairness and network transactions (80 acceptance cases)
Base 98f176c2bffec7832e45bb5001bf05e6743b777c passed geometry 52488776591 and optics 52488776701. Extend P05–P07, not release scope. Admit 2–8 connected polynomial single-span Bezier panels, explicit full-edge affine seams with existing orientation/width conventions and whole-edge coefficient validation through C0–C3; exterior boundary pole layers locked through requested order 0–3. Up to 64 unique scalar variables across panels, <=1024 point/bar targets and <=256 protected UV points; nonfinite/unsupported admission rejected. Build global homogeneous displacement constraints from shared seam coefficient rows and fixed-weight point sensitivities, using existing native Factorization. Solve one coupled optical Gauss–Newton system, globally scale projected steps into bounds, check actual rounded seam coefficients (<=1e-8), original protected UV positions (<=1e-8 mm), exact locked poles and sampled regularity. No seam repair, rational connected admission, general G3 or whole-domain regularity claim. Mixed point/bar target weights explicit; bar active-set switches unsupported at evaluated iterates. Optional nonnegative edit-fairness weight penalizes mean squared second differences of control-pole displacement in U/V (mm²); not physical curvature energy or Class-A fairness certification. Report pure optical RMS, edit fairness and total objective separately; accept only decreasing total objective with optical improvement. Atomic network document owns surfaces, immutable seams, unique identity/revision and 32 snapshot undo/redo; only private proposals accepted, stale/cross-document/no-op rejected, commit revalidates seams and regularity. 32 feasible moving-seam cases across orders, reversal, widths and optical target types; 8 admission/boundary/hardpoint rejection cases; 8 fairness cases; 32 transaction cases (80 total). Independent target construction, >=95% optical RMS reduction for unregularized known feasible targets, mandatory seam/perimeter/hardpoint thresholds. No unverified WX-D100 credit; production remains untouched.

## PHOTON-006 — compatible rational and multispan moving seams
Base 86fab367c5c8caa2218f7d76884a9fb76841ef9d passed geometry 52490592060 and release 52490592007. Extend the existing coupled solver and network document, not the older fixed-seam API. Admit open-clamped NURBS axes with degree <=12 and <=32 poles per axis. Along each seam require equal along degree, identical normalized along knots after orientation reversal, and exactly matching normalized edge weights. In the first order+1 transverse control layers, each weight must equal its corresponding edge weight. Thus the transverse denominator derivatives vanish through the requested order and the along rational basis is shared; matching Cartesian coefficients is sufficient for whole-edge C0–C3 affine transverse derivative equality. Native endpoint B-spline derivatives scaled by knot-domain extent / declared width replace single-span finite differences for this path. Reject incompatible weights, knots, degrees and unsupported near seam weight variation rather than infer continuity from samples. Retain original polynomial solver path and 1e-8 coefficient tolerance; additionally sample actual oriented rational seam jets on 21 stations and all along knot breakpoints (same parameter mapping) with position <=1e-8 mm, derivative <=1e-7. This is a restricted fixed-weight compatibility proof, not arbitrary rational G3. Original protected exterior, hardpoints, edit bounds and atomic proposals remain. Test independent feasible optical recovery across orders, rational weights, multi-span axes and orientation, plus rejection and transaction cases. No score credit or production change.

## PHOTON-007 — calibrated camera highlight stroke to connected physical panels

Major research milestone: let a designer select a finite studio light bar,
draw a calibrated camera-space highlight stroke across connected surfaces,
and specify positions along that bar. The first bounded pure Rust slice
takes actual x-right/y-down pixels, calibrated focal lengths/principal point,
right/up/forward camera axes, finite visible depth interval, desired bar
fractions and weights — **no client UV guesses**. A drawn pixel polyline can
assign bar fractions automatically by cumulative arclength between two
explicitly selected interior bar endpoints, including reverse traversal. It proves each admitted
surface has an exact affine world XY polynomial Bezier chart (nonunit native
domains and reversed directions permitted), bounds actual height derivatives
using Bernstein control differences, and only intersects a camera ray when
its vertical direction dominates every possible in-plane height rate.
Bounded root bisection, original native evaluation and reprojection check
produce actual ray/UV hits. Every provided panel is tested; unique frontmost
positive hit is selected, overlapping near-equal depths, shared seam ties,
potentially visible grazing/unsupported charts and misses explicitly refuse.
Visibility is only against this supplied graph family; no general trimmed
rational/multispan visibility, image-space trick, raster picking or arbitrary
occluder claim.

The actual original native UVs drive one finite bar coupled moving-seam
optimization. Only world-Z pole coordinates may move so exact XY charts
survive. Existing exterior, same-parameter seam derivative and protected
hardpoint constraints remain unchanged. The fixed correspondence inverse
is then audited by re-intersecting the **same actual camera pixels** on the
candidate, requiring the same uniquely visible panel, a requested minimum
real re-raycast optical RMS reduction, and maximum material-point projection
drift in pixels. Finite bar interior active-set restrictions remain.
Immutable PhotonNetworkDocument proposal stores original request, controls,
options, revision and actual coupled candidate; commit repeats the complete
intersection/optimization/audit and rejects stale, foreign or unequal
replay before atomic native edit. Existing undo/redo preserve actual surfaces.

The first acceptance fixture is a genuinely connected two-panel curved
polynomial graph with nonunit native domains, C1 moving seam, fixed exterior
and interior protected hardpoints inside edited support. Independent flat
mirror geometry generates one physical finite bar target and eight actual
camera pixels spanning both panels. Independently evaluate original/candidate
ray gap, actual re-raycast bar match, geometry preservation and endpoint-
inclusive seam derivatives. Require >=95% real screen-ray RMS reduction on
this admitted synthetic fixture, hardpoint and seam tolerances <=1e-8 mm,
strict positive visibility clearance where multiple hits exist, explicit
refusal of grazing/ambiguous/unresolved/outside hits and drift violations.
Record actual measured evidence and exact SHA; not general dynamic
correspondence nor production UI. Next major sub-slices: actual target
creation from multiple bars/pixel resampling; rational and trimmed
multispan certified intersection including arbitrary occluders; iterative
coupled correspondence refresh with global bounds, physical multi-view
stroke conflicts and quantified Class-A fairness; original industrial
vehicle panel data, independent optical oracle and measured preview latency.

### PHOTON-007 measured first acceptance

Exact code candidate da8a1e51165ac1e4a0fab34bf908cbd920bbdb23,
release optics workflow 52522573683 (Rust 1.101.0): three calibrated
stroke tests passed. Eight pixels on two actual curved native panels,
one independently defined finite light bar. Actual re-raycast weighted
optical RMS 4.254052357467e-2 to 1.990596082483e-5 (99.953207% decrease),
original material-point max projection drift 6.591246632865e-3 px,
candidate actual ray lift gap 7.278593001340e-12 mm. Coupled rank 4 and
4 accepted steps; all exterior coordinates and original XY/knots/weights
exact, 41 endpoint-inclusive seam derivative stations and actual interior
protected positions within 1e-8 mm. Independent physical mirror/finite
bar RMS agrees within 1e-12. Local debug rerun of same source: three tests
passed, after RMS 1.990596082486e-5, same max drift, ray gap
7.292817777823e-12 mm and rank 4. Debug solver took three accepted steps.
Actual native proposal replay, stale/foreign rejection, atomic undo/redo,
strict material drift refusal and frontmost/ambiguity/grazing/miss refusal
all passed. Synthetic bounded chart experiment, no industrial panel,
general visibility, Class-A fairness or benchmark score claim.

### PHOTON-007 phase 2 — simultaneous multi-view calibrated inverse

Accept 2–4 named physical camera/studio-bar strokes, <=256 total pixels,
each with its own camera intrinsics/extrinsics, bar and desired longitudinal
fractions, material drift bound and minimum actual screen-ray RMS decrease.
No user-specified UVs. The same original graph network is ray-intersected
independently per view. Normalize per-pixel weights within each view, then
explicit relative view weights across the set, refusing floating underflow
instead of silently ignoring a view or sample. Submit every actual native
target and the original common exterior/seam/UV hardpoints to **one**
coupled optimizer; do not sequentially optimize or restore per-view
surfaces. Re-raycast every original pixel on that one candidate, enforce
each view's unique same-panel visibility and material motion bound, and
independently require each view's requested optical RMS decrease. If the
joint solution satisfies one high-weight camera but fails another, return
all measured per-view optical diagnostics, not candidate geometry. There
is no sacrifice mode: relative optimizer importance cannot waive a
mandatory acceptance gate. Unresolved candidate visibility or drift
refuses the whole proposal with identified view and phase. Immutable
multi-view document proposal is tied to one original revision and repeats
all camera mapping, fitting and audits before one native atomic commit;
stale/foreign/refused proposals do not mutate and undo/redo restore actual
native geometry. Same bounded chart family; no general NURBS occlusion.

Acceptance: two distinct camera calibrations, second tilted with different
intrinsics and separate physical light bars, 8 and 6 pixel strokes
independently constructed from the same desired flat mirror surface,
original two connected curved native panels, actual interior protected
hardpoint constraints and moving C1 seam. Each view must reduce actual
re-raycast RMS by >=95%, seam/hardpoint <=1e-8 mm, original exterior/XY
and weights/knots exact. Independent reciprocal mirror and finite bar
formula checks each view, and explicit normalized view weights 1:2
remain independent of different sample counts/weights. Deliberately
incompatible same-camera same-bar strokes with desired fraction
difference 0.08 and 100:1 optimizer weighting must refuse when the
dominant view passes but the other fails, preserving both original
surfaces/revision. Verify missing/ambiguous and drift view identification,
foreign/stale replay and exact undo/redo. No production changes or
benchmark-score credit; record actual release measurements and exact CI.

#### Measured multi-view acceptance

Exact code candidate d6c17e80b2daab8c67e66a1259785d1765a2df3f,
release optics workflow 52524101726: five camera-stroke tests passed,
including both prior single-view and genuine simultaneous two-view
operations. Independent reciprocal-ray optical evaluation agrees with
native per-view RMS to 1e-12. Four network constraints and three accepted
coupled optimizer steps; native exterior/XY/knots/weights unchanged,
41 endpoint-inclusive C1 seam stations and actual interior protected
hardpoint positions within 1e-8 mm.

| Actual re-raycast view | Pixels | Normalized weight | RMS before | RMS after | RMS decrease | Max material projection drift (px) | Max ray lift gap (mm) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Front studio | 8 | 1/3 | 4.254052357467e-2 | 8.073828066880e-5 | 99.810209% | 6.606907107653e-3 | 9.594588345214e-12 |
| Tilted studio | 6 | 2/3 | 4.056375035622e-1 | 7.655821474338e-4 | 99.811264% | 4.088798364332e-2 | 7.789456703236e-12 |
| Joint | 14 | 1 | 3.321110581008e-1 | 6.268308434509e-4 | 99.811259% | — | — |

A deliberate same-ray/same-bar conflict with different fraction targets
separated by 0.08 and relative optimizer weights 100:1 produced a
dominant-view RMS of 4.254052357467e-2 to 1.608410307613e-4 (99.621911%
decrease) while the other view's RMS was 9.060737357416e-2 to
7.996788171337e-2 (only 11.742413%). Its mandatory 95% reduction failed:
all numeric view audits returned as conflict, no native candidate
published, original shapes and revision retained. Same-ray fraction
targets also imply a lower bound of 0.08 on the sum of the two RMS
residuals (triangle inequality under their same normalized pixel
weights), while their requested combined after-RMS ceiling is below
0.00666; no candidate can satisfy both strict targets on these rays.
Separate candidate material drift and original missing-view refusals
identify the view and phase. Multi-view document replay, stale/foreign
proposal refusal and exact undo/redo passed.

This is one admitted synthetic graph/finite-bar family with measured
real per-view camera-ray evidence, not arbitrary automotive visibility,
global dynamic correspondence, Class-A causality or a WX-D100 score.

## PHOTON-008 — positive rational multispan calibrated visibility

Extend the actual camera hit path, not merely the already-rational optical
optimizer. Keep the admitted exact affine polynomial fast path. New bounded
family: clamped native degree 1–8, at most 24 poles per axis and 64 tensor
knot cells, original interior knot multiplicity below degree (at least
C1), positive normalized weights [1e-6,1] constant along U and permitted
to vary along V, exact separable physical Cartesian control projection
X(u), Y(v). This is a genuinely rational Y projection, not an affine UV
assumption. X is polynomial and Y positive rational, independent of the
other coordinate. Exact homogeneous dyadic Boehm knot insertion into
each Bezier cell for X/Y/weights rejects any nonrepresentable alpha or
exact projection arithmetic. Z control products and extraction use
outward intervals including the actual original/candidate stored
coefficients; no claim of exact rounded Z extraction.

In every native knot cell prove strict monotone physical X from positive
or negative polynomial Bernstein differences. For rational Y, derive
Bernstein coefficients of the rational derivative numerator from pair
determinants (j-i)(Yw_j w_i-Yw_i w_j) and positive Bernstein pair factors
over t(1-t); require a strict positive lower coefficient after orientation
sign. Bound the Z derivative numerator by outward intervals on the
same pairs and physical dz/dy by the ratio of these bounds (common positive
denominator W^2 cancels). Bound physical dz/dx by U control differences,
positive minimum weight and X derivative bound. Global maximum cell
bounds and strict positive camera ray-Z dominance certify monotonic
height residual across the continuous original cells; do not skip an
unresolved potentially visible surface. Invert physical XY by bisection
of the original native row/column projection curves across their original
knot domains, then evaluate the actual source surface at returned native
UV and verify lift and calibrated reprojection with the same mm/pixel
thresholds as PHOTON-007. Each hit reports chart family, proven cell
count, actual original UV knot cell and positive monotonic margin.
Original and edited source surfaces retain knots/weights/XY and all
existing seam, exterior and hardpoint constraints; post-edit raycasts
repeat the new proof and strict per-view optical and visibility checks.

Acceptance uses two connected genuinely rational nonunit-domain panels,
four original knot cells per panel (degree-four U, degree-two V), unequal
positive V weights and actual nonaffine rational Y projection. Independently
project 8 actual native UVs at an oblique calibrated camera, covering all
8 cells, verify actual UV and ray gap <1e-9; real frontmost rational
occluder, exact duplicate ambiguity, miss, grazing ray, inconsistent
transverse weights and folded projection refuse. The existing physical
two-camera/two-bar strokes are mapped anew on this different rational
multispan geometry, jointly fit once using actual native optical
derivatives, independently re-raycast and evaluate actual optical reduction
>=95% per view with exact exterior, native weights/knots/XY and protected
interior positions/seam derivative residuals <=1e-8 mm, then verify atomic
document replay/undo/redo. This is a restricted positive rational graph
visibility proof, not arbitrary NURBS, trim, multiple-root, general
occlusion or industrial Class-A certification. No production change or
unverified WX-D100 score.

### PHOTON-008 measured first acceptance

Exact code candidate ce6087c99df709646f5ddab1c580b93ef078ffde,
release optics workflow 52525825993: all seven calibrated stroke tests
passed, including prior polynomial single/multi-view regression. Eight
independent oblique projection samples spanning all eight actual original
knot cells across two genuinely rational multispan panels, maximum native
UV difference 3.641531520771e-13 and actual ray lift gap
4.445952387566e-13 mm. The source rational Y midpoint differs from a
linear UV projection by more than 0.1 mm. Rational frontmost occlusion,
duplicate tie, grazing, miss, inconsistent transverse weights and folded
projection all tested.

| Actual re-raycast rational view | RMS before | RMS after | RMS decrease | Max material projection drift (px) | Max candidate lift gap (mm) |
|---|---:|---:|---:|---:|---:|
| Front studio | 4.131339204735e-1 | 2.238493269132e-4 | 99.945817% | 6.378332798704e-3 | 9.131610323745e-12 |
| Tilted studio | 6.917716144337e-1 | 8.355681576578e-4 | 99.879213% | 4.754121973506e-2 | 9.706904072030e-12 |
| Joint | 6.131273846214e-1 | 6.943718536305e-4 | 99.886749% | — | — |

Actual coupled rank 6, four accepted release steps, original exterior,
XY projection, knots and rational weights exact; 41 endpoint-inclusive
native seam derivative stations and original interior protected points
within 1e-8 mm. Independent physical mirror/finite-bar RMS agrees to
1e-12. Revision replay, stale refusal, exact undo/redo passed. Local
debug rerun also passed all seven tests with actual joint after-RMS
6.943718536311e-4, rank 6, seven accepted steps; same source mapping
error and same drift/lift to rounding. Bounded positive rational
graph family only, no generalized NURBS ray visibility, trims or
industrial Class-A qualification.

## PHOTON-009 — actual native trimmed visibility and protected inverse

Retain PHOTON-008 certified graph-support admission/ray monotonic proof
and actual original native UV inversion. Register original named native
FreeTrimRegion surfaces with up to eight holes/64 original rational
Bezier trim arcs of degree 1–8 and positive bounded weights. Intersect
every graph support first, then classify the **actual hit in its own
original native region**. Only Inside retained geometry occludes;
Outside (hole or beyond outer trim) is transparent. Return all actual
skipped foreground support hits/source IDs, original native UV and
ray depth alongside the uniquely visible retained original panel.
Boundary, near-boundary, grazing/unresolved graph chart, tied retained
depth and unsupported trim/weight/region refuse the entire stroke.
Do not silently select a farther panel when a foreground trim is
numerically ambiguous.

Before native FreeTrimRegion classification, require separation of a
conservative normalized UV guard square from every original trim arc.
Guard derives from actual ray lift residual, positive graph monotonic
margin, per-cell physical projection derivative lower bounds and an
explicit conservative floating numerical floor. Outward homogeneous
interval de Casteljau subdivision of the original positive rational
Bezier control hulls proves exclusion of the guard square (bounded
recursion/budget; unresolved refuses). Native floating root evaluation
is not an exact arbitrary surface intersection certificate. This is
real rational UV trim geometry, not a polygonal hole approximation.

First protected trimmed inverse intentionally locks all supports with
holes or non-full original rectangular trim, preserving the complete
lifted aperture geometry. Complete rectangular supports may move only
interior world-Z control coordinates, never any original boundary pole
even at seams. Exact original native pcurve rings, weights, knots and
physical trim boundary positions are preserved. Original trimmed ray
correspondences enter one existing coupled constrained finite-bar solve;
rebuild actual native regions from unchanged original rational UV arcs,
re-raycast same pixels, require same visible original source and same
skipped foreground identities, material projection drift and actual
optical RMS gate. Existing seam/exterior/interior native hardpoints
remain locked. Disposable PhotonTrimmedNetworkDocument wraps the atomic
network transaction, retains immutable original named rational trim
rings, replays actual solve and visibility evidence before commit;
stale/foreign/refused edit leaves whole geometry unchanged. Exact undo/
redo reconstruct the native regions with the original UV rings.

Acceptance: two actual overlapping projected graph panels joined along a
real common G0 edge; front slanted retained surface with four positive
rational Bezier aperture arcs, rear curved panel with full rectangular
trim and one actual protected interior hardpoint. One calibrated camera
and one physical horizontal finite light bar; desired front/back
reflection targets independently computed from known surface geometry,
six actual camera pixels yielding front/rear/rear/rear/rear/front.
Four foreground support hits are outside actual native hole; untrimmed
visibility incorrectly selects front support for the same pixels. Exact
hole boundary, same-depth true retained duplicate and grazing ray
explicitly fail. Actual rear coupled optical edit >=95% true re-raycast
RMS decrease, front complete native aperture unchanged, actual rear trim
boundaries and protected hardpoint/seam <=1e-8 mm, exact original trim
rings/source identities; no arbitrary trim deformation or generalized
NURBS visibility claim, no production change. Record actual evidence
and exact CI, no unverified benchmark-score credit.

### PHOTON-009 measured first acceptance

Local native debug acceptance of code candidate
1556b7e09c299de3ce72f2a1e29f796e83cfdd3a: all nine calibrated stroke
tests passed (prior single/multi-view and rational multispan regressions
included). Actual six camera rays, four real nearer support hits
classified Outside the original rational aperture, selected farther
native retained rear panel; minimum actual removed-foreground-to-rear
depth separation 3.707636971887e-1 mm, maximum selected actual ray
lift gap 8.981045074297e-12 mm. The same hole mapping and boundary
refusal also pass on PHOTON-008's actual rational multispan supports with
nonunit original UV domains (not only the affine support fast path).

Protected aperture inverse actual re-raycast RMS
5.427196958423e-3 to 1.396369721520e-6 (99.974271% reduction), max
material projection drift 1.716860509418e-3 px and candidate actual ray
lift gap 6.269313498305e-12 mm. Rank 1, three accepted coupled steps.
Independent mirror/bar oracle agrees within 1e-12. Actual native
front aperture support remained bitwise identical; front aperture and
rear lifted trim positions at 17 endpoint-inclusive stations on every
original rational UV arc had exactly zero gap. Original native rings
and source IDs retained, original protected interior point and native
G0 seam within 1e-8 mm. Exact same selected panel and four skipped
foreground identities after re-raycast. Boundary/grazing/tied retained
depth and locked hole-bearing support/boundary-control edit refusals,
foreign/stale proposal and exact replay/undo/redo passed. No industrial
Class-A, generalized NURBS visibility or score claim.

## PHOTON-010 — exact protected rational conic shape mode

Previous trimmed inverse deliberately locked every hole-bearing support.
This independent new bounded mode admits one original positive
constant-weight polynomial graph (native unit UV, single-span degree
10×8), exact four original rectangular outer arcs and one actual closed
rational conic hole comprised of four original quadratic rational Bézier
arcs. Do not approximate the hole as a polygon or assume a conventional
rounded sqrt(2)/2 circle is exact. For every original arc use homogeneous
Bernstein product algebra and **all five exact numerator coefficients**
of [(4u−2)w]²+[(4v−2)w]²−w². Require all twenty coefficients exactly zero
in stored binary64 arithmetic; otherwise refuse. The admitted circle has
native center (1/2,1/2), radius 1/4, and exact rational quarter-arc
parameterization derived from (1−t²)/(1+t²), 2t/(1+t²) with dyadic
normalized weights [1/2,1/2,1]. Original native FreeTrimRegion certifies
the actual closed region, topology and positive UV curve weights.

Exact mode height delta, with scalar amplitude a:
Δz = a · (705600 / 4194304) ·
u²(1−u)² v²(1−v)² [(4u−2)²+(4v−2)²−1]² (8u−1)².

Use exact integer monomial-to-tensor-Bernstein conversion with binomial
LCMs 2520 and 280, then dyadic scaling. All stored mode coefficients
are exactly representable, bounded by 1; each candidate scalar amplitude
quantized to 1/1024 mm, ≤1000 mm cumulative bound, and actual Cartesian
stored coefficient additions/multiplications/differences verified exact
or refused. Squared factors prove whole original aperture/perimeter
**positions and both first surface derivatives** unchanged, plus a
protected original interior iso-line u=1/8. These are algebraic whole-locus
identities, not sampled tolerances; arbitrary unprotected hardpoints,
nonexact conic arithmetic and incident seam orders above 1 are refused.
Preserve original native weights/knots/XY, other panels, boundary and
first jets. Independently recheck actual native seam and hardpoint
geometry. This mode deliberately does not permit arbitrary trim deformation,
general conic centers/radii or Class-A certification.

Calibrated camera pixels map to actual original native trimmed surfaces
using PHOTON-009 visibility proof. One bounded scalar Gauss–Newton solve
uses actual analytic native optical pole Jacobian columns contracted with
the exact mode coefficients, monotonic backtracking and quantized actual
stored candidates, not a fabricated shape or image-space adjustment.
Rebuild original native rational UV loops on actual changed surface;
repeat same camera ray/trim classification, preserve source IDs and
foreground aperture paths, screen loss improvement and material drift.
Separate protected-trim native document verifies exact cumulative stored
mode relative to immutable original template before reading/committing,
repeats full preview at original revision then commits one actual
candidate with native graph validation, exact undo/redo. Previous
locked-support API remains unchanged. No production UI or unverified
benchmark score credit.

Acceptance: exact rational conic aperture over actual curved positive
degree 10×8 polynomial graph, linked original rear panel with physical
G0 seam. Original visible front is intentionally perturbed by this
nontrivial native mode, desired front plane/rear and calibrated light
bar targets built from independent reciprocal mirror geometry, actual
front pixels alongside rear rays through the aperture. Require genuine
edit of front native poles, independent physical re-raycast optical
improvement >=95%, actual visible-point displacement, exact pcurve/source
identity, twenty zero exact homogeneous coefficients and first derivative
identity proved by mode factor, independent original trim value/first
jet measurements at endpoint-inclusive stations <=1e-10 mm, protected
original interior iso-line/hardpoint/seam. Refuse approximate circle with
rounded sqrt(2)/2 weight, unsupported interior hardpoint, material drift
violation, stale/foreign revision and use of legacy unconstrained
hole-bearing controls. Record measured native evidence and exact CI.

### PHOTON-010 measured first native acceptance

The 80 mm near-camera setup correctly refused the perturbed graph from
its conservative graph-slope ray admission, rather than bypassing
the proof. A physically different 400 mm telephoto calibration with
4000 px focal length, the fixed studio bar at z=400 mm, and independently
recomputed target fractions passes the exact same ray proof and geometry.

Local debug acceptance: actual protected conic native mode inverse
RMS 2.052773893532e-1 to 1.911675420678e-14, quantized amplitude
−16 mm, 35 genuinely changed stored control poles, independent actual
visible material point moves 1.132028410211e-1 mm, max projection drift
2.883290124146e-2 px and actual candidate lift gap
9.974468238540e-12 mm. Two accepted scalar steps; 20 exact zero
homogeneous conic coefficients. Independent 264 endpoint-inclusive
actual original rational trim and perimeter surface-jet stations,
actual max position deviation 7.771561172376e-16 mm and max first
partial derivative difference 5.329070518201e-15 mm. These tiny
evaluation-roundoff measurements accompany the exact stored
whole-locus identity proof, rather than substitute for it.
Original native first-jet/perimeter and iso-line factors, fixed rear
support, actual trimmed visibility path, original rings and source
identity, protected native seam/hardpoint and revision replay/undo/redo
passed. No general conic/arbitrary trim edit, optical image trick,
industrial Class-A or WX-D100 score.

### PHOTON-011: rank-two protected conic modes

A bounded degree 10×9 unit affine XY graph with the original exact rational conic and rectangular perimeter allows two independent exact Z modes. They share the squared perimeter, conic and U=1/8 factors from PHOTON-010; the second multiplies by (2v−1). Exact integer power-to-Bernstein conversion uses LCMs 2520 and 252 and a power-of-two normalization. Both amplitudes lie on the 1/1024 mm lattice. Exact stored summed deltas and symmetric/antisymmetric coefficient-pair recovery prove cumulative whole-curve first-jet identity. No arbitrary trim or visibility claim.

One rank-checked two-column native optical Gauss–Newton solve jointly fits 2–4 distinct calibrated strokes; bounded monotonic discrete backtracking only admits exact stored arithmetic. Every view re-raycasts independently and must achieve its own requested optical improvement, visibility identity and material drift bounds. Conflict yields numeric audits, no candidate. Other panels remain fixed; incident seam order ≤1 and exact mode-zero hardpoints are preserved. The separate document wrapper replays immutable source plus all views before committing, with undo/redo. PHOTON-010 scalar API remains unchanged. Candidate acceptance requires actual physical two-bar fixture, independent optical oracle, trim jets, conflict refusal, strict CI and release-optics gates.

Local native measured physical fixture: lower camera ray RMS 11.11898240089 → 2.064857388983e−14, upper 28.50300291654 → 2.060506338198e−14; exact cumulative amplitudes −12 and −8 mm, 42 native poles changed in three accepted steps. Two visible material positions independently moved 0.086332613766 and 0.135792464534 mm; maximum per-view material drift 0.019762543425 and 0.031063655473 px; candidate ray lift gaps below 1e−11 mm. Independently checked 264 original trim/perimeter first-jet stations, maximum position 6.661338147751e−16 mm and first partial 4.884981308351e−15 mm, in addition to algebraic whole-curve identity. The conflicting third request uses identical calibrated rays and bar but fractions offset 0.015; explicit 99.99% reduction targets imply total allowed RMS 0.002223797215290, strictly less than the necessary separation. Atomic refusal retains original native surfaces and revision. This is a bounded synthetic exact-mode fixture, not general trimmed industrial surfacing parity.

### PHOTON-012: two original rational apertures, one protected native shape edit

A degree 12×12 unit affine XY native polynomial graph supports two disjoint exact rational conics, centered at (.25,.5) and (.75,.5), radius .125. Independently certify 20 homogeneous implicit zero coefficients on each original aperture, allowing either loop order. The mode is the squared rectangle perimeter times both squared circle implicit factors, normalized by 27720²/2^40. Integer (i128 intermediates) power-to-Bernstein conversion yields 169 exact dyadic coefficients. A bounded quantized scalar edit preserves the entire original 3D curves and first surface jets of both apertures and perimeter, not merely sampled points. Both actual original UV trim loops are retained. Unproved approximate conic, unsupported hardpoint, inexact stored edit, changed visibility and conflicting optical requirements refuse.

Two to four calibrated physical strokes drive one native constrained edit, each independently reraycasted and audited. The joint fixture crosses both real openings with visible native bridge and retained farther surface, plus a second physical view outside both openings. Other panels remain fixed; incident seam order ≤1, exact hardpoints, immutable original source and revision-safe replay/undo/redo. No arbitrary aperture or visibility claim.

Actual first release-optics fixture: RMS through both openings 0.008444994996336 → 1.808307989748e−14, around both openings 47.32481981703 → 1.522085928797e−14. Exact amplitude −16 mm, 81 native poles changed, visible bridge-adjacent material motion 0.058990398435 mm, three accepted steps. Independently reraycasted all 26 calibrated samples; six support hits skipped through the two apertures, both original/candidate source selections preserved and native bridge selected. Per-view material drift 0.000843307761 and 0.015404872058 px; ray lift gaps below 9.782e−12 mm. Across 396 original trim/perimeter first-jet stations, perimeter exact zero, original two rings position 1.5543e−15 and 6.6614e−16 mm, first derivatives 5.7732e−15 and 5.9953e−15 mm. Independent analytic whole-poly surface motion checked; exact algebraic proof is separate from these sampled residuals. Result explicitly maps immutable original panel source ID and original left/right conic ring indices (reversed input fixture returns [2,1]). Approximate single bad hole, unprotected hardpoint and incompatible optical view refuse atomically; stale proposal, undo and redo checked. No broad industrial parity claim.

### PHOTON-013: exact protected cross-panel optical edit

Two different original degree10×8 conic-trimmed native panels joined at an admitted original first-derivative seam can now change together. Each uses its own independently quantized exact original conic/perimeter/U=1/8 first-jet zero mode. Both complete original boundaries and first jets are algebraically unchanged, hence the actual connected shared seam remains unchanged; this is not a moving-seam operation. Two analytic optical columns act on disjoint original visible source rows, so the joint normal matrix is diagonal by construction, rank two when both original source modes are observable. One joint bounded candidate and monotone backtracking updates both stored control nets before any acceptance. Other source panels remain fixed.

Calibrated strokes must visibly span both selected original source IDs. Every view and every visible selected source within each view must independently meet its requested physical screen-ray optical reduction, original visibility/source identity and material drift. Explicit refusal if either original selected source is never visible, seam does not qualify, hardpoints are not exact mode zeros, arithmetic is not exact, or optical requests conflict. Whole-network original source revisions, re-proved cumulative mode deltas and exact replay preserve atomic commit/undo/redo. A physically connected fixed rear support is retained in the actual fixture; a foreground-support variant obstructs both original editable panels and must refuse. No arbitrary network, trim or industrial parity claim.

Actual local native fixture: both calibrated views span original left and right conic-trimmed panels joined by G1, with six original retained support hits through the two apertures and immutable source IDs preserved. Initially narrow physical studio bar correctly refused end-point singular rays; the wider calibrated finite bar admits the actual perturbed reflections without relaxing any optical or geometry acceptance tolerance. Through-panels actual ray RMS 0.01028164859344 → 1.429087814498e−13, around-panels 66.28557198554 → 1.257480214130e−13. Exact amplitudes −16 and +12 mm, 35 poles each, physical visible source movements −0.1132028410211 and +0.08490213076584 mm, rank2, three accepted steps. Actual material pixel drift 0.005694170139 and 0.008829355330 px, independently reraycasted original source ray lift below 9.095e−12 mm. At 65 independently sampled shared seam positions, original and candidate position/partials max [0,1.4322e−14,0] mm; independently checked 528 original trim/perimeter stations across both sources, position max [7.7716e−16,1.3323e−15] mm and first-jet max [5.3291e−15,4.7740e−15] mm, alongside exact whole-curve proof. Both source-specific RMS audits per view reach numerical floor. Fixed connected support turned into an actual foreground blocker hides both original editable sources; explicit visibility refusal occurs before optical evaluation. Duplicate conflicting global stroke required RMS ceilings sum 2.877752227624e−6 vs .015 mandatory separation; atomic refusal. Stale proposal and undo/redo proven. Numerical floor on this bounded physically constructed target is not general industrial parity.

Independent no-sacrifice fixture deliberately assigns conflicting original left-source samples weight 1e−8, causing global view totals to pass but its separately normalized achieved RMS 0.015 violates its own optical target. Required combined ceilings 0.001791280354046 < 0.015 mandatory separation; typed per-source conflict and unchanged revision/native surfaces. Release physical RMS through/around views 1.485651376554e−13 / 1.371550211119e−13 respectively after edit, all 19 actual camera/optical tests pass.

### PHOTON-014: moving original shared seam with exact protected apertures

Two original conic-trimmed degree10×10 native affine XY panels connected by a shared UMax/UMin non-reversed original first-derivative seam can now reshape together while that seam actually moves. Canonical s runs from fixed exterior to moving seam, mirrored on the right. Both modes contain original squared conic, fixed exterior, V perimeter, and protected s=1/8 first-jet zero factors. The shared mode uses q0=q(1,v), f=s²(8s−1)², K=49q0+(1−s)(210q0+1568); algebraically (f q² K)_s(1)=0. Both exact original Bernstein boundary and inward rows agree with one common amplitude (and the two independent interior basis rows are zero there). Thus the shared seam position and tangential first derivative may move consistently; original transverse derivative is preserved. Other prescribed edges and both complete original aperture first jets stay exact.

Exact integer power-to-Bernstein conversion of degree10×10 uses LCM2520² and separate dyadic scales 2^37 and 2^25. Three quantized actual native amplitudes (shared plus one interior per original source) are jointly solved by analytic optical Jacobian with nonzero off-diagonal shared/interior terms, rank-checked three-variable Schur complement and monotonic exact candidate backtracking. Stored net proof recovers shared amplitudes from identical seam rows, independent interior from other rows, verifies all exact stored deltas and both cumulative shared amplitudes. Original source loops, immutable fixed support, independent view/source visibility and optical acceptance, explicit conflict/occlusion and moving-seam hardpoint refusal, atomic source replay and undo/redo. Not arbitrary seam orientation, graph, trim or industrial parity.

Actual local native optical fixture: original larger perturbations correctly refused singular reflected-ray targets; a physically admitted nonzero shared starting amplitude +.5 mm and independent +3/−2 mm are recovered exactly as shared −.5, interior −3/+2 mm. Actual common native seam center moves 0.09360459916934 mm, maximum 0.1257412025964 mm, and two visible neighboring source material positions move −0.050104901268 and −0.010307027472 mm. Through-panels ray RMS 12.34618357493 → 1.434320213975e−13; around-panels RMS 39.42060920350 → 1.265783746164e−13; actual pixel drift 0.002826479463 / 0.002819251024 px, candidate ray lift below 9.095e−12 mm. Both physical views independently pass each visible original source; 63 native poles in each, rank3, three steps. Independent exact stored boundary and inward row deltas agree on both sources. Across 65 independently sampled original/candidate seam stations, shared position and partial mismatches max [0,1.7902e−14,0] mm, unchanged transverse first partial gap 1.7764e−15 mm. Across 462 protected original conic/other perimeter stations, position max2.2205e−15 and first jet max4.4410e−15 mm beside whole algebraic identity. Six real retained support hits through both apertures; actual occlusion, attempt to lock a moving seam point, incompatible physical view (allowed RMS sum .002469237722 < .015 mandatory separation) refuse atomically. Source replay and undo/redo keep original source identity. This is a bounded exact-mode synthetic reference, not general moving industrial seams.

### PHOTON-015: exact canonical G2 moving shared seam

Two original degree11×10 conic-trimmed native affine XY panels with equal physical transverse widths and non-reversed UMax/UMin order-2 seam. Common moving mode retains the exact original conic, other prescribed first-jet boundary and protected iso factors and zero transverse first derivative at the shared edge. The independent interior modes introduce a **cubic** shared-edge zero, so their entire shared second jet is zero. Exact integer Bernstein conversion (U LCM2310, V LCM2520, dyadic scales 2^37 and 2^24). Before and after editing, verify all original/candidate XYZ canonical boundary, first and second derivative row equalities using exact binary64 differences, equal shared transverse widths and identical V correspondence. This gives whole shared position, tangent and second derivative compatibility; mixed and tangential derivatives follow from the identical derivative row curves. The common seam can move and change actual shape operator identically on both supports; independent local interior adjustments cannot spoil it. No general reparameterized or arbitrary industrial G2 seam claim.

Three independently quantized variables share one actual optical inverse, exact stored cumulative common amplitude and interior replay. Measured independent native differential normal/shape-operator compatibility along actual shared seam, and actual change of shape operator at its center, separately from whole canonical coefficient proof. Original protected conics/other edges, both source-visible calibrated views and source-specific no-sacrifice conditions, occlusion and incompatible strict refusal, atomic history.

Actual local physical native reference: shared seam center moves 0.08580421590523 mm, maximum displacement 0.1152627690467 mm, and actual world shape-operator change at center **0.2844233973701 inverse mm**. Both original and edited same-orientation connected surfaces have shared normal gap 1.3547e−14 degrees, shape-operator gap 7.945e−16 inverse mm; six independently sampled canonical position/first/second jet mismatches across 65 stations [0,1.6112e−14,0,2.5583e−13,3.4198e−13,0] mm alongside exact original/candidate coefficient row compatibility. Actual calibrated ray RMS through both panels 9.214385249136 → 1.721056145382e−13, around both 30.45500840874 → 1.516888266539e−13; material drift 0.002261811062 / 0.002408464830 px, ray lift <9.854e−12 mm. Exact amplitudes common −0.5, interiors −3 and +2 mm, rank3, three steps, 70 poles changed per source; visible positions move −0.029512869888 and −0.020392523810 mm. 462 protected original conic/other boundary stations maximum position 3.5528e−15 mm and first-jet gap 6.4393e−15 mm beside whole exact algebraic preservation. Wrong G1 seam, locked moving point, true occluder, geometrically incompatible global or separately normalized underweighted source optical requests all refuse atomically. Global required ceilings sum .001842878338 vs .015 mandatory separation; per-source allowed sum .0002680096601 vs .015. Exact immutable source replay/undo/redo tested. Numerical-floor optical target is a bounded exact synthetic reference, not broad industrial parity.

### PHOTON-016: three original native panels, two independently moving G2 seams

Bounded degree12×10 original trimmed affine native chain, three distinct editable panel IDs plus immutable connected rear support. The common moving mode now has a cubic opposite-edge zero (not merely a first-jet zero), so two independently moving non-reversed equal-width G2 seams can share an original center support without disturbing one another's second jets. Each outer support uses its adjacent seam mode; middle support sums mirrored left mode, right mode, and independent interior mode with cubic zeros on both shared edges. All three original conic apertures and remaining exterior first jets are exact. Source-specific hardpoints must be zeros of every active mode. Exact integer power-to-Bernstein conversion, dyadic normalized control coefficients, quantized global stored Z coefficient sum checked exactly. Recover both common amplitudes from middle original seam rows then independent middle amplitude from original interior; all source nets re-verified, both shared original/candidate canonical XYZ position/first/second rows exactly equal.

One joint full rank-three normalized positive definite normal matrix (middle observations constrain all three variables), actual coupled Cholesky solve, exact simultaneous candidate/backtracking. Report independently moving seam points and world shape-operator changes, sampled shared normal/shape gaps, actual material/source optical residuals, independent source/view no-sacrifice and strict real occlusion/conflict. Atomic original network/revision replay and undo/redo. Bounded exact chart and topology only, no arbitrary industrial network claim. This isolated candidate descends from the unpromoted PHOTON-015 exact candidate and cannot be promoted until that predecessor receives both exact gates.

Actual local native physically calibrated fixture: independently moving left/middle G2 seam center 0.0643531619289206 mm and middle/right seam center 0.04826487144669045 mm, actual common shape-operator changes 0.20829380145205048 and 0.1562203510890379 inverse mm. Both actual edited seam normal and shape-operator gaps zero at sampled stations; 130 independent original/candidate six-jet comparisons max0.000000000000917481 mm plus exact whole original/candidate canonical row proof. Three mode amplitudes −0.5, +0.375, −2 mm; initial normalized off-diagonal coupling 0.3104425520645, rank3, two joint accepted steps. Three original source nets physically edited (70+91+70=231 poles), middle visible material shifts −0.02233270211833 mm. Through-aperture physical RMS 6.923059668392 → 1.449416194754e−13; around-aperture 23.01058955455 → 1.369401152292e−13. Actual pixel drift .002432163718/.002718575327 px; ray lift <8.241e−12 mm; nine real original foreground aperture removals, six independently accepted source/view audits. 660 original protected trim/other edge stations max position 3.9968e−15 mm and first jet 1.0659e−14 mm beside whole exact conic proof. Actual occluder, unprotected middle hardpoint, globally conflicting optical stroke, and separately normalized underweighted middle source residue .015 (despite passing weighted view total) refuse atomically. Immutable original three-source replay, stale proposal refusal and undo/redo verified. Numerical reference is a bounded exact profile, not arbitrary industrial network.

### PHOTON-017: exact world-oriented curved native optical network

Genuine world-oriented optical input is no longer required to use the world-Z affine XY graph direction. An explicit proper right-handed signed-axis permutation and exactly representable translation define a physical chart frame. Transform original native world control nets, original UV trims, calibrated camera axes/origins, finite physical strip start/direction and unchanged length into that chart exactly; refuse any rounding in stored-point transformations or improper/reflected frame. Perform the actual coupled two-seam G2 native edit, restore the original world orientation exactly, verify original/candidate canonical XYZ G2 rows in the world nets, and re-prove original immutable source modes/history. Independent actual restored world native UV lift and projection checks for every original/candidate retained hit and skipped nearer trim support, world camera/light optical residual per view and per source, material drift/hardpoints, world intrinsic G2 normal and shape change audit. No image-space shortcut and no arbitrary floating-point rotation or general chart claim.

Three original distinct curved native panels (global exact nonflat quadratic base + independent source modes) are physically rotated into a vertical world chart and translated. Two real calibrated world cameras with different physical origins and world-oriented strip lights drive the joint edit. The prior unframed XY operation must reject these world supports. Independent desired curved-surface reflection targets, world-space residual oracle, exact world X edits with unchanged world Y/Z coordinates, original per-source UV trim and seam identity, actual occlusion and weighted-source conflict refusal, revision-safe replay/undo/redo. Isolated descendant of PHOTON-016; never promote ahead of predecessor exact gates.

Actual physically curved world-native reference: proper signed-axis [2,3,1] orientation, exact translation [32,−16,8] mm; a non-dyadic camera/strip translation was correctly refused and the admitted physical second camera uses dyadic y=.3125 (another physical x origin −20). The previous unframed world-Z chart operation refuses these actual world-oriented sources. Desired curved noncoplanar native supports measured world normal difference 1.806114273467 degrees; world native X coordinates actually change while original world Y/Z coefficients remain exact. Actual WORLD calibrated/reflected ray RMS through 6.959150179468 → 4.363825070671e−12, around 21.46712673106 → 4.750467099185e−12, independently recomputed world lift max6.8744e−13 mm and projection max1.5917e−12 px. Two moving G2 seam centers .06435316193 and .04826487145 mm, actual world shape-operator changes .207520291 and .1549968014 inverse mm, original/candidate exact canonical world rows and measured candidate world normal gap5.2321e−13 degrees, shape gap4.1840e−14 inverse mm. Normalized coupling .2953441624, all 231 source poles edited on the world height axis, exact source amplitudes −.5,+.375,−2, actual nine skipped native support hits and six independently accepted world-source audits. Actual occlusion, improper/reflected axes, inexact translated point and underweighted conflicting source refuse without mutation. Exact world revision replay and undo/redo. Bounded exact orientation and curved chart, not arbitrary rigid rotation or industrial visibility.

### PHOTON-018: exact canonical G3 moving shared seam

Bounded original degree10×12 conic-trimmed native supports with identical normalized canonical V, equal physical transverse widths and non-reversed UMax/UMin order-3 seam. With t=1−s and Q=q(1,v), the common mode s² q² v²(1−v)² K, K=Q²+(2Q²+32Q)t+(Q²+48Q+256)t²−512t³, has identically zero first and third powers of t at the shared seam. The independent interior mode s²(1−s)^4 q² v²(1−v)² vanishes through its complete shared third jet. Both have exact original conic and other prescribed first-jet perimeter zeros. Exact integer Bernstein conversion (LCMs2520/27720, dyadic scales2^32/2^22). Verify complete XYZ boundary and first/second/third derivative coefficient row equality in original and candidate, with exact arithmetic and common physical orientation, not mere point samples. The common shared seam position, tangential derivatives, and compatible curvature/curvature-gradient can change; independent source interiors cannot spoil G3. This is a bounded canonical profile, not arbitrary noncanonical geometric G3.

Three actual quantized native amplitudes under joint optical rank-checked Schur solve, per-source/per-view physical acceptance and visibility, exact stored original conic and other source constraints, and immutable revision replay. Actual nonflat curved target with physically calibrated cameras/light bars, independent original source native third jets and intrinsic world shape operator plus covariant curvature-gradient gap and actual change off-center at the moving seam. Separate proper signed-axis world orientation of actual native surfaces independently verifies intrinsic curvature-gradient invariance. Actual occlusion, wrong order2 seam, incompatible global and source-specific optical constraints, moving-seam locked point refusal. Annotated isolated ancestor, no promotion before previous exact gates.

Actual curved physical native reference: common seam center moves 0.08233773987740 mm, max0.1639066074219 mm; actual intrinsic covariant curvature-gradient change at v=.375 **0.2001738863773 inverse mm²**. Actual shared curvature-gradient gap 3.669654595455e−14 inverse mm²; after exact proper signed-axis world orientation of actual native surfaces, independently measured same change 0.2001738863773 inverse mm² and shared gap1.757379087485e−14 inverse mm². Actual common shape-operator change 0.2565143140075 inverse mm, shared normal gap2.2150e−14 degrees and shape gap2.2747e−15 inverse mm. 65 original/candidate independent full-ten-component canonical jet station comparisons through order three, max4.583e−12 mm beside exact whole original/candidate XYZ coefficient row proof; transverse first-jet original preservation1.555e−15 mm. Two actual calibrated ray RMS values .004499878323269 → 1.863420460934e−13 and 32.89210171995 → 3.176594637908e−13; pixel drift .002002587333/.004479595802 px, actual ray lift below9.661e−12 mm. Exact amplitudes shared −1 and independent −2/+1 mm, rank3, two steps, 81+81 actual native poles, neighboring actual material shifts −.03543634/−.03452431 mm. Both original conic apertures and other prescribed boundary first jets: 462 independent stations max position1.999e−15 mm and first jet6.440e−15 mm; exact algebraic first-jet identity remains the proof. Actual occlusion, G2-not-G3 shared seam, locked moving point and incompatible duplicate stroke (allowed ceilings sum2.007344124084e−6 vs .015 separation) refuse atomically. Exact immutable source replay/stale/undo/redo. Bounded physically constructed reference, no broad industrial G3 claim.

Actual per-source no-sacrifice fixture: deliberately underweighted original left source (1e−14 relative sample weight) allows the strict global view RMS targets to pass, but separately normalized left-source actual residual .015 exceeds combined allowed ceilings 2.439253378284e−7. Typed ConflictingSourceViews and unchanged native surfaces/revision verified. All three actual G3 fixtures passed locally; strict all-target Clippy passed.
