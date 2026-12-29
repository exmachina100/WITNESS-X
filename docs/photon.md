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
