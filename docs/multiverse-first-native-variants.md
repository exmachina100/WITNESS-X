# Multiverse acceptance cases 29–32 — bounded native research

Owner-approved 2026-12-28 parallel research; isolated branch from
accepted C37 1d912bf42addd12e5bb739d279b79a92f8eefced. Not a release
gate or a change to the criteria.

**Native contract:** given a revision-safe, projected-normal-certified
SplineDocument, source-derived pole and world-point locks, and up to
four native UV handle sweeps, enumerate the ordered Cartesian product
(up to 32 candidates). Each handle target is its original world-space
point plus signed amplitude in mm along a normalized direction.
Alternatives are ordinary native hard-constraint previews on the same
original document; each preserves the exact ordered basis and weights,
independently checks protected pole and native world-point residuals
<= 1e-8 mm, existing network seam residual criteria and projected-normal
certificate, and rejects excessive maximum pole movement. No source
mutation during generation, and no relaxation of hard equalities.

The native physical objective is integrated area-weighted bending plus
a specified length squared times curvature-gradient energy using the
existing geometric quadrature. Second objective is RMS displacement of
the unchanged ordered poles (not world-surface Hausdorff distance).
Deterministic nondominated fronts, then fairness, RMS, enumeration ID
are the ordering; rejected alternatives cannot be ranked or committed.
Source duplicates and near-duplicates of a better-ranked feasible
alternative are explicitly excluded by the specified RMS separation;
minimum pairwise RMS is reported for retained alternatives. Pareto
front numbers describe the feasible pre-diversity pool. Point/lock
contradictions, missing regularity or numerical evidence, displacement
limits and insufficient diversity return typed outcomes without
silently substituting a surface.

Selection consumes the original revision-bound proposal. Native
SplineDocument commit independently re-solves and verifies the same
candidate; stale/foreign/rejected alternatives fail, and its undo
restores exact original geometry. This is constrained research
enumeration, not a general global optimizer or design intelligence
ranking. Positive projected normals are not a global embedding proof;
there is no collision/package-clearance, trim-aware energy, semantic
style transfer, or arbitrary topology change claim.

**Evidence fixture:** two curved compatible cubic multispan native
panels, 100 mm physical-width seam with order 2 shared
parametric continuity, protected outer-perimeter poles and a measured
native point. Three distinct feasible signed crown changes with common
locks; redundant recipe suppression, source duplicate, over-movement
and explicit locked-point conflict paths. Independent 201 native seam
stations verify residual through shared physical-width order 2, and
independently evaluate all source locks and target points. Repeat
generation checks candidates/reports/ranks exactly; stale/foreign
rejection and exact undo exercise native transaction. No generic
Class-A claim.

Artifact `native_multiverse --out multiverse-evidence` exports source
and each ranked alternative as original native WX surface records
(with exact native encode/decode) and geometry-only per-panel STEP,
plus sampled section CSV and numeric manifest. The STEP is not a
sewn solid, and no independent STEP reference is implied. The release
workflow records exact SHA and compiler.

## Verified local evidence (2026-12-30)

Pinned Rust 1.101.0: 3 new native Multiverse regressions and 8 retained
constraint/spline-network regressions passed. Strict focused Clippy
`-D warnings`, rustfmt and diff checks passed. The actual artifact
example generated and independently decoded exact native source and
alternative surfaces (eight panel records, eight geometry-only STEP
files), numerical manifest and native cross-section CSV. Source
document revision 0 is unchanged during enumeration. Deterministic
rank and measured outputs:

| Rank | Crown offset mm | RMS pole motion mm | Max pole motion mm | Fairness |
|---|---:|---:|---:|---:|
| 1 (ID2) | +2 | 0.9237604307 | 2.6666666667 | 0.07144291874 |
| 2 (ID0) | -4 | 1.8475208614 | 5.3333333333 | 0.1369893120 |
| 3 (ID4) | +6 | 2.7712812921 | 8.0000000000 | 0.4040808686 |

Minimum pairwise fixed-basis RMS = 1.8475208614 mm. Maximum lock gap
0 mm; target gap <= 7.1608e-15 mm; evaluator seam residual <=
1.7764e-15 in the documented physical-width seam convention.
Six of twelve recipes explicitly refused incompatible protected-point
movement; one exact duplicate (0 mm RMS), one source duplicate
(2.247e-15 mm RMS), and one exceeded 20 mm movement limit (133.3333 mm
measured). No rejected candidate is accessible or ranked. Native
winner selection followed by undo restored exact source surfaces
at revision 2. Artifact release validation and full source CI are
separate gates pending exact published SHA.
