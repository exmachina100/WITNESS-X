# Witness X — approved research roadmap

**Mission:** Geometry that understands design. Native Rust mathematical modeling for automotive and industrial design; not a mesh editor, image generator or Parasolid wrapper. Keep Witness 3D production independent and non-regressive. Start with Living Geometry and Photon; build shared mathematics before additional features. This plan is the scope authority.

| Gate | Time target (from kickoff; estimates) | Required evidence |
|---|---|---|
| X0 native foundation | days 1–30 | NURBS basis and derivatives; numerical constraints; five-patch automotive fixture; revision-safe preview/commit; reproducible tests |
| X1 LIVING | days 30–60 | connected freeform surfaces respond to a design handle; protected package geometry; seam and curvature checks; live preview |
| X2 PHOTON | days 60–90 | inverse reflection target from fixed camera/lighting; analytic normals and objective; improved reflection residual while honoring hard constraints |
| X3 GENOME | months 3–6 | measurable surface signatures, design inheritance, emotional geometry controls, feature transplantation on distinct products |
| X4 MULTIVERSE / IMMUNITY / CHRONOS | months 4–10 | constrained alternatives; geometric diagnostics and safe repair; versioned branch/merge with conflicts and rollback |
| X5 MATTER / MORPH / FIELD / SENTIENCE | months 6–12+ | material/process rules; configuration/time continuity; physical fields; multi-agent proposals under deterministic validation |
| X6 product evolution | research horizon | negative space modeling, resolution-independent geometry, real-world feedback into design DNA; industrial-grade interoperability and independent acceptance |

## Original feature register — preserve all 15
1. Living Geometry: coupled surface networks.
2. Sculpting with Light (Photon): inverse reflection control.
3. Emotional Geometry: designer-defined measurable character constraints.
4. Geometric DNA (Genome): transferable mathematical design language.
5. Quantum Design States (Multiverse): constrained design space, not quantum computing.
6. Surface Immune System (Immunity): detect and safely repair defects.
7. Geometry Time Machine (Chronos): reversible history and semantic merge.
8. Material-Aware Geometry (Matter): process-informed geometry.
9. Fourth-Dimensional Surfacing (Morph): continuous configuration/time.
10. Geometry from Forces (Field): editable surface solutions for physical/style fields.
11. Geometry Transplantation: transferable curvature and feature behavior.
12. Designing the Invisible: protected negative-space volumes.
13. Resolution-Independent CAD: controlled refit/simplification with error bounds.
14. Autonomous Geometric Intelligence (Sentience): competing agent proposals, deterministic kernel decisions.
15. Self-Evolving Product: feedback-driven next-generation geometry.

## Sprint X0 sequence
- X0.1 implement native rational bicubic Bézier evaluation and analytic parametric derivatives through order 3 (a one-span NURBS special case); independently validate math.
- X0.2 create a five-patch panel; first restricted analytic shape mode with locked outer perimeter, fixed x/y, adjustable center crown. Measure equal-parameter C0–C3 seam residuals and sample regularity. Preview must be nonmutating and stale commits rejected. This is a constrained prototype, not a general network solver.
- X0.3 general knot vectors, weights and surface evaluation; nonuniform knot tests and derivatives; patch import/export exchange format.
- X0.4 arbitrary patch graph, exact hard constraints, sparse least squares / nonlinear optimization; incompatible constraints return typed failures. Orientation, unequal domains, trimmed boundaries and G1–G3 geometric continuity are distinct gates.
- X0.5 connect a disposable Witness 3D fixture via an adapter and its revision-safe preview flow; independent compatibility tests. No write to production until specifically authorized.
- X0.6 fixed-camera Photon proof, with forward optical residual before inverse solving. Verify target improvement, feasibility and shape preservation.

## Acceptance and no drift
Initial goals: boundary deviation <= 0.01 mm, G1 normal-angle <= 0.1 degrees, explicit G2/G3 numerical tests (not inferred from appearance); preview 30–60 FPS and simple commit under 1s on defined hardware; protected hardpoints; STEP round-trip; original model unchanged after rejected edits. Only the restricted fixture's tighter parametric checks apply in X0.2. No universal Class-A certification claim. Every feature needs numeric and visual evidence where relevant. Changes to objective, priority order, target geometry or acceptance gates require documented owner approval; experiments may refine method, not silently weaken goals. Do not substitute UI animation, mesh deformation, screenshots or language-model guesses for geometric results. Maintain STATUS.md and ADRs after each change. Start new sessions with AGENTS.md and this file.

## Owner-approved additional objective — competitive kernel excellence (2026-12-27)
Preserve the existing gate sequence, all 15 feature objectives and mandatory acceptance thresholds. Alongside each gate, progressively establish reproducible competitive evidence against OCCT and Parasolid. The long-term ambition is to surpass Parasolid on standard kernel capabilities, independently of design-intelligence performance; this is a research target, not a current claim or guarantee.

- WX-K100 standard kernel index (weights sum to 100): mathematical accuracy 10, surface continuity/fairness 15, topology 15, booleans 10, blending/offsetting/trimming 10, performance 10, numerical stability 10, design intent/constraint preservation 10, interoperability 5, memory/scalability 5. Aspirational target >=98/100 and higher than measured Parasolid on the same suite; report individual category gaps, not just aggregate scores.
- WX-D100 independent design-intelligence index: cover all 15 original feature objectives, with explicit measurable acceptance tests and published weights fixed before comparison. Aspirational target 100/100 against the agreed suite and higher than competing implementations where comparable. Do not award points for feature names or untested claims.
- Use identical public synthetic fixtures, operation semantics, units, tolerances, hardware and documented kernel versions. Record correctness, failures, residuals, median/p95 latency, memory, scaling, reproducibility and commit/CI evidence. Invalid results cannot earn speed credit. Distinguish unsupported, untested and failed cases; report coverage separately. No tolerance relaxation or cherry-picking.
- Develop the benchmark harness incrementally alongside approved gates; use native Rust evidence and independent references, OCCT where legally available, and Parasolid only with authorized licensed access. No paid services or confidential data. Until comparative execution exists, label scores hypothetical or unavailable, never verified rankings.
- Keep WITNESS-X isolated from production Witness 3D; X0.5 remains disposable adapter validation. Record benchmark evidence and limitations in STATUS.md as development advances. This objective supplements, not replaces, the existing roadmap and does not authorize skipping gates.

## Owner-approved priority — Native STEP Exchange (2026-12-27)
Develop the next 20-item STEP workstream alongside remaining general curved B-rep work in X0.4, before claiming industrial exchange readiness. Preserve all existing gates and the disposable X0.5 adapter; no production changes. AP242-first, with explicitly tested AP203/AP214 compatibility. Native Rust geometry/topology translation; no OCCT or Parasolid runtime dependency. Evaluate ruststep/Truck as candidate references or parsing components only after license, security and architecture review; no dependency adoption is implied.

### Twenty implementation slices (test-first, independently verified)
1. Bounded ISO 10303-21 lexical parser.
2. Entity records, reference resolution and malformed/cyclic input handling.
3. Schema detection and explicit supported-entity profiles.
4. Units, tolerances and coordinate normalization.
5. B-spline and rational curve translation.
6. Exact rational NURBS surface translation, knots and weights.
7. Analytic plane/cylinder/cone/sphere/torus supports as native capability permits.
8. Placement and coordinate transformations.
9. Vertex and edge geometry.
10. Oriented edges and parameter-space correspondence.
11. Trim loops, pcurves and orientation.
12. Advanced faces with original supports preserved.
13. Shell reconstruction.
14. Manifold and orientation validation.
15. Tolerance and gap diagnostics; no silent healing.
16. Solid reconstruction for supported topology, explicit rejection otherwise.
17. Deterministic STEP export.
18. Supported colours and layers with explicit metadata coverage.
19. Independent import/export round-trip validation.
20. Industrial exchange benchmark suite with public synthetic fixtures and authorized CAD references.

### Acceptance and roadmap integration
Target round-trip surface deviation <=0.001 mm on admitted fixtures, boundary gap <=0.01 mm, G1 deviation <=0.1 degrees, explicit G2/G3 checks where applicable; preserve rational knots/weights, units, orientation and closed-solid integrity. Report unsupported entities, partial coverage and failures; zero silent corruption. Do not claim general STEP or Class-A certification from a restricted subset. Record actual residuals, topology, median/p95, memory and CI evidence under WX-K100 interoperability. Test AP242 first; AP203/AP214 compatibility is a separate coverage matrix. Full assemblies and PMI follow the core exchange workstream as later industrial interoperability extensions, not prerequisites for the initial parser. X0.5 disposable adapter and X0.6 Photon retain their existing acceptance criteria; no skipped gates.

Industrial demonstration: import an authorized automotive exterior STEP fixture, perform a protected native surface edit, export and independently re-import; validate unchanged regions and intended edits separately. Future Geometry Awakening research under X1/X3/X5: infer symmetry, hardpoints, feature relationships and editable constraints from imported geometry; require deterministic validation and explicit uncertainty, never claim recovery of original CAD history. Preserve all 15 original objectives and WX-K100/WX-D100 targets.

## Owner-approved parallel research activation (2026-12-28)
Begin isolated research prototypes in parallel with X0.4; this supplements the gate sequence, not an X0.4 exit or permission to release prematurely. Temporary branches research/photon, research/genome, research/multiverse, research/living, research/immunity and research/chronos may be based on the current integration lane. No historical branch reuse. Next 40 slices: core 15, Photon 8, Genome 5, Multiverse 4, Living 3, Immunity 3, Chronos 2. Each branch owns distinct modules/tests; shared interface changes require coordination. Preserve all 15 objectives, WX-K100 and WX-D100, mandatory tolerances and disposable adapter gate. Merge only after exact-SHA validation and integration review. Main and production Witness 3D remain untouched. Research prototypes do not count as completed gates. Eight-week prototype schedule is a planning estimate, not a delivery guarantee.

## Owner target refinement (2026-12-28)
WX-K100 target is now at least 99/100; WX-D100 remains 100/100. Pursue independent parallel workstreams with separate evidence and scores. Neither score is a prerequisite for beginning research on the other. Preserve all original release gates, matched benchmark rules, and acceptance tolerances. No score credit for branch creation, plans, or untested features.

## Owner-approved boundary-first surfacing priority (2026-12-29)
Within X0.4, prioritize an integrated industrial-design surface-construction
workflow: four compatible rational boundary curves, general edge basis
alignment, per-edge G0/G1/G2 with immutable neighbouring faces, interior
guides, N-sided fills and free-form trim/retrim. See
[the surface-first acceptance plan](docs/x04-boundary-surfacing.md).
This priority supplements existing intersection, B-rep, STEP and research
work; it does not waive any acceptance or release gate.

## Owner surfacing acceptance refinement (2026-12-29)
For xNURBS-like functionality, prioritize native G1/G2 to immutable
neighbors and smooth internal N-sided seams, then general valid boundary
closure (concave/curved/2-sided/closed-curve), interior guide curves,
flatness/tension/quad layout and quality controls. Base closure must not
depend on accepting a suggested quad layout. See the detailed
[boundary-first plan](docs/x04-boundary-surfacing.md). Add a separate
Rust kernel WASM target and the WITNESS 3DX adapter in S08, preserving
the native desktop product. Original tolerances, X0.4 through X0.6 and
all 15 research objectives remain mandatory. Do not substitute sampled
meshes for mathematical surfaces or claim third-party parity prematurely.

## Owner-requested industrial capability gap audit (2026-12-29)
The [public-source industrial capability gap matrix](docs/industrial-capability-gap-audit.md)
adds explicit acceptance for variational constraints, general topology,
loft/sweep/blend/offset, projection/imprint, repair, local editing,
analysis and long-term hybrid geometry. xNURBS's own variational layer
and Parasolid's documented modeling functions are separate functional
targets. Preserve the native Rust implementation and existing priority
order, numerical thresholds, original 15 objectives, matched evidence
requirements and all release gates.

## Owner-approved integrated surfacing parity batch (2026-12-29)
Execute the following as one coordinated batch from the accepted X0.4
integration lane. Prioritize 1, 2 and 8 for side-by-side designer testing.
No release gate, prior acceptance rule, or research objective is waived.

1. Trimmed-edge continuity: G1/G2 to actual source trim pcurves, rather
   than only isoparametric source grids; retain native correspondence.
2. 3D curved outlines: valid spatial curved and single/multiple closed
   curves, with real native NURBS support and valid trim/topology.
3. Mixed G0/G1/G2 chosen independently per boundary in one solve.
4. Interior open or closed guide curves, including floating guides.
5. Flatness [0,1] default 0.95; tension [0,1] default 0.5; optional
   quad-sided layout; boundary flow Natural, Normal, Next, Adjacent.
6. Auto/High/Max quality; satisfy tolerances distance 0.001 cm (0.01 mm)
   and angle 0.1 degrees. Preserve tighter existing numerical gates.
7. Structured refusals with measured residuals and explicit unmet targets;
   reject unsupported or infeasible combinations without silent downgrade.
8. One callable typed app interface for native desktop Rust and a separate
   browser WASM build, returning real analytic surfaces and diagnostics.
   Verify a runtime round trip, not just target compilation.

For each item distinguish implemented/admitted scope, explicit refusal and
general feature gaps. Compare independently against authorized industrial
fixtures before claiming parity. No third-party proprietary implementation
reuse. See [batch acceptance](docs/x04-surfacing-parity-batch.md).

## Broader core checkpoint (2026-12-29)
The owner requested that surfacing not displace the original kernel plan.
See [next core acceptance priorities](docs/x04-next-core-acceptance.md).
Resume general intersection tracing, embedded curved B-rep and STEP before
claiming X0.4 completion; the original parallel research allocation and
X0.5/X0.6 gates remain intact.

## Owner-approved later industrial acceptance phase (2026-12-29)
First close the existing WX-K100 / WX-D100 and Parasolid capability gap,
including current eight surfacing requirements and all original release
gates. The following is the subsequent acceptance phase, not a diversion
or a replacement for the 99-score objective. See
[industrial acceptance benchmark plan](docs/industrial-acceptance-benchmark-plan.md).

## Owner clarification: engineering task batches (2026-12-29)
"Next 40" means forty distinct engineering implementation tasks for missing
capabilities, not forty samples of the same feature. Each task has a
meaningful code change and the minimum sufficient positive, adversarial
and regression verification. Tests remain mandatory; their count is not
the task score. See [40-task capability closure queue](docs/x04-forty-functional-tasks.md).
Current Parasolid/WX-K100 gate remains first; industrial acceptance follows.

## Next distinct engineering batch B (owner, 16:06 IST)
Continue monotonically from accepted 050ddb5. Use the [next 40 functional
capabilities](docs/x04-next-forty-capabilities.md), preserving the prior
queue and strict gates. Cover missing generality, not additional samples
of already implemented functions. Later industrial benchmarks remain
deferred until the existing capability benchmark is met.

## Next distinct engineering batch C (continuation, owner 17:54 IST)
Batch B accepted at d79d8464 with bounded profiles and verified exact gates.
Continue actual missing geometry and interoperability via
[batch C functional capabilities](docs/x04-capability-batch-c.md). The 99 target
remains; no new score without full matched normative evidence.
