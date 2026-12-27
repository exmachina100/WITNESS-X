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
