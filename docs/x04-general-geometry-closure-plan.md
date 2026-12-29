# WITNESS X — General geometry closure plan (2026-12-30)

Owner direction: start implementation now using public mathematical and product information, plan the remaining work. This is a **supplement to PLAN.md**, not a new score rubric. Keep WX-K100's existing ten weights, target >=99/100, WX-D100=100, all original numerical thresholds, the existing release gates, native Rust ownership, and stable production pins. Do not claim knowledge of Parasolid internals or a commercial score without actual authorized comparison.

## Public evidence and engineering inference

- [Siemens Parasolid SDK](https://www.siemens.com/en-us/products/plm-components/parasolid/3d-modeling-sdk/): public functional scope includes freeform sheets, solids, direct edits, repair and geometric/topological inquiries. [v39 release](https://blogs.sw.siemens.com/plm-components/parasolid-v39-0-advancing-the-future-of-geometry-modeling/) describes flexible reblending and mixed representations. These are public capabilities, not claimed implementations or timings.
- [OCCT Boolean specification](https://occt3d.com/dev/doc/overview/html/specification__boolean_operations.html): independently documented intersection, splitting, classification, and reconstruction stages. Use an independent native implementation and legally permitted comparison, not copied code.
- [Robust tracing of rational surface intersections, ACM Solid Modeling 2004](https://web.mit.edu/deslab/pubs/files/SM04.pdf): demonstrates why validated parameter-space and 3D error bounds matter. [Surface to Surface Intersections survey](https://www.tandfonline.com/doi/abs/10.1080/16864360.2004.10738287): numerical tracing and interval validation are established research directions. Neither proves our implementation.
- [OCCT shape healing](https://occt3d.com/dev/doc/overview/html/occt_user_guides__shape_healing.html): public repair categories; our policy is explicit bounded repairs, never silent tolerance inflation.
- [Alias Class-A guidance](https://help.autodesk.com/view/ALIAS/2027/ENU/?guid=GUID-64611955-D2CC-44F2-98F0-D4F1FE931D8B) and [surface continuity evaluation](https://help.autodesk.com/cloudhelp/2026/ENU/Alias-Tool-Palette-Reference/files/Evaluate-palette/GUID-28B3968E-BD93-408C-8ACC-2639D55ABA52.html): distinguish numerical continuity from fair highlight flow.
- [NIST free CAD models and STEP files](https://www.nist.gov/ctl/smart-connected-systems-division/smart-connected-manufacturing-systems-group/mbe-pmi-0), [STEP analyzer](https://www.nist.gov/services-resources/software/step-file-analyzer-and-viewer), [CAx-IF recommended practices](https://www.mbx-if.org/home/cax/recpractices/): reference independent exchange coverage and validation properties. Attribute appropriately; no NIST endorsement. [ABC CAD dataset](https://deep-geometry.github.io/abc-dataset/) is a candidate for broader shape distribution, not an operations benchmark; verify individual model rights before download/use; don't upload copyrighted model collections to repository.

## Dependency architecture

Fundamental predicate and certified surface operations -> intersection graph with original native UV lifts -> trim arrangement/split -> face-region classification -> topology reconstruction -> valid shell or solid -> revision-safe preview/commit -> independent exchange. Branch discovery, branch tracing, pcurve correspondence, topology assembly, and commit must report separate success/unsupported/unresolved outcomes. Every result retains source identities, orientation, native knots/weights, units, boundary samples and achieved numerical bounds; failed operations do not mutate originals. A mesh is display evidence, not the analytic result.

C29 implements initial independent reusable stages, on exact C28 candidate 8be1805ac550217af2c033f3faecae1ae0e060e4; integration only after exact checks. It must not imply complete arbitrary geometry. Stages can iterate in parallel on already-verified inputs, then join in an end-to-end operation using explicit typed contracts.

## Remaining functional work in dependency order

| ID | Implementation | Evidence required (within existing gates) |
|---|---|---|
| J01 | Rational knot-cell subdivision with conservative 3D bounds and deterministic candidate pruning | independently known intersecting and separated cells, no lost branches |
| J02 | Generic independently charted NURBS surface intersection correction and adaptive trace | non-analytic transverse surfaces, swapped/reversed/native nonunit domains, original UV lift and closure |
| J03 | Discover all components and handle closed curves, near tangencies, singular branches | known disconnected/closed components, typed unresolved when completeness cannot be certified |
| J04 | Common/tangent face regions and degenerate edges | coincident overlap distinguished from transverse crossing and point tangency |
| J05 | Paired source pcurve construction with full-interval certificates | paired XYZ deviation/UV mapping across knots, branch continuity and source identity |
| J06 | UV arrangement and splitting of general curved boundaries, holes and crossings | retained exact rational source, winding, orientation, loop containment, adjacency |
| J07 | Split/retrim surface regions and propagate topology mappings | stable original support and edge provenance, disjoint and nested holes, reject ambiguous overlaps |
| J08 | Region classification and generalized solid composition | native face regions selected consistently for union/intersection/cut; no mesh proxy |
| J09 | Manifold reconstruction and sewing | directed paired edges, closed shells, multi-shell cavity orientation, no overlap/nonmanifold admissions |
| J10 | End-to-end intersection -> trim -> Boolean with transactions | immutable previews; source identity, valid volume/area, stable commit, undo, stale refusal; independent same-input operator results |
| J11 | Robustness primitives and tolerance audit | robust predicates and conditioning with explicit singular, near-coincident and budget-exhausted cases |
| J12 | Bounded repair of gaps, seams, slivers and short edges | classify first, measured before/after geometry and topology; reject repairs outside budget |
| J13 | Generic true normal offset/refit | original surface jets, curvature focal singularity, global self-intersection handling, whole-profile deviation |
| J14 | Rolling-ball edge/face blend with actual contact solving | original tangent contacts, trim and sew; radius and normal evidence |
| J15 | Variable-radius and G2 blend/corner transition | blend law, mixed contact types, endpoint and corner continuity, interference handling |
| J16 | Reblend, face extension, defeaturing and local direct edits | stable source lineage, valid topology after repeated edit, typed unsupported outcomes |
| J17 | General trimmed G2/G3 and guide-controlled surface construction | true original neighbor derivatives and constraint feasibility, mixed orders, nontrivial closed/concave guides |
| J18 | Class-A fairness and diagnostics | curvature comb, curvature derivative/shape operator, continuous highlight flow and protected constraints; numerical plus visual review |
| J19 | Scale and conditioning suite | same geometry translated/scaled, near-degenerate cases, deterministic bounded residuals and explicit refusal taxonomy |
| J20 | Performance/memory profiling and acceleration | fixed hardware, workload, seeds, median/p95, peak memory, repeated cold/warm edits; no tests-as-speed claims |
| J21 | AP242 edited curved B-rep exchange | native knots/weights/units/UV/edge orientation, closed-solid validity, <=0.001 mm admitted round-trip and independent area/volume/centroid |
| J22 | Independent public exchange fixtures and controlled model diversity | NIST/CAx-IF rights-verified input, loss/refusal ledger, independent readback; AP203/AP214 compatibility separately |
| J23 | Original frozen benchmark plus same-input matched operation expansion | frozen inputs/outputs/tolerances, valid operation result, maximum errors, failure and unavailable separated; authorized licensed commercial execution only |
| J24 | Disposable desktop Rust and browser WASM adapter and integrated workflows | actual runtime both targets with equivalent geometry, errors, IDs, preview/commit/undo; no production pin changes before approval |

J01–J11 are the dependency-critical path to broader B-rep (C29 starts intersection, trim, reconstruction, robustness). J12–J18 depend on it, while profiling and independent exchange fixtures can run in parallel. J19–J24 consolidate evidence without changing the benchmark definition. After the current 99 capability target, execute the already approved industrial-acceptance phase (PMI, assemblies, repeated edits, comparative workflows). This plan assigns no points for task count. Public features establish intended comparisons, not measured Parasolid scores.

## Verification on every slice
Red first where practical; native positive and adversarial tests, old regressions, strict fmt/Clippy, immutable original geometry and measured whole-profile errors where justified. Exact combined Windows/Linux and existing independent reference/release workflows must be green before integration. Record limitations separately, no unsupported generality claim.
