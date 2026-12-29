# WITNESS X: industrial surfacing and Parasolid capability gap audit

Owner request 2026-12-29: make sure the native kernel roadmap covers the
capabilities required by an xNURBS-like surface workflow and conventional
industrial modeling. This is a functional target and acceptance index, not
a claim of matched benchmark parity or an authorization to depend on
third-party kernels. All code remains original native Rust.

## Public source distinction

[xNURBS product](https://www.xnurbs.com/product/) identifies its own
variational geometry engine. Its [features](https://www.xnurbs.com/) and
[release notes](https://www.xnurbs.com/whats-new/) describe constrained
surface generation, interior data, control of degree and spans,
regeneration and conflict feedback. Those are not necessarily operations
provided by the host application's geometry kernel. Our design needs both
a variational surface solver and a general exact modeling/topology kernel.

Siemens' [Parasolid overview](https://www.siemens.com/en-us/products/plm-components/parasolid/),
[SDK overview](https://www.siemens.com/en-us/products/plm-components/parasolid/3d-modeling-sdk/),
[advanced surfacing brochure](https://www.plm.automation.siemens.com/en_sg/Images/3847_tcm963-7382.pdf),
[version 31.1](https://blogs.sw.siemens.com/plm-components/parasolid-version-31-1-release-highlights/),
[version 38](https://blogs.sw.siemens.com/plm-components/whats-new-in-parasolid-v-38-0/),
[version 39](https://blogs.sw.siemens.com/plm-components/parasolid-v39-0-advancing-the-future-of-geometry-modeling/),
and [data exchange](https://blogs.sw.siemens.com/plm-components/parasolid-data-exchange/)
describe broad modeling, analysis, hybrid bodies and repair. We use
these public functional descriptions and independent mathematical
tests; we do not copy proprietary APIs/code, assume undocumented
internals, or claim to have matched a licensed implementation.

## Gap matrix and explicit acceptance

Reference baseline: integrated 5cd0cdd, bounded native rational fills,
conditional G1/G2 two-sided bridge, existing graph, trimming, STEP and
orthogonal solid APIs. Existing PLAN.md gates and tolerances remain in
force; "partial" is not interchangeable with industrial operation.

| Priority | Native capability | Current gap / next acceptance |
|---|---|---|
| P0 | Variational shape construction | General constraint set, hard/soft separation, energy/fairness objective, adaptive degree/span budget, stable solution and clear conflicts. Prove original constraints and independent fairness improvements, not just attractive visuals. |
| P0 | Neighbor and internal patch continuity | Multi-edge G0/G1/G2 requests independently, trimmed/partial edges and orientation, compatible junction conditions. Fix source faces; report each seam and all unmet constraints. No silent downgrade; a lower-continuity preview needs explicit acceptance. Current two-sided and corner-fan scope is restricted. |
| P0 | Hole closure and quad layout | Valid closed 1/2/3/N-edge and L-shaped inputs, nonplanar and curved projected loops, concave loops and islands, degeneracies; topology suggestion independent of base fill. Preserve native edges, reject self-intersection/invalid topology, report patch count, G1/G2, deviation, fairness. |
| P0 | Interior shape controls | Hard guide curves, points, normals and tangencies; loft/sweep rail and section correspondence, endpoint/vertex matching; independent guide deviation, constraint infeasibility and undo. |
| P0 | Explicit surface degree/spans | Exact basis conversion and bounded refit, editable construction dependencies, regeneration after changed input, robust conflict visualization data. Check native deviation and protected edge behavior independently. |
| P0 | Trim, projection and imprint | General curve/curve, curve/surface and surface/surface intersection with all branches and native paired UV curves; projection by closest point, vector and perspective; trim, retrim, split, extend to target and imprint. Preserve support and report tangency/coincidence/ambiguity. |
| P0 | Topological integration | Sew/knit sheets to consistent oriented shells, distinguish sheet/solid/general result type, preserve identity and shared edges. Check manifold topology, gaps, closedness, orientation and volume; partial results are explicit. |
| P0 | Edited industrial exchange | Export edited curved supports, pcurves, topology, units/placements and metadata; external CAD roundtrip <=0.001 mm on admitted fixtures, no silent entity loss. |
| P1 | Loft, sweep, revolve, profile operations | Native rational section/path profiles, variable section, rails, tangent/curvature constraints, rotation and multi-profile correspondence; expose seam and profile residuals. Construction no longer confined to basic app adapters. |
| P1 | Blend, fillet and chamfer | Face-face and edge-based blends, constant/variable radius and width, G2 transition, setback/corner treatment, caps/overflow, reblending after face edits. Measure radius/continuity and report infeasible boundaries. |
| P1 | Offset, shell and thicken | Bounded exact/approximated offset with error certificate, self-intersection and singularity diagnostics, offset chains and gap treatment, hollow/thicken valid bodies. Verify thickness and valid topology. |
| P1 | Direct editing and topology | Move/replace/extend faces, preserve or regenerate edges, local repair, feature removal, Boolean sheet/wire/solid interactions, region tracking and persistent entity references. Undo and rollback all failed proposals. |
| P1 | Model healing and quality | Locate invalid topology, small gaps, degenerate curves, self-intersections, sliver faces, repair/refit within explicit limits, downgrade complex geometry to analytic forms only within tolerance. No silent healing. |
| P1 | Native analysis construction | Exact/controlled sections, silhouettes and projection curves, isoclines, draft, curvature/normal/fairness, deviation, volume/area and centroid. Explicit error and hardware evidence. |
| P2 | Hybrid and scale | Later native mixed precise/faceted workflows, scan/mesh-to-NURBS fitting with measured error, optional implicit/lattice geometry, large-model memory and multithreaded query measurements, robust tessellation with edge positions. Keep display mesh separate from canonical NURBS. |
| P2 | Interchange beyond STEP | Evaluate IGES and legal/native interoperability requirements; explicit lossy mapping and validation. Neither XT file support nor access to a proprietary runtime is assumed. |

## Benchmark and release rules

Each operation needs synthetic analytic references, representative
automotive/industrial shape tests, malformed/degenerate/infeasible cases,
same-semantics native timings and memory. Where legally accessible,
execute matching fixtures in comparator kernels (OCCT/Parasolid);
no commercial comparison score from internal test counts. Preserve
WX-K100 and WX-D100 independent targets, all 15 innovations, production
Witness 3D independence, disposable adapter gate and separate Rust WASM
target. This audit supplements the existing order; it does not supersede
the immediate G1/G2, closure, guides and surface-quality priorities.
