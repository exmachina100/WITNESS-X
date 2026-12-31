# X0.4 External Analytic STEP to Editable Native B-Rep Bridge

## Scope

This slice adds an explicit, additive bridge from admitted `ExternalAnalyticSolid` records (`src/step/external_analytic.rs`) to canonical editable `NativeHoledTrimShell` solids (`src/trim/holed_shell.rs`) in `src/step/external_editable_bridge.rs`.

Entry points:
- `StepFile::external_analytic_solid(&self, solid_id: u64) -> Result<ExternalAnalyticSolid, StepError>`
- `export_external_analytic_solid(solid: &ExternalAnalyticSolid) -> Result<String, StepError>`
- `ExternalAnalyticSolid::to_editable_native_shell(&self) -> Result<ExternalEditableSolid, ExternalEditableBridgeError>`
- `StepFile::external_analytic_editable_shell(&self, solid_id: u64) -> Result<ExternalEditableSolid, ExternalEditableBridgeError>`

No existing STEP parser defaults, Boolean algorithms, or tolerance/score criteria are modified.

## Supported Families and Exact Mathematical Mapping

1. **External Convex Planar Polyhedra (`ExternalAnalyticSolidKind::ConvexPlanar`)**
   - Converts each validated external planar face directly to an exact bilinear planar NURBS `Surface` (`S(u, v) = origin + u * x + v * y`, degree 1x1, padded UV domain to avoid 1-ULP boundary overshoot while keeping exact affine plane geometry) trimmed by exact degree-1 UV line segments from the external `VERTEX_POINT` loop.
   - Preserves **1-to-1** STEP face, edge, and vertex source IDs (`ExternalFaceProvenance::Exact`, `ExternalEdgeProvenance::Exact`, `ExternalVertexProvenance::Exact`).

2. **External Non-Convex & Multi-Holed Planar B-Reps (`ExternalAnalyticSolidKind::GeneralPlanar`)**
   - **External admission (`admit_general_planar` in `src/step/external_analytic.rs`):** Admits straight-edged closed oriented 2-manifold planar solids with non-convex faces and `0..=16` inner `FACE_BOUND` hole loops per face (e.g., extruded concave L-brackets, rectangular through-hole solids, multi-hole genus-2 plates) at arbitrary tilted placements in mm or inch units.
   - Enforces strict coplanarity (`<= 1e-6 mm`), simple non-self-intersecting loops without 180-degree foldbacks, unique CCW outer loop and strictly CW hole loops (no duplicate `FACE_OUTER_BOUND`), strict pairwise loop separation (`> 1e-6 mm`, rejecting touching or crossing loops), strict hole containment inside the outer loop and mutual exclusion between holes, opposite-edge manifold incidence 2, connected face graph, single-cycle vertex links, exact Euler-Poincare characteristic `chi = V - E + F - R = 2 - 2g`, positive volume (`> 0`) via exact Divergence/Green's theorem integrals, exact ray-cast point-in-solid classification (concave notches and through-holes classify `Outside`), and deterministic AP242 re-export preserving `FACE_OUTER_BOUND` and all `FACE_BOUND` holes.
   - **Exact 1-to-1 editable conversion (`bridge_general_planar`):** Builds exact bilinear planar NURBS supports trimmed via `FreeTrimRegion::new(surface, outer, holes)` (reversing UV loops and setting `NativeSewFace.reversed = true` when `same_sense == false` so `FreeTrimRegion` sees CCW outer + CW holes while sewing preserves the exact `-plane.z` normal and original edge directions). Preserves **1-to-1** `Exact` face, edge, and vertex IDs with zero convex-hull collapse or hole removal.

3. **External Periodic Right Circular Cylinders (`ExternalAnalyticSolidKind::Cylinder`)**
   - 8 exact 45-degree rational NURBS octant charts (`w = cos(pi/8)`) aligned to `seam_azimuth_rad` + 2 exact rational-trimmed planar circular caps, preserving cap/seam/vertex IDs and explicit split provenance.

4. **External Nondegenerate Right Circular Cone Frusta (`ExternalAnalyticSolidKind::ConeFrustum`)**
   - 8 exact 45-degree rational ruled conical octants (`w = cos(pi/8)`) aligned to `seam_azimuth_rad` + 2 exact rational-trimmed planar circular caps, preserving cap/seam/vertex IDs and explicit split provenance.

5. **External Regular Ring Tori (`ExternalAnalyticSolidKind::RingTorus`)**
   - Strict regular ring admission (`R > r > MAX_GAP_MM`), 2 `SEAM_CURVE` `CIRCLE`s + 4 periodic 2D `PCURVE`s, CCW `(u, v)` winding, deterministic AP242 re-export, and exact 8x8 biquadratic rational NURBS editable conversion (`64F / 128E / 64V`, `genus = 1`).

6. **External Spherical Solids (`ExternalAnalyticSolidKind::Sphere`)**
   - 1-face closed `SPHERICAL_SURFACE` admission (both 4-edge OCCT `DEGENERATE_PCURVE` pole layout and 2-edge meridian seam layout), deterministic AP242 re-export, and mathematically regular 18-face exact rational editable sphere (`16` 45x45 zone patches + `2` conformal inverse-stereographic polar caps on `[-0.5, 0.5]^2` trimmed at `u^2 + v^2 = (sqrt(2) - 1)^2`, regular Jacobian ratio `1.0` everywhere including both poles).

## Explicit Refusals and Limits

- **Pointed Apex Cone (`ExternalAnalyticSolidKind::PointedCone`):** Returns `Err(ExternalEditableBridgeError::UnsupportedSolidKind(ExternalAnalyticSolidKind::PointedCone))` because `src/sewing.rs:888, 915-931, 939-943` forbids degenerate edges and singular boundary Jacobians, and a pointed cone is not a C1-smooth 2-manifold at its apex.
- Curved edges on multi-holed planar faces (e.g., circular holes in planar plates — mixed plane+cylinder B-reps), horn/spindle tori (`R <= r`), B-spline surfaces, and assemblies remain out of scope and explicitly rejected.
- Local verification in this environment ran on `rustc 1.100.0` without local Python OCCT/OCP; results are preliminary until independently verified on pinned Rust `1.101.0` and real OCCT XDE exports.
