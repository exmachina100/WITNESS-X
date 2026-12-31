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
   - Exact degree-1x1 bilinear planar NURBS supports, linear UV trim loops, **1-to-1** STEP face/edge/vertex IDs.

2. **External Non-Convex & Multi-Holed Planar B-Reps (`ExternalAnalyticSolidKind::GeneralPlanar`)**
   - Straight-edged closed oriented 2-manifold planar solids with non-convex outer loops and `0..=16` straight inner `FACE_BOUND` hole loops per face, exact Euler-Poincare characteristic `chi = V - E + F - R = 2 - 2g`, exact Green/Divergence mass & centroid, ray-cast classification, deterministic AP242 re-export, and **1-to-1** `Exact` editable conversion via `FreeTrimRegion::new(surface, outer, holes)`.

3. **External Mixed Analytic Plates/Prisms with Circular Cylindrical Through-Holes (`ExternalAnalyticSolidKind::PlanarCylHoledPrism`)**
   - **External admission (`admit_planar_cyl_holed_prism` in `src/step/external_analytic.rs`):** Admits straight-edged planar prisms (convex or non-convex outer profile) with `1..=16` disjoint circular cylindrical through-holes parallel to the prism axis at arbitrary tilted placements in mm or inch units.
   - Strictly validates: 2 parallel holed end caps (`1` outer straight loop + `H` 1-edge `CIRCLE` `FACE_BOUND` hole loops, CW around each cap's outward normal) + `M >= 3` perpendicular 4-edge planar side walls + `H` internal `CYLINDRICAL_SURFACE` hole walls (`same_sense == false` inward normal, axis parallel to `+-prism_z`, concentric full circles lying on both cap planes, mandatory `SEAM_CURVE` `LINE` with 2 periodic 2D `PCURVE`s separated by `2*pi`, validated circle `PCURVE`s), strict non-tangent containment inside the outer polygon (`dist(center, edge) > r + 1e-6 mm`), strict pairwise disjointness (`dist(c_i, c_j) > r_i + r_j + 1e-6 mm`), exact volume/area/centroid, exact classification, and deterministic AP242 re-export.
   - Strictly rejects overlapping/tangent holes, holes tangent to or outside the outer boundary, oblique/non-parallel holes, blind/non-through holes, wrong cylinder `same_sense = .T.`, and missing seam `SEAM_CURVE`/`PCURVE`s.
   - **Exact editable conversion (`bridge_planar_cyl_holed_prism`):** Preserves **1-to-1** `Exact` face, edge, and vertex IDs for all outer planar faces (`2` caps + `M` side walls), outer straight edges, outer vertices, and each hole's original seam edge and seam vertices; splits each cylindrical through-hole wall into **8 exact 45-degree rational cylindrical octants** (`w = cos(pi/8)`, `reversed = true` for inward hole normal `-r`, explicit `ChartSplit`/`SplitFromEdge`/`ChartSplitOnFace`/`ChartSplitOnEdge` provenance) sharing bitwise-identical circular octant arcs with the CW rational circular UV hole loops on both caps (`2 + M + 8H` faces, `3M + 24H` edges, `2M + 16H` vertices, `genus = H`).

4. **External Periodic Right Circular Cylinders (`ExternalAnalyticSolidKind::Cylinder`)**
   - 8 exact 45-degree rational NURBS octants (`w = cos(pi/8)`) + 2 rational-trimmed planar caps, explicit split provenance.

5. **External Nondegenerate Right Circular Cone Frusta (`ExternalAnalyticSolidKind::ConeFrustum`)**
   - 8 exact 45-degree rational ruled conical octants (`w = cos(pi/8)`) + 2 rational-trimmed planar caps, explicit split provenance.

6. **External Regular Ring Tori (`ExternalAnalyticSolidKind::RingTorus`)**
   - Strict regular ring admission (`R > r > MAX_GAP_MM`), 2 `SEAM_CURVE` `CIRCLE`s + 4 periodic `PCURVE`s, and exact 8x8 biquadratic rational NURBS editable conversion (`64F / 128E / 64V`, `genus = 1`).

7. **External Spherical Solids (`ExternalAnalyticSolidKind::Sphere`)**
   - 1-face closed `SPHERICAL_SURFACE` admission (4-edge OCCT `DEGENERATE_PCURVE` pole layout and 2-edge meridian seam layout) and mathematically regular 18-face exact rational editable sphere (`16` 45x45 zone patches + `2` conformal inverse-stereographic polar caps, regular Jacobian ratio `1.0` everywhere including both poles).

## Explicit Refusals and Limits

- **Pointed Apex Cone (`ExternalAnalyticSolidKind::PointedCone`):** Returns `Err(ExternalEditableBridgeError::UnsupportedSolidKind(ExternalAnalyticSolidKind::PointedCone))` because `src/sewing.rs:888, 915-931, 939-943` forbids degenerate edges and singular boundary Jacobians, and a pointed cone is not a C1-smooth 2-manifold at its apex.
- Blind/counterbored/stepped holes, oblique/non-parallel holes, curved outer profiles (filleted corners on holed plates), mixed straight+circular hole loops on the same plate, horn/spindle tori, B-spline surfaces, and assemblies remain out of scope and explicitly rejected.
- Local verification in this environment ran on `rustc 1.100.0` without local Python OCCT/OCP; results are preliminary until independently verified on pinned Rust `1.101.0` and real OCCT XDE exports.
