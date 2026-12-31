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

4. **External Mixed Analytic Plates/Prisms with Blind Cylindrical Flat-Bottom Pockets & Through Counterbored/Stepped Coaxial Holes (`ExternalAnalyticSolidKind::PlanarSteppedPocketPrism`)**
   - **External admission (`admit_planar_stepped_pocket_prism` in `src/step/external_analytic.rs`):** Admits straight-edged planar prisms (convex or non-convex outer profile) with up to `16` combined disjoint cavities at arbitrary tilted placements in mm or inch units:
     - **Blind cylindrical flat-bottom pockets** (top-entry or bottom-entry): `1` circular `FACE_BOUND` entry hole on the entry cap + `1` internal `CYLINDRICAL_SURFACE` (`same_sense == false`, axis parallel to `+-prism_z`, mandatory `SEAM_CURVE` `LINE` + 2 periodic 2D `PCURVE`s separated by `2*pi`, validated circle `PCURVE`s) + `1` circular flat-bottom `PLANE` floor disk (`depth > 1e-6 mm`, remaining bottom thickness `height - depth > 1e-6 mm`, outward floor normal pointing toward the entry cap, matching circle winding).
     - **Through counterbored / stepped coaxial holes** (top-counterbored or bottom-counterbored): `1` circular `FACE_BOUND` bore entry hole + `1` circular `FACE_BOUND` pilot exit hole + `2` coaxial internal `CYLINDRICAL_SURFACE` walls (`same_sense == false`, `r_bore > r_pilot + 1e-6 mm`, concentricity `<= 1e-6 mm`, mandatory `SEAM_CURVE` + periodic `PCURVE`s on both) + `1` annular `PLANE` shoulder face at `z_step in (1e-6, height - 1e-6)` with outer `r_bore` CCW and inner `r_pilot` CW circular loops around the shoulder outward normal.
   - Strictly validates: zero leftover/unmatched cylinder faces or cap holes, strict non-tangent containment inside `outer_2d` (`dist(center, edge) > r_env + 1e-6 mm`), strict pairwise disjointness across all pockets and counterbores (`dist(c_i, c_j) > r_env_i + r_env_j + 1e-6 mm`), exact volume, exact surface area, exact asymmetric 3D centroid, exact Euler-Poincare characteristic `chi = 2 - 2 * counterbores.len()`, exact point classification, and deterministic AP242 re-export.
   - Strictly rejects: inverted floor/shoulder normals, non-coaxial counterbores, invalid radii (`r_bore <= r_pilot`), zero/through-depth blind pockets, cavity-cavity or cavity-outer tangency/overlap, oblique/non-parallel axes, and missing `SEAM_CURVE`/`PCURVE`s.
   - **Exact editable conversion (`bridge_planar_stepped_pocket_prism`):** Preserves **1-to-1** `Exact` face, edge, and vertex IDs for all outer planar faces (`2` caps + `M` walls), every blind pocket floor disk, every counterbore annular shoulder face, outer straight edges/vertices, and every original cylinder seam edge/vertex; splits each internal cylindrical wall (`P + 2C` cylinders) into **8 exact 45-degree rational cylindrical octants** (`w = cos(pi/8)`, `reversed = true`) sharing bitwise-identical circular octant arcs with the trimmed planar caps, floor disks, and annular shoulders (`2 + M + P + C + 8*(P + 2C)` faces, `genus = C`).

5. **External Mixed Analytic Plates/Prisms with Coaxial Conical Countersinks & Cylindrical Through Bores (`ExternalAnalyticSolidKind::PlanarCountersunkPrism`)**
   - **External admission (`admit_planar_countersunk_prism` in `src/step/external_analytic.rs`):** Admits straight-edged planar prisms (convex or non-convex outer profile) with `1..=16` disjoint through countersunk holes (top-entry or bottom-entry, or mixed) at arbitrary tilted placements in mm or inch units:
     - Each countersunk hole consists of a circular `FACE_BOUND` entry opening (`r_outer`), a nondegenerate internal `CONICAL_SURFACE` frustum (`same_sense == false`, `semi_angle in (0, pi/2)`, `r_outer > r_pilot + 1e-6 mm`, `r_pilot > 1e-6 mm` with no apex singularity, exact conical radius law `r0 + z_cone * tan(alpha)` at both ends, mandatory `SEAM_CURVE` `LINE` + 2 periodic 2D `PCURVE`s separated by `2*pi`, validated circle `PCURVE`s), a shared closed `CIRCLE` transition edge (`e_trans`, radius `r_pilot`) with opposite oriented incidence, and a coaxial internal `CYLINDRICAL_SURFACE` pilot through bore (`same_sense == false`, mandatory `SEAM_CURVE` + periodic `PCURVE`s) exiting at the opposite cap's circular `FACE_BOUND` hole.
   - Strictly validates: zero leftover/unmatched faces or cap holes, strict non-tangent containment inside `outer_2d` (`dist(center, edge) > r_outer + 1e-6 mm`), strict pairwise disjointness (`dist(c_i, c_j) > r_outer_i + r_outer_j + 1e-6 mm`), exact frustum+cylinder volume/area/asymmetric 3D centroid, exact Euler-Poincare characteristic `chi = 2 - 2K`, exact perpendicular-distance classification, and deterministic AP242 re-export.
   - Strictly rejects: tangent/overlapping countersinks, outer-boundary tangency, mismatched cone radius/semi-angle, non-coaxial cone and pilot bore, oblique axes, missing `SEAM_CURVE`, corrupted cone `PCURVE`s, inverted `same_sense = .T.`, and `r_outer <= r_pilot` or apex singularities.
   - **Exact editable conversion (`bridge_planar_countersunk_prism`):** Preserves **1-to-1** `Exact` face, edge, and vertex IDs for all outer planar faces (`2` caps + `M` side walls), outer straight edges/vertices, and all original cone and cylinder seam edges/vertices; splits each conical countersink wall and each pilot cylinder wall into **8 exact 45-degree rational ruled octants** (`w = cos(pi/8)`, `reversed = true`) sharing bitwise-identical circular octant arcs along the transition circle `e_trans` and cap hole loops (`2 + M + 16K` faces, `genus = K`).

6. **External Periodic Right Circular Cylinders (`ExternalAnalyticSolidKind::Cylinder`)**
   - 8 exact 45-degree rational NURBS octants (`w = cos(pi/8)`) + 2 rational-trimmed planar caps, explicit split provenance.

7. **External Nondegenerate Right Circular Cone Frusta (`ExternalAnalyticSolidKind::ConeFrustum`)**
   - 8 exact 45-degree rational ruled conical octants (`w = cos(pi/8)`) + 2 rational-trimmed planar caps, explicit split provenance.

8. **External Regular Ring Tori (`ExternalAnalyticSolidKind::RingTorus`)**
   - Strict regular ring admission (`R > r > MAX_GAP_MM`), 2 `SEAM_CURVE` `CIRCLE`s + 4 periodic `PCURVE`s, and exact 8x8 biquadratic rational NURBS editable conversion (`64F / 128E / 64V`, `genus = 1`).

9. **External Spherical Solids (`ExternalAnalyticSolidKind::Sphere`)**
   - 1-face closed `SPHERICAL_SURFACE` admission (4-edge OCCT `DEGENERATE_PCURVE` pole layout and 2-edge meridian seam layout) and mathematically regular 18-face exact rational editable sphere (`16` 45x45 zone patches + `2` conformal inverse-stereographic polar caps, regular Jacobian ratio `1.0` everywhere including both poles).

## Explicit Refusals and Limits

- **Pointed Apex Cone (`ExternalAnalyticSolidKind::PointedCone`):** Returns `Err(ExternalEditableBridgeError::UnsupportedSolidKind(ExternalAnalyticSolidKind::PointedCone))` because `src/sewing.rs:888, 915-931, 939-943` forbids degenerate edges and singular boundary Jacobians, and a pointed cone is not a C1-smooth 2-manifold at its apex.
- Multi-stepped (>2 diameters) holes, double-sided countersinks, blind conical/countersunk pockets, mixed hole families (e.g. countersinks + counterbores/pockets/plain through-holes) on the same plate, oblique/non-parallel holes, curved outer profiles (filleted corners on holed plates), mixed straight+circular hole loops on the same plate, horn/spindle tori, B-spline surfaces, and assemblies remain out of scope and explicitly rejected.
- Local verification in this environment ran on `rustc 1.100.0` without local Python OCCT/OCP; results are preliminary until independently verified on pinned Rust `1.101.0` and real OCCT XDE exports.
