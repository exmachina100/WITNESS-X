# Bounded External CAD (OCCT / AP214 / AP242) Analytic B-rep Admission

## Diagnosis of External OCCT XDE Refusals
On C41 (`ef0901ab5e8e54c81e68a10bbc7f88c7667526f4`), an external OCCT XDE (`STEPCAFControl_Writer` / `STEPControl_Writer`) analytic box was refused by both existing geometry routes:
1. **`convex_solid(id)` → `UnsupportedEntity(edge_curve_geom_id)`**: `src/step_compat/topology.rs` (`planar_face` line 563–564 and `edge_point` line 490) called `self.simple(support_id, "LINE", 3)` directly on `EDGE_CURVE.edge_geometry` without unwrapping `SURFACE_CURVE` (which OCCT emits by default when `write.surfacecurve.mode=1`). In addition, `step_compat/solid.rs` rejected single-loop `FACE_BOUND`, and `step/analytic_edges/planar_faces.rs` rejected `.PCURVE_S1.`/`.PCURVE_S2.` on `SURFACE_CURVE` as well as OCCT's 3-component 2D pcurve context `(GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() REPRESENTATION_CONTEXT('2D SPACE',''))`.
2. **`edited_native_shell(id)` → `Geometry(ConstraintViolation)`**: `edited_native_shell` admits only AP242 1 mm `B_SPLINE_SURFACE_WITH_KNOTS` shells, not analytic `PLANE` / `CYLINDRICAL_SURFACE` / `CONICAL_SURFACE` solids.
3. **Cylinders and cones**: External OCCT `BRepPrimAPI_MakeCylinder` / `BRepPrimAPI_MakeCone` emit closed `CIRCLE` edges (`start_vertex == end_vertex`), 1-edge cap `EDGE_LOOP`s, and `SEAM_CURVE` edges used twice with opposite orientations on the periodic lateral face, all of which existing strict planar/spline loop readers explicitly reject.

## Implemented Bounded Native Support
Existing strict `convex_solid`, `edited_native_shell`, `planar_face`, `edge`, and `edge_loop` routes remain completely unchanged. A dedicated canonical entry point **`StepFile::external_analytic_solid(solid_id)`** and deterministic AP242 exporter **`export_external_analytic_solid`** were added in `src/step/external_analytic.rs`:
- **External layout support**:
  - `SURFACE_CURVE` and `SEAM_CURVE` with `.CURVE_3D.`, `.PCURVE_S1.`, `.PCURVE_S2.`.
  - 2-component and OCCT 3-component 2D `DEFINITIONAL_REPRESENTATION` `PCURVE` contexts, with explicit geometric lift verification of 2D `LINE` and `CIRCLE` (`AXIS2_PLACEMENT_2D`) pcurves against 3D supports (`<= 1e-6 mm`).
  - `FACE_OUTER_BOUND` and single-loop `FACE_BOUND`, explicit length units (`SI_UNIT` / `CONVERSION_BASED_UNIT`), and radians context for `CONICAL_SURFACE`.
  - Arbitrary 3D rigid `AXIS2_PLACEMENT_3D` frames; ignores unrelated product/presentation records in the same file.
- **Admitted exact analytic solid families**:
  1. `ConvexPlanar`: closed connected strictly convex planar polyhedra (`4..=256` faces), manifold opposite edge sharing, simple vertex link cycles, Euler `V - E + F = 2`, outward orientation check, exact fan volume/area/centroid, half-space `classify`.
  2. `Cylinder`: 1 `CYLINDRICAL_SURFACE` + 2 perpendicular `PLANE` caps (`3F/3E/2V`), coaxial closed `CIRCLE` cap edges, `SEAM_CURVE`/`LINE` generator, outward cap and lateral orientation, exact analytic volume/area/centroid/bounds, analytic `classify`.
  3. `ConeFrustum` (`3F/3E/2V`) & `PointedCone` (`2F/2E/2V`): 1 `CONICAL_SURFACE` + 1 or 2 perpendicular `PLANE` caps, coaxial `CIRCLE` radii matching `r(z) = r0 + z * tan(alpha)`, seam generator + apex check, outward orientation, exact analytic volume/area/centroid/bounds, analytic `classify`.
- **Deterministic AP242 re-export (`export_external_analytic_solid`)**: writes exact analytic `PLANE` / `CYLINDRICAL_SURFACE` / `CONICAL_SURFACE` supports in native mm/radians and self-verifies round-trip admission before returning.

## Preliminary Verification Evidence (Local Rust `1.100.0`, No Local OCCT)
- **Independent fixture generator**: `tools/generate_external_analytic_step.py` generates 5 deterministic OCCT-layout AP214/AP242 fixtures in `fixtures/external_analytic/` with closed-form reference manifest (`manifest.json`):
  1. `occt_box_ap214_mm.stp` (tilted 120×80×50 mm box, `.PCURVE_S1.`, 24 pcurves) — reproduces `convex_solid` `UnsupportedEntity` & `edited_native_shell` `Geometry` refusals, admitted by `external_analytic_solid` (`V = 480,000 mm³`, `A = 39,200 mm²`, gap `<= 1e-8 mm`).
  2. `occt_box_ap242_inch.stp` (tilted 4×3×2 in box, `CONVERSION_BASED_UNIT('INCH')`, `.PCURVE_S2.`, `FACE_BOUND`-only) — admitted (`scale = 25.4`, `V = 393,289.536 mm³`, `A = 33,548.32 mm²`).
  3. `occt_cylinder_ap214_mm.stp` (tilted `R = 35 mm`, `H = 90 mm`, `SEAM_CURVE` + `CIRCLE` caps) — admitted (`3F/3E/2V`, exact analytic `V`, `A`, centroid).
  4. `occt_cone_frustum_ap242_mm.stp` (tilted `R1 = 15 mm`, `R2 = 40 mm`, `H = 75 mm`, `SEAM_CURVE`) — admitted (`3F/3E/2V`, exact analytic `V`, `A`, centroid).
  5. `occt_cone_apex_ap242_mm.stp` (tilted `R = 30 mm`, `H = 60 mm` pointed cone) — admitted (`2F/2E/2V`, exact analytic `V`, `A`, centroid).
- **Test-first red → green**: 16 compile errors before implementation; 5/5 tests in `tests/step_external_analytic.rs` pass after implementation (including 6 adversarial refusals: flipped box/cylinder orientation, invalid `SURFACE_CURVE` enum, off-line corrupted 2D `PCURVE`, mismatched cylinder radius, non-finite `classify`).
- **Preliminary caveat**: Local environment has `rustc 1.100.0` (not pinned `1.101.0`) and no local OCCT runtime. Independent verification against real OCCT XDE output and pinned Rust `1.101.0` is required before promotion.

## Remaining Limits
- Bounded to single-shell `MANIFOLD_SOLID_BREP` convex planar polyhedra, right circular cylinders, cone frustums, and pointed cones (single outer loop per face; no cavities/`BREP_WITH_VOIDS`, non-convex planar pockets, holes in planar faces, split-arc cylinders, spheres/tori, oblique/trimmed cylinders/cones, or Boolean/offset operations).
- Does not modify existing strict `convex_solid`, `edited_native_shell`, or presentation metadata routes.
