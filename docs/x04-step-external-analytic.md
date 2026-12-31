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

## Independent genuine OCCT admission and exchange verification

Original Neon handoff claimed commit `7284d9555d0f2b0d41ffe4fb799f4ebdffd3bcf5`,
source patch SHA256
`798386cb161cc1bf453b9d9d626b7f9b2f698b56229725094d8fc37eb9566901`.
The exact patch was imported by git am onto C41
`ef0901ab5e8e54c81e68a10bbc7f88c7667526f4`, local commit
`ebf0d70e7a556ac8ff7fb2c00a250cbb7588a4e4`, tree
`006d91504da4b6bd9386972f73e8358889caa5e0`. Commit metadata differs;
all patch content is preserved. Original pinned native 5/5 handcrafted
OCCT-layout regression tests passed. They were not genuine OCCT exports.

The separate genuine fixtures in [external_analytic_actual](../fixtures/external_analytic_actual)
were produced by actual OCCT 7.8.1.1 STEPControl_Writer on synthetic tilted
box, cylinder, widening/narrowing conical frusta and pointed cones, and
an actual inch-labelled 4×3×2 box. The previous independent XDE analytic
box is copied byte-for-byte. The unmodified industry writer STEP records
are preserved, including original whitespace. Actual OCP readback forms
the physical reference; no assumption is made that the generator's
numeric input coordinates are always mm when writing inch files.

Independent baseline red reproduced genuine input successes for mm
geometry but also several unacceptable admissions and exchange failures:

- a cone cap pcurve displaced axially by 5 mm, a pointed-cone seam angle
  change, a pcurve assigned to a nonincident face, a cap-plane tilt with
  world-space circular gap above tolerance, a subtly tilted 2D seam,
  and a 2D shape-representation context that borrowed unrelated units
  were all falsely admitted.
- The untyped numeric OCCT simple LENGTH_MEASURE_WITH_UNIT inch record
  failed under the strict canonical unit profile.
- Original re-exports lacked product definition links. STEPControl_Reader
  read their records but transferred zero roots.

The narrow correction keeps all original global strict reader entry
points, default unit/placement behavior and physical tolerance unchanged.
Only the external analytic profile accepts the actual simple untyped
numeric length-measure variant, using the existing dimensional and
same-global-unit checks and scoped placement scaling. Any explicit
B-rep representation of the selected solid must refer to a 3D context
with its own compatible single length unit. Every supplied associated
pcurve must correspond to an actual incident face and be validated;
incorrect duplicate/seam counts and unsupported curve subtypes fail.
The bounded periodic pcurve line lifts use whole axial/circular
span angular-drift bounds in physical mm. Cone cap and apex seam
pcurves are no longer skipped. Whole circle centre/radius/plane
orientation bounds include the physical radius times unit-normal
rotation, not merely dot tolerance. All admitted edge-support
residuals contribute to the reported maximum. This is analytic-locus
validation for the explicit line/full-circle profile, not arbitrary
pcurve parameter correspondence or editable B-rep reconstruction.
Standard deterministic product definition and representation links
are now emitted, as in the already validated native edited-shell
export. The emitted analytic surface supports remain exact.

The prior independently verified XDE AP242 source header fix is
separate lineage: direct C41 rejects OCCT's literal new-line/dotted
AP242 OID before even selecting the external geometry profile. It is
not a reason to relax ordinary STEP DATA strings or the global parser.
The genuine AP242 files are available for a separate composed
verification against that exact prior fix.

This is an additive immutable ExternalAnalyticSolid read/classify/
measure/re-export profile, **not** native editable arbitrary curved
B-rep admission, not Boolean/offset/trim capability, and not the app's
full external CAD interchange. No frozen benchmark denominator,
tolerance, score, main/integration/app pin mutation.

Actual independent evidence: 8/8 genuine AP214 input and native re-export
pairs read as one valid outward positive-volume solid by OCCT, matching
unique topology, degenerate edge counts and analytic plane/cylinder/cone
types. Native pointed-cone abstract topology is 2F/2E/2V (Euler2); OCCT
represents the collapsed apex with an additional degenerate edge,
which is tracked explicitly in the reference. Maximum independent
volume error 1.15979e-7 mm³, area error 1.00372e-8 mm², centroid
error 1.09402e-11 mm and bidirectional 7×7 original/return analytic
support sample residual 1.60322e-11 mm, within the existing physical
acceptance bounds. Native actual supplied pcurve counts: 24 each
box, 6 cylinder/frusta, 4 each apex; max certified bounded
physical-locus/curve gap 4.483e-11 mm. The source and native output
byte SHA256 are included in the [actual comparator report](evidence/occt-external-analytic-actual-v1.json). Dedicated isolated
source/integration workflow regenerates the native outputs and runs
the independent comparator using real OCP. Original handcrafted
acceptance remains intact. Pinned 1.101.0 targeted and retained
suite 255/255 passed; final mechanical lint correction and strict
all-target recheck retain the identical algorithm.
