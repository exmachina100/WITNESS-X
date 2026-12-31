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
   - Respects external `ADVANCED_FACE.same_sense`: reversed faces reverse their UV loop and sew-arc traversal while setting `NativeSewFace.reversed = true`, preserving exact outward face normals and positive volume.
   - Preserves **1-to-1** STEP face, edge, and vertex source IDs (`ExternalFaceProvenance::Exact`, `ExternalEdgeProvenance::Exact`, `ExternalVertexProvenance::Exact`).

2. **External Periodic Right Circular Cylinders (`ExternalAnalyticSolidKind::Cylinder`)**
   - Aligns local frame `(e0, e1, z)` to the external seam azimuth `seam_azimuth_rad` so chart 0 begins directly on the external `seam_edge_id` and its `bot_vertex_id` / `top_vertex_id`.
   - Splits the periodic cylindrical face into **8 exact 45-degree rational NURBS octant charts** (degree 2 in `u`, degree 1 in `v`, exact middle weight `w = cos(pi/8)`, zero mesh/fitting/approximation) with bitwise-identical periodic wraparound endpoints.
   - Trims both planar circular caps on exact bilinear planes with 8 exact rational quadratic circular UV arcs (`w = cos(pi/8)`), preserving exact outward cap normals (`reversed = true` on bottom cap, `false` on top cap).
   - Preserves exact original IDs for the two caps, the original seam edge, and both original seam vertices, and assigns deterministic collision-free IDs (`> max_source_id`) with explicit many-to-one/split provenance.

3. **External Nondegenerate Right Circular Cone Frusta (`ExternalAnalyticSolidKind::ConeFrustum`)**
   - Computes exact end radii `r_bot = r0 + z0 * tan(alpha)` and `r_top = r0 + z1 * tan(alpha)` from the validated STEP `CONICAL_SURFACE` parameters and strictly guards nondegeneracy (`r_bot > 1e-6 mm`, `r_top > 1e-6 mm`, `z1 - z0 > 1e-6 mm`, `cos(alpha) > 1e-6`).
   - Aligns local frame `(e0, e1, z)` to `seam_azimuth_rad` and splits the lateral face into **8 exact 45-degree rational ruled conical octants** (degree 2 in `u`, degree 1 in `v`, shared rational weights `[1, cos(pi/8), 1]` at both `z0` and `z1`), plus 2 exact rational-trimmed planar circular caps.
   - Preserves original IDs for `bot_face_id`, `top_face_id`, `seam_edge_id`, `bot_vertex_id`, `top_vertex_id` and records explicit split provenance.

4. **External Regular Ring Tori (`ExternalAnalyticSolidKind::RingTorus`)**
   - **External admission (`src/step/external_analytic.rs`):** Admits a 1-face closed periodic `TOROIDAL_SURFACE` with strict regular ring guard (`major_radius > minor_radius > MAX_GAP_MM`), alternating opposite-oriented 4-use seam loop over 2 `SEAM_CURVE` `CIRCLE` edges meeting at 1 `VERTEX_POINT` (`V=1, E=2, F=1, chi=0`), mandatory 4 periodic 2D `PCURVE` lines separated by `2*pi`, positive outward CCW `(u, v)` winding, arbitrary tilted placement, mm/inch units, exact analytic mass/area/bounds/classification, and deterministic AP242 re-export.
   - **Exact editable conversion (`bridge_ring_torus`):** Converts into an **8x8 grid of exact 45-degree biquadratic rational NURBS patches** (`64F / 128E / 64V`, `genus = 1`, zero fitting/mesh) with exact original `vertex_id` at `(0, 0)` and full deterministic provenance.

5. **External Spherical Solids (`ExternalAnalyticSolidKind::Sphere`)**
   - **External admission (`src/step/external_analytic.rs`):** Admits a 1-face closed `SPHERICAL_SURFACE` (`radius > MAX_GAP_MM`, `same_sense = .T.`) in either the standard 4-edge OCCT layout (1 meridian `SEAM_CURVE` `CIRCLE` with 2 vertical `PCURVE`s separated by `2*pi` + 2 `DEGENERATE_PCURVE` pole edges at `v = +-pi/2`) or the 2-edge minimal meridian-seam layout (`[+seam, -seam]`), with arbitrary tilted placement, mm/inch units, exact volume (`4/3 * pi * R^3`), area (`4 * pi * R^2`), bounds, classification, and deterministic AP242 re-export.
   - **Distinct from `src/graph_lens/native_sphere.rs`:** `build_native_regular_sphere` is axis-aligned and restricted to exact-arithmetic dyadic radii; this slice handles arbitrary positive finite radii and arbitrary tilted placements from external CAD STEP files.
   - **Regular coordinate poles vs. pointed-cone singularity:** Unlike a pointed cone apex (not a C1-smooth 2-manifold), a sphere's poles are merely coordinate singularities of `(u, v)` latitude-longitude charts. `bridge_sphere` covers the sphere with **18 mathematically regular exact rational NURBS charts** (`18F / 40E / 24V`, `genus = 0`, zero fitting/mesh):
     - **16 exact 45x45 biquadratic rational zone patches** covering latitude `[-pi/4, +pi/4]` (where `cos(phi) >= 1/sqrt(2) > 0`), aligned to `u_seam_rad`.
     - **2 exact inverse-stereographic biquadratic rational NURBS polar caps** on `[-0.5, 0.5]^2` (`sigma_+- = R * (2u, 2v, +-(1 - u^2 - v^2)) / (1 + u^2 + v^2)`, strictly positive weights `[0.5, 1.0, 1.5]`), trimmed by the exact rational circle `u^2 + v^2 = (sqrt(2) - 1)^2` (8 exact 45-degree arcs matching the zone patches at `phi = +-pi/4`). Both stereographic charts are conformal everywhere: `|du x dv| / (|du| |dv|) == 1.0` identically, including at both true poles `(0, 0)`.

6. **Independent Verification Inside the Bridge**
   - Samples every converted surface against its exact analytic support (`max_support_deviation_mm <= 1e-6 mm`), outward unit normal (`dot >= 1 - 1e-9`), and (for spheres) conformal Jacobian regularity (`area / (|du| |dv|) >= 1 - 1e-9`).
   - Sews via unmodified `sew_closed_native_region_shell`, then independently verifies `measure_shell(&shell)` volume and surface area against `ExternalAnalyticSolid::report()` within `1e-6` relative tolerance.

## Explicit Refusals and Limits

- **Pointed Apex Cone (`ExternalAnalyticSolidKind::PointedCone`):** Returns `Err(ExternalEditableBridgeError::UnsupportedSolidKind(ExternalAnalyticSolidKind::PointedCone))` because `src/sewing.rs:888, 915-931, 939-943` forbids degenerate edges and singular boundary Jacobians, and a pointed cone is not a C1-smooth 2-manifold at its apex.
- Horn/spindle tori (`R <= r`), non-convex planar faces, holed external faces, B-spline surfaces, and assemblies remain out of scope and explicitly rejected.
- Local verification in this environment ran on `rustc 1.100.0` without local Python OCCT/OCP; results are preliminary until independently verified on pinned Rust `1.101.0` and real OCCT XDE exports.
