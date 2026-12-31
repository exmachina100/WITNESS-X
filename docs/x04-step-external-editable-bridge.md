# X0.4 External Analytic STEP to Editable Native B-Rep Bridge

## Scope

This slice adds an explicit, additive bridge from admitted `ExternalAnalyticSolid` records (`src/step/external_analytic.rs`) to canonical editable `NativeHoledTrimShell` solids (`src/trim/holed_shell.rs`) in `src/step/external_editable_bridge.rs`.

Entry points:
- `ExternalAnalyticSolid::to_editable_native_shell(&self) -> Result<ExternalEditableSolid, ExternalEditableBridgeError>`
- `StepFile::external_analytic_editable_shell(&self, solid_id: u64) -> Result<ExternalEditableSolid, ExternalEditableBridgeError>`

No existing STEP parser defaults, external analytic admission rules, Boolean algorithms, or tolerance/score criteria are modified.

## Supported Families and Exact Mathematical Mapping

1. **External Convex Planar Polyhedra (`ExternalAnalyticKind::ConvexPlanar`)**
   - Converts each validated external planar face directly to an exact bilinear planar NURBS `Surface` (`S(u, v) = origin + u * x + v * y`, degree 1x1, padded UV domain to avoid 1-ULP boundary overshoot while keeping exact affine plane geometry) trimmed by exact degree-1 UV line segments from the external `VERTEX_POINT` loop.
   - Respects external `ADVANCED_FACE.same_sense`: reversed faces reverse their UV loop and sew-arc traversal while setting `NativeSewFace.reversed = true`, preserving exact outward face normals and positive volume.
   - Preserves **1-to-1** STEP face, edge, and vertex source IDs (`ExternalFaceProvenance::Exact`, `ExternalEdgeProvenance::Exact`, `ExternalVertexProvenance::Exact`).

2. **External Periodic Right Circular Cylinders (`ExternalAnalyticKind::Cylinder`)**
   - Aligns local frame `(e0, e1, z)` to the external seam azimuth `seam_azimuth_rad` so chart 0 begins directly on the external `seam_edge_id` and its `bot_vertex_id` / `top_vertex_id`.
   - Splits the periodic cylindrical face into **8 exact 45-degree rational NURBS octant charts** (degree 2 in `u`, degree 1 in `v`, exact middle weight `w = cos(pi/8)`, zero mesh/fitting/approximation) with bitwise-identical periodic wraparound endpoints.
   - Trims both planar circular caps on exact bilinear planes with 8 exact rational quadratic circular UV arcs (`w = cos(pi/8)`), preserving exact outward cap normals (`reversed = true` on bottom cap, `false` on top cap).
   - Preserves exact original IDs for the two caps, the original seam edge, and both original seam vertices, and assigns deterministic collision-free IDs (`> max_source_id`) with explicit many-to-one/split provenance.

3. **External Nondegenerate Right Circular Cone Frusta (`ExternalAnalyticKind::ConeFrustum`)**
   - Computes exact end radii `r_bot = r0 + z0 * tan(alpha)` and `r_top = r0 + z1 * tan(alpha)` from the validated STEP `CONICAL_SURFACE` parameters and strictly guards nondegeneracy (`r_bot > 1e-6 mm`, `r_top > 1e-6 mm`, `z1 - z0 > 1e-6 mm`, `cos(alpha) > 1e-6`).
   - Aligns local frame `(e0, e1, z)` to `seam_azimuth_rad` so chart 0 begins directly on `seam_edge_id` and `bot_vertex_id` / `top_vertex_id`.
   - Splits the conical lateral face into **8 exact 45-degree rational ruled conical octants** (degree 2 in `u`, degree 1 in `v`, shared rational weights `[1, cos(pi/8), 1]` at both `z0` and `z1`). Because bottom and top circular arcs share identical rational weights, the denominator cancels linearly in `v` so `S(u, v) = (r(v) cos theta(u), r(v) sin theta(u), v)` is mathematically exact to machine epsilon with zero fitting or mesh approximation.
   - Trims bottom (`r_bot` at `z0`, `reversed = true`) and top (`r_top` at `z1`, `reversed = false`) planar circular caps with 8 exact rational quadratic circular UV arcs (`w = cos(pi/8)`) sharing bitwise-identical endpoints with the lateral octants.
   - Preserves original IDs for `bot_face_id`, `top_face_id`, `seam_edge_id`, `bot_vertex_id`, `top_vertex_id` and records explicit split provenance (`ChartSplit { chart_count: 8 }`, `SplitFromEdge { segment_count: 8 }`, `ChartSplitOnFace`, `ChartSplitOnEdge`) for all generated chart IDs.

4. **Independent Verification Inside the Bridge**
   - Samples every converted surface against its exact analytic support (`max_support_deviation_mm <= 1e-6 mm`) and, for `ConeFrustum`, independently verifies the outward unit normal `dot(unit(du x dv), (cos theta cos alpha, sin theta cos alpha, -sin alpha)) >= 1 - 1e-9`.
   - Sews via `sew_closed_native_region_shell`, then independently verifies `measure_shell(&shell)` volume and surface area against `ExternalAnalyticSolid::report()` within `1e-6` relative tolerance.

## Explicit Refusals and Pointed-Cone Blocker

- **Pointed Apex Cone (`ExternalAnalyticKind::PointedCone`):** Returns `Err(ExternalEditableBridgeError::UnsupportedSolidKind(ExternalAnalyticSolidKind::PointedCone))`.
  - **Exact technical blocker in native sewing (`src/sewing.rs`):**
    1. `src/sewing.rs:888` rejects degenerate 0-length edges (`arc.vertices[0] == arc.vertices[1]` -> `NativeSewError::InvalidFace`).
    2. `src/sewing.rs:915-931` evaluates `surface.jet_ordered(u, v, 1)` at `k = 0..=20` along every boundary arc (including both endpoints) and requires `norm(cross(du, dv)) > 1e-10 * norm(du) * norm(dv)` and `norm(tangent) > 0.0`, returning `NativeSewError::SingularBoundary` otherwise.
    3. `src/sewing.rs:939-943` rejects zero-length boundary arcs (`distance(endpoints[0], endpoints[1]) <= tolerance_mm` -> `NativeSewError::DegenerateEdge`).
    4. Mathematically, a pointed cone is not a C1-smooth 2-manifold at the apex (its Gauss map has a finite-radius circle of unit normals converging to a single point), so no regular C1 NURBS surface parameterization can have a non-singular Jacobian `cross(du, dv) != 0` at the apex vertex without relaxing native sewing contracts.
- Non-convex planar faces, faces with inner holes, tori, spheres, B-spline surfaces, and assemblies remain out of scope and gated by `ExternalAnalyticSolid` admission.
- Local verification in this environment ran on `rustc 1.100.0` without local Python OCCT/OCP; results are preliminary until independently verified on pinned Rust `1.101.0` and real OCCT XDE exports.
