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
   - Preserves exact original IDs for the two caps, the original seam edge, and both original seam vertices, and assigns deterministic collision-free IDs (`> max_source_id`) with explicit many-to-one/split provenance:
     - Cylindrical octant faces: `ExternalFaceProvenance::ChartSplit { source_face_id, chart_index, chart_count: 8 }`
     - Circular arc edges: `ExternalEdgeProvenance::SplitFromEdge { source_edge_id, segment_index, segment_count: 8 }`
     - Internal chart seam edges: `ExternalEdgeProvenance::ChartSplitOnFace { source_face_id, seam_index }`
     - Internal circle split vertices: `ExternalVertexProvenance::ChartSplitOnEdge { source_edge_id, split_index }`

3. **Independent Verification Inside the Bridge**
   - Sews via `sew_closed_native_region_shell`, then independently verifies `measure_shell(&shell)` for:
     - positive volume and agreement with `ExternalAnalyticSolid::report().volume_mm3` within `1e-4` relative tolerance,
     - surface area agreement with `ExternalAnalyticSolid::report().area_mm2` within `1e-4` relative tolerance,
     - exact support deviation `max_support_deviation_mm <= 1e-6 mm` (sampled across all converted surfaces against the exact analytic planes/cylinder).

## Explicit Refusals and Limits

- `ExternalAnalyticKind::ConeFrustum` and `ExternalAnalyticKind::PointedCone` return `Err(ExternalEditableBridgeError::UnsupportedAnalyticKind { solid_id, kind })`. Pointed-cone apex singularity and frustum chart mapping are intentionally excluded from this slice.
- Non-convex planar faces, faces with inner holes, tori, spheres, B-spline surfaces, and assemblies are outside this bridge's scope and remain gated by `ExternalAnalyticSolid` admission.
- Local verification in this environment ran on `rustc 1.100.0` without local Python OCCT/OCP; results are preliminary until independently verified on pinned Rust `1.101.0` and real OCCT XDE exports.
