# X0.4 External Analytic STEP to Editable Native B-Rep Bridge

## Scope

This slice adds an explicit, additive bridge from admitted `ExternalAnalyticSolid` records (`src/step/external_analytic.rs`) to canonical editable `NativeHoledTrimShell` solids (`src/sewing.rs`) in `src/step/external_editable_bridge.rs`.

Entry points:
- `ExternalAnalyticSolid::to_editable_native_shell(&self) -> Result<ExternalEditableSolid, ExternalEditableBridgeError>`
- `StepFile::external_analytic_editable_shell(&self, solid_id: u64) -> Result<ExternalEditableSolid, ExternalEditableBridgeError>`

No existing STEP parser defaults, external analytic admission rules, Boolean algorithms, or tolerance/score criteria are modified.

## Supported Families and Exact Mathematical Mapping

1. **External Convex Planar Polyhedra (`ExternalAnalyticSolidKind::ConvexPlanar`)**
   - Converts each validated external planar face directly to an exact bilinear planar NURBS `Surface` (`S(u, v) = origin + u * x + v * y`, degree 1x1, padded UV domain to avoid 1-ULP boundary overshoot while keeping exact affine plane geometry) trimmed by exact degree-1 UV line segments from the external `VERTEX_POINT` loop.
   - Respects external `ADVANCED_FACE.same_sense`: reversed faces reverse their UV loop and sew-arc traversal while setting `NativeSewFace.reversed = true`, preserving exact outward face normals and positive volume.
   - Preserves **1-to-1** STEP face, edge, and vertex source IDs (`ExternalFaceProvenance::Exact`, `ExternalEdgeProvenance::Exact`, `ExternalVertexProvenance::Exact`).

2. **External Periodic Right Circular Cylinders (`ExternalAnalyticSolidKind::Cylinder`)**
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
     - positive volume and agreement with `ExternalAnalyticSolid::report().volume_mm3` within `1e-6` relative tolerance,
     - surface area agreement with `ExternalAnalyticSolid::report().area_mm2` within `1e-6` relative tolerance,
     - whole stored support deviation `max_support_deviation_mm <= 1e-6 mm` against the originating analytic planes/cylinder (outward interval Bernstein proof, below). Existing centroid limit remains 1e-4 mm.

## Explicit Refusals and Limits

- `ExternalAnalyticSolidKind::ConeFrustum` and `ExternalAnalyticSolidKind::PointedCone` return `Err(ExternalEditableBridgeError::UnsupportedSolidKind(kind))`. Pointed-cone apex singularity and frustum chart mapping are intentionally excluded from this slice.
- Non-convex planar faces, faces with inner holes, tori, spheres, B-spline surfaces, and assemblies are outside this bridge's scope and remain gated by `ExternalAnalyticSolid` admission.
- Original handoff verification used synthetic OCCT-layout STEP and Rust 1.100. It is not independent CAD evidence. The dedicated actual OCCT test uses real STEPControl writer/reader and independent Boolean/whole-boundary samples.


## Independent verification and mathematical corrections

The original patch (SHA256 `c5b5966021362dd3207d303c13ec86d9b637f18112f9d2435e0f12987236f5ba`) is preserved as a distinct source commit with its original external-analytic parent. The independently verified external admission correction is a second merge parent. The wrapped AP242 FILE_SCHEMA lexer correction is the exact already reviewed scoped hunk from local `3e25237`; DATA strings and geometry admission remain unchanged.

The bridge's generated IDs are disjoint from contributing source topology IDs. The 45 required identities (14 split vertices, 16 split ring arcs, 7 internal chart seams, 8 chart faces) are range-checked before allocating; an admitted seam ID at `u64::MAX` now refuses explicitly before any wrap/debug panic or invalid sewing.

The previous 5×5 support samples have been replaced by conservative whole-chart bounds. For a positive rational plane surface, signed distance to the source plane is a convex combination of original control-point signed distances. For each degree-(2,1) cylindrical Bezier chart, homogeneous vector polynomial `X = Σ B_i w_i ((P_i−O)×Z)` and scalar `W = Σ B_i w_i` satisfy
```
radial² − R² = (X·X − R²(Z·Z)W²) / ((Z·Z)W²).
```
The numerator's degree-(4,2) Bernstein coefficients are enclosed with outward-rounded binary64 operations and exact binomial ratios enclosed outward. The positive denominator uses the minimum stored weight and lower squared-axis norm. Dividing by R bounds absolute radial distance because radial+R≥R. The proof covers the stored chart rather than relying on exact mathematical trigonometric identities or a fixed sample grid. The two original cap planes are also checked, not only the generated local cap frames.

Native sewing independently checks paired lifted-edge evidence over complete common curve parameter intervals using the existing native profile and its unchanged physical threshold. Exact source vertex identity is verified against original STEP CARTESIAN_POINT coordinates in native mm; periodic split indices and source edge/face identity sets are checked separately from generated IDs. The explicit chart split order is around +source cylinder axis, starting at the original seam. Native topology alone does not claim general embedded volume certification; these bounded admitted analytic families and independent downstream operations are the evidence.

The independent oracle generates tilted AP214 mm and AP242 inch boxes and cylinders and two AP242 cones with actual OCCT 7.8.1.1 STEPControl_Writer. It reads the original and native STEP export, performs its own cut against the separately exported cutting tool, then compares valid closed geometry, volume, area, centroid and bidirectional trimmed-boundary distances. Trimmed-boundary samples are external evidence, not a continuous certificate. Native whole paired-lift and support proofs remain separate. Both cone kinds are explicitly refused; no claim of arbitrary curves, conic solids, or assembly occurrence editing.

### Actual independent measured evidence (Rust 1.101 / OCCT 7.8.1.1)

Four actual STEP source solids each produce a valid native bridge and an independently
verified through-bore edit. Across all eight exported actual geometry comparisons,
there are 7,972 bidirectional trimmed-world stations; max absolute volume difference
(6.531\times 10^{-8}\) mm³, area (6.411\times10^{-9}\) mm², centroid
(1.269\times10^{-11}\) mm and sampled world-boundary gap
(5.954\times10^{-11}\) mm. OCCT validates one closed solid in each comparison;
Euler characteristic 2/genus 0 before editing and 0/genus 1 afterwards, even where
native chart subdivision adds edges. The 72 original native sewn edges were checked
at 257 stations each against their complete paired-lift certificate, maximum observed
gap (9.939\times10^{-11}\) mm. The actual source-vertex positions are compared to
the original STEP coordinates with the admitted unit conversion. Both genuine cone
families refuse at the bridge. [Independent numeric report](evidence/native-external-editable-bridge-occt.json).

## Cone frustum successor source composition (verification pending)
The original frustum patch extends the periodic split chart construction to positive
nonzero endpoint radii varying linearly with axial height. The original patch and
the independently corrected box/cylinder bridge are the ordered merge parents.
The previous refusal statement and prior evidence above describe the prior verified
source; they are not evidence for the new frustum lane. Subsequent independent
verification will qualify the bounded extension while retaining pointed-cone refusal.
