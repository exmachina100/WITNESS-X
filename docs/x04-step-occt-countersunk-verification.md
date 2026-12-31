# Independent OCCT/XDE Countersunk Prism STEP Verification

## Scope

This verification lane independently validates `ExternalAnalyticSolidKind::PlanarCountersunkPrism` (`a92861de648bd3564430678f0b305594ef5a04b2`) against real OpenCASCADE (`cadquery-ocp==7.8.1.1.post1`) B-rep solids exported through OCCT XDE (`STEPCAFControl_Writer`) without modifying geometry scope, parser defaults, sewing/Boolean tolerances, or benchmark criteria.

## Components

1. **OCCT/XDE Exporter & Independent Readback Verifier:** `tools/occt_countersunk_prism_verify.py`
   - Builds genuine OCCT solids via `BRepPrimAPI_MakeBox`, `BRepPrimAPI_MakeCone`, `BRepPrimAPI_MakeCylinder`, `BRepAlgoAPI_Fuse`, `BRepAlgoAPI_Cut`, and 3D tilted rigid transforms (`BRepBuilderAPI_Transform` + `gp_Trsf::SetDisplacement`).
   - Exports via `STEPCAFControl_Writer` (`TDocStd_Document` + `XCAFDoc_DocumentTool`) using explicit `write.step.schema` (`AP214IS` / `AP242DIS`) and `write.step.unit` (`MM` / `IN`).
   - Independently measures every OCCT source solid (`BRepCheck_Analyzer`, `BRepGProp::VolumeProperties_s`, `BRepGProp::SurfaceProperties_s`, surface type counts, coaxial `GeomAbs_Circle` cone-cylinder transition edges, and manifold edge-face incidence).
   - Invokes `examples/verify_countersunk_step.rs` on every source STEP file and independently reads back **both** Witness X's analytic AP242 re-export (`export_external_analytic_solid`) and editable native STEP re-export (`export_edited_shell`) into OCCT (`STEPControl_Reader` + `BRepCheck_Analyzer` + `BRepGProp`).

2. **Native Rust Verification CLI:** `examples/verify_countersunk_step.rs`
   - Runs `StepFile::parse` → `external_analytic_solid` → `to_editable_native_shell` → `measure_shell` → `export_external_analytic_solid` → `export_edited_shell` → `edited_native_shell` round-trip and outputs a deterministic JSON report.

3. **Native Rust Manifest Test Harness:** `tests/step_external_countersunk_occt_manifest.rs`
   - Always validates the manifest parser contract in `cargo test`.
   - When `WITNESS_X_OCCT_COUNTERSUNK_MANIFEST` is set to the `manifest.json` produced by `tools/occt_countersunk_prism_verify.py`, verifies every valid and invalid OCCT-exported `.stp` file natively against OCCT ground-truth metrics.

4. **Pinned CI Workflow:** `.github/workflows/occt-countersunk-prism-verification.yml`
   - Pinned to **Rust `1.101.0`** (`rustfmt` + strict `clippy -D warnings` + `--release` tests) and **`cadquery-ocp==7.8.1.1.post1`**.

## Fixture Matrix

| Fixture | Schema / Unit | Geometry | Expected Outcome |
| --- | --- | --- | --- |
| `tilted_ap214_mm_multi_top_bottom` | `AP214IS` / `MM` | Tilted 100×60×20 mm plate, 2 disjoint through countersinks (top-entry 45° + bottom-entry non-45°), genus 2 | Admitted, editable bridged, analytic & edited STEP OCCT readback valid |
| `tilted_ap242_inch_non45_top` | `AP242DIS` / `IN` | Tilted 4.0×2.5×1.0 in plate, 1 top-entry non-45° countersink, genus 1 | Admitted in native mm, editable bridged, OCCT readback valid |
| `tilted_ap242_mm_bottom_non45` | `AP242DIS` / `MM` | Tilted 90×55×22 mm plate, 1 bottom-entry non-45° countersink, genus 1 | Admitted, editable bridged, OCCT readback valid |
| `invalid_tangent_holes` | `AP242DIS` / `MM` | 2 countersinks with `d == r_outer_1 + r_outer_2` | Rejected |
| `invalid_overlapping_holes` | `AP242DIS` / `MM` | 2 overlapping countersinks (`d < r_outer_1 + r_outer_2`) | Rejected |
| `invalid_oblique_axis` | `AP242DIS` / `MM` | Countersink axis tilted 10° from plate normal | Rejected |
| `invalid_non_coaxial_pilot` | `AP242DIS` / `MM` | Pilot cylinder offset 1.0 mm from cone axis | Rejected |
| `invalid_pointed_apex_blind` | `AP242DIS` / `MM` | Blind pointed-apex conical pocket (`r_pilot = 0`) | Rejected |

## Local Execution Status

- **Unrun locally (environment limitation):** Local container has `rustc 1.100.0` and does **not** have Python `OCP` (`cadquery-ocp`) or Rust `1.101.0` installed.
- Local verification covers Python syntax (`py_compile`) + `--check-only`, Rust compilation (`examples/verify_countersunk_step.rs`), `cargo fmt --check`, strict `cargo clippy`, `step_external_countersunk_occt_manifest` contract test, and retained `step_external_countersunk_plate` (3/3). Actual OCCT/XDE export + readback and pinned Rust `1.101.0` execution remain **unrun** until executed in `.github/workflows/occt-countersunk-prism-verification.yml` or an OCCT + Rust 1.101.0 host.
