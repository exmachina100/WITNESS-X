# Native STEP AP242/AP214 color and layer presentation metadata

## Scope and motivation (PLAN.md STEP Slice 18)
Prior to this slice, WITNESS-X had no native STEP color or layer reader or exporter (`STYLED_ITEM`, `OVER_RIDING_STYLED_ITEM`, `COLOUR_RGB`, `DRAUGHTING_PRE_DEFINED_COLOUR`, `MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION`, and `PRESENTATION_LAYER_ASSIGNMENT` were all reported as untranslated by `StepFile::untranslated_entity_ids`, and `export_edited_shell` emitted unstyled, layerless geometry). External CAD/OCCT XDE readers (`STEPCAFControl_Reader` / `XCAFDoc_ColorTool` / `XCAFDoc_LayerTool`) therefore saw no solid/face color or layer semantics.

## Implemented native capabilities
- **`StepFile::presentation_metadata(&self)`** (`src/step/presentation.rs`):
  - Admits AP242 (`AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF`), AP214 (`AUTOMOTIVE_DESIGN`), and AP203 edition 2; explicitly refuses AP203 edition 1 (`CONFIG_CONTROL_DESIGN`) files carrying presentation records with `StepError::UnsupportedSchema`.
  - Validates `MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION` referencing a 3D `GEOMETRIC_REPRESENTATION_CONTEXT`, `STYLED_ITEM`, and `OVER_RIDING_STYLED_ITEM` (rejecting orphan styled items and invalid override targets).
  - Decodes `PRESENTATION_STYLE_ASSIGNMENT` (and AP242 direct `SURFACE_STYLE_USAGE`) → `SURFACE_STYLE_USAGE` (`.POSITIVE.`, `.NEGATIVE.`, `.BOTH.`) → `SURFACE_SIDE_STYLE` → `SURFACE_STYLE_FILL_AREA` → `FILL_AREA_STYLE` → `FILL_AREA_STYLE_COLOUR` → `COLOUR_RGB` (finite `[0.0, 1.0]`) or the 8 ISO 10303-46 `DRAUGHTING_PRE_DEFINED_COLOUR` names.
  - Decodes `PRESENTATION_LAYER_ASSIGNMENT` with unique non-empty ASCII layer names and validated topological/geometric targets (`MANIFOLD_SOLID_BREP`, `BREP_WITH_VOIDS`, `CLOSED_SHELL`, `OPEN_SHELL`, `ADVANCED_FACE`, `B_SPLINE_SURFACE_WITH_KNOTS`).
  - Explicitly refuses out-of-range RGB, unknown predefined colors, unsupported style subtypes (such as `CURVE_STYLE` or transparency/rendering styles), non-geometric targets, conflicting duplicate `(target, side)` styles, and duplicate/empty layer names with zero silent dropping.
  - Provides `StepPresentationMetadata::effective_color_for_target` (face/override precedence with optional parent solid fallback) and `layers_for_target`.
- **`export_styled_edited_shell`** (`src/step/presentation.rs`):
  - Builds directly on canonical `export_edited_shell` without modifying existing geometry admission, tolerances, or B-rep export behavior.
  - Deterministically appends AP242 `COLOUR_RGB` style chains, `STYLED_ITEM` records for the solid and requested faces, `MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION` referencing context `#4`, and `PRESENTATION_LAYER_ASSIGNMENT` records.
  - Performs immediate native round-trip verification of both geometry (`edited_native_shell`) and presentation metadata (`presentation_metadata`) before returning.
- **`StepFile::untranslated_entity_ids`** (`src/step.rs`):
  - Registers the 12 newly translated presentation and layer entity names in `PRESENTATION_KNOWN`.

## Preliminary verification evidence (local Rust 1.100.0; no local OCCT)
- Test-first red confirmed unresolved presentation APIs before implementation (`tests/step_presentation_metadata.rs`).
- Green native execution on Rust 1.100.0 (`cargo test --test step_presentation_metadata`): 4/4 passed.
- Industrial-scale (200 mm × 140 mm × ~40 mm) closed rational bicubic curved solid with asymmetric native knot domains (`[0, 2] × [0, 1.5]`), non-unit interior rational weights, solid + face RGB colors, and 2 CAD layers:
  - STEP size: 30,870 bytes; topology preserved: 6 faces, 12 edges, 8 vertices, genus 0, exact knots and rational weights.
  - Max sampled surface deviation (11×11 grid per face): `0.000e0 mm` (threshold `<= 0.001 mm`).
  - Max boundary/edge gap bound: `2.201e-8 mm` (threshold `<= 0.01 mm`).
  - Max sampled G1 normal-angle deviation: `1.479e-6 deg` (threshold `<= 0.1 deg`).
  - Volume / area / centroid gaps: `0.000e0 mm³` / `0.000e0 mm²` / `0.000e0 mm`.
- **Preliminary caveat**: Local environment provides `rustc 1.100.0` (not pinned `1.101.0`) and no OCCT/OCP runtime. Independent verification on pinned Rust 1.101.0 and OCCT XDE (`STEPCAFControl_Reader` / `XCAFDoc_ColorTool` / `XCAFDoc_LayerTool`) is still required before promotion.

## Remaining limits
- Surface fill colors (`COLOUR_RGB`, `DRAUGHTING_PRE_DEFINED_COLOUR`) and `PRESENTATION_LAYER_ASSIGNMENT` only; no curve/point/text styles, transparency/rendering reflectance, invisible-item flags, assembly-occurrence color overrides, or PMI.
- Styling targets are restricted to the explicit supported geometric/topological entity whitelist; unsupported targets or style subtypes refuse explicitly rather than silently dropping metadata.
