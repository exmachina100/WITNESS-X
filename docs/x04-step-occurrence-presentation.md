# Native STEP AP242/AP214 Per-Occurrence Surface Color & Presentation Overrides

## Scope (STEP Exchange Semantics Only)
Extends the immutable body/face presentation slice (`ba08a9b4a9e4a859b3efe1b24eee343b3820d111`) with bounded ISO 10303-242 / AP214 per-occurrence surface color overrides (`CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM`) for linked assembly part instances without modifying existing parser defaults, body/face `StepFile::presentation_metadata()`, or strict unstyled assembly readers.

## Canonical Entity & Identity Model (`src/step/occurrence_presentation.rs`)
- **Explicit canonical occurrence identity (`StepOccurrenceKey`)**: Every expanded leaf instance is keyed by its exact root-to-leaf `NEXT_ASSEMBLY_USAGE_OCCURRENCE` (NAUO) entity-ID chain (`nauo_ids`), corresponding `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` IDs (`cdsr_ids`), and NAUO identifier strings (`occurrence_identifiers`). No guessing by product name or shared representation.
- **Assembly DAG & rigid transforms**: Resolves `SHAPE_DEFINITION_REPRESENTATION` → `PRODUCT_DEFINITION_SHAPE` → `PRODUCT_DEFINITION` (parts and assemblies), `NEXT_ASSEMBLY_USAGE_OCCURRENCE`, `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION`, `(REPRESENTATION_RELATIONSHIP(...) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(...) SHAPE_REPRESENTATION_RELATIONSHIP())`, and `ITEM_DEFINED_TRANSFORMATION` (`AXIS2_PLACEMENT_3D` → `AXIS2_PLACEMENT_3D`), composing exact world rigid placements along every path and rejecting DAG cycles with `StepError::CyclicReference`.
- **Per-occurrence overrides (`CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM`)**:
  - Accepts `style_context` lists referencing `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION`, `REPRESENTATION_RELATIONSHIP` (SRR), or `NEXT_ASSEMBLY_USAGE_OCCURRENCE` (in either root→leaf or leaf→root order, canonicalized to root→leaf).
  - Validates contiguous root-to-leaf path connectivity and verifies that the styled `target_id` (`MANIFOLD_SOLID_BREP` or `ADVANCED_FACE`) is owned by the leaf part of that exact occurrence path.
  - Rejects broken/non-root/cyclic paths, wrong-part targets, conflicting duplicate `(nauo_path, target_id, side)` overrides, orphan overrides outside `MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION`, and AP203 edition 1 (`CONFIG_CONTROL_DESIGN`) files carrying presentation records (`StepError::UnsupportedSchema`).
- **Deterministic non-bleeding precedence (`StepAssemblyPresentation::resolve_solid_color`, `resolve_face_color`)**:
  1. `OccurrenceFaceOverride` (exact `nauo_path` + `face_id`)
  2. `OccurrenceSolidOverride` (exact `nauo_path` + `solid_id`)
  3. `DefinitionFaceStyle` (part definition's own `ADVANCED_FACE` style)
  4. `DefinitionSolidStyle` (part definition's own `MANIFOLD_SOLID_BREP` style)
- **Deterministic AP242 styled rigid nested assembly exporter (`export_styled_rigid_nested_edited_assembly`)**:
  - Builds directly on `export_rigid_nested_edited_assembly` (preserving exact rational NURBS supports, knots, weights, pcurves, 3D cubic edges, and rigid `ITEM_DEFINED_TRANSFORMATION`s), appends deterministic `STYLED_ITEM` definition styles and `CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM` occurrence overrides (with root-to-leaf `#cdsr` `style_context`), and immediately self-verifies round-trip admission before returning.

## Preliminary Verification Evidence (Local Rust `1.100.0`, No Local OCCT)
- Test-first red confirmed missing occurrence presentation APIs (`tests/step_occurrence_presentation.rs`).
- Green execution: 3/3 tests in `tests/step_occurrence_presentation.rs` pass:
  1. Independently authored AP214 nested assembly with 4 instances of 1 reused part across 2 rotated/translated subassembly instances: verifies exact world placements, solid/face overrides via both CDSR and SRR `style_context`, exact `StepColorSource` provenance, and zero bleed to unstyled sibling `[SUB_R, BRACKET_A]`.
  2. Deterministic `export_styled_rigid_nested_edited_assembly` + re-read on 2 real curved closed rational `NativeHoledTrimShell` parts across 5 rigid nested instances: verifies exact occurrence overrides, zero bleed, and exact native geometry/volume/area/topology preservation via `edited_native_shell`.
  3. Strict refusals: AP203 ed1 (`UnsupportedSchema`), broken non-root `style_context` (`InvalidEntity`), conflicting duplicate override (`InvalidEntity`), orphan override (`InvalidEntity`), and occurrence DAG cycle (`CyclicReference`).
- **Preliminary caveat**: Local environment provides `rustc 1.100.0` (not pinned `1.101.0`) and no OCCT/OCP runtime. Independent verification on pinned Rust `1.101.0` and real OCCT XDE (`STEPCAFControl_Reader` / `XCAFDoc_ColorTool`) is required before promotion.

## Remaining Limits
- Covers surface fill colors (`COLOUR_RGB`, `DRAUGHTING_PRE_DEFINED_COLOUR`) on `MANIFOLD_SOLID_BREP` and `ADVANCED_FACE` targets in single-root acyclic assembly DAGs (`<= 32` depth, `<= 256` leaf instances).
- Subassembly-level intermediate overrides (targeting a non-leaf assembly node rather than a leaf part solid/face), `MAPPED_ITEM` occurrence overrides, curve/transparency/invisibility styles, and PMI remain explicitly outside this batch.
