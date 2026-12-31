# Bounded AP242 Semantic PMI Import & Deterministic Export

## Scope (X6 Industrial Interchange — First Semantic PMI Slice)
Prior to this slice, WITNESS-X had zero native semantic PMI entities (`SHAPE_ASPECT`, `GEOMETRIC_ITEM_SPECIFIC_USAGE`, `DIMENSIONAL_SIZE`, `DIMENSIONAL_LOCATION`, `DIMENSIONAL_CHARACTERISTIC_REPRESENTATION`, `SHAPE_DIMENSION_REPRESENTATION`, `PLUS_MINUS_TOLERANCE`, `TOLERANCE_VALUE`, `FLATNESS_TOLERANCE`). This narrow additive slice implements bounded ISO 10303-242 (AP242) semantic PMI reading and deterministic export attached to exact canonical `ADVANCED_FACE` and `EDGE_CURVE` entity IDs, without altering geometry admission, tolerances, occurrence presentation, external analytic routes, or benchmark criteria.

## Supported AP242 Semantic PMI Model (`src/step/semantic_pmi.rs`)
- **`StepFile::semantic_pmi(&self)`**:
  - **Schema enforcement**: AP242-only (`Schema::Ap242`); AP203/AP214 files carrying semantic PMI entities refuse with `StepError::UnsupportedSchema`.
  - **Feature attachment**: `SHAPE_ASPECT` (`product_definitional = .T.`) linked via `GEOMETRIC_ITEM_SPECIFIC_USAGE` to exact `ADVANCED_FACE` or `EDGE_CURVE` entities verified to belong to the referenced `ADVANCED_BREP_SHAPE_REPRESENTATION`'s topology. Dangling `SHAPE_ASPECT`s with zero links or non-member/unsupported targets refuse explicitly.
  - **Semantic dimensions**: `DIMENSIONAL_SIZE` (single aspect) and `DIMENSIONAL_LOCATION` (two distinct aspects) linked via `DIMENSIONAL_CHARACTERISTIC_REPRESENTATION` → `SHAPE_DIMENSION_REPRESENTATION` → `MEASURE_REPRESENTATION_ITEM` (`LENGTH_MEASURE_WITH_UNIT` converted to native mm, or `PLANE_ANGLE_MEASURE_WITH_UNIT` validated in SI radians; strictly positive finite nominals).
  - **Bilateral tolerances**: `PLUS_MINUS_TOLERANCE` → `TOLERANCE_VALUE(lower, upper)` matching the nominal dimension's unit kind (`LengthMm` or `PlaneAngleRad`) with strictly `lower <= upper`; duplicate tolerances on the same dimension or orphan tolerances refuse explicitly.
  - **Form geometric tolerances (datum-free)**: `FLATNESS_TOLERANCE`, `CYLINDRICITY_TOLERANCE`, and `ROUNDNESS_TOLERANCE` with strictly positive finite `LENGTH_MEASURE_WITH_UNIT` magnitude (mm) attached to a valid `SHAPE_ASPECT`.
  - **Explicit refusals (zero silent dropping)**: Refuses `TESSELLATED_ANNOTATION_OCCURRENCE`, `ANNOTATION_*_OCCURRENCE`, `DRAUGHTING_CALLOUT`, and unsupported GD&T subtypes (`POSITION_TOLERANCE`, `PROFILE_OF_A_SURFACE_TOLERANCE`, `PERPENDICULARITY_TOLERANCE`, `PARALLELISM_TOLERANCE`, `CONCENTRICITY_TOLERANCE`, `RUNOUT_TOLERANCE`, datum-referenced or modifier-qualified tolerances) with `StepError::UnsupportedEntity(id)`.
- **`export_ap242_with_semantic_pmi`**:
  - Deterministically appends AP242 semantic PMI to an existing valid AP242 STEP document without modifying or renumbering any original geometry/topology entity IDs, then immediately self-verifies round-trip admission via `StepFile::semantic_pmi`.

## Preliminary Verification Evidence (Local Rust `1.100.0`, No Local OCCT)
- **Independent fixture generator**: `tools/generate_ap242_semantic_pmi_fixture.py` generates `fixtures/semantic_pmi/ap242_plate_pmi_mm.stp` (SHA-256 `7db3f780838bce8ede8fc2847af848dab7f041a718e7883bed2daf81055d190b`) and `fixtures/semantic_pmi/manifest.json`: a real 120×80×20 mm solid plate (`6F/12E/8V`) with 4 `SHAPE_ASPECT`s, `plate_thickness` (`20.0 ± 0.05 mm`), `plate_length` (`120.0 ± 0.10 mm`), `orthogonality_angle` (`π/2 ± 0.002 rad`), and `top_face_flatness` (`0.02 mm`).
- **Test-first red → green**: 12 compile errors before implementation; 3/3 tests in `tests/step_semantic_pmi.rs` pass after implementation:
  1. Independent AP242 plate PMI import + independent native B-rep geometry cross-check (`file.solid`, `file.shell`, `file.advanced_face`, `file.edge`): exact `0.0 mm` / `0.0 rad` residual between nominal PMI and actual geometry; zero untranslated PMI entities.
  2. Deterministic `export_ap242_with_semantic_pmi` on native `export_box`: byte-identical repeat export, unchanged original `OrthogonalSolid`, exact PMI round-trip.
  3. 8 strict refusals: AP214 PMI (`UnsupportedSchema`), dangling `SHAPE_ASPECT`, `CARTESIAN_POINT` target, inverted tolerance bounds, duplicate `PLUS_MINUS_TOLERANCE`, zero geometric tolerance magnitude, `TESSELLATED_ANNOTATION_OCCURRENCE`, and `POSITION_TOLERANCE`.
- **Preliminary caveat**: Local environment has `rustc 1.100.0` (not pinned `1.101.0`) and no OCCT/OCP runtime. Independent verification on pinned Rust `1.101.0` and real OCCT XDE (`STEPCAFControl_Reader` / `XCAFDoc_DimTolTool`) is required before promotion.

## Explicit Unsupported Limits
- Datum features / datum reference frames (`DATUM_FEATURE`, `DATUM`, `DATUM_SYSTEM`), orientation/location/profile/runout GD&T (`PERPENDICULARITY_TOLERANCE`, `POSITION_TOLERANCE`, `PROFILE_OF_A_SURFACE_TOLERANCE`, `RUNOUT_TOLERANCE`), material-condition modifiers (`MMC`/`LMC`), ISO limits-and-fits (`LIMITS_AND_FITS`), assembly-level PMI, and graphical/tessellated PMI presentation remain explicitly unsupported and refused.
