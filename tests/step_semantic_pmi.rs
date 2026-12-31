//! Test-first bounded AP242 semantic PMI import and deterministic export tests:
//! SHAPE_ASPECT + GEOMETRIC_ITEM_SPECIFIC_USAGE attached to exact face/edge IDs,
//! DIMENSIONAL_SIZE / DIMENSIONAL_LOCATION with length & angle units and
//! bilateral PLUS_MINUS_TOLERANCE, form geometric tolerances (FLATNESS /
//! CYLINDRICITY / ROUNDNESS), independent geometry cross-checks, and strict
//! refusal of dangling/ambiguous/unsupported/tessellated PMI.

use std::fs;
use witness_x::orthogonal::{Box3, OrthogonalSolid};
use witness_x::step::{
    export_ap242_with_semantic_pmi, export_box, BilateralToleranceSpec, DimensionSpec,
    DimensionTargetSpec, GeometricToleranceSpec, Schema, SemanticPmiExportSpec, ShapeAspectSpec,
    StepDimensionKind, StepError, StepFile, StepGeometricToleranceKind, StepPmiMeasureKind,
    StepPmiTargetKind,
};

fn load_fixture() -> String {
    let path = format!(
        "{}/fixtures/semantic_pmi/ap242_plate_pmi_mm.stp",
        env!("CARGO_MANIFEST_DIR")
    );
    fs::read_to_string(&path).unwrap_or_else(|e| panic!("failed to read {path}: {e}"))
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

#[test]
fn independent_ap242_plate_semantic_pmi_and_native_geometry_verification() {
    let text = load_fixture();
    let file = StepFile::parse(&text).unwrap();
    assert_eq!(file.schema(), Schema::Ap242);

    // Verify real native B-rep geometry is independently valid.
    let shell = file.shell(153).unwrap();
    assert!(shell.is_closed());
    assert_eq!(shell.faces().len(), 6);
    assert_eq!(shell.edge_count(), 12);
    assert_eq!(shell.vertex_count(), 8);
    let _solid = file.solid(154).unwrap();

    // Parse semantic PMI and verify exact canonical entity IDs and values.
    let pmi = file.semantic_pmi().unwrap();
    assert_eq!(pmi.schema, Schema::Ap242);
    assert_eq!(pmi.length_scale_mm, 1.0);
    assert_eq!(pmi.shape_aspects.len(), 4);
    assert_eq!(pmi.dimensions.len(), 3);
    assert_eq!(pmi.geometric_tolerances.len(), 1);

    // None of our translated semantic PMI entities may appear as untranslated.
    let untranslated = file.untranslated_entity_ids();
    for sa in &pmi.shape_aspects {
        assert!(!untranslated.contains(&sa.entity_id));
    }
    for d in &pmi.dimensions {
        assert!(!untranslated.contains(&d.entity_id));
        assert!(!untranslated.contains(&d.characteristic_rep_id));
        assert!(!untranslated.contains(&d.dimension_rep_id));
        if let Some(t) = &d.tolerance {
            assert!(!untranslated.contains(&t.plus_minus_id));
            assert!(!untranslated.contains(&t.tolerance_value_id));
        }
    }
    for gt in &pmi.geometric_tolerances {
        assert!(!untranslated.contains(&gt.entity_id));
    }

    // 1. plate_thickness (DIMENSIONAL_LOCATION: bottom #92 -> top #104, 20.0 mm +/- 0.05 mm)
    let d_thick = pmi
        .dimensions
        .iter()
        .find(|d| d.name == "plate_thickness")
        .unwrap();
    assert_eq!(d_thick.entity_id, 172);
    assert_eq!(d_thick.description, "Overall plate thickness");
    assert_eq!(d_thick.measure_kind, StepPmiMeasureKind::LengthMm);
    assert!((d_thick.nominal_value - 20.0).abs() <= 1e-12);
    let tol_t = d_thick.tolerance.as_ref().unwrap();
    assert!((tol_t.lower - (-0.05)).abs() <= 1e-12);
    assert!((tol_t.upper - 0.05).abs() <= 1e-12);
    let StepDimensionKind::Location {
        relating_shape_aspect_id,
        related_shape_aspect_id,
    } = d_thick.kind
    else {
        panic!("expected Location dimension");
    };
    let bot_targets = pmi.targets_for_aspect(relating_shape_aspect_id).unwrap();
    let top_targets = pmi.targets_for_aspect(related_shape_aspect_id).unwrap();
    assert_eq!(bot_targets.len(), 1);
    assert_eq!(bot_targets[0].entity_id, 92);
    assert_eq!(bot_targets[0].kind, StepPmiTargetKind::AdvancedFace);
    assert_eq!(top_targets[0].entity_id, 104);
    // Independently measure actual distance between bottom and top planes from geometry.
    let f_bot = file.advanced_face(92).unwrap();
    let f_top = file.advanced_face(104).unwrap();
    let p_bot = f_bot.jet([0.0, 0.0], 0).unwrap()[0][0];
    let p_top = f_top.jet([0.0, 0.0], 0).unwrap()[0][0];
    let actual_thickness = dot(
        [
            p_top[0] - p_bot[0],
            p_top[1] - p_bot[1],
            p_top[2] - p_bot[2],
        ],
        f_top.normal(),
    );
    assert!((actual_thickness - d_thick.nominal_value).abs() <= 1e-12);
    assert!(
        actual_thickness >= d_thick.nominal_value + tol_t.lower
            && actual_thickness <= d_thick.nominal_value + tol_t.upper
    );

    // 2. plate_length (DIMENSIONAL_SIZE: edge #40, 120.0 mm +/- 0.10 mm)
    let d_len = pmi
        .dimensions
        .iter()
        .find(|d| d.name == "plate_length")
        .unwrap();
    assert_eq!(d_len.entity_id, 180);
    assert_eq!(d_len.measure_kind, StepPmiMeasureKind::LengthMm);
    assert!((d_len.nominal_value - 120.0).abs() <= 1e-12);
    let StepDimensionKind::Size { shape_aspect_id } = d_len.kind else {
        panic!("expected Size dimension");
    };
    let edge_targets = pmi.targets_for_aspect(shape_aspect_id).unwrap();
    assert_eq!(edge_targets[0].entity_id, 40);
    assert_eq!(edge_targets[0].kind, StepPmiTargetKind::EdgeCurve);
    let edge = file.edge(40).unwrap();
    let actual_len = dist(edge.jet(0.0, 0).unwrap()[0], edge.jet(1.0, 0).unwrap()[0]);
    assert!((actual_len - d_len.nominal_value).abs() <= 1e-12);

    // 3. orthogonality_angle (DIMENSIONAL_LOCATION: bottom #92 -> front #116, pi/2 rad +/- 0.002 rad)
    let d_ang = pmi
        .dimensions
        .iter()
        .find(|d| d.name == "orthogonality_angle")
        .unwrap();
    assert_eq!(d_ang.measure_kind, StepPmiMeasureKind::PlaneAngleRad);
    assert!((d_ang.nominal_value - std::f64::consts::FRAC_PI_2).abs() <= 1e-12);
    let f_front = file.advanced_face(116).unwrap();
    let actual_angle = dot(f_bot.normal(), f_front.normal())
        .clamp(-1.0, 1.0)
        .acos();
    assert!((actual_angle - d_ang.nominal_value).abs() <= 1e-12);

    // 4. top_face_flatness (FLATNESS_TOLERANCE: 0.02 mm on SA_TOP_FACE #166 -> face #104)
    let gt = &pmi.geometric_tolerances[0];
    assert_eq!(gt.entity_id, 197);
    assert_eq!(gt.name, "top_face_flatness");
    assert_eq!(gt.kind, StepGeometricToleranceKind::Flatness);
    assert!((gt.magnitude_mm - 0.02).abs() <= 1e-12);
    assert_eq!(gt.shape_aspect_id, 166);
}

#[test]
fn deterministic_export_and_reread_semantic_pmi_preserving_geometry() {
    let box_solid =
        OrthogonalSolid::from_boxes(&[Box3::new([0.0, 0.0, 0.0], [100.0, 60.0, 15.0]).unwrap()])
            .unwrap();
    let base_text = export_box(&box_solid).unwrap();
    let base_file = StepFile::parse(&base_text).unwrap();
    let solid_id = base_file.solid_ids()[0];
    let orig_solid = base_file.solid(solid_id).unwrap();
    let shell_id = base_file.shell_ids()[0];
    let shell = base_file.shell(shell_id).unwrap();
    let face0_id = shell.faces()[0].id();
    let face1_id = shell.faces()[1].id();
    // Find ADVANCED_BREP_SHAPE_REPRESENTATION entity ID.
    let rep_id = (1..=1000)
        .find(|&id| {
            base_file
                .entity(id)
                .is_ok_and(|e| e.component("ADVANCED_BREP_SHAPE_REPRESENTATION").is_some())
        })
        .unwrap();

    let aspects = [
        ShapeAspectSpec {
            name: "SA_FACE_A",
            description: "First face",
            target_ids: &[face0_id],
        },
        ShapeAspectSpec {
            name: "SA_FACE_B",
            description: "Second face",
            target_ids: &[face1_id],
        },
    ];
    let dims = [DimensionSpec {
        name: "box_span",
        aspect_indices: DimensionTargetSpec::Location {
            relating: 0,
            related: 1,
        },
        measure_kind: StepPmiMeasureKind::LengthMm,
        nominal_value: 100.0,
        tolerance: Some(BilateralToleranceSpec {
            kind: StepPmiMeasureKind::LengthMm,
            lower: -0.05,
            upper: 0.05,
        }),
    }];
    let gts = [GeometricToleranceSpec {
        name: "face_a_flatness",
        description: "Flatness control",
        kind: StepGeometricToleranceKind::Flatness,
        magnitude_mm: 0.015,
        aspect_index: 0,
    }];
    let spec = SemanticPmiExportSpec {
        representation_id: rep_id,
        product_identifier: "WX-BOX-PMI",
        product_name: "Tolerance Box",
        shape_aspects: &aspects,
        dimensions: &dims,
        geometric_tolerances: &gts,
    };

    let exp1 = export_ap242_with_semantic_pmi(&base_text, &spec).unwrap();
    let exp2 = export_ap242_with_semantic_pmi(&base_text, &spec).unwrap();
    assert_eq!(exp1.text, exp2.text, "export must be deterministic");

    let reread = StepFile::parse(&exp1.text).unwrap();
    // Exact original solid geometry and entity IDs preserved unchanged.
    assert_eq!(reread.solid(solid_id).unwrap(), orig_solid);

    let pmi = reread.semantic_pmi().unwrap();
    assert_eq!(pmi.shape_aspects.len(), 2);
    assert_eq!(pmi.dimensions.len(), 1);
    assert_eq!(pmi.geometric_tolerances.len(), 1);
    assert_eq!(pmi.dimensions[0].name, "box_span");
    assert!((pmi.dimensions[0].nominal_value - 100.0).abs() <= 1e-12);
    assert!((pmi.geometric_tolerances[0].magnitude_mm - 0.015).abs() <= 1e-12);
}

#[test]
fn strict_refusals_for_schema_dangling_ambiguous_unsupported_and_tessellated_pmi() {
    let fixture = load_fixture();
    let lf = fixture.replace("\r\n", "\n");
    let crlf = lf.replace('\n', "\r\n");
    for base in [lf, crlf] {
        verify_strict_refusals(&base);
    }
}

/// Insert one actual DATA entity without assuming platform line endings.
/// Preserve the fixture bytes except for the requested negative-control record.
fn parse_with_data_entity(base: &str, id: u64, component: &str, args: &str) -> StepFile {
    let original = StepFile::parse(base).unwrap();
    assert_eq!(original.entity(id), Err(StepError::MissingReference(id)));

    let (data, footer) = base
        .rsplit_once("ENDSEC;")
        .expect("DATA section terminator");
    assert_eq!(footer.trim(), "END-ISO-10303-21;");
    assert!(data.ends_with('\n'));
    let eol = if data.ends_with("\r\n") { "\r\n" } else { "\n" };
    let record = format!("#{id}={component}({args});");
    let mutated = format!("{data}{record}{eol}ENDSEC;{footer}");
    assert_ne!(mutated, base);
    assert_eq!(mutated.matches(&record).count(), 1);
    let parsed = StepFile::parse(&mutated).unwrap();
    assert!(parsed.entity(id).unwrap().component(component).is_some());
    parsed
}

fn verify_strict_refusals(base: &str) {
    // 1. AP214 carrying semantic PMI -> UnsupportedSchema.
    let ap214 = base.replace(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        "AUTOMOTIVE_DESIGN",
    );
    assert_ne!(base, ap214);
    assert_eq!(
        StepFile::parse(&ap214).unwrap().semantic_pmi(),
        Err(StepError::UnsupportedSchema)
    );

    // 2. Dangling SHAPE_ASPECT with no GEOMETRIC_ITEM_SPECIFIC_USAGE -> InvalidEntity.
    let dangling = base.replace(
        "#167=GEOMETRIC_ITEM_SPECIFIC_USAGE('','Top face link',#166,#155,#104);",
        "",
    );
    assert_ne!(base, dangling);
    assert_eq!(
        StepFile::parse(&dangling).unwrap().semantic_pmi(),
        Err(StepError::InvalidEntity(166))
    );

    // 3. GEOMETRIC_ITEM_SPECIFIC_USAGE targeting a CARTESIAN_POINT (#5) -> UnsupportedEntity(5).
    let bad_target = base.replace(
        "#167=GEOMETRIC_ITEM_SPECIFIC_USAGE('','Top face link',#166,#155,#104);",
        "#167=GEOMETRIC_ITEM_SPECIFIC_USAGE('','Bad link',#166,#155,#5);",
    );
    assert_ne!(base, bad_target);
    assert_eq!(
        StepFile::parse(&bad_target).unwrap().semantic_pmi(),
        Err(StepError::UnsupportedEntity(5))
    );

    // 4. Inverted bilateral tolerance (lower > upper) -> InvalidEntity.
    let inverted = base.replace(
        "#178=TOLERANCE_VALUE(#176,#177);",
        "#178=TOLERANCE_VALUE(#177,#176);",
    );
    assert_ne!(base, inverted);
    assert_eq!(
        StepFile::parse(&inverted).unwrap().semantic_pmi(),
        Err(StepError::InvalidEntity(178))
    );

    // 5. Duplicate PLUS_MINUS_TOLERANCE on same dimension -> InvalidEntity.
    let dup_tol = parse_with_data_entity(base, 900, "PLUS_MINUS_TOLERANCE", "#178,#172");
    assert_eq!(dup_tol.semantic_pmi(), Err(StepError::InvalidEntity(900)));

    // 6. Zero/non-positive geometric tolerance magnitude -> InvalidEntity.
    let zero_gt = base.replace(
        "LENGTH_MEASURE(2.00000000000000004E-02)",
        "LENGTH_MEASURE(0.00000000000000000E+00)",
    );
    assert_ne!(base, zero_gt);
    assert!(StepFile::parse(&zero_gt).unwrap().semantic_pmi().is_err());

    // 7. Tessellated annotation occurrence must NOT be silently ignored -> UnsupportedEntity.
    let tess = parse_with_data_entity(
        base,
        901,
        "TESSELLATED_ANNOTATION_OCCURRENCE",
        "'fake_pmi',(),#104",
    );
    assert_eq!(tess.semantic_pmi(), Err(StepError::UnsupportedEntity(901)));

    // 8. Unsupported GD&T subtype (POSITION_TOLERANCE) -> UnsupportedEntity.
    let pos_gt = parse_with_data_entity(base, 902, "POSITION_TOLERANCE", "'pos','',#196,#166");
    assert_eq!(
        pos_gt.semantic_pmi(),
        Err(StepError::UnsupportedEntity(902))
    );
}
