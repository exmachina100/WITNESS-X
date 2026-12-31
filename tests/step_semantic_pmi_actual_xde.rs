//! Actual OCCT STEPCAFControl_Writer inputs, not handcrafted PMI records.
use witness_x::step::{
    StepDimensionKind, StepFile, StepGeometricToleranceKind, StepPmiMeasureKind,
};
const BOX: &str = include_str!("../fixtures/semantic_pmi/box.step");
const CYLINDER: &str = include_str!("../fixtures/semantic_pmi/cylinder.step");
#[test]
fn actual_xde_box() {
    let s = StepFile::parse(BOX).unwrap().semantic_pmi().unwrap();
    assert_eq!(s.shape_aspects.len(), 5);
    assert_eq!(s.dimensions.len(), 2);
    assert_eq!(s.geometric_tolerances.len(), 1);
    let l = &s.dimensions[0];
    assert_eq!(l.measure_kind, StepPmiMeasureKind::LengthMm);
    assert_eq!(l.nominal_value, 20.);
    let t = l.tolerance.unwrap();
    assert_eq!((t.lower, t.upper), (-0.05, 0.10));
    let StepDimensionKind::Location {
        relating_shape_aspect_id,
        related_shape_aspect_id,
    } = l.kind
    else {
        panic!("expected location")
    };
    assert_eq!(
        s.targets_for_aspect(relating_shape_aspect_id).unwrap()[0].entity_id,
        331
    );
    assert_eq!(
        s.targets_for_aspect(related_shape_aspect_id).unwrap()[0].entity_id,
        338
    );
    let a = &s.dimensions[1];
    assert_eq!(a.measure_kind, StepPmiMeasureKind::PlaneAngleRad);
    assert!((a.nominal_value - std::f64::consts::FRAC_PI_2).abs() < 1e-12);
    let t = a.tolerance.unwrap();
    assert_eq!((t.lower, t.upper), (-0.001, 0.002));
    assert_eq!(
        s.geometric_tolerances[0].kind,
        StepGeometricToleranceKind::Flatness
    );
    assert_eq!(s.geometric_tolerances[0].magnitude_mm, 0.02);
}
#[test]
fn actual_xde_cylinder() {
    let s = StepFile::parse(CYLINDER).unwrap().semantic_pmi().unwrap();
    assert_eq!(s.shape_aspects.len(), 2);
    assert_eq!(s.dimensions.len(), 1);
    assert_eq!(s.dimensions[0].name, "diameter");
    assert_eq!(s.dimensions[0].nominal_value, 16.);
    let t = s.dimensions[0].tolerance.unwrap();
    assert_eq!((t.lower, t.upper), (-0.05, 0.10));
    assert_eq!(
        s.geometric_tolerances[0].kind,
        StepGeometricToleranceKind::Cylindricity
    );
    assert_eq!(s.geometric_tolerances[0].magnitude_mm, 0.03);
    for a in s.shape_aspects {
        assert_eq!(a.targets[0].entity_id, 17);
    }
}

#[test]
fn native_box_semantic_export_actual_xde_profile() {
    use witness_x::orthogonal::{Box3, OrthogonalSolid};
    use witness_x::step::{
        export_ap242_with_semantic_pmi, export_box, BilateralToleranceSpec, DimensionSpec,
        DimensionTargetSpec, GeometricToleranceSpec, SemanticPmiExportSpec, ShapeAspectSpec,
    };
    let solid =
        OrthogonalSolid::from_boxes(&[Box3::new([0., 0., 0.], [120., 80., 20.]).unwrap()]).unwrap();
    let base = export_box(&solid).unwrap();
    let file = StepFile::parse(&base).unwrap();
    let rep = (1..=1000)
        .find(|id| {
            file.entity(*id)
                .is_ok_and(|e| e.component("ADVANCED_BREP_SHAPE_REPRESENTATION").is_some())
        })
        .unwrap();
    let shell = file.shell(file.shell_ids()[0]).unwrap();
    let find_face = |axis: usize, position: f64| {
        shell
            .faces()
            .iter()
            .map(|f| f.id())
            .find(|&id| {
                let f = file.advanced_face(id).unwrap();
                let p = f.jet([0., 0.], 0).unwrap()[0][0];
                f.normal()[axis].abs() > 0.99 && (p[axis] - position).abs() < 1e-9
            })
            .unwrap()
    };
    let bottom = [find_face(2, 0.)];
    let top = [find_face(2, 20.)];
    let side = [find_face(0, 0.)];
    let aspects = [
        ShapeAspectSpec {
            name: "bottom",
            description: "",
            target_ids: &bottom,
        },
        ShapeAspectSpec {
            name: "top",
            description: "",
            target_ids: &top,
        },
        ShapeAspectSpec {
            name: "side",
            description: "",
            target_ids: &side,
        },
    ];
    let dims = [
        DimensionSpec {
            name: "linear distance",
            aspect_indices: DimensionTargetSpec::Location {
                relating: 0,
                related: 1,
            },
            measure_kind: StepPmiMeasureKind::LengthMm,
            nominal_value: 20.,
            tolerance: Some(BilateralToleranceSpec {
                kind: StepPmiMeasureKind::LengthMm,
                lower: -0.05,
                upper: 0.10,
            }),
        },
        DimensionSpec {
            name: "angular location",
            aspect_indices: DimensionTargetSpec::Location {
                relating: 1,
                related: 2,
            },
            measure_kind: StepPmiMeasureKind::PlaneAngleRad,
            nominal_value: std::f64::consts::FRAC_PI_2,
            tolerance: Some(BilateralToleranceSpec {
                kind: StepPmiMeasureKind::PlaneAngleRad,
                lower: -0.001,
                upper: 0.002,
            }),
        },
    ];
    let gts = [GeometricToleranceSpec {
        name: "flatness",
        description: "",
        kind: StepGeometricToleranceKind::Flatness,
        magnitude_mm: 0.02,
        aspect_index: 1,
    }];
    let spec = SemanticPmiExportSpec {
        representation_id: rep,
        product_identifier: "NATIVE-PMI",
        product_name: "Native box",
        shape_aspects: &aspects,
        dimensions: &dims,
        geometric_tolerances: &gts,
    };
    let export = export_ap242_with_semantic_pmi(&base, &spec).unwrap();
    let read = StepFile::parse(&export.text).unwrap();
    assert_eq!(
        read.solid(file.solid_ids()[0]).unwrap(),
        file.solid(file.solid_ids()[0]).unwrap()
    );
    let pmi = read.semantic_pmi().unwrap();
    assert_eq!(pmi.dimensions.len(), 2);
    assert_eq!(pmi.dimensions[0].tolerance.unwrap().lower, -0.05);
    assert_eq!(pmi.dimensions[1].tolerance.unwrap().upper, 0.002);
    if let Some(dir) = std::env::var_os("WX_PMI_EVIDENCE") {
        let dir = std::path::PathBuf::from(dir);
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("native.step"), export.text).unwrap();
        std::fs::write(dir.join("plain.step"), base).unwrap();
    }
}
fn refuse(old: &str, new: &str) {
    assert!(BOX.contains(old), "{old}");
    let text = BOX.replacen(old, new, 1);
    assert!(
        StepFile::parse(&text).unwrap().semantic_pmi().is_err(),
        "{new}"
    );
}
#[test]
fn actual_pmi_malformed_attachment_units_and_orphans_refuse() {
    refuse(
        "#351 = SHAPE_ASPECT('','',#4,.T.);",
        "#351 = SHAPE_ASPECT('','',#5,.T.);",
    );
    refuse(
        "#352 = GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#351,#10,#331);",
        "#352 = GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#351,#10,#345);",
    );
    refuse(
        "#360 = MEASURE_WITH_UNIT(5.E-02,#346);",
        "#360 = MEASURE_WITH_UNIT(5.E-02,#347);",
    );
    refuse(
        "#360 = MEASURE_WITH_UNIT(5.E-02,#346);",
        "#360 = MEASURE_WITH_UNIT(-5.E-02,#346);",
    );
    refuse(
        "#370 = ANGULAR_LOCATION('',$,#363,#365,.EQUAL.);",
        "#370 = ANGULAR_LOCATION('',$,#363,#365,.LARGE.);",
    );
    refuse(
        "#362 = PLUS_MINUS_TOLERANCE(#361,#358);",
        "#362 = PLUS_MINUS_TOLERANCE(#361,#358);\n#999 = TOLERANCE_VALUE(#360,#359);",
    );
    refuse("#357 = DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#358,#356);","#357 = DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#358,#356);\n#999 = SHAPE_DIMENSION_REPRESENTATION('',(#355),#345);");
    refuse(
        "#378 = FLATNESS_TOLERANCE('','',#375,#376);",
        "#378 = FLATNESS_TOLERANCE('','',#375,#376);\n#999 = DATUM_FEATURE('','',#4,.T.);",
    );
    refuse(
        "#352 = GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#351,#10,#331);",
        "#999 = ADVANCED_FACE('',(#18),#32,.F.);\n#352 = GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#351,#10,#999);",
    );
    refuse(
        "#356 = SHAPE_DIMENSION_REPRESENTATION('',(#355),#345);",
        "#999 = (GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#346,#347,#348)) REPRESENTATION_CONTEXT('other',''));\n#356 = SHAPE_DIMENSION_REPRESENTATION('',(#355),#999);",
    );
    // Another valid PDS of same textual name, not owner of this representation.
    refuse(
        "#351 = SHAPE_ASPECT('','',#4,.T.);",
        "#999 = PRODUCT_DEFINITION_SHAPE('','',#5);\n#351 = SHAPE_ASPECT('','',#999,.T.);",
    );
}

#[test]
fn native_pmi_writer_on_genuine_cylinder_geometry() {
    use witness_x::step::{
        export_ap242_with_semantic_pmi, BilateralToleranceSpec, DimensionSpec, DimensionTargetSpec,
        GeometricToleranceSpec, SemanticPmiExportSpec, ShapeAspectSpec,
    };
    // This tests PMI authoring on actual external analytic STEP, not editable
    // native surface admission. Original geometry records stay byte-exact.
    let (prefix, _) = CYLINDER.split_once("#119 = SHAPE_ASPECT").unwrap();
    let base = format!("{prefix}ENDSEC;\nEND-ISO-10303-21;\n");
    let aspects = [ShapeAspectSpec {
        name: "wall",
        description: "",
        target_ids: &[17],
    }];
    let dims = [DimensionSpec {
        name: "diameter",
        aspect_indices: DimensionTargetSpec::Size(0),
        measure_kind: StepPmiMeasureKind::LengthMm,
        nominal_value: 16.,
        tolerance: Some(BilateralToleranceSpec {
            kind: StepPmiMeasureKind::LengthMm,
            lower: -0.05,
            upper: 0.10,
        }),
    }];
    let gts = [GeometricToleranceSpec {
        name: "cylindricity",
        description: "",
        kind: StepGeometricToleranceKind::Cylindricity,
        magnitude_mm: 0.03,
        aspect_index: 0,
    }];
    let spec = SemanticPmiExportSpec {
        representation_id: 10,
        product_identifier: "CYLINDER-PMI",
        product_name: "Cylinder",
        shape_aspects: &aspects,
        dimensions: &dims,
        geometric_tolerances: &gts,
    };
    let export = export_ap242_with_semantic_pmi(&base, &spec).unwrap();
    assert!(export.text.starts_with(prefix));
    let read = StepFile::parse(&export.text)
        .unwrap()
        .semantic_pmi()
        .unwrap();
    assert_eq!(read.dimensions[0].nominal_value, 16.);
    assert_eq!(read.geometric_tolerances[0].magnitude_mm, 0.03);
    if let Some(dir) = std::env::var_os("WX_PMI_EVIDENCE") {
        let dir = std::path::PathBuf::from(dir);
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("native-cylinder.step"), export.text).unwrap();
    }
}
