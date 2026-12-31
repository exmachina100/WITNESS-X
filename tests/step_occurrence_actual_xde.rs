//! Genuine STEPCAFControl_Writer nested and reused occurrence fixtures.
use witness_x::step::{Schema, StepColorSource, StepFile};
const AP214: &str = include_str!("../fixtures/occurrence_actual/xde_nested_ap214.step");
const AP242: &str = include_str!("../fixtures/occurrence_actual/xde_nested_ap242.step");
const DEPTH3_214: &str = include_str!("../fixtures/occurrence_actual/xde_depth3_ap214.step");
const DEPTH3_242: &str = include_str!("../fixtures/occurrence_actual/xde_depth3_ap242.step");
type ExpectedOccurrence<'a> = (&'a [u64], [f64; 3], [f64; 3], bool);
fn check(text: &str, schema: Schema, rows: &[ExpectedOccurrence<'_>]) {
    let p = StepFile::parse(text).unwrap();
    assert_eq!(p.schema(), schema);
    let a = p.assembly_occurrence_presentation().unwrap();
    assert_eq!(a.instances.len(), rows.len());
    assert_eq!(
        a.occurrence_overrides.len(),
        rows.iter().filter(|r| r.3).count()
    );
    for (path, center, color, edited) in rows {
        let inst = a.instance_by_nauo_path(path).unwrap();
        let world = inst.world_placement.transform([10., 6., 3.5]).unwrap();
        assert!(
            (0..3).all(|k| (world[k] - center[k]).abs() < 1e-9),
            "path {path:?} world {world:?}"
        );
        let actual = a.resolve_solid_color(path).unwrap().unwrap();
        assert!([actual.rgb.red, actual.rgb.green, actual.rgb.blue]
            .iter()
            .zip(color)
            .all(|(a, b)| (a - b).abs() < 2e-8));
        let face = a
            .definition_styles
            .iter()
            .find(|style| inst.face_ids.contains(&style.target_id))
            .unwrap();
        let primer = a.resolve_face_color(path, face.target_id).unwrap().unwrap();
        assert!(matches!(
            primer.source,
            StepColorSource::DefinitionFaceStyle { .. }
        ));
        assert!([primer.rgb.red, primer.rgb.green, primer.rgb.blue]
            .iter()
            .zip([0.18, 0.20, 0.24])
            .all(|(a, b)| (a - b).abs() < 2e-8));
        assert_eq!(
            matches!(
                actual.source,
                StepColorSource::OccurrenceSolidOverride { .. }
            ),
            *edited
        );
    }
}
#[test]
fn actual_reused_nested_xde_ap214_and_ap242() {
    let rows: &[ExpectedOccurrence<'_>] = &[
        (&[58, 407], [110., 6., 3.5], [0.85, 0.12, 0.15], true),
        (&[58, 413], [124., 10., 3.5], [0.72, 0.74, 0.78], false),
        (&[418, 407], [-10., 94., 3.5], [0.72, 0.74, 0.78], false),
        (&[418, 413], [-24., 90., 3.5], [0.15, 0.85, 0.12], true),
        (&[423], [10., 6., 33.5], [0.1, 0.2, 0.9], true),
    ];
    check(AP214, Schema::Ap214, rows);
    check(AP242, Schema::Ap242, rows);
}
#[test]
fn actual_recursive_higher_usage_context_ap214_and_ap242() {
    let rows: &[ExpectedOccurrence<'_>] = &[
        (&[50, 77, 426], [120., 6., 3.5], [0.85, 0.12, 0.15], true),
        (&[50, 77, 432], [134., 10., 3.5], [0.72, 0.74, 0.78], false),
        (&[50, 437, 426], [0., 94., 3.5], [0.72, 0.74, 0.78], false),
        (&[50, 437, 432], [-14., 90., 3.5], [0.15, 0.85, 0.12], true),
    ];
    check(DEPTH3_214, Schema::Ap214, rows);
    check(DEPTH3_242, Schema::Ap242, rows);
}
fn reject(s: &str, old: &str, new: &str) {
    assert!(s.contains(old), "{old}");
    let bad = s.replacen(old, new, 1);
    let p = StepFile::parse(&bad).unwrap();
    assert!(
        p.assembly_occurrence_presentation().is_err(),
        "admitted {new}"
    );
}
#[test]
fn actual_wrong_context_path_target_and_duplicates_refuse() {
    reject(
        AP214,
        "#430 = SPECIFIED_HIGHER_USAGE_OCCURRENCE('','',$,#5,#62,$,#58,#407);",
        "#430 = SPECIFIED_HIGHER_USAGE_OCCURRENCE('','',$,#5,#62,$,#58,#418);",
    );
    reject(
        AP214,
        "#431 = SHAPE_REPRESENTATION('',(#41),#398);",
        "#431 = SHAPE_REPRESENTATION('',(#45),#398);",
    );
    reject(
        AP214,
        "#453 = OVER_RIDING_STYLED_ITEM('overriding color',(#454),#68,#437);",
        "#453 = OVER_RIDING_STYLED_ITEM('overriding color',(#454),#70,#445);",
    );
    reject(
        AP214,
        "#469 = OVER_RIDING_STYLED_ITEM('overriding color',(#470),#68,#437);",
        "#469 = OVER_RIDING_STYLED_ITEM('overriding color',(#470),#68,#445);",
    );
    reject(
        AP214,
        "#468 = COLOUR_RGB('',9.999999991362E-02,0.199999998682,0.899999998185);",
        "#468 = COLOUR_RGB('',0.8,0.2,0.9);",
    );
    reject(
        AP214,
        "#430 = SPECIFIED_HIGHER_USAGE_OCCURRENCE('','',$,#5,#62,$,#58,#407);",
        "#430 = SPECIFIED_HIGHER_USAGE_OCCURRENCE('','',$,#5,#62,$,#430,#407);",
    );
}
