//! Cross-profile evidence on the actual consolidated C43 source. Geometry and
//! metadata are read explicitly; a geometry-only re-export is not advertised
//! as a styled or PMI-preserving editable B-rep export.
use witness_x::step::{
    export_external_analytic_solid, ExternalAnalyticSolidKind, Schema, StepFile,
};
const INCH: &str = include_str!("../fixtures/external_analytic_actual/box_ap242_inch.step");
const XDE: &str = include_str!("../fixtures/external_analytic_actual/xde_box_ap242.step");
const PMI_BOX: &str = include_str!("../fixtures/semantic_pmi/box.step");
const PMI_CYL: &str = include_str!("../fixtures/semantic_pmi/cylinder.step");

fn geometry_profile(
    p: &StepFile,
    name: &str,
    kind: ExternalAnalyticSolidKind,
    pcurves: usize,
    volume: f64,
    area: f64,
    center: [f64; 3],
) {
    assert_eq!(p.schema(), Schema::Ap242);
    let solid = p.external_analytic_solid(15).unwrap();
    let report = solid.report();
    assert_eq!(report.kind, kind);
    assert_eq!(report.validated_pcurve_count, pcurves);
    assert_eq!(report.euler_characteristic, 2);
    assert!(report.max_boundary_gap_mm <= 1e-6);
    assert!((report.volume_mm3 - volume).abs() <= 1e-5);
    assert!((report.area_mm2 - area).abs() <= 1e-4);
    assert!((0..3).all(|k| (report.centroid_mm[k] - center[k]).abs() <= 1e-5));
    let out = export_external_analytic_solid(&solid).unwrap();
    let reread = StepFile::parse(&out).unwrap();
    assert!(reread
        .presentation_metadata()
        .unwrap()
        .styled_items
        .is_empty());
    assert!(reread.semantic_pmi().unwrap().dimensions.is_empty());
    if let Some(dir) = std::env::var_os("WX_NEON_COMPOSITION_OUT") {
        let dir = std::path::PathBuf::from(dir);
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join(format!("{name}.step")), out).unwrap();
    }
}

#[test]
fn actual_ap242_inch_header_and_explicit_geometry_profile() {
    let p = StepFile::parse(INCH).unwrap();
    assert!(
        p.length_scale_mm().is_err(),
        "strict default unit profile is unchanged"
    );
    geometry_profile(
        &p,
        "inch-ap242",
        ExternalAnalyticSolidKind::ConvexPlanar,
        24,
        393289.5360000689,
        33548.320000004955,
        [92.44188680051113, -0.7789203348314435, 16.538344130259453],
    );
}

#[test]
fn actual_ap242_xde_color_geometry_independent_profiles() {
    let p = StepFile::parse(XDE).unwrap();
    let style = p.presentation_metadata().unwrap();
    assert_eq!(style.styled_items.len(), 3);
    assert_eq!(style.layers.len(), 2);
    assert!(style.styled_items.iter().any(|s| s.target_id == 15));
    assert!(p.semantic_pmi().unwrap().dimensions.is_empty());
    geometry_profile(
        &p,
        "xde-ap242",
        ExternalAnalyticSolidKind::ConvexPlanar,
        24,
        1680.,
        928.,
        [10., 6., 3.5],
    );
}

#[test]
fn actual_pmi_attachment_and_explicit_analytic_geometry_profiles() {
    let p = StepFile::parse(PMI_BOX).unwrap();
    let m = p.semantic_pmi().unwrap();
    assert_eq!(m.dimensions.len(), 2);
    assert_eq!(m.geometric_tolerances.len(), 1);
    assert!(m.shape_aspects.iter().all(|a| a.representation_id == 10));
    geometry_profile(
        &p,
        "pmi-box",
        ExternalAnalyticSolidKind::ConvexPlanar,
        24,
        192000.,
        27200.,
        [60., 40., 10.],
    );
    let p = StepFile::parse(PMI_CYL).unwrap();
    let m = p.semantic_pmi().unwrap();
    assert_eq!(m.dimensions.len(), 1);
    assert_eq!(m.geometric_tolerances.len(), 1);
    assert!(m.shape_aspects.iter().all(|a| a.targets[0].entity_id == 17));
    geometry_profile(
        &p,
        "pmi-cylinder",
        ExternalAnalyticSolidKind::Cylinder,
        6,
        1280. * std::f64::consts::PI,
        448. * std::f64::consts::PI,
        [0., 0., 10.],
    );
}
