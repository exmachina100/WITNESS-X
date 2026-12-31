//! Genuine, unmodified OCCT STEPControl_Writer and STEPCAFControl_Writer fixtures.
use witness_x::step::{export_external_analytic_solid, ExternalAnalyticSolidKind, StepFile};
const BOX: &str = include_str!("../fixtures/external_analytic_actual/box_ap214_mm.step");
const INCH: &str = include_str!("../fixtures/external_analytic_actual/box_ap214_inch.step");
const CYL: &str = include_str!("../fixtures/external_analytic_actual/cylinder_ap214_mm.step");
const FRUSTUM: &str =
    include_str!("../fixtures/external_analytic_actual/cone_frustum_ap214_mm.step");
const APEX: &str = include_str!("../fixtures/external_analytic_actual/cone_apex_ap214_mm.step");
const FRUSTUM_DEC: &str =
    include_str!("../fixtures/external_analytic_actual/cone_decreasing_ap214_mm.step");
const APEX_DEC: &str =
    include_str!("../fixtures/external_analytic_actual/cone_apex_decreasing_ap214_mm.step");
const XDE: &str = include_str!("../fixtures/external_analytic_actual/xde_box_ap214.step");
fn check(
    text: &str,
    kind: ExternalAnalyticSolidKind,
    pc: usize,
    v: f64,
    a: f64,
    c: [f64; 3],
    name: &str,
) {
    let f = StepFile::parse(text).unwrap();
    let s = f.external_analytic_solid(15).unwrap();
    let r = s.report();
    assert_eq!(r.kind, kind);
    assert_eq!(r.validated_pcurve_count, pc, "{name}");
    assert!(r.max_boundary_gap_mm <= 1e-6);
    assert_eq!(r.euler_characteristic, 2);
    assert!((r.volume_mm3 - v).abs() <= 1e-5, "{name} {:?}", r);
    assert!((r.area_mm2 - a).abs() <= 1e-4, "{name}");
    assert!((0..3).all(|i| (r.centroid_mm[i] - c[i]).abs() < 1e-5));
    let out = export_external_analytic_solid(&s).unwrap();
    assert!(
        out.contains("SHAPE_DEFINITION_REPRESENTATION("),
        "missing product representation link"
    );
    if let Some(path) = std::env::var_os("WX_EXTERNAL_ANALYTIC_OUT") {
        let p = std::path::PathBuf::from(path).join(format!("{name}.step"));
        std::fs::write(p, out).unwrap();
    }
    println!(
        "{name} source V={} A={} C={:?} pcs={} max_gap={}",
        r.volume_mm3, r.area_mm2, r.centroid_mm, r.validated_pcurve_count, r.max_boundary_gap_mm
    );
}
#[test]
fn actual_occt_planar_and_external_xde_root() {
    use ExternalAnalyticSolidKind::ConvexPlanar;
    check(
        BOX,
        ConvexPlanar,
        24,
        479999.99999997707,
        39199.999999999614,
        [100.66688516519466, -6.740197925340677, 15.594475764847896],
        "box",
    );
    check(XDE, ConvexPlanar, 24, 1680., 928., [10., 6., 3.5], "xde");
}
#[test]
fn actual_occt_inch_external_profile_only() {
    let f = StepFile::parse(INCH).unwrap();
    assert!(
        f.length_scale_mm().is_err(),
        "strict global profile must not be broadened"
    );
    check(
        INCH,
        ExternalAnalyticSolidKind::ConvexPlanar,
        24,
        393289.5360000689,
        33548.320000004955,
        [92.44188680051113, -0.7789203348314435, 16.538344130259453],
        "inch",
    );
}
#[test]
fn actual_occt_periodic_and_conic_all_associated_pcurves() {
    use ExternalAnalyticSolidKind::*;
    check(
        CYL,
        Cylinder,
        6,
        346360.59005827206,
        27488.935718910485,
        [34.81980506061958, 4.639610121239229, 49.27922024247837],
        "cylinder",
    );
    check(
        FRUSTUM,
        ConeFrustum,
        6,
        190459.05462398886,
        19393.46545827758,
        [35.50314201071116, 6.006284021428007, 52.01256804285329],
        "frustum",
    );
    check(
        FRUSTUM_DEC,
        ConeFrustum,
        6,
        190459.0546237403,
        19393.465458263832,
        [30.8631997569836, -3.273600486035382, 33.45279902793055],
        "frustum_dec",
    );
    check(
        APEX,
        PointedCone,
        4,
        56548.66776464258,
        9149.766646169926,
        [34.81980506061799, 4.639610121237816, 49.279220242474565],
        "apex",
    );
    check(
        APEX_DEC,
        PointedCone,
        4,
        56548.6677645889,
        9149.766646165019,
        [28.273268353538292, -8.453463292923397, 23.093073414153196],
        "apex_dec",
    );
}
fn reject_replace(text: &str, old: &str, new: &str) {
    assert!(text.contains(old), "{old}");
    let changed = text.replacen(old, new, 1);
    let f = StepFile::parse(&changed).unwrap();
    assert!(f.external_analytic_solid(15).is_err(), "admitted bad {new}");
}
#[test]
fn actual_cone_pcurve_invalid_lift_and_association_must_refuse() {
    reject_replace(
        FRUSTUM,
        "#38 = CARTESIAN_POINT('',(0.,75.));",
        "#38 = CARTESIAN_POINT('',(0.,80.));",
    );
}
#[test]
fn actual_apex_seam_bad_chart_refuses() {
    reject_replace(
        APEX,
        "#66 = CARTESIAN_POINT('',(6.28318530718,-0.));",
        "#66 = CARTESIAN_POINT('',(5.,-0.));",
    );
}
#[test]
fn actual_cone_wrong_face_pcurve_refuses() {
    reject_replace(
        FRUSTUM,
        "#30 = PCURVE('',#31,#36);",
        "#30 = PCURVE('',#93,#36);",
    );
}
#[test]
fn actual_small_tilt_wrong_cap_support_refuses() {
    reject_replace(
        FRUSTUM,
        "#46 = DIRECTION('',(0.218217890236,0.436435780472,0.872871560944));",
        "#46 = DIRECTION('',(0.218227890236,0.436435780472,0.872871560944));",
    );
}
#[test]
fn actual_wrong_representation_context_does_not_borrow_unrelated_units() {
    reject_replace(
        BOX,
        "#10 = ADVANCED_BREP_SHAPE_REPRESENTATION('',(#11,#15),#345);",
        "#10 = ADVANCED_BREP_SHAPE_REPRESENTATION('',(#11,#15),#42);",
    );
}
#[test]
fn actual_small_angular_seam_drift_fails_physical_lift() {
    // 5e-10 rad/mm is below the legacy ANGLE_TOL but drifts more
    // than 1e-6 mm over this physical 35×90 cylinder.
    reject_replace(
        CYL,
        "#68 = DIRECTION('',(0.,1.));",
        "#68 = DIRECTION('',(5.E-10,1.));",
    );
}
#[test]
fn actual_inch_inconsistent_conversion_and_dimension_refuse() {
    reject_replace(
        INCH,
        "#348 = LENGTH_MEASURE_WITH_UNIT(25.4,#349);",
        "#348 = LENGTH_MEASURE_WITH_UNIT(-25.4,#349);",
    );
    reject_replace(
        INCH,
        "#347 = DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);",
        "#347 = DIMENSIONAL_EXPONENTS(0.,1.,0.,0.,0.,0.,0.);",
    );
}
