use witness_x::step_native::StepFile;
use witness_x::trim::TrimLocation;

const HEADER: &str = "ISO-10303-21;HEADER;FILE_DESCRIPTION(('fixture'),'2;1');FILE_NAME('fixture.stp','',(''),(''),'WX','WX','');FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;DATA;";
const BASE: &str = "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));#2=GLOBAL_UNIT_ASSIGNED_CONTEXT((#1));#3=(GEOMETRIC_REPRESENTATION_CONTEXT(2) REPRESENTATION_CONTEXT('',''));#10=CARTESIAN_POINT('',(0.,0.,0.));#11=CARTESIAN_POINT('',(10.,0.,0.));#12=CARTESIAN_POINT('',(0.,20.,0.));#13=CARTESIAN_POINT('',(10.,20.,4.));#14=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#10,#12),(#11,#13)),.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(2.,4.),(5.,9.),.UNSPECIFIED.);#20=CARTESIAN_POINT('',(2.,5.));#21=CARTESIAN_POINT('',(4.,5.));#22=CARTESIAN_POINT('',(2.,9.));#23=CARTESIAN_POINT('',(4.,9.));";
fn data() -> String {
    let mut s = BASE.to_owned();
    for (i, (a, b, uv_a, uv_b, lo, hi)) in [
        (10, 11, 20, 21, 2, 4),
        (11, 13, 21, 23, 5, 9),
        (12, 13, 22, 23, 2, 4),
        (10, 12, 20, 22, 5, 9),
    ]
    .into_iter()
    .enumerate()
    {
        let n = 30 + i * 10;
        s.push_str(&format!("#{n}=B_SPLINE_CURVE_WITH_KNOTS('',1,(#{a},#{b}),.UNSPECIFIED.,.F.,.F.,(2,2),({lo}.,{hi}.),.UNSPECIFIED.);#{}=B_SPLINE_CURVE_WITH_KNOTS('',1,(#{uv_a},#{uv_b}),.UNSPECIFIED.,.F.,.F.,(2,2),({lo}.,{hi}.),.UNSPECIFIED.);#{}=DEFINITIONAL_REPRESENTATION('',(#{}),#3);#{}=PCURVE('',#14,#{});#{}=SURFACE_CURVE('',#{n},(#{}),.CURVE_3D.);",n+1,n+2,n+1,n+3,n+2,n+4,n+3));
    }
    s.push_str("#80=VERTEX_POINT('',#10);#81=VERTEX_POINT('',#11);#82=VERTEX_POINT('',#13);#83=VERTEX_POINT('',#12);#84=EDGE_CURVE('',#80,#81,#34,.T.);#85=EDGE_CURVE('',#81,#82,#44,.T.);#86=EDGE_CURVE('',#82,#83,#54,.F.);#87=EDGE_CURVE('',#83,#80,#64,.F.);#88=ORIENTED_EDGE('',*,*,#84,.T.);#89=ORIENTED_EDGE('',*,*,#85,.T.);#90=ORIENTED_EDGE('',*,*,#86,.T.);#91=ORIENTED_EDGE('',*,*,#87,.T.);#92=EDGE_LOOP('',(#88,#89,#90,#91));#93=FACE_OUTER_BOUND('',#92,.T.);#94=ADVANCED_FACE('',(#93),#14,.T.);");
    s
}
fn parse(d: &str) -> StepFile {
    StepFile::parse(&format!("{HEADER}{d}ENDSEC;END-ISO-10303-21;")).unwrap()
}
fn fixture() -> StepFile {
    parse(&data())
}
fn changed(a: &str, b: &str) -> StepFile {
    let d = data();
    assert!(d.contains(a));
    parse(&d.replace(a, b))
}
fn close(a: [f64; 3], b: [f64; 3]) {
    for (a, b) in a.into_iter().zip(b) {
        assert!((a - b).abs() < 1e-8);
    }
}
#[test]
fn pcurve_source_surface() {
    assert_eq!(fixture().pcurve(33).unwrap().support_id(), 14);
}
#[test]
fn pcurve_source_curve() {
    assert_eq!(fixture().pcurve(33).unwrap().curve_id(), 31);
}
#[test]
fn pcurve_native_domain() {
    assert_eq!(
        fixture().pcurve(33).unwrap().curve().axis().domain(),
        [2., 4.]
    );
}
#[test]
fn pcurve_uv_not_scaled_by_mm() {
    let d = changed(".MILLI.,.METRE.", "$,.METRE.");
    assert_eq!(d.pcurve(33).unwrap().curve().poles(), &[[2., 5.], [4., 5.]]);
}
#[test]
fn pcurve_exact_middle() {
    assert_eq!(
        fixture().pcurve(33).unwrap().curve().jet(3.).unwrap()[0],
        [3., 5.]
    );
}
#[test]
fn pcurve_derivative() {
    assert_eq!(
        fixture().pcurve(33).unwrap().curve().jet(3.).unwrap()[1],
        [1., 0.]
    );
}
#[test]
fn pcurve_rejects_3d_pole() {
    assert!(changed("(2.,5.)", "(2.,5.,0.)").pcurve(33).is_err());
}
#[test]
fn pcurve_rejects_3d_context() {
    assert!(changed(
        "GEOMETRIC_REPRESENTATION_CONTEXT(2)",
        "GEOMETRIC_REPRESENTATION_CONTEXT(3)"
    )
    .pcurve(33)
    .is_err());
}
#[test]
fn pcurve_rejects_multiple_items() {
    assert!(changed(
        "DEFINITIONAL_REPRESENTATION('',(#31),#3)",
        "DEFINITIONAL_REPRESENTATION('',(#31,#41),#3)"
    )
    .pcurve(33)
    .is_err());
}
#[test]
fn pcurve_rejects_non_surface_support() {
    assert!(changed("PCURVE('',#14,#32)", "PCURVE('',#10,#32)")
        .pcurve(33)
        .is_err());
}
#[test]
fn surface_curve_original_3d_id() {
    assert_eq!(fixture().surface_curve(34).unwrap().curve_id(), 30);
}
#[test]
fn surface_curve_original_pcurve_id() {
    assert_eq!(fixture().surface_curve(34).unwrap().pcurve_ids(), &[33]);
}
#[test]
fn surface_curve_exact_lift() {
    let d = fixture();
    let c = d.surface_curve(34).unwrap();
    close(c.point(3.).unwrap(), [5., 0., 0.]);
}
#[test]
fn surface_curve_v_direction_lift() {
    close(
        fixture().surface_curve(44).unwrap().point(7.).unwrap(),
        [10., 10., 2.],
    );
}
#[test]
fn surface_curve_rejects_duplicate_pcurve() {
    assert!(changed("(#33),.CURVE_3D.", "(#33,#33),.CURVE_3D.")
        .surface_curve(34)
        .is_err());
}
#[test]
fn surface_curve_rejects_unverified_master() {
    assert!(changed("(#33),.CURVE_3D.", "(#33),.PCURVE_S1.")
        .surface_curve(34)
        .is_err());
}
#[test]
fn surface_curve_rejects_mismatched_support() {
    assert!(
        changed("SURFACE_CURVE('',#30,(#33)", "SURFACE_CURVE('',#40,(#33)")
            .surface_curve(34)
            .is_err()
    );
}
#[test]
fn surface_curve_rejects_noniso_pcurve() {
    assert!(changed("(4.,5.)", "(4.,6.)").surface_curve(34).is_err());
}
#[test]
fn surface_curve_rejects_nonmatching_domain() {
    assert!(changed(
        "(#20,#21),.UNSPECIFIED.,.F.,.F.,(2,2),(2.,4.)",
        "(#20,#21),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.)"
    )
    .surface_curve(34)
    .is_err());
}
#[test]
fn wrapped_edge_keeps_identity() {
    let e = fixture().edge(84).unwrap();
    assert_eq!(e.geometry, 34);
}
#[test]
fn wrapped_edge_exact_point() {
    close(fixture().edge_point(85, 0.5).unwrap(), [10., 10., 2.]);
}
#[test]
fn wrapped_edge_reversed_point() {
    close(fixture().edge_point(86, 0.).unwrap(), [10., 20., 4.]);
}
#[test]
fn wrapped_edge_domain() {
    assert_eq!(fixture().edge_curve_domain(85).unwrap(), [5., 9.]);
}
#[test]
fn nurbs_face_support_identity() {
    assert_eq!(fixture().nurbs_face(94).unwrap().support_id(), 14);
}
#[test]
fn nurbs_face_original_domains() {
    assert_eq!(
        fixture().nurbs_face(94).unwrap().domain().bounds(),
        [[2., 4.], [5., 9.]]
    );
}
#[test]
fn nurbs_face_exact_interior() {
    close(
        fixture().nurbs_face(94).unwrap().point(3., 7.).unwrap(),
        [5., 10., 1.],
    );
}
#[test]
fn nurbs_face_rejects_outside() {
    assert!(fixture().nurbs_face(94).unwrap().point(1., 7.).is_err());
}
#[test]
fn nurbs_face_boundary_uv_orientation() {
    assert_eq!(
        fixture()
            .nurbs_face(94)
            .unwrap()
            .boundary_uv(86, 0.)
            .unwrap(),
        [4., 9.]
    );
}
#[test]
fn nurbs_face_boundary_classification() {
    assert_eq!(
        fixture()
            .nurbs_face(94)
            .unwrap()
            .domain()
            .classify([2., 7.])
            .unwrap(),
        TrimLocation::Boundary
    );
}
#[test]
fn nurbs_face_rejects_reversed_sense_without_bound() {
    assert!(changed("(#93),#14,.T.", "(#93),#14,.F.")
        .nurbs_face(94)
        .is_err());
}
