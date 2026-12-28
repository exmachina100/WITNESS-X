use witness_x::step_native::StepFile;
use witness_x::trim::TrimLocation;

const HEADER: &str = "ISO-10303-21;HEADER;FILE_DESCRIPTION(('fixture'),'2;1');FILE_NAME('fixture.stp','',(''),(''),'WX','WX','');FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;DATA;";
const BASE: &str = "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));#2=GLOBAL_UNIT_ASSIGNED_CONTEXT((#1));#4=CARTESIAN_POINT('',(0.,0.,0.));#5=AXIS2_PLACEMENT_3D('',#4,$,$);";
fn doc(data: &str) -> StepFile {
    StepFile::parse(&format!("{HEADER}{BASE}{data}ENDSEC;END-ISO-10303-21;")).unwrap()
}
fn close(a: [f64; 3], b: [f64; 3]) {
    for (a, b) in a.into_iter().zip(b) {
        assert!((a - b).abs() < 1e-8);
    }
}
const CURVE: &str = "#10=CARTESIAN_POINT('',(5.,3.,0.));#11=CARTESIAN_POINT('',(10.,0.,0.));#12=VERTEX_POINT('',#4);#13=VERTEX_POINT('',#11);#14=B_SPLINE_CURVE_WITH_KNOTS('',2,(#4,#10,#11),.UNSPECIFIED.,.F.,.F.,(3,3),(2.,6.),.UNSPECIFIED.);#15=EDGE_CURVE('',#12,#13,#14,.T.);#16=EDGE_CURVE('',#13,#12,#14,.F.);#17=ORIENTED_EDGE('',*,*,#15,.F.);";
#[test]
fn spline_edge_identity() {
    let e = doc(CURVE).edge(15).unwrap();
    assert_eq!([e.start, e.end, e.geometry], [12, 13, 14]);
}
#[test]
fn spline_edge_exact_middle() {
    close(doc(CURVE).edge_point(15, 0.5).unwrap(), [5., 1.5, 0.]);
}
#[test]
fn spline_edge_native_domain() {
    assert_eq!(doc(CURVE).edge_curve_domain(15).unwrap(), [2., 6.]);
}
#[test]
fn reversed_spline_edge() {
    close(doc(CURVE).edge_point(16, 0.).unwrap(), [10., 0., 0.]);
}
#[test]
fn reversed_oriented_spline_edge() {
    close(
        doc(CURVE).oriented_edge_point(17, 1.).unwrap(),
        [0., 0., 0.],
    );
}
#[test]
fn spline_edge_rejects_wrong_sense() {
    assert!(doc(&CURVE.replace("#14,.T.", "#14,.F.")).edge(15).is_err());
}
#[test]
fn spline_edge_rejects_nonmonotone_control_polygon() {
    assert!(doc(&CURVE.replace("(5.,3.,0.)", "(15.,3.,0.)"))
        .edge(15)
        .is_err());
}
#[test]
fn spline_edge_rejects_parameter_outside() {
    assert!(doc(CURVE).edge_point(15, 1.01).is_err());
}
const TRI: &str = "#10=CARTESIAN_POINT('',(10.,0.,0.));#11=CARTESIAN_POINT('',(0.,10.,0.));#12=VERTEX_POINT('',#4);#13=VERTEX_POINT('',#10);#14=VERTEX_POINT('',#11);#15=DIRECTION('',(1.,0.,0.));#16=DIRECTION('',(-1.,1.,0.));#17=DIRECTION('',(0.,-1.,0.));#18=VECTOR('',#15,1.);#19=VECTOR('',#16,1.);#20=VECTOR('',#17,1.);#21=LINE('',#4,#18);#22=LINE('',#10,#19);#23=LINE('',#11,#20);#24=EDGE_CURVE('',#12,#13,#21,.T.);#25=EDGE_CURVE('',#13,#14,#22,.T.);#26=EDGE_CURVE('',#14,#12,#23,.T.);#27=ORIENTED_EDGE('',*,*,#24,.T.);#28=ORIENTED_EDGE('',*,*,#25,.T.);#29=ORIENTED_EDGE('',*,*,#26,.T.);#30=EDGE_LOOP('',(#27,#28,#29));#31=PLANE('',#5);#32=FACE_OUTER_BOUND('',#30,.T.);#33=ADVANCED_FACE('',(#32),#31,.T.);";
#[test]
fn planar_face_preserves_support() {
    let f = doc(TRI).planar_face(33).unwrap();
    assert_eq!(f.support_id(), 31);
    assert_eq!(f.id(), 33);
}
#[test]
fn planar_face_exact_uv() {
    let f = doc(TRI).planar_face(33).unwrap();
    assert_eq!(f.domain().outer(), &[[0., 0.], [10., 0.], [0., 10.]]);
}
#[test]
fn planar_face_inside() {
    let f = doc(TRI).planar_face(33).unwrap();
    assert_eq!(f.domain().classify([2., 3.]).unwrap(), TrimLocation::Inside);
    close(f.point(2., 3.).unwrap(), [2., 3., 0.]);
}
#[test]
fn planar_face_outside_rejected() {
    assert!(doc(TRI).planar_face(33).unwrap().point(8., 8.).is_err());
}
#[test]
fn planar_face_boundary() {
    let f = doc(TRI).planar_face(33).unwrap();
    assert_eq!(
        f.domain().classify([5., 5.]).unwrap(),
        TrimLocation::Boundary
    );
}
#[test]
fn derived_linear_pcurve() {
    let f = doc(TRI).planar_face(33).unwrap();
    assert_eq!(f.boundary_uv(25, 0.25).unwrap(), [7.5, 2.5]);
    close(f.boundary_point(25, 0.25).unwrap(), [7.5, 2.5, 0.]);
}
#[test]
fn face_reversed_bound_and_sense() {
    let d = doc(&TRI
        .replace("#30,.T.", "#30,.F.")
        .replace("#31,.T.", "#31,.F."));
    let f = d.planar_face(33).unwrap();
    assert!(!f.same_sense());
    close(f.normal(), [0., 0., -1.]);
    assert_eq!(f.boundary_uv(24, 0.).unwrap(), [10., 0.]);
}
#[test]
fn inconsistent_face_orientation_rejected() {
    assert!(doc(&TRI.replace("#31,.T.", "#31,.F."))
        .planar_face(33)
        .is_err());
}
#[test]
fn off_plane_face_rejected() {
    let extra = "#40=CARTESIAN_POINT('',(0.,0.,1.));#41=AXIS2_PLACEMENT_3D('',#40,$,$);";
    let d = doc(&format!(
        "{}{extra}",
        TRI.replace("PLANE('',#5)", "PLANE('',#41)")
    ));
    assert!(d.planar_face(33).is_err());
}
#[test]
fn open_shell_boundary_count() {
    let d = doc(&format!("{TRI}#40=OPEN_SHELL('',(#33));"));
    let s = d.planar_shell(40).unwrap();
    assert!(!s.closed);
    assert_eq!((s.face_count, s.edge_count, s.boundary_edges), (1, 3, 3));
}
#[test]
fn closed_shell_rejects_boundary_edges() {
    assert!(doc(&format!("{TRI}#40=CLOSED_SHELL('',(#33));"))
        .planar_shell(40)
        .is_err());
}
#[test]
fn shell_rejects_duplicate_face() {
    assert!(doc(&format!("{TRI}#40=OPEN_SHELL('',(#33,#33));"))
        .planar_shell(40)
        .is_err());
}
