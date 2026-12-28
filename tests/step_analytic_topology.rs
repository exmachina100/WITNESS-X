use witness_x::step_native::{StepError, StepFile};
const HEADER: &str = "ISO-10303-21;HEADER;FILE_DESCRIPTION(('fixture'),'2;1');FILE_NAME('fixture.stp','',(''),(''),'WX','WX','');FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;DATA;";
const BASE: &str = "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));#2=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#3)) REPRESENTATION_CONTEXT('',''));#3=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));#4=CARTESIAN_POINT('',(0.,0.,0.));#5=AXIS2_PLACEMENT_3D('',#4,$,$);";
fn doc(data: &str) -> StepFile {
    StepFile::parse(&format!("{HEADER}{BASE}{data}ENDSEC;END-ISO-10303-21;")).unwrap()
}
fn close(a: [f64; 3], b: [f64; 3]) {
    for (a, b) in a.into_iter().zip(b) {
        assert!((a - b).abs() < 1e-9, "{a} != {b}");
    }
}
const P: f64 = std::f64::consts::FRAC_PI_2;
#[test]
fn plane_native_parameters() {
    close(
        doc("#6=PLANE('',#5);")
            .analytic_surface(6)
            .unwrap()
            .point(2., 3.)
            .unwrap(),
        [2., 3., 0.],
    );
}
#[test]
fn cylinder_native_radius_and_height() {
    close(
        doc("#6=CYLINDRICAL_SURFACE('',#5,10.);")
            .analytic_surface(6)
            .unwrap()
            .point(P, 2.)
            .unwrap(),
        [0., 10., 2.],
    );
}
#[test]
fn sphere_equator() {
    close(
        doc("#6=SPHERICAL_SURFACE('',#5,10.);")
            .analytic_surface(6)
            .unwrap()
            .point(P, 0.)
            .unwrap(),
        [0., 10., 0.],
    );
}
#[test]
fn sphere_pole() {
    close(
        doc("#6=SPHERICAL_SURFACE('',#5,10.);")
            .analytic_surface(6)
            .unwrap()
            .point(0., P)
            .unwrap(),
        [0., 0., 10.],
    );
}
#[test]
fn torus_minor_angle() {
    close(
        doc("#6=TOROIDAL_SURFACE('',#5,10.,2.);")
            .analytic_surface(6)
            .unwrap()
            .point(0., P)
            .unwrap(),
        [10., 0., 2.],
    );
}
#[test]
fn torus_major_angle() {
    close(
        doc("#6=TOROIDAL_SURFACE('',#5,10.,2.);")
            .analytic_surface(6)
            .unwrap()
            .point(P, 0.)
            .unwrap(),
        [0., 12., 0.],
    );
}
#[test]
fn cone_slant_parameter() {
    close(
        doc("#6=CONICAL_SURFACE('',#5,10.,0.5235987755982988);")
            .analytic_surface(6)
            .unwrap()
            .point(0., 2.)
            .unwrap(),
        [11., 0., 3_f64.sqrt()],
    );
}
#[test]
fn rotated_analytic_frame() {
    close(doc("#6=DIRECTION('',(0.,1.,0.));#7=DIRECTION('',(1.,0.,0.));#8=CARTESIAN_POINT('',(3.,4.,5.));#9=AXIS2_PLACEMENT_3D('',#8,#6,#7);#10=PLANE('',#9);").analytic_surface(10).unwrap().point(2.,3.).unwrap(),[5.,4.,2.]);
}
#[test]
fn bad_analytic_radius_rejected() {
    assert!(doc("#6=CYLINDRICAL_SURFACE('',#5,0.);")
        .analytic_surface(6)
        .is_err());
}
#[test]
fn spindle_torus_rejected() {
    assert!(doc("#6=TOROIDAL_SURFACE('',#5,2.,3.);")
        .analytic_surface(6)
        .is_err());
}
#[test]
fn angle_context_is_explicit() {
    let raw = format!(
        "{HEADER}{}#6=CONICAL_SURFACE('',#5,10.,0.5);ENDSEC;END-ISO-10303-21;",
        BASE.replace("(#1,#3)", "(#1)")
    );
    assert!(StepFile::parse(&raw).unwrap().analytic_surface(6).is_err());
}
#[test]
fn nonfinite_analytic_parameter_rejected() {
    assert!(doc("#6=PLANE('',#5);")
        .analytic_surface(6)
        .unwrap()
        .point(f64::NAN, 0.)
        .is_err());
}
const TRI: &str = "#10=CARTESIAN_POINT('',(10.,0.,0.));#11=CARTESIAN_POINT('',(0.,10.,0.));#12=VERTEX_POINT('',#4);#13=VERTEX_POINT('',#10);#14=VERTEX_POINT('',#11);#15=DIRECTION('',(1.,0.,0.));#16=DIRECTION('',(-1.,1.,0.));#17=DIRECTION('',(0.,-1.,0.));#18=VECTOR('',#15,1.);#19=VECTOR('',#16,1.);#20=VECTOR('',#17,1.);#21=LINE('',#4,#18);#22=LINE('',#10,#19);#23=LINE('',#11,#20);#24=EDGE_CURVE('',#12,#13,#21,.T.);#25=EDGE_CURVE('',#13,#14,#22,.T.);#26=EDGE_CURVE('',#14,#12,#23,.T.);#27=ORIENTED_EDGE('',*,*,#24,.T.);#28=ORIENTED_EDGE('',*,*,#25,.T.);#29=ORIENTED_EDGE('',*,*,#26,.T.);#30=EDGE_LOOP('',(#27,#28,#29));";
#[test]
fn vertex_identity_and_geometry() {
    let d = doc(TRI);
    assert_eq!(d.vertex(13).unwrap().id, 13);
    close(d.vertex(13).unwrap().point, [10., 0., 0.]);
}
#[test]
fn line_edge_preserves_endpoint_ids() {
    let e = doc(TRI).edge(24).unwrap();
    assert_eq!([e.start, e.end, e.geometry], [12, 13, 21]);
    assert!(e.same_sense);
}
#[test]
fn reversed_oriented_edge() {
    let d = doc(&format!("{TRI}#31=ORIENTED_EDGE('',*,*,#24,.F.);"));
    let e = d.oriented_edge(31).unwrap();
    assert_eq!([e.start, e.end, e.edge], [13, 12, 24]);
}
#[test]
fn line_direction_mismatch_rejected() {
    assert!(doc(&TRI.replace("#21,.T.", "#21,.F.")).edge(24).is_err());
}
#[test]
fn off_support_endpoint_rejected() {
    assert!(doc(&TRI.replace("(10.,0.,0.)", "(10.,1.,0.)"))
        .edge(24)
        .is_err());
}
#[test]
fn edge_loop_closed_by_identity() {
    let d = doc(TRI);
    assert_eq!(
        d.edge_loop(30)
            .unwrap()
            .iter()
            .map(|e| e.edge)
            .collect::<Vec<_>>(),
        vec![24, 25, 26]
    );
}
#[test]
fn edge_loop_rejects_disconnected_order() {
    let d = doc(&TRI.replace("(#27,#28,#29)", "(#27,#29,#28)"));
    assert!(d.edge_loop(30).is_err());
}
#[test]
fn rational_surface_raw_weight_scale_preserved() {
    let d=doc("#10=CARTESIAN_POINT('',(0.,1.,0.));#11=CARTESIAN_POINT('',(1.,0.,0.));#12=CARTESIAN_POINT('',(1.,1.,0.));#13=(BOUNDED_SURFACE() B_SPLINE_SURFACE(1,1,((#4,#10),(#11,#12)),.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS((2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(((2.,4.),(3.,6.))) REPRESENTATION_ITEM('') SURFACE());");
    assert_eq!(d.raw_surface_weights(13).unwrap(), vec![2., 3., 4., 6.]);
    assert_eq!(
        d.surface(13).unwrap().weights(),
        &[1. / 3., 0.5, 2. / 3., 1.]
    );
    assert!(matches!(
        d.analytic_surface(13),
        Err(StepError::UnsupportedEntity(13))
    ));
}
