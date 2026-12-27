use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};
use witness_x::differential::analyze;
use witness_x::step::{StepError, StepFile};

const BASE:&str="#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));#2=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));#3=GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2));#4=CARTESIAN_POINT('',(0.,0.,0.));#5=AXIS2_PLACEMENT_3D('',#4,$,$);#6=DIRECTION('',(1.,0.,0.));#7=VECTOR('',#6,2.);#8=LINE('',#4,#7);";
fn file(data: &str) -> StepFile {
    parse(&format!("{BASE}{data}"))
}
fn parse(data: &str) -> StepFile {
    StepFile::parse(&format!("ISO-10303-21;HEADER;FILE_DESCRIPTION(('test'),'2;1');FILE_NAME('test.stp','',(''),(''),'WX','WX','');FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;DATA;{data}ENDSEC;END-ISO-10303-21;")).unwrap()
}
fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-8, "{a} != {b}");
}
fn point(a: [f64; 3], b: [f64; 3]) {
    for (x, y) in a.into_iter().zip(b) {
        close(x, y);
    }
}
#[test]
fn plane_analytic_support() {
    let f = file("#10=PLANE('',#5);");
    let j = f.analytic_surface(10).unwrap().jet(3., 4., 3).unwrap();
    point(j[0][0], [3., 4., 0.]);
    point(j[1][0], [1., 0., 0.]);
    point(j[0][1], [0., 1., 0.]);
    point(j[2][0], [0.; 3]);
}
#[test]
fn cylinder_analytic_support() {
    let f = file("#10=CYLINDRICAL_SURFACE('',#5,10.);");
    let j = f
        .analytic_surface(10)
        .unwrap()
        .jet(FRAC_PI_2, 3., 3)
        .unwrap();
    point(j[0][0], [0., 10., 3.]);
    point(j[1][0], [-10., 0., 0.]);
    let d = analyze(&j).unwrap();
    close(d.principal[0], -0.1);
    close(d.principal[1], 0.);
}
#[test]
fn cone_analytic_support() {
    let f = file(&format!("#10=CONICAL_SURFACE('',#5,10.,{FRAC_PI_4:.17E});"));
    let s = f.analytic_surface(10).unwrap();
    let j = s.jet(0., 2., 3).unwrap();
    point(j[0][0], [12., 0., 2.]);
    point(j[0][1], [1., 0., 1.]);
    point(j[1][1], [0., 1., 0.]);
    assert!(s.jet(0., -11., 0).is_err());
}
#[test]
fn sphere_analytic_support() {
    let f = file("#10=SPHERICAL_SURFACE('',#5,5.);");
    let s = f.analytic_surface(10).unwrap();
    let j = s.jet(0., 0., 3).unwrap();
    point(j[0][0], [5., 0., 0.]);
    let d = analyze(&j).unwrap();
    close(d.principal[0], -0.2);
    close(d.principal[1], -0.2);
    assert!(s.jet(0., FRAC_PI_2, 1).is_err());
}
#[test]
fn ring_torus_analytic_support() {
    let f = file("#10=TOROIDAL_SURFACE('',#5,10.,2.);");
    let s = f.analytic_surface(10).unwrap();
    point(s.jet(0., FRAC_PI_2, 3).unwrap()[0][0], [10., 0., 2.]);
    let d = analyze(&s.jet(0., 0., 3).unwrap()).unwrap();
    close(d.principal[0], -0.5);
    close(d.principal[1], -1. / 12.);
}
#[test]
fn transformed_analytic_axes() {
    let f=file("#10=CARTESIAN_POINT('',(1.,2.,3.));#11=DIRECTION('',(0.,1.,0.));#12=AXIS2_PLACEMENT_3D('',#10,$,#11);#13=PLANE('',#12);");
    point(
        f.analytic_surface(13).unwrap().jet(2., 4., 0).unwrap()[0][0],
        [-3., 4., 3.],
    );
}
#[test]
fn requested_order_analytic_jets() {
    let f = file("#10=TOROIDAL_SURFACE('',#5,10.,2.);");
    let s = f.analytic_surface(10).unwrap();
    let full = s.jet(0.4, 0.7, 3).unwrap();
    for order in 0..=3 {
        let j = s.jet(0.4, 0.7, order).unwrap();
        for (u, row) in j.iter().enumerate() {
            for (v, p) in row.iter().enumerate() {
                assert_eq!(*p, if u + v <= order { full[u][v] } else { [0.; 3] });
            }
        }
    }
    assert!(s.jet(0., 0., 4).is_err());
}
#[test]
fn reject_bad_radii_and_cone_units() {
    let f=file("#10=CYLINDRICAL_SURFACE('',#5,0.);#11=TOROIDAL_SURFACE('',#5,2.,3.);#12=SPHERICAL_SURFACE('',#5,-1.);#13=CONICAL_SURFACE('',#5,1.,0.);");
    for id in 10..=13 {
        assert!(f.analytic_surface(id).is_err());
    }
    let f = parse(&format!(
        "{}#10=CONICAL_SURFACE('',#5,10.,0.5);",
        BASE.replace("(#1,#2)", "(#1)")
    ));
    assert!(f.analytic_surface(10).is_err());
}
#[test]
fn length_units_normalized() {
    let f = parse(&format!(
        "{}#10=CYLINDRICAL_SURFACE('',#5,0.01);",
        BASE.replace(".MILLI.", "$")
    ));
    point(
        f.analytic_surface(10).unwrap().jet(0., 2., 0).unwrap()[0][0],
        [10., 0., 2.],
    );
}
#[test]
fn line_vector_parameterization() {
    let f = file("");
    let c = f.analytic_curve(8).unwrap();
    let j = c.jet(3., 3).unwrap();
    point(j[0], [6., 0., 0.]);
    point(j[1], [2., 0., 0.]);
    point(j[2], [0.; 3]);
}
#[test]
fn circle_analytic_curve() {
    let f = file("#10=CIRCLE('',#5,5.);");
    let j = f.analytic_curve(10).unwrap().jet(FRAC_PI_2, 3).unwrap();
    point(j[0], [0., 5., 0.]);
    point(j[1], [-5., 0., 0.]);
    point(j[2], [0., -5., 0.]);
    point(j[3], [5., 0., 0.]);
}
#[test]
fn ellipse_analytic_curve() {
    let f = file("#10=ELLIPSE('',#5,5.,2.);");
    let c = f.analytic_curve(10).unwrap();
    point(c.jet(0., 0).unwrap()[0], [5., 0., 0.]);
    point(c.jet(FRAC_PI_2, 1).unwrap()[0], [0., 2., 0.]);
}
#[test]
fn curve_invalid_geometry_and_order() {
    let f = file(
        "#10=ELLIPSE('',#5,2.,5.);#11=CIRCLE('',#5,-1.);#12=VECTOR('',#6,0.);#13=LINE('',#4,#12);",
    );
    assert!(f.analytic_curve(10).is_err());
    assert!(f.analytic_curve(11).is_err());
    assert!(f.analytic_curve(13).is_err());
    let c = f.analytic_curve(8).unwrap();
    assert!(c.jet(f64::NAN, 0).is_err());
    assert!(c.jet(0., 4).is_err());
}
const EDGES:&str="#10=CARTESIAN_POINT('',(6.,0.,0.));#11=VERTEX_POINT('',#4);#12=VERTEX_POINT('',#10);#13=EDGE_CURVE('',#11,#12,#8,.T.);#14=EDGE_CURVE('',#12,#11,#8,.F.);#15=ORIENTED_EDGE('',*,*,#13,.F.);#16=ORIENTED_EDGE('',*,*,#13,.T.);";
#[test]
fn vertex_identity_and_position() {
    let f = file(EDGES);
    let v = f.vertex(12).unwrap();
    assert_eq!(v.id(), 12);
    point(v.point(), [6., 0., 0.]);
}
#[test]
fn line_edge_same_sense() {
    let f = file(EDGES);
    let e = f.edge(13).unwrap();
    assert_eq!(e.parameters(), [0., 3.]);
    point(e.jet(0.5, 1).unwrap()[0], [3., 0., 0.]);
    point(e.jet(0.5, 1).unwrap()[1], [6., 0., 0.]);
    let e = f.edge(14).unwrap();
    assert_eq!(e.parameters(), [3., 0.]);
    point(e.jet(0.5, 1).unwrap()[1], [-6., 0., 0.]);
}
#[test]
fn full_spline_edge() {
    let f=file(&format!("{EDGES}#20=B_SPLINE_CURVE_WITH_KNOTS('',1,(#4,#10),.UNSPECIFIED.,.F.,.F.,(2,2),(2.,4.),.UNSPECIFIED.);#21=EDGE_CURVE('',#11,#12,#20,.T.);"));
    let e = f.edge(21).unwrap();
    assert_eq!(e.parameters(), [2., 4.]);
    point(e.jet(0.5, 3).unwrap()[0], [3., 0., 0.]);
}
#[test]
fn oriented_edge_reversal() {
    let f = file(EDGES);
    let e = f.oriented_edge(15).unwrap();
    assert_eq!(e.id(), 15);
    assert_eq!(e.edge_id(), 13);
    assert_eq!(e.vertices(), [12, 11]);
    point(e.jet(0., 1).unwrap()[0], [6., 0., 0.]);
    point(e.jet(0.5, 1).unwrap()[1], [-6., 0., 0.]);
}
const TRI:&str="#10=CARTESIAN_POINT('',(6.,0.,0.));#17=CARTESIAN_POINT('',(0.,8.,0.));#11=VERTEX_POINT('',#4);#12=VERTEX_POINT('',#10);#18=VERTEX_POINT('',#17);#19=DIRECTION('',(-6.,8.,0.));#20=VECTOR('',#19,10.);#21=LINE('',#10,#20);#22=DIRECTION('',(0.,-1.,0.));#23=VECTOR('',#22,8.);#24=LINE('',#17,#23);#13=EDGE_CURVE('',#11,#12,#8,.T.);#25=EDGE_CURVE('',#12,#18,#21,.T.);#26=EDGE_CURVE('',#18,#11,#24,.T.);#16=ORIENTED_EDGE('',*,*,#13,.T.);#27=ORIENTED_EDGE('',*,*,#25,.T.);#28=ORIENTED_EDGE('',*,*,#26,.T.);";
#[test]
fn closed_loop_identity() {
    let f = file(&format!("{TRI}#29=EDGE_LOOP('',(#16,#27,#28));"));
    let l = f.edge_loop(29).unwrap();
    assert_eq!(l.id(), 29);
    assert_eq!(l.edges().len(), 3);
    assert_eq!(l.edges()[0].vertices(), [11, 12]);
    assert_eq!(l.edges()[2].vertices(), [18, 11]);
}
#[test]
fn reject_ambiguous_or_invalid_edges() {
    let f=file(&format!("{EDGES}#20=EDGE_CURVE('',#11,#12,#8,.F.);#21=CIRCLE('',#5,5.);#22=EDGE_CURVE('',#11,#12,#21,.T.);#23=ORIENTED_EDGE('',#11,#12,#13,.T.);#24=EDGE_LOOP('',(#16,#15));#25=EDGE_CURVE('',#11,#11,#8,.T.);"));
    assert!(f.edge(20).is_err());
    assert!(matches!(f.edge(22), Err(StepError::UnsupportedEntity(_))));
    assert!(f.oriented_edge(23).is_err());
    assert!(f.edge_loop(24).is_err());
    assert!(f.edge(25).is_err());
}
#[test]
fn reject_offcurve_and_disconnected_loop() {
    let f=file(&format!("{TRI}#29=EDGE_LOOP('',(#16,#28,#27));#30=EDGE_CURVE('',#11,#18,#8,.T.);#31=B_SPLINE_CURVE_WITH_KNOTS('',1,(#4,#10),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);#32=EDGE_CURVE('',#11,#18,#31,.T.);"));
    assert!(f.edge_loop(29).is_err());
    assert!(f.edge(30).is_err());
    assert!(f.edge(32).is_err());
    let g = file("#10=SPHERICAL_SURFACE('',#5,5.);");
    assert!(g.analytic_surface(10).unwrap().jet(0., PI, 0).is_err());
}
