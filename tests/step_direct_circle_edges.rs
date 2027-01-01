use std::f64::consts::{PI, TAU};
use witness_x::step::StepFile;
fn parse(data: &str) -> StepFile {
    StepFile::parse(&format!("ISO-10303-21;HEADER;FILE_DESCRIPTION(('circle test'),'2;1');FILE_NAME('test.stp','',(''),(''),'WX','WX','');FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;DATA;#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));#2=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));#3=GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2));#4=CARTESIAN_POINT('',(0.,0.,0.));#5=AXIS2_PLACEMENT_3D('',#4,$,$);#6=CARTESIAN_POINT('',(5.,0.,0.));#7=VERTEX_POINT('',#6);#8=CIRCLE('',#5,5.);{data}ENDSEC;END-ISO-10303-21;")).unwrap()
}
fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-8, "{a} {b}");
}
fn point(a: [f64; 3], b: [f64; 3]) {
    for (a, b) in a.into_iter().zip(b) {
        close(a, b)
    }
}
#[test]
fn original_open_cascade_physical_block_two_semicircle_loops() {
    let f = StepFile::parse(include_str!("fixtures/direct-circle-two-semicircles.stp")).unwrap();
    for (loop_id, z, ids) in [(108, 13., [110, 121]), (169, 0., [171, 182])] {
        let l = f.edge_loop(loop_id).unwrap();
        assert_eq!(l.edges().len(), 2);
        for (i, e) in l.edges().iter().enumerate() {
            assert_eq!(e.edge_id(), ids[i]);
            let edge = f.edge(ids[i]).unwrap();
            close(edge.parameters()[1] - edge.parameters()[0], PI);
            let j = e.jet(0.5, 3).unwrap();
            point(j[0], [23., if i == 0 { 12. } else { 26. }, z]);
            close(j[1][0].abs(), 7. * PI);
            close(j[1][1], 0.);
        }
        assert_eq!(
            l.edges()[0].vertices(),
            [l.edges()[1].vertices()[1], l.edges()[1].vertices()[0]]
        );
    }
    // Existing strict planar face profile remains deliberately unsupported.
    assert!(f.advanced_face(88).is_err());
}
#[test]
fn one_closed_circle_and_reversed_orientation() {
    let f = parse(
        "#9=EDGE_CURVE('',#7,#7,#8,.T.);#10=ORIENTED_EDGE('',*,*,#9,.F.);#11=EDGE_LOOP('',(#10));",
    );
    let e = f.edge(9).unwrap();
    assert_eq!(e.vertices(), [7, 7]);
    close(e.parameters()[1] - e.parameters()[0], TAU);
    point(e.jet(0.25, 1).unwrap()[0], [0., 5., 0.]);
    point(e.jet(0.25, 1).unwrap()[1], [-5. * TAU, 0., 0.]);
    let l = f.edge_loop(11).unwrap();
    assert_eq!(l.edges().len(), 1);
    point(l.edges()[0].jet(0.25, 1).unwrap()[0], [0., -5., 0.]);
}
