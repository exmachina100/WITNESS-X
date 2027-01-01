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
// Round-trip decimal debug values retain each native binary64 control bit.
fn dump(
    id: u64,
    q: &witness_x::nurbs::IsoCurve,
    center: [f64; 3],
    normal: [f64; 3],
    radius: f64,
    positive: bool,
) {
    println!("DIRECT_CIRCLE_PROOF {{\"id\":{id},\"center\":{center:?},\"normal\":{normal:?},\"radius\":{radius},\"positive\":{positive},\"knots\":{:?},\"weights\":{:?},\"poles\":{:?}}}",q.axis().knots(),q.weights(),q.poles());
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
            let q = edge.rational_circle().unwrap();
            dump(ids[i], q, [23., 19., z], [0., 0., -1.], 7., true);
            assert_eq!(q.axis().degree(), 2);
            assert_eq!(q.axis().knots(), &[0., 0., 0., 0.5, 0.5, 1., 1., 1.]);
            for (w, expected) in
                q.weights()
                    .iter()
                    .zip([1., 2_f64.sqrt() / 2., 1., 2_f64.sqrt() / 2., 1.])
            {
                close(*w, expected);
            }
            for k in 0..=256 {
                let t = k as f64 / 256.;
                let j = q.jet_ordered(t, 1).unwrap();
                close((j[0][0] - 23.).hypot(j[0][1] - 19.), 7.);
                close(j[0][2], z);
                assert!((j[0][0] - 23.) * j[1][1] - (j[0][1] - 19.) * j[1][0] < 0.);
            }
            point(
                q.jet_ordered(0., 0).unwrap()[0],
                edge.jet(0., 0).unwrap()[0],
            );
            point(
                q.jet_ordered(1., 0).unwrap()[0],
                edge.jet(1., 0).unwrap()[0],
            );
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
    for id in [207, 229] {
        let l = f.edge_loop(id).unwrap();
        assert_eq!(l.edges().len(), 4);
        for (a, b) in l.edges().iter().zip(l.edges().iter().cycle().skip(1)) {
            assert_eq!(a.vertices()[1], b.vertices()[0]);
        }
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
    let q = e.rational_circle().unwrap();
    assert_eq!(
        q.axis().knots(),
        &[0., 0., 0., 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1., 1., 1.]
    );
    assert_eq!(q.poles()[0], q.poles()[8]);
    dump(9, q, [0.; 3], [0., 0., 1.], 5., true);
    for k in 0..=256 {
        let p = q.jet_ordered(k as f64 / 256., 0).unwrap()[0];
        close(p[0].hypot(p[1]), 5.);
        close(p[2], 0.);
    }
    point(e.jet(0.25, 1).unwrap()[0], [0., 5., 0.]);
    point(e.jet(0.25, 1).unwrap()[1], [-5. * TAU, 0., 0.]);
    let l = f.edge_loop(11).unwrap();
    assert_eq!(l.edges().len(), 1);
    point(l.edges()[0].jet(0.25, 1).unwrap()[0], [0., -5., 0.]);
}

#[test]
fn directed_wrap_long_and_negative_sense() {
    let f=parse("#9=CARTESIAN_POINT('',(0.,-5.,0.));#10=VERTEX_POINT('',#9);#11=EDGE_CURVE('',#10,#7,#8,.T.);#12=EDGE_CURVE('',#7,#10,#8,.F.);#13=EDGE_CURVE('',#7,#10,#8,.T.);#14=EDGE_CURVE('',#10,#10,#8,.F.);");
    for (id, delta, mid, n) in [
        (11, PI / 2., [5. / 2_f64.sqrt(), -5. / 2_f64.sqrt(), 0.], 1),
        (12, -PI / 2., [5. / 2_f64.sqrt(), -5. / 2_f64.sqrt(), 0.], 1),
        (
            13,
            3. * PI / 2.,
            [-5. / 2_f64.sqrt(), 5. / 2_f64.sqrt(), 0.],
            3,
        ),
        (14, -TAU, [0., 5., 0.], 4),
    ] {
        let e = f.edge(id).unwrap();
        close(e.parameters()[1] - e.parameters()[0], delta);
        point(e.jet(0.5, 0).unwrap()[0], mid);
        let q = e.rational_circle().unwrap();
        assert_eq!(q.weights().len(), 2 * n + 1);
        dump(id, q, [0.; 3], [0., 0., 1.], 5., delta > 0.);
        for k in 0..=128 {
            let j = q.jet_ordered(k as f64 / 128., 1).unwrap();
            close(j[0][0].hypot(j[0][1]), 5.);
            assert!((j[0][0] * j[1][1] - j[0][1] * j[1][0]) * delta > 0.);
        }
    }
}
#[test]
fn short_loops_and_circle_endpoint_errors_remain_fail_closed() {
    let f=parse("#9=CARTESIAN_POINT('',(-5.,0.,0.));#10=VERTEX_POINT('',#9);#11=VERTEX_POINT('',#6);#12=CARTESIAN_POINT('',(5.,0.,0.001));#13=VERTEX_POINT('',#12);#14=CIRCLE('',#5,0.);#15=EDGE_CURVE('',#7,#11,#8,.T.);#16=EDGE_CURVE('',#7,#13,#8,.T.);#17=EDGE_CURVE('',#7,#7,#14,.T.);#18=EDGE_CURVE('',#7,#10,#8,.T.);#19=EDGE_CURVE('',#10,#7,#8,.F.);#20=ORIENTED_EDGE('',*,*,#18,.T.);#21=ORIENTED_EDGE('',*,*,#19,.T.);#22=EDGE_LOOP('',(#20,#21));#23=EDGE_LOOP('',(#20));#24=EDGE_CURVE('',#10,#7,#8,.T.);#25=ORIENTED_EDGE('',*,*,#24,.T.);#26=EDGE_LOOP('',(#20,#25));#27=EDGE_LOOP('',(#20,#20));#28=DIRECTION('',(0.,1.,0.));#29=AXIS2_PLACEMENT_3D('',#4,$,#28);#30=CIRCLE('',#29,5.);#31=EDGE_CURVE('',#10,#7,#30,.T.);#32=ORIENTED_EDGE('',*,*,#31,.T.);#33=EDGE_LOOP('',(#20,#32));");
    for id in [15, 16, 17] {
        assert!(f.edge(id).is_err(), "{id}");
    }
    for id in [22, 23, 27, 33] {
        assert!(f.edge_loop(id).is_err(), "{id}");
    }
    assert!(f.edge_loop(26).is_ok());
}

#[test]
fn conditioned_true_scale_circle_and_unsafe_world_translation() {
    let f = parse("#9=CARTESIAN_POINT('',(10000.,-5000.,1000.));#10=AXIS2_PLACEMENT_3D('',#9,$,$);#11=CIRCLE('',#10,200.);#12=CARTESIAN_POINT('',(10200.,-5000.,1000.));#13=VERTEX_POINT('',#12);#14=EDGE_CURVE('',#13,#13,#11,.T.);#15=CARTESIAN_POINT('',(1000000000.,0.,0.));#16=AXIS2_PLACEMENT_3D('',#15,$,$);#17=CIRCLE('',#16,5.);#18=CARTESIAN_POINT('',(1000000005.,0.,0.));#19=VERTEX_POINT('',#18);#20=EDGE_CURVE('',#19,#19,#17,.T.);");
    let e = f.edge(14).unwrap();
    let q = e.rational_circle().unwrap();
    dump(14, q, [10000., -5000., 1000.], [0., 0., 1.], 200., true);
    for k in 0..=1024 {
        let p = q.jet_ordered(k as f64 / 1024., 0).unwrap()[0];
        close((p[0] - 10000.).hypot(p[1] + 5000.), 200.);
        close(p[2], 1000.);
    }
    assert!(
        f.edge(20).is_err(),
        "world offsets with insufficient Cartesian evaluation resolution must refuse"
    );
}

#[test]
fn near_world_conditioning_limit() {
    let f=parse("#9=CARTESIAN_POINT('',(700000.,0.,0.));#10=AXIS2_PLACEMENT_3D('',#9,$,$);#11=CIRCLE('',#10,5.);#12=CARTESIAN_POINT('',(700005.,0.,0.));#13=VERTEX_POINT('',#12);#14=EDGE_CURVE('',#13,#13,#11,.T.);#15=CARTESIAN_POINT('',(710000.,0.,0.));#16=AXIS2_PLACEMENT_3D('',#15,$,$);#17=CIRCLE('',#16,5.);#18=CARTESIAN_POINT('',(710005.,0.,0.));#19=VERTEX_POINT('',#18);#20=EDGE_CURVE('',#19,#19,#17,.T.);");
    let e = f.edge(14).unwrap();
    let q = e.rational_circle().unwrap();
    dump(14, q, [700000., 0., 0.], [0., 0., 1.], 5., true);
    for k in 0..=1024 {
        let p = q.jet_ordered(k as f64 / 1024., 0).unwrap()[0];
        close((p[0] - 700000.).hypot(p[1]), 5.);
        close(p[2], 0.);
    }
    assert!(f.edge(20).is_err());
}
