use std::f64::consts::PI;
use witness_x::{step::StepFile, trim::TrimLocation};
#[test]
fn real_caps_both_orientations_and_source_ids() {
    let f = StepFile::parse(include_str!("fixtures/direct-circle-two-semicircles.stp")).unwrap();
    for (face, normal, bounds, edges) in [
        (
            88,
            [0., 0., 1.],
            [89, 107],
            [[47, 70, 94, 102], [110, 110, 121, 121]],
        ),
        (
            156,
            [0., 0., -1.],
            [157, 168],
            [[31, 61, 162, 136], [171, 171, 182, 182]],
        ),
    ] {
        assert!(f.advanced_face(face).is_err());
        let a = f.direct_circular_planar_face(face).unwrap();
        assert_eq!(a.id(), face);
        assert_eq!(a.normal(), normal);
        assert_eq!(a.bound_ids(), bounds);
        assert!((a.area_mm2() - (51. * 43. - 49. * PI)).abs() < 1e-8);
        for (i, expected) in edges.iter().enumerate() {
            let ids: Vec<_> = a
                .arc_sources(i)
                .unwrap()
                .iter()
                .map(|s| s.edge_id())
                .collect();
            assert_eq!(ids, *expected);
        }
        let region = a.region();
        assert_eq!(region.loops().len(), 2);
        assert_eq!(region.loops()[0].len(), 4);
        assert_eq!(region.loops()[1].len(), 4);
        for (i, bound) in bounds.iter().enumerate() {
            for (j, (q, map)) in region.loops()[i]
                .iter()
                .zip(a.arc_sources(i).unwrap())
                .enumerate()
            {
                assert_eq!(map.bound_id(), *bound);
                let span = map.region_span();
                let source = f.edge(map.edge_id()).unwrap();
                let want_forward = if face == 88 {
                    span[1] > span[0]
                } else {
                    span[1] < span[0]
                };
                assert_eq!(map.face_forward(), want_forward);
                if i == 1 {
                    let native = source.rational_circle().unwrap();
                    let k = if span[0].min(span[1]) == 0. { 0 } else { 2 };
                    let mut p = native.poles()[k..k + 3].to_vec();
                    let mut w = native.weights()[k..k + 3].to_vec();
                    if span[1] < span[0] {
                        p.reverse();
                        w.reverse();
                    }
                    assert_eq!(q.weights(), w);
                    for (uv, p) in q.poles().iter().zip(p) {
                        assert_eq!([uv[0], uv[1], if face == 88 { 13. } else { 0. }], p);
                    }
                }
                println!("CIRCULAR_PLANAR_ARC {{\"face\":{face},\"ring\":{i},\"arc\":{j},\"source\":{},\"bound\":{},\"oriented\":{},\"face_forward\":{},\"span\":{span:?},\"poles\":{:?},\"weights\":{:?},\"knots\":{:?}}}",map.edge_id(),map.bound_id(),map.oriented_edge_id(),map.face_forward(),q.poles(),q.weights(),q.axis().knots());
            }
        }
        for v in [0., 2., 8., 12., 18., 19., 20., 26.1, 40., 43.] {
            for u in [0., 1., 12., 16.1, 22., 23., 29.9, 31., 50., 51.] {
                let x = a.classify([u, v]).unwrap();
                let code = match x {
                    TrimLocation::Inside => 1,
                    TrimLocation::Outside => -1,
                    TrimLocation::Boundary => 0,
                };
                println!(
                    "CIRCULAR_PLANAR_CLASS {{\"face\":{face},\"uv\":[{u},{v}],\"class\":{code}}}"
                );
            }
        }
        assert_eq!(a.classify([23., 19.]).unwrap(), TrimLocation::Outside);
        assert_eq!(a.classify([30., 19.]).unwrap(), TrimLocation::Boundary);
        assert_eq!(a.classify([30.001, 19.]).unwrap(), TrimLocation::Inside);
        assert_eq!(a.classify([52., 19.]).unwrap(), TrimLocation::Outside);
    }
}

const FIXTURE: &str = include_str!("fixtures/direct-circle-two-semicircles.stp");
fn edit(s: &str, a: &str, b: &str) -> String {
    assert_eq!(s.matches(a).count(), 1, "{a}");
    s.replace(a, b)
}
fn rejected(s: &str) {
    let f = StepFile::parse(s).unwrap();
    assert!(f.direct_circular_planar_face(88).is_err());
}
#[test]
fn one_full_circle_and_exact_axis_exchanged_chart() {
    let full = edit(
        &edit(
            FIXTURE,
            "#108 = EDGE_LOOP('',(#109,#120));",
            "#108 = EDGE_LOOP('',(#109));",
        ),
        "#110 = EDGE_CURVE('',#111,#113,#115,.T.);",
        "#110 = EDGE_CURVE('',#111,#111,#115,.T.);",
    );
    let f = StepFile::parse(&full).unwrap();
    let a = f.direct_circular_planar_face(88).unwrap();
    assert_eq!(a.region().loops()[1].len(), 4);
    assert!(a.arc_sources(1).unwrap().iter().all(|s| s.edge_id() == 110));
    assert!((a.area_mm2() - (2193. - 49. * PI)).abs() < 1e-8);
    let rotated = edit(
        FIXTURE,
        "#131 = DIRECTION('',(1.,0.,-0.));",
        "#131 = DIRECTION('',(0.,1.,0.));",
    );
    let f = StepFile::parse(&rotated).unwrap();
    let a = f.direct_circular_planar_face(88).unwrap();
    assert_eq!(a.normal(), [0., 0., 1.]);
    assert_eq!(a.classify([19., -23.]).unwrap(), TrimLocation::Outside);
    assert_eq!(a.classify([19., -30.001]).unwrap(), TrimLocation::Inside);
}
#[test]
fn strict_circle_hole_face_and_identity_negatives() {
    for (a, b) in [
        (
            "#107 = FACE_BOUND('',#108,.T.);",
            "#107 = FACE_BOUND('',#108,.F.);",
        ),
        (
            "#89 = FACE_BOUND('',#90,.T.);",
            "#89 = FACE_BOUND('',#90,.F.);",
        ),
        (
            "#107 = FACE_BOUND('',#108,.T.);",
            "#107 = FACE_OUTER_BOUND('',#108,.T.);",
        ),
        (
            "#88 = ADVANCED_FACE('',(#89,#107),#127,.T.);",
            "#88 = ADVANCED_FACE('',(#89,#89),#127,.T.);",
        ),
        (
            "#129 = CARTESIAN_POINT('',(0.,0.,13.));",
            "#129 = CARTESIAN_POINT('',(0.,0.,13.001));",
        ),
        (
            "#130 = DIRECTION('',(0.,0.,1.));",
            "#130 = DIRECTION('',(1.,0.,1.));",
        ),
        (
            "#131 = DIRECTION('',(1.,0.,-0.));",
            "#131 = DIRECTION('',(1.,1.,0.));",
        ),
        (
            "#88 = ADVANCED_FACE('',(#89,#107),#127,.T.);",
            "#88 = ADVANCED_FACE('',(#89),#127,.T.);",
        ),
        (
            "#121 = EDGE_CURVE('',#113,#111,#122,.T.);",
            "#121 = EDGE_CURVE('',#113,#172,#122,.T.);",
        ),
    ] {
        rejected(&edit(FIXTURE, a, b));
    }
    // Circle remains a valid direct closed loop, but now tangent / crossing
    // the left rectangle side. No endpoint mismatch can mask containment.
    for center in [7., 6.] {
        let mut x = FIXTURE.to_owned();
        for (id, old, new) in [
            (112, 30., center + 7.),
            (114, 16., center - 7.),
            (117, 23., center),
            (124, 23., center),
        ] {
            x = edit(
                &x,
                &format!("#{id} = CARTESIAN_POINT('',({old:.0}.,19.,13.));"),
                &format!("#{id} = CARTESIAN_POINT('',({new:.0}.,19.,13.));"),
            );
        }
        let f = StepFile::parse(&x).unwrap();
        assert!(f.edge_loop(108).is_ok());
        assert!(f.direct_circular_planar_face(88).is_err());
    }
    let wrapped=edit(FIXTURE,"#110 = EDGE_CURVE('',#111,#113,#115,.T.);","#110 = EDGE_CURVE('',#111,#113,#999,.T.); #999 = SURFACE_CURVE('',#115,(#998),.CURVE_3D.); #998 = PCURVE('',#127,#115);");
    rejected(&wrapped);
}
