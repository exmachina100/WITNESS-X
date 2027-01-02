use std::f64::consts::PI;
use witness_x::{step::StepFile, trim::TrimLocation};
const TWO: &str = include_str!("fixtures/direct-circle-2-holes.stp");
const THREE: &str = include_str!("fixtures/direct-circle-3-holes.stp");
#[test]
fn real_two_and_three_hole_caps_both_orientations() {
    for (n, src, bottom) in [(2, TWO, 176), (3, THREE, 196)] {
        let f = StepFile::parse(src).unwrap();
        for (face, normal) in [(88, [0., 0., 1.]), (bottom, [0., 0., -1.])] {
            assert!(f.advanced_face(face).is_err());
            assert!(f.direct_circular_planar_face(face).is_err());
            let a = f.direct_multi_circular_planar_face(face).unwrap();
            assert_eq!(a.id(), face);
            assert_eq!(a.normal(), normal);
            assert_eq!(a.bound_ids().len(), n + 1);
            assert_eq!(a.region().loops().len(), n + 1);
            assert!(
                (a.area_mm2() - (90. * 63. - PI * [36., 64., 25.][..n].iter().sum::<f64>())).abs()
                    < 1e-8
            );
            let (bounds, ids): (Vec<u64>, Vec<[u64; 4]>) = match (n, face) {
                (2, 88) => (
                    vec![89, 107, 127],
                    vec![
                        [47, 70, 94, 102],
                        [110, 110, 121, 121],
                        [130, 130, 141, 141],
                    ],
                ),
                (2, 176) => (
                    vec![177, 188, 208],
                    vec![
                        [31, 61, 182, 156],
                        [191, 191, 202, 202],
                        [211, 211, 222, 222],
                    ],
                ),
                (3, 88) => (
                    vec![89, 107, 127, 147],
                    vec![
                        [47, 70, 94, 102],
                        [110, 110, 121, 121],
                        [130, 130, 141, 141],
                        [150, 150, 161, 161],
                    ],
                ),
                (3, 196) => (
                    vec![197, 208, 228, 248],
                    vec![
                        [31, 61, 202, 176],
                        [211, 211, 222, 222],
                        [231, 231, 242, 242],
                        [251, 251, 262, 262],
                    ],
                ),
                _ => unreachable!(),
            };
            assert_eq!(a.bound_ids(), bounds);
            for (i, expected) in ids.iter().enumerate() {
                assert_eq!(a.region().loops()[i].len(), 4);
                let maps = a.arc_sources(i).unwrap();
                assert_eq!(maps.len(), 4);
                assert_eq!(
                    maps.iter().map(|m| m.edge_id()).collect::<Vec<_>>(),
                    *expected
                );
                for (j, (q, map)) in a.region().loops()[i].iter().zip(maps).enumerate() {
                    let span = map.region_span();
                    assert_eq!(map.bound_id(), bounds[i]);
                    assert_eq!(
                        map.face_forward(),
                        if face == 88 {
                            span[1] > span[0]
                        } else {
                            span[1] < span[0]
                        }
                    );
                    if i > 0 {
                        let source = f.edge(map.edge_id()).unwrap();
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
                    println!("MULTI_CIRCULAR_ARC {{\"n\":{n},\"face\":{face},\"ring\":{i},\"arc\":{j},\"source\":{},\"bound\":{},\"oriented\":{},\"face_forward\":{},\"span\":{span:?},\"poles\":{:?},\"weights\":{:?},\"knots\":{:?}}}",map.edge_id(),map.bound_id(),map.oriented_edge_id(),map.face_forward(),q.poles(),q.weights(),q.axis().knots());
                }
            }
            for v in [0., 12., 18., 19., 25., 37., 45., 55., 63.] {
                for u in [0., 12., 18., 24., 37., 45., 53., 67., 72., 77., 90.] {
                    let loc = a.classify([u, v]).unwrap();
                    let code = match loc {
                        TrimLocation::Inside => 1,
                        TrimLocation::Outside => -1,
                        TrimLocation::Boundary => 0,
                    };
                    println!("MULTI_CIRCULAR_CLASS {{\"n\":{n},\"face\":{face},\"uv\":[{u},{v}],\"class\":{code}}}");
                }
            }
            for (x, y, r) in [(18., 18., 6.), (45., 37., 8.), (72., 19., 5.)][..n]
                .iter()
                .copied()
            {
                assert_eq!(a.classify([x, y]).unwrap(), TrimLocation::Outside);
                assert_eq!(a.classify([x + r, y]).unwrap(), TrimLocation::Boundary);
                assert_eq!(
                    a.classify([x + r + 0.001, y]).unwrap(),
                    TrimLocation::Inside
                );
            }
            assert_eq!(a.classify([91., 31.]).unwrap(), TrimLocation::Outside);
        }
    }
}

fn edit(s: &str, a: &str, b: &str) -> String {
    assert_eq!(s.matches(a).count(), 1, "{a}");
    s.replace(a, b)
}
fn moved_second(cx: f64, cy: f64) -> String {
    let mut text = TWO.to_owned();
    for (id, old, new) in [
        (132, 53., cx + 8.),
        (134, 37., cx - 8.),
        (137, 45., cx),
        (144, 45., cx),
    ] {
        text = edit(
            &text,
            &format!("#{id} = CARTESIAN_POINT('',({old:.0}.,37.,13.));"),
            &format!("#{id} = CARTESIAN_POINT('',({new:.17E},{cy:.17E},13.));"),
        );
    }
    text
}
#[test]
fn strict_pair_hole_tangent_intersect_nested_and_near_uncertain_refuse() {
    for (cx, cy) in [
        (32., 18.),
        (31.5, 18.),
        (18., 18.),
        (32. + 2_f64.powi(-27), 18.),
    ] {
        let t = moved_second(cx, cy);
        let f = StepFile::parse(&t).unwrap();
        assert!(
            f.edge_loop(108).is_ok() && f.edge_loop(128).is_ok(),
            "original separate loops {cx},{cy}"
        );
        assert!(
            matches!(
                f.direct_multi_circular_planar_face(88),
                Err(witness_x::step::StepError::Geometry(
                    witness_x::Error::ConstraintViolation
                ))
            ),
            "pair {cx},{cy}"
        );
    }
    // Axis-aligned control hulls overlap, but the actual circular separation
    // is strictly positive. The exact pair and original refinement permit it.
    let t = moved_second(29., 29.);
    let f = StepFile::parse(&t).unwrap();
    let a = f.direct_multi_circular_planar_face(88).unwrap();
    let p = [22.8_f64, 22.8_f64];
    assert!((p[0] - 18.).hypot(p[1] - 18.) > 6. && (p[0] - 29.).hypot(p[1] - 29.) > 8.);
    assert_eq!(a.classify(p).unwrap(), TrimLocation::Inside);
}
#[test]
fn mixed_full_turn_and_source_order_and_bounded_refusals() {
    let t = edit(
        &edit(
            TWO,
            "#128 = EDGE_LOOP('',(#129,#140));",
            "#128 = EDGE_LOOP('',(#129));",
        ),
        "#130 = EDGE_CURVE('',#131,#133,#135,.T.);",
        "#130 = EDGE_CURVE('',#131,#131,#135,.T.);",
    );
    let f = StepFile::parse(&t).unwrap();
    let a = f.direct_multi_circular_planar_face(88).unwrap();
    assert!(a.arc_sources(2).unwrap().iter().all(|s| s.edge_id() == 130));
    let t = edit(
        TWO,
        "#88 = ADVANCED_FACE('',(#89,#107,#127),#147,.T.);",
        "#88 = ADVANCED_FACE('',(#127,#89,#107),#147,.T.);",
    );
    let f = StepFile::parse(&t).unwrap();
    let a = f.direct_multi_circular_planar_face(88).unwrap();
    assert_eq!(a.bound_ids(), &[89, 127, 107]);
    assert!(a
        .arc_sources(1)
        .unwrap()
        .iter()
        .all(|s| [130, 141].contains(&s.edge_id())));
    for (x,y) in [("#127 = FACE_BOUND('',#128,.T.);","#127 = FACE_BOUND('',#128,.F.);"),("#127 = FACE_BOUND('',#128,.T.);","#127 = FACE_OUTER_BOUND('',#128,.T.);"),("#88 = ADVANCED_FACE('',(#89,#107,#127),#147,.T.);","#88 = ADVANCED_FACE('',(#89,#107,#107),#147,.T.);"),("#88 = ADVANCED_FACE('',(#89,#107,#127),#147,.T.);","#88 = ADVANCED_FACE('',(#89,#107,#127,#127,#127,#127,#127,#127,#127,#127,#127,#127,#127,#127,#127,#127,#127),#147,.T.);")]{let t=edit(TWO,x,y);let f=StepFile::parse(&t).unwrap(); assert!(f.direct_multi_circular_planar_face(88).is_err());}
    let f = StepFile::parse(include_str!("fixtures/direct-circle-two-semicircles.stp")).unwrap();
    assert!(f.direct_circular_planar_face(88).is_ok());
    assert!(f.direct_multi_circular_planar_face(88).is_err());
}
