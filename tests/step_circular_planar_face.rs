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
        for i in 0..2 {
            let ids: Vec<_> = a
                .arc_sources(i)
                .unwrap()
                .iter()
                .map(|s| s.edge_id())
                .collect();
            assert_eq!(ids, edges[i]);
        }
        assert_eq!(a.classify([23., 19.]).unwrap(), TrimLocation::Outside);
        assert_eq!(a.classify([30., 19.]).unwrap(), TrimLocation::Boundary);
        assert_eq!(a.classify([30.001, 19.]).unwrap(), TrimLocation::Inside);
        assert_eq!(a.classify([52., 19.]).unwrap(), TrimLocation::Outside);
    }
}
