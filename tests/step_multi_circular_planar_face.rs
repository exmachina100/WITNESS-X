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
            for i in 0..=n {
                assert_eq!(a.region().loops()[i].len(), 4);
                assert_eq!(a.arc_sources(i).unwrap().len(), 4);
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
