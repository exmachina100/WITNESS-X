use witness_x::nurbs::{Axis, Surface};
use witness_x::refine::Direction;
use witness_x::section::MatchedSurfaceSection;

fn pair(weights: Vec<f64>) -> (Surface, Surface) {
    let a = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let s = Surface::new(
        a.clone(),
        a.clone(),
        vec![
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 10.0],
            [0.0, 10.0, 5.0],
            [10.0, 10.0, 20.0],
        ],
        weights.clone(),
    )
    .unwrap();
    let t = Surface::new(
        a.clone(),
        a,
        vec![
            [0.0, 0.0, 8.0],
            [10.0, 0.0, 8.0],
            [0.0, 10.0, 10.0],
            [10.0, 10.0, 12.0],
        ],
        weights,
    )
    .unwrap();
    (s, t)
}

#[test]
fn continuous_two_nonplanar_surfaces_with_analytic_uv_jet() {
    let (a, b) = pair(vec![1.0; 4]);
    let section = MatchedSurfaceSection::new(&a, &b, Direction::U).unwrap();
    assert_eq!(section.fixed_domain(), [0.0, 1.0]);
    for i in 0..=32 {
        let v = i as f64 / 32.0;
        let d = 10.0 + 3.0 * v;
        let expected = [
            (8.0 - 3.0 * v) / d,
            -54.0 / d.powi(2),
            324.0 / d.powi(3),
            -2916.0 / d.powi(4),
        ];
        let j = section.jet(v).unwrap();
        for (k, e) in expected.into_iter().enumerate() {
            assert!((j.uv[k][0] - e).abs() <= 1e-10);
            assert!((j.xyz[k][0] - 10.0 * e).abs() <= 1e-8);
        }
        assert!(j.max_position_gap_mm <= 1e-8);
        assert!(j.max_jet_gap <= 1e-8);
        assert!((j.xyz[0][2] - (8.0 + 2.0 * v + 2.0 * j.uv[0][0] * v)).abs() <= 1e-8);
    }
}

#[test]
fn rational_pair_swap_and_fail_closed() {
    let (a, b) = pair(vec![1.0, 0.75, 1.0, 0.75]);
    let s = MatchedSurfaceSection::new(&a, &b, Direction::U).unwrap();
    let t = MatchedSurfaceSection::new(&b, &a, Direction::U).unwrap();
    for v in [0.0, 0.25, 0.5, 0.75, 1.0] {
        let x = s.jet(v).unwrap();
        let y = t.jet(v).unwrap();
        assert!(x.max_jet_gap <= 1e-8);
        assert!(y.max_jet_gap <= 1e-8);
        assert!((x.uv[0][0] - y.uv[0][0]).abs() <= 1e-10);
    }
    assert!(MatchedSurfaceSection::new(&a, &a, Direction::U).is_err());
    let (_, c) = pair(vec![1.0; 4]);
    assert!(MatchedSurfaceSection::new(&a, &c, Direction::U).is_err());
    assert!(s.jet(f64::NAN).is_err());
}
