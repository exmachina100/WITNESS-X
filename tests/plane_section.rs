use witness_x::nurbs::{Axis, Surface};
use witness_x::refine::{insert_knot, Direction};
use witness_x::section::PlaneSection;

fn bilinear() -> Surface {
    let a = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    Surface::new(
        a.clone(),
        a,
        vec![
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 10.0],
            [0.0, 10.0, 5.0],
            [10.0, 10.0, 20.0],
        ],
        vec![1.0; 4],
    )
    .unwrap()
}

#[test]
fn continuous_section_and_analytic_third_order_jet() {
    let s = bilinear();
    let section = PlaneSection::new(
        &s,
        Direction::U,
        [0.0, 0.0, 8.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, 1.0],
    )
    .unwrap();
    assert_eq!(section.fixed_domain(), [0.0, 1.0]);
    for i in 0..=32 {
        let v = i as f64 / 32.0;
        let d = 10.0 + 5.0 * v;
        let expected = [
            (8.0 - 5.0 * v) / d,
            -90.0 / d.powi(2),
            900.0 / d.powi(3),
            -13500.0 / d.powi(4),
        ];
        let j = section.jet(v).unwrap();
        for (k, e) in expected.into_iter().enumerate() {
            assert!((j.uv[k][0] - e).abs() <= 1e-10);
            assert!((j.xyz[k][0] - 10.0 * e).abs() <= 1e-8);
            assert!((j.xyz[k][2] - if k == 0 { 8.0 } else { 0.0 }).abs() <= 1e-8);
        }
        assert!((j.xyz[0][1] - 10.0 * v).abs() <= 1e-10);
        assert!((j.xyz[1][1] - 10.0).abs() <= 1e-10);
        assert!(j.plane_residual_mm <= 1e-8);
    }
    assert!(section.jet(-0.1).is_err());
}

#[test]
fn rational_cylinder_section_continues_through_a_native_knot() {
    let u = Axis::new(2, vec![2.0, 2.0, 2.0, 4.0, 4.0, 4.0]).unwrap();
    let v = Axis::new(1, vec![-3.0, -3.0, 5.0, 5.0]).unwrap();
    let mut poles = Vec::new();
    for z in [0.0, 200.0] {
        poles.extend([[100.0, 0.0, z], [100.0, 100.0, z], [0.0, 100.0, z]]);
    }
    let s = Surface::new(
        u,
        v,
        poles,
        [1.0, std::f64::consts::FRAC_1_SQRT_2, 1.0].repeat(2),
    )
    .unwrap();
    let s = insert_knot(&s, Direction::U, 3.0).unwrap();
    let section = PlaneSection::new(
        &s,
        Direction::U,
        [0.0; 3],
        [1.0, -1.0, 0.0],
        [1.0, 1.0, 0.0],
    )
    .unwrap();
    for v in [-3.0, 0.0, 5.0] {
        let j = section.jet(v).unwrap();
        assert!((j.uv[0][0] - 3.0).abs() <= 1e-10);
        assert!((j.xyz[0][0] - 100.0 * std::f64::consts::FRAC_1_SQRT_2).abs() <= 1e-8);
        assert!((j.xyz[0][2] - 25.0 * (v + 3.0)).abs() <= 1e-8);
        assert!((j.xyz[1][2] - 25.0).abs() <= 1e-8);
        assert!(j.xyz[2].iter().chain(&j.xyz[3]).all(|x| x.abs() <= 1e-8));
    }
}

#[test]
fn reverse_axis_and_reject_unproven_coverage() {
    let s = bilinear();
    let section = PlaneSection::new(
        &s,
        Direction::V,
        [0.0, 4.0, 0.0],
        [0.0, -1.0, 0.0],
        [0.0, 0.0, 1.0],
    )
    .unwrap();
    let j = section.jet(0.5).unwrap();
    assert!((j.uv[0][1] - 0.4).abs() <= 1e-10);
    assert!((j.xyz[0][1] - 4.0).abs() <= 1e-8);
    assert!(PlaneSection::new(
        &s,
        Direction::U,
        [0.0, 0.0, 1.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, 1.0]
    )
    .is_err());
    assert!(PlaneSection::new(
        &s,
        Direction::U,
        [0.0, 0.0, 8.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, -1.0]
    )
    .is_err());
    assert!(PlaneSection::new(&s, Direction::U, [0.0; 3], [0.0; 3], [0.0, 0.0, 1.0]).is_err());
}
