use witness_x::nurbs::{Axis, Surface};
use witness_x::trim::UvCurve;

#[test]
fn rational_uv_curve_preserves_exact_circle_and_native_domains() {
    let axis = Axis::new(2, vec![2.0, 2.0, 2.0, 5.0, 5.0, 5.0]).unwrap();
    let c = UvCurve::new(
        axis.clone(),
        vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
        vec![1.0, 0.5_f64.sqrt(), 1.0],
    )
    .unwrap();
    assert_eq!(c.axis(), &axis);
    assert_eq!(c.jet(2.0).unwrap()[0], [1.0, 0.0]);
    assert_eq!(c.jet(5.0).unwrap()[0], [0.0, 1.0]);
    for k in 0..=50 {
        let j = c.jet(2.0 + 3.0 * k as f64 / 50.0).unwrap();
        let dot = |a: [f64; 2], b: [f64; 2]| a[0] * b[0] + a[1] * b[1];
        assert!((dot(j[0], j[0]) - 1.0).abs() < 1e-12);
        assert!(dot(j[0], j[1]).abs() < 1e-12);
        assert!((dot(j[1], j[1]) + dot(j[0], j[2])).abs() < 1e-12);
        assert!((3.0 * dot(j[1], j[2]) + dot(j[0], j[3])).abs() < 1e-12);
    }
    assert!(c.jet(1.0).is_err());
    assert!(c.jet(f64::NAN).is_err());
    assert!(UvCurve::new(
        axis,
        vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
        vec![1.0, 0.0, 1.0]
    )
    .is_err());
}

#[test]
fn exact_surface_lift_chain_rule_through_third_order() {
    let axis = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let c = UvCurve::new(axis, vec![[0.0, 0.0], [0.0, 0.5], [1.0, 1.0]], vec![1.0; 3]).unwrap();
    let a = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let s = Surface::new(
        a.clone(),
        a,
        vec![
            [0.0, 0.0, 0.0],
            [100.0, 0.0, 0.0],
            [0.0, 120.0, 0.0],
            [100.0, 120.0, 20.0],
        ],
        vec![1.0; 4],
    )
    .unwrap();
    for k in 0..=20 {
        let t = k as f64 / 20.0;
        let expected = [
            [100.0 * t * t, 120.0 * t, 20.0 * t * t * t],
            [200.0 * t, 120.0, 60.0 * t * t],
            [200.0, 0.0, 120.0 * t],
            [0.0, 0.0, 120.0],
        ];
        let actual = c.lifted_jet(&s, t).unwrap();
        for (a, b) in actual.iter().zip(expected) {
            for (x, y) in a.iter().zip(b) {
                assert!((x - y).abs() < 1e-9);
            }
        }
    }
    let bad = UvCurve::new(
        Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![[2.0, 0.0], [2.0, 1.0]],
        vec![1.0; 2],
    )
    .unwrap();
    assert!(bad.lifted_jet(&s, 0.5).is_err());
}
