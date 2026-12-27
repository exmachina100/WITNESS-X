use witness_x::differential::{
    compare, compare_ordered, infer_local_map, offset_sample, NormalAlignment,
};
use witness_x::{Error, Jet};

fn plane() -> Jet {
    let mut j = [[[0.0; 3]; 4]; 4];
    j[1][0] = [1.0, 0.0, 0.0];
    j[0][1] = [0.0, 1.0, 0.0];
    j
}
#[test]
fn g0_admits_position_only() {
    let mut a = plane();
    a[1][0] = [f64::NAN; 3];
    let mut b = a;
    b[0][0] = [0.0, 3.0, 4.0];
    let r = compare_ordered(&a, &b, NormalAlignment::Same, 0).unwrap();
    assert_eq!(r.position_gap_mm, 5.0);
    assert_eq!(r.normal_angle_deg, None);
    assert!(compare_ordered(&a, &b, NormalAlignment::Same, 1).is_err());
}
#[test]
fn g1_independent_of_second_and_third() {
    let a = plane();
    let mut b = a;
    b[2][0] = [f64::NAN; 3];
    b[3][0] = [f64::INFINITY; 3];
    let r = compare_ordered(&a, &b, NormalAlignment::Same, 1).unwrap();
    assert_eq!(r.normal_angle_deg, Some(0.0));
    assert_eq!(r.shape_operator_gap, None);
    assert!(compare_ordered(&a, &b, NormalAlignment::Same, 2).is_err());
}
#[test]
fn g2_independent_of_third() {
    let mut a = plane();
    a[2][0] = [0.0, 0.0, 2.0];
    let mut b = a;
    b[2][0][2] = 3.0;
    b[3][0] = [f64::NAN; 3];
    let r = compare_ordered(&a, &b, NormalAlignment::Same, 2).unwrap();
    assert_eq!(r.shape_operator_gap, Some(1.0));
    assert_eq!(r.curvature_gradient_gap, None);
    assert!(compare_ordered(&a, &b, NormalAlignment::Same, 3).is_err());
}
#[test]
fn g3_retains_legacy_and_detects_gradient() {
    let a = plane();
    let mut b = a;
    b[3][0] = [0.0, 0.0, 4.0];
    let r = compare_ordered(&a, &b, NormalAlignment::Same, 3).unwrap();
    let old = compare(&a, &b, NormalAlignment::Same).unwrap();
    assert_eq!(r.curvature_gradient_gap, Some(4.0));
    assert_eq!(r.curvature_gradient_gap, Some(old.curvature_gradient_gap));
}
#[test]
fn invalid_order_and_orientation() {
    let a = plane();
    let mut b = a;
    b[0][1][1] = -1.0;
    assert!(compare_ordered(&a, &b, NormalAlignment::Same, 4).is_err());
    assert_eq!(
        compare_ordered(&a, &b, NormalAlignment::Same, 1)
            .unwrap()
            .normal_angle_deg,
        Some(180.0)
    );
    assert_eq!(
        compare_ordered(&a, &b, NormalAlignment::Opposite, 1)
            .unwrap()
            .normal_angle_deg,
        Some(0.0)
    );
}
#[test]
fn local_map_ignores_unrequested_jets() {
    let a = plane();
    let mut b = a;
    b[3][0] = [f64::NAN; 3];
    assert!(infer_local_map(&a, &b, 2).is_ok());
    assert!(infer_local_map(&a, &b, 3).is_err());
}
#[test]
fn g1_and_g2_do_not_require_overflowing_third_order_arithmetic() {
    let mut a = plane();
    a[1][0] = [0.01, 0.0, 0.0];
    a[3][0] = [0.0, 0.0, f64::MAX];
    assert!(compare_ordered(&a, &a, NormalAlignment::Same, 1).is_ok());
    assert!(compare_ordered(&a, &a, NormalAlignment::Same, 2).is_ok());
    assert!(compare_ordered(&a, &a, NormalAlignment::Same, 3).is_err());
}
#[test]
fn plane_offset_point_and_tangents() {
    let a = plane();
    let o = offset_sample(&a, 3.0).unwrap();
    assert_eq!(o.point, [0.0, 0.0, 3.0]);
    assert_eq!(o.du, a[1][0]);
    assert_eq!(o.dv, a[0][1]);
    assert_eq!(o.principal, [0.0; 2]);
}
fn cylinder() -> Jet {
    let mut j = plane();
    j[0][0] = [10.0, 0.0, 0.0];
    j[1][0] = [0.0, 10.0, 0.0];
    j[0][1] = [0.0, 0.0, 1.0];
    j[2][0] = [-10.0, 0.0, 0.0];
    j[3][0] = [0.0, -10.0, 0.0];
    j
}
#[test]
fn cylinder_offset_curvature_and_derivatives() {
    let j = cylinder();
    let o = offset_sample(&j, 2.0).unwrap();
    assert_eq!(o.point, [12.0, 0.0, 0.0]);
    assert!((o.du[1] - 12.0).abs() < 1e-12);
    assert_eq!(o.dv, [0.0, 0.0, 1.0]);
    assert!((o.principal[0] + 1.0 / 12.0).abs() < 1e-12);
    assert_eq!(o.principal[1], 0.0);
}
#[test]
fn focal_crossing_and_bad_offset_rejected() {
    let j = cylinder();
    assert_eq!(offset_sample(&j, -10.0), Err(Error::ConstraintViolation));
    assert!(offset_sample(&j, -11.0).is_err());
    assert!(offset_sample(&j, f64::NAN).is_err());
    let mut j = j;
    j[3][0] = [f64::NAN; 3];
    assert!(offset_sample(&j, 1.0).is_ok());
}
