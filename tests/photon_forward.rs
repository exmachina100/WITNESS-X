use witness_x::nurbs::{Axis, Surface};
use witness_x::photon::{evaluate_reflection_sample, reflected_direction, sample_reflection_grid};
use witness_x::Error;

fn fixture(z: f64) -> Surface {
    let axis = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    Surface::new(
        axis.clone(),
        axis,
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 1.0, z],
        ],
        vec![1.0; 4],
    )
    .unwrap()
}

fn near(a: [f64; 3], b: [f64; 3]) {
    for (x, y) in a.into_iter().zip(b) {
        assert!((x - y).abs() <= 1e-12, "{a:?} != {b:?}");
    }
}

#[test]
fn plane_mirror_law_and_matched_camera() {
    let s = fixture(0.0);
    let r = evaluate_reflection_sample(&s, [0.5, 0.5], [-0.5, 0.5, 1.0], [1.5, 0.5, 1.0]).unwrap();
    let k = 1.0 / 2.0_f64.sqrt();
    near(r.point_mm, [0.5, 0.5, 0.0]);
    near(r.normal, [0.0, 0.0, 1.0]);
    near(r.incident, [k, 0.0, -k]);
    near(r.reflected, [k, 0.0, k]);
    assert!(r.residual <= 1e-12);
}

#[test]
fn curved_patch_matches_independent_bilinear_normal() {
    let s = fixture(2.0);
    let r = evaluate_reflection_sample(&s, [0.25, 0.75], [0.0, 0.0, 3.0], [0.0, 1.0, 4.0]).unwrap();
    let k = 3.5_f64.sqrt();
    near(r.point_mm, [0.25, 0.75, 0.375]);
    near(r.normal, [-1.5 / k, -0.5 / k, 1.0 / k]);
    assert!(r.residual >= 0.0 && r.residual <= 2.0);
}

#[test]
fn normal_reversal_does_not_change_reflection() {
    let a = reflected_direction([1.0, 0.0, -1.0], [0.0, 0.0, 3.0]).unwrap();
    let b = reflected_direction([1.0, 0.0, -1.0], [0.0, 0.0, -3.0]).unwrap();
    near(a, b);
    near(a, [1.0 / 2.0_f64.sqrt(), 0.0, 1.0 / 2.0_f64.sqrt()]);
}

#[test]
fn deterministic_grid_and_order() {
    let s = fixture(0.0);
    let light = [0.0, 0.0, 2.0];
    let camera = [1.0, 1.0, 3.0];
    let a = sample_reflection_grid(&s, light, camera, [3, 2]).unwrap();
    let b = sample_reflection_grid(&s, light, camera, [3, 2]).unwrap();
    assert_eq!(a, b);
    assert_eq!(a.len(), 6);
    assert_eq!(a[0].uv, [0.0, 0.0]);
    assert_eq!(a[2].uv, [1.0, 0.0]);
    assert_eq!(a[3].uv, [0.0, 1.0]);
    assert_eq!(a[5].uv, [1.0, 1.0]);
}

#[test]
fn singular_and_nonfinite_inputs_are_rejected() {
    assert!(reflected_direction([0.0; 3], [0.0, 0.0, 1.0]).is_err());
    assert!(reflected_direction([1.0, 0.0, 0.0], [f64::NAN, 0.0, 1.0]).is_err());
    let s = fixture(0.0);
    assert_eq!(
        evaluate_reflection_sample(&s, [0.5, 0.5], [0.5, 0.5, 0.0], [0.0, 0.0, 1.0]),
        Err(Error::Singular)
    );
    assert!(sample_reflection_grid(&s, [0.0, 0.0, 2.0], [0.0, 0.0, 3.0], [usize::MAX, 2]).is_err());
}

#[test]
fn collapsed_surface_is_rejected() {
    let axis = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let s = Surface::new(axis.clone(), axis, vec![[0.0; 3]; 4], vec![1.0; 4]).unwrap();
    assert_eq!(
        evaluate_reflection_sample(&s, [0.5, 0.5], [0.0, 0.0, 2.0], [0.0, 0.0, 3.0]),
        Err(Error::Singular)
    );
}

#[test]
fn non_unit_native_parameter_domain_is_preserved() {
    let u = Axis::new(1, vec![2.0, 2.0, 4.0, 4.0]).unwrap();
    let v = Axis::new(1, vec![-3.0, -3.0, -1.0, -1.0]).unwrap();
    let s = Surface::new(
        u,
        v,
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 1.0, 0.0],
        ],
        vec![1.0; 4],
    )
    .unwrap();
    let grid = sample_reflection_grid(&s, [0.0, 0.0, 2.0], [0.0, 0.0, 3.0], [2, 2]).unwrap();
    assert_eq!(grid[0].uv, [2.0, -3.0]);
    assert_eq!(grid[3].uv, [4.0, -1.0]);
    near(grid[3].point_mm, [1.0, 1.0, 0.0]);
}
