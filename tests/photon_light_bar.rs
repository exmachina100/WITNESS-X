use witness_x::nurbs::{Axis, Surface};
use witness_x::photon::{evaluate_light_bar, LightBar};
use witness_x::Error;

fn plane() -> Surface {
    let a = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    Surface::new(
        a.clone(),
        a,
        vec![
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [0.0, 2.0, 0.0],
            [2.0, 2.0, 0.0],
        ],
        vec![1.0; 4],
    )
    .unwrap()
}

#[test]
fn mirror_ray_hits_middle_of_finite_bar() {
    let bar = LightBar::new([-1.0, 0.0, 2.0], [-1.0, 2.0, 2.0]).unwrap();
    let s = evaluate_light_bar(&plane(), [0.5, 0.5], [3.0, 1.0, 2.0], &bar).unwrap();
    assert!((s.bar_fraction - 0.5).abs() < 1e-12);
    assert!((s.ray_distance_mm - 8.0_f64.sqrt()).abs() < 1e-12);
    assert!(s.gap_mm < 1e-12);
}

#[test]
fn finite_endpoint_is_not_infinite_line() {
    let bar = LightBar::new([-1.0, 2.0, 2.0], [-1.0, 3.0, 2.0]).unwrap();
    let s = evaluate_light_bar(&plane(), [0.5, 0.5], [3.0, 1.0, 2.0], &bar).unwrap();
    assert_eq!(s.bar_fraction, 0.0);
    assert!((s.gap_mm - 1.0).abs() < 1e-12);
}

#[test]
fn source_behind_ray_clamps_to_origin() {
    let bar = LightBar::new([3.0, 0.0, -2.0], [3.0, 2.0, -2.0]).unwrap();
    let s = evaluate_light_bar(&plane(), [0.5, 0.5], [3.0, 1.0, 2.0], &bar).unwrap();
    assert_eq!(s.ray_distance_mm, 0.0);
    assert!((s.bar_fraction - 0.5).abs() < 1e-12);
    assert!((s.gap_mm - 8.0_f64.sqrt()).abs() < 1e-12);
}

#[test]
fn reject_parallel_ambiguous_correspondence() {
    let bar = LightBar::new([-1.0, 1.0, 2.0], [-2.0, 1.0, 3.0]).unwrap();
    assert_eq!(
        evaluate_light_bar(&plane(), [0.5, 0.5], [3.0, 1.0, 2.0], &bar),
        Err(Error::Singular)
    );
}

#[test]
fn reject_invalid_bar_and_camera() {
    assert!(LightBar::new([0.0; 3], [0.0; 3]).is_err());
    assert!(LightBar::new([0.0; 3], [f64::NAN, 0.0, 0.0]).is_err());
    let bar = LightBar::new([-1.0, 0.0, 2.0], [-1.0, 2.0, 2.0]).unwrap();
    assert!(evaluate_light_bar(&plane(), [0.5, 0.5], [1.0, 1.0, 0.0], &bar).is_err());
}
