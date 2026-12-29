use witness_x::nurbs::{Axis, Surface};
use witness_x::photon::{evaluate_reflection_sample, preview_interior_pole, OpticalTarget};
use witness_x::Error;

fn patch(crown: f64) -> Surface {
    let a = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let poles = (0..9)
        .map(|i| {
            [
                (i % 3) as f64,
                (i / 3) as f64,
                if i == 4 { crown } else { 0.0 },
            ]
        })
        .collect();
    Surface::new(a.clone(), a, poles, vec![1.0; 9]).unwrap()
}

fn known_target(crown: f64) -> OpticalTarget {
    let desired = patch(crown);
    let uv = [0.25, 0.5];
    let light = [0.5, 1.0, 4.0];
    let r = evaluate_reflection_sample(&desired, uv, light, [0.5, 1.0, 5.0]).unwrap();
    let camera = std::array::from_fn(|k| r.point_mm[k] + 4.0 * r.reflected[k]);
    OpticalTarget::new(uv, light, camera, 1.0).unwrap()
}

#[test]
fn inverse_preview_recovers_feasible_optical_target() {
    let original = patch(0.0);
    let before = original.clone();
    let t = known_target(0.3);
    let p = preview_interior_pole(&original, &[t], 4, 2, 0.5).unwrap();
    assert!(p.after.rms_chord <= 0.05 * p.before.rms_chord);
    assert!((p.displacement_mm - 0.3).abs() < 1e-5);
    assert_eq!(original, before);
    for i in 0..9 {
        if i != 4 {
            assert_eq!(p.surface.poles()[i], original.poles()[i]);
        }
    }
    assert_eq!(p.surface.weights(), original.weights());
    assert_eq!(p.surface.axes(), original.axes());
}

#[test]
fn displacement_bound_is_hard() {
    let original = patch(0.0);
    let p = preview_interior_pole(&original, &[known_target(0.3)], 4, 2, 0.1).unwrap();
    assert!(p.displacement_mm.abs() <= 0.1);
    assert!(p.after.rms_chord < p.before.rms_chord);
    assert!(p.after.rms_chord > 1e-6);
}

#[test]
fn boundary_pole_is_never_editable() {
    let original = patch(0.0);
    for i in [0, 1, 2, 3, 5, 6, 7, 8] {
        assert_eq!(
            preview_interior_pole(&original, &[known_target(0.3)], i, 2, 0.5),
            Err(Error::InvalidInput)
        );
    }
}

#[test]
fn invalid_edit_request_is_rejected() {
    let original = patch(0.0);
    let t = known_target(0.3);
    assert!(preview_interior_pole(&original, &[t], 9, 2, 0.5).is_err());
    assert!(preview_interior_pole(&original, &[t], 4, 3, 0.5).is_err());
    for limit in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(preview_interior_pole(&original, &[t], 4, 2, limit).is_err());
    }
    assert!(preview_interior_pole(&original, &[], 4, 2, 0.5).is_err());
}

#[test]
fn satisfied_target_returns_unchanged_surface() {
    let s = patch(0.3);
    let p = preview_interior_pole(&s, &[known_target(0.3)], 4, 2, 0.5).unwrap();
    assert_eq!(p.surface, s);
    assert_eq!(p.displacement_mm, 0.0);
    assert_eq!(p.accepted_steps, 0);
}

#[test]
fn preview_is_deterministic() {
    let s = patch(0.0);
    let t = known_target(0.3);
    let a = preview_interior_pole(&s, &[t], 4, 2, 0.5).unwrap();
    let b = preview_interior_pole(&s, &[t], 4, 2, 0.5).unwrap();
    assert_eq!(a, b);
}
