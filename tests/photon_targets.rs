use witness_x::nurbs::{Axis, Surface};
use witness_x::photon::{evaluate_targets, reflection_jacobian, OpticalTarget};
use witness_x::Error;

fn surface() -> Surface {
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

fn target(camera: [f64; 3], weight: f64) -> OpticalTarget {
    OpticalTarget::new([0.5, 0.5], [1.0, 1.0, 2.0], camera, weight).unwrap()
}

#[test]
fn matched_target_is_zero() {
    let t = target([1.0, 1.0, 4.0], 1.0);
    let r = evaluate_targets(&surface(), &[t]).unwrap();
    assert!(r.rms_chord < 1e-12);
    assert!(r.max_angle_rad < 1e-12);
    assert_eq!(r.samples.len(), 1);
}

#[test]
fn orthogonal_target_has_known_angle_and_chord() {
    let t = target([3.0, 1.0, 0.0], 1.0);
    let r = evaluate_targets(&surface(), &[t]).unwrap();
    assert!((r.rms_chord - 2.0_f64.sqrt()).abs() < 1e-12);
    assert!((r.max_angle_rad - std::f64::consts::FRAC_PI_2).abs() < 1e-12);
    assert!((r.mean_squared_chord - 2.0).abs() < 1e-12);
}

#[test]
fn weighted_objective_matches_reference() {
    let targets = [target([1.0, 1.0, 4.0], 3.0), target([3.0, 1.0, 0.0], 1.0)];
    let r = evaluate_targets(&surface(), &targets).unwrap();
    assert!((r.mean_squared_chord - 0.5).abs() < 1e-12);
    assert!((r.rms_chord - 0.5_f64.sqrt()).abs() < 1e-12);
    assert!((r.max_chord - 2.0_f64.sqrt()).abs() < 1e-12);
}

#[test]
fn opposite_target_is_pi() {
    let r = evaluate_targets(&surface(), &[target([1.0, 1.0, -4.0], 1.0)]).unwrap();
    assert!((r.max_angle_rad - std::f64::consts::PI).abs() < 1e-12);
    assert!((r.max_chord - 2.0).abs() < 1e-12);
}

#[test]
fn rejects_invalid_weights_coordinates_and_empty_targets() {
    for w in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(OpticalTarget::new([0.5, 0.5], [0.0; 3], [1.0; 3], w).is_err());
    }
    assert!(OpticalTarget::new([f64::NAN, 0.5], [0.0; 3], [1.0; 3], 1.0).is_err());
    assert!(OpticalTarget::new([0.5, 0.5], [f64::INFINITY; 3], [1.0; 3], 1.0).is_err());
    assert!(evaluate_targets(&surface(), &[]).is_err());
}

#[test]
fn invalid_uv_or_coincident_camera_rejects_entire_batch() {
    let invalid = OpticalTarget::new([2.0, 0.5], [1.0; 3], [3.0; 3], 1.0).unwrap();
    let valid = target([1.0, 1.0, 4.0], 1.0);
    assert!(evaluate_targets(&surface(), &[valid, invalid]).is_err());
    let coincident = target([1.0, 1.0, 0.0], 1.0);
    assert_eq!(
        evaluate_targets(&surface(), &[valid, coincident]),
        Err(Error::Singular)
    );
}

#[test]
fn weights_are_scale_invariant_and_results_deterministic() {
    let a = [target([1.0, 1.0, 4.0], 3.0), target([3.0, 1.0, 0.0], 1.0)];
    let b = [
        target([1.0, 1.0, 4.0], 3e200),
        target([3.0, 1.0, 0.0], 1e200),
    ];
    let ra = evaluate_targets(&surface(), &a).unwrap();
    let rb = evaluate_targets(&surface(), &b).unwrap();
    assert_eq!(ra, evaluate_targets(&surface(), &a).unwrap());
    assert!((ra.mean_squared_chord - rb.mean_squared_chord).abs() < 1e-12);
}

#[test]
fn rational_pole_jacobian_matches_central_difference() {
    let a = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let poles = vec![
        [0.0, 0.0, 0.0],
        [2.0, 0.0, 0.2],
        [0.0, 2.0, 0.3],
        [2.0, 2.0, 1.0],
    ];
    let weights = vec![1.0, 0.7, 0.9, 0.8];
    let s = Surface::new(a.clone(), a.clone(), poles.clone(), weights.clone()).unwrap();
    let t = OpticalTarget::new([0.3, 0.7], [-1.0, 1.0, 4.0], [3.0, 2.0, 4.0], 1.0).unwrap();
    let j = reflection_jacobian(&s, &t).unwrap();
    assert_eq!(j.len(), 4);
    let h = 1e-5;
    for p in j {
        for axis in 0..3 {
            let mut plus = poles.clone();
            let mut minus = poles.clone();
            plus[p.index][axis] += h;
            minus[p.index][axis] -= h;
            let sp = Surface::new(a.clone(), a.clone(), plus, weights.clone()).unwrap();
            let sm = Surface::new(a.clone(), a.clone(), minus, weights.clone()).unwrap();
            let rp = evaluate_targets(&sp, &[t]).unwrap().samples[0].residual;
            let rm = evaluate_targets(&sm, &[t]).unwrap().samples[0].residual;
            for k in 0..3 {
                let fd = (rp[k] - rm[k]) / (2.0 * h);
                assert!((p.columns[axis][k] - fd).abs() < 2e-8);
            }
        }
    }
}
