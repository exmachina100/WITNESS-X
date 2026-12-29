use witness_x::nurbs::{Axis, Surface};
use witness_x::photon::{evaluate_light_bar_targets, LightBar, LightBarTarget};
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

fn bar() -> LightBar {
    LightBar::new([-1.0, 0.0, 2.0], [-1.0, 2.0, 2.0]).unwrap()
}

fn target(b: LightBar, fraction: f64, scale: f64, weight: f64) -> LightBarTarget {
    LightBarTarget::new([0.5, 0.5], [3.0, 1.0, 2.0], b, fraction, scale, weight).unwrap()
}

#[test]
fn exact_bar_target_is_zero() {
    let r = evaluate_light_bar_targets(&plane(), &[target(bar(), 0.5, 1.0, 1.0)]).unwrap();
    assert!(r.rms_error < 1e-12);
    assert!(r.max_gap_mm < 1e-12);
    assert!(r.max_fraction_error < 1e-12);
}

#[test]
fn fraction_target_displacement_has_known_residual() {
    let r = evaluate_light_bar_targets(&plane(), &[target(bar(), 0.25, 1.0, 1.0)]).unwrap();
    assert!((r.samples[0].fraction_error - 0.25).abs() < 1e-12);
    assert!((r.rms_error - 0.25).abs() < 1e-12);
}

#[test]
fn endpoint_gap_uses_explicit_mm_scale() {
    let b = LightBar::new([-1.0, 2.0, 2.0], [-1.0, 3.0, 2.0]).unwrap();
    let r = evaluate_light_bar_targets(&plane(), &[target(b, 0.0, 2.0, 1.0)]).unwrap();
    assert!((r.max_gap_mm - 1.0).abs() < 1e-12);
    assert!((r.samples[0].normalized_gap - 0.5).abs() < 1e-12);
    assert!((r.rms_error - 0.5).abs() < 1e-12);
}

#[test]
fn weighted_combined_objective_matches_reference() {
    let t = [target(bar(), 0.5, 1.0, 3.0), target(bar(), 0.0, 1.0, 1.0)];
    let r = evaluate_light_bar_targets(&plane(), &t).unwrap();
    assert!((r.mean_squared_error - 0.0625).abs() < 1e-12);
    assert!((r.rms_error - 0.25).abs() < 1e-12);
}

#[test]
fn bar_reversal_with_mirrored_target_is_invariant() {
    let a = target(bar(), 0.2, 1.0, 1.0);
    let reversed = LightBar::new([-1.0, 2.0, 2.0], [-1.0, 0.0, 2.0]).unwrap();
    let b = target(reversed, 0.8, 1.0, 1.0);
    let ra = evaluate_light_bar_targets(&plane(), &[a]).unwrap();
    let rb = evaluate_light_bar_targets(&plane(), &[b]).unwrap();
    assert!((ra.rms_error - rb.rms_error).abs() < 1e-12);
    assert!((ra.samples[0].fraction_error + rb.samples[0].fraction_error).abs() < 1e-12);
}

#[test]
fn invalid_desired_fraction_is_rejected() {
    for f in [-0.1, 1.1, f64::NAN, f64::INFINITY] {
        assert!(LightBarTarget::new([0.5, 0.5], [3.0, 1.0, 2.0], bar(), f, 1.0, 1.0).is_err());
    }
}

#[test]
fn invalid_gap_scale_or_weight_is_rejected() {
    for x in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(LightBarTarget::new([0.5, 0.5], [3.0, 1.0, 2.0], bar(), 0.5, x, 1.0).is_err());
        assert!(LightBarTarget::new([0.5, 0.5], [3.0, 1.0, 2.0], bar(), 0.5, 1.0, x).is_err());
    }
}

#[test]
fn invalid_batch_is_rejected() {
    assert!(evaluate_light_bar_targets(&plane(), &[]).is_err());
    let valid = target(bar(), 0.5, 1.0, 1.0);
    let invalid = LightBarTarget::new([2.0, 0.5], [3.0, 1.0, 2.0], bar(), 0.5, 1.0, 1.0).unwrap();
    assert!(evaluate_light_bar_targets(&plane(), &[valid, invalid]).is_err());
    let excessive = vec![valid; 65_537];
    assert!(evaluate_light_bar_targets(&plane(), &excessive).is_err());
}

#[test]
fn parallel_correspondence_rejects_entire_report() {
    let b = LightBar::new([-1.0, 1.0, 2.0], [-2.0, 1.0, 3.0]).unwrap();
    let targets = [target(bar(), 0.5, 1.0, 1.0), target(b, 0.5, 1.0, 1.0)];
    assert_eq!(
        evaluate_light_bar_targets(&plane(), &targets),
        Err(Error::Singular)
    );
}
