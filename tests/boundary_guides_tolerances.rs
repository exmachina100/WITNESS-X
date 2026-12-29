//! Numeric refusal for an unattainably strict user tolerance.
use witness_x::{
    boundary::{fit_surface_guides, GuideFitError, GuideOptions, GuideTolerances, SurfaceGuide},
    nurbs::{Axis, IsoCurve, Surface},
    refine::Direction,
};

#[test]
fn explicit_tolerance_mode_reports_actual_residual_and_target() {
    let a = Axis::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
    let b = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let seed = Surface::new(
        a.clone(),
        a,
        (0..4)
            .flat_map(|j| {
                (0..4).map(move |i| {
                    [
                        10. * i as f64 / 3.,
                        10. * j as f64 / 3.,
                        if i == 1 && j == 2 { 1.3 } else { 0. },
                    ]
                })
            })
            .collect(),
        vec![1.; 16],
    )
    .unwrap();
    let curve = IsoCurve::new(
        b,
        vec![[0., 5., 0.], [5., 5., 0.7], [10., 5., 0.]],
        vec![1.; 3],
    )
    .unwrap();
    let g = SurfaceGuide {
        curve: &curve,
        direction: Direction::U,
        fixed: 0.5,
        span: [0., 1.],
        reverse: false,
    };
    let limits = GuideTolerances {
        distance_mm: 1e-18,
        angle_deg: 1e-18,
    };
    let loose = fit_surface_guides(
        &seed,
        &[g],
        [0., 0., 1.],
        GuideOptions {
            tolerances: limits,
            ..GuideOptions::default()
        },
    )
    .unwrap();
    assert!(loose.guides[0].max_distance_bound_mm < 0.01);
    let strict = fit_surface_guides(
        &seed,
        &[g],
        [0., 0., 1.],
        GuideOptions {
            satisfy_tolerances: true,
            tolerances: limits,
            ..GuideOptions::default()
        },
    );
    match strict {
        Err(GuideFitError::Tolerance {
            guide,
            distance_bound_mm,
            tangent_angle_deg,
            distance_target_mm,
            angle_target_deg,
        }) => {
            assert_eq!(guide, 0);
            assert_eq!(distance_target_mm, 1e-18);
            assert_eq!(angle_target_deg, 1e-18);
            assert!(distance_bound_mm > distance_target_mm || tangent_angle_deg > angle_target_deg);
        }
        other => panic!("expected numerical tolerance refusal: {other:?}"),
    }
}
