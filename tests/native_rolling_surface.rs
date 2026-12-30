use std::f64::consts::FRAC_1_SQRT_2;
use witness_x::{
    nurbs::{Axis, Surface},
    rolling_ball::ContactRequest,
    rolling_surface::{build_rolling_surface, SweepError, SweepOptions},
};
fn cylinder(r: f64, other: bool, angle: f64) -> Surface {
    let u = Axis::new(2, vec![2., 2., 2., 5., 5., 5.]).unwrap();
    let v = Axis::new(2, vec![-10., -10., -10., 0., 10., 10., 10.]).unwrap();
    let (s, c) = angle.sin_cos();
    let mut p = Vec::new();
    let mut w = Vec::new();
    for z in [-10., -5., 5., 10.] {
        for (x, y, weight) in [(r, 0., 1.), (r, r, FRAC_1_SQRT_2), (0., r, 1.)] {
            p.push(if other {
                [x, c * z - s * y, s * z + c * y]
            } else {
                [x, y, z]
            });
            w.push(weight);
        }
    }
    Surface::new(u, v, p, w).unwrap()
}
#[test]
fn curved_support_native_sweep() {
    for theta in [0., 0.35] {
        let a = cylinder(5., false, 0.);
        let b = cylinder(4., true, theta);
        let stations = (0..=48).map(|i| 3.5 + i as f64 / 48.).collect::<Vec<_>>();
        let request = ContactRequest {
            signed_radii: [0.4, -0.4],
            gauge: 0,
            seed: [3.5, 3.5, 3., 5.],
            stations: &stations,
            max_chart_step: 0.5,
        };
        let result = build_rolling_surface(&a, &b, request, SweepOptions::default()).unwrap();
        assert!(result.matches_sources(&a, &b));
        assert_eq!(result.spans().len(), 48);
        let report = result.report();
        println!("curved rolling sweep theta={theta}: {report:?}");
        assert!(
            report.max_lift_bound_mm <= 0.01
                && report.max_section_error_mm <= 0.01
                && report.max_normal_angle_deg <= 0.1
                && report.normal_lower_bound > 0.
        );
        let (s, c) = theta.sin_cos();
        let mut independent = 0.0_f64;
        let mut mapped_gap = 0.0_f64;
        let mut analytic_angle = 0.0_f64;
        for span in result.spans() {
            for side in 0..2 {
                for i in 0..=11 {
                    let d = span.source_uv[side].axis().domain();
                    let t = d[0] + (d[1] - d[0]) * i as f64 / 11.;
                    let jet = result.surface().jet_ordered(t, side as f64, 1).unwrap();
                    let p = jet[0][0];
                    let uv = span.source_uv[side].jet(t).unwrap()[0];
                    let original = [&a, &b][side].jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                    let norm = |x: [f64; 3]| x[0].hypot(x[1]).hypot(x[2]);
                    mapped_gap = mapped_gap.max(norm(std::array::from_fn(|k| p[k] - original[k])));
                    let cross = |x: [f64; 3], y: [f64; 3]| {
                        [
                            x[1] * y[2] - x[2] * y[1],
                            x[2] * y[0] - x[0] * y[2],
                            x[0] * y[1] - x[1] * y[0],
                        ]
                    };
                    let n = cross(jet[1][0], jet[0][1]);
                    let radial = if side == 0 {
                        [original[0], original[1], 0.]
                    } else {
                        let z = -s * original[1] + c * original[2];
                        [original[0], -s * z, c * z]
                    };
                    let angle = (norm(cross(n, radial)) / (norm(n) * norm(radial)))
                        .asin()
                        .to_degrees();
                    analytic_angle = analytic_angle.max(angle);
                    let source_radius = if side == 0 {
                        p[0].hypot(p[1]) - 5.
                    } else {
                        p[0].hypot(-s * p[1] + c * p[2]) - 4.
                    };
                    independent = independent.max(source_radius.abs());
                }
            }
        }
        assert!(
            independent < 0.01 && mapped_gap <= report.max_lift_bound_mm && analytic_angle < 0.1
        );
        println!("independent mapped gap {mapped_gap:e}, analytic cylinder normal angle {analytic_angle:e}");
        println!("independently measured original cylinder boundary residual {independent:e}");
    }
}
#[test]
fn refuses_invalid_budget_and_focal() {
    let a = cylinder(5., false, 0.);
    let b = cylinder(4., true, 0.);
    let stations = [3.5, 4., 4.5];
    let req = ContactRequest {
        signed_radii: [0.4, -0.4],
        gauge: 0,
        seed: [3.5, 3.5, 3., 5.],
        stations: &stations,
        max_chart_step: 0.5,
    };
    assert!(matches!(
        build_rolling_surface(
            &a,
            &b,
            req,
            SweepOptions {
                tolerance_mm: 0.02,
                ..SweepOptions::default()
            }
        ),
        Err(SweepError::InvalidInput)
    ));
    assert!(build_rolling_surface(
        &a,
        &b,
        ContactRequest {
            signed_radii: [-5., 5.],
            ..req
        },
        SweepOptions::default()
    )
    .is_err());
    assert!(build_rolling_surface(
        &a,
        &b,
        req,
        SweepOptions {
            tolerance_mm: 1e-10,
            ..SweepOptions::default()
        }
    )
    .is_err());
}
