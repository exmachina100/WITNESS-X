use std::f64::consts::FRAC_1_SQRT_2;
use witness_x::{
    nurbs::{Axis, Surface},
    rolling_ball::{trace_variable_rolling_ball_contacts, VariableContactRequest},
    rolling_surface::{build_variable_rolling_surface, SweepError, SweepOptions},
    variable_blend::VariableRadiusLaw,
};
fn cylinder(r: f64, other: bool, theta: f64) -> Surface {
    let u = Axis::new(2, vec![2., 2., 2., 5., 5., 5.]).unwrap();
    let v = Axis::new(2, vec![-10., -10., -10., 0., 10., 10., 10.]).unwrap();
    let (s, c) = theta.sin_cos();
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
fn norm(x: [f64; 3]) -> f64 {
    x[0].hypot(x[1]).hypot(x[2])
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|k| a[k] - b[k])
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
#[test]
fn original_variable_contact_to_native_small_circle_envelope() {
    let a = cylinder(5., false, 0.);
    let b = cylinder(4., true, 0.35);
    let originals = (a.clone(), b.clone());
    let law = VariableRadiusLaw::new(
        Axis::new(2, vec![3.5, 3.5, 3.5, 4., 4.5, 4.5, 4.5]).unwrap(),
        vec![0.25, 0.35, 0.42, 0.65],
    )
    .unwrap();
    let stations = [3.5, 3.7, 3.9, 4.1, 4.3, 4.5];
    let trace = trace_variable_rolling_ball_contacts(
        &a,
        &b,
        VariableContactRequest {
            law: &law,
            normal_signs: [1., -1.],
            gauge: 0,
            seed: [3.5, 3.5, 3., 5.],
            stations: &stations,
            max_chart_step: 0.45,
        },
    )
    .unwrap();
    let fit_grid = (0..=64).map(|i| 3.5 + i as f64 / 64.).collect::<Vec<_>>();
    let result =
        build_variable_rolling_surface(&a, &b, &trace, &fit_grid, SweepOptions::default()).unwrap();
    assert!(result.matches_sources(&a, &b));
    assert_eq!((a.clone(), b.clone()), originals);
    assert_eq!(result.spans().len(), 64);
    assert_eq!(result.normal_signs(), [1., -1.]);
    let report = result.report();
    println!(
        "variable curved envelope report {report:?}; sampled envelope residual {:e}",
        result.max_sampled_envelope_residual_mm()
    );
    assert!(
        report.max_lift_bound_mm < 0.01
            && report.max_normal_angle_deg < 0.1
            && report.max_radius_error_mm < 0.01
            && report.normal_lower_bound > 0.
    );
    let (mut envelope, mut radius, mut gap, mut angle, mut small_circle_shift) =
        (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    for i in 0..64 {
        let t = (fit_grid[i] + fit_grid[i + 1]) * 0.5;
        let s = trace.evaluate_at(t).unwrap();
        let p = s.contact.center;
        let r = law.radius(t).unwrap();
        let h = 1e-5;
        let lo = trace.evaluate_at(t - h).unwrap().contact.center;
        let hi = trace.evaluate_at(t + h).unwrap().contact.center;
        let velocity = sub(hi, lo).map(|x| x / (2. * h));
        let dr = (law.radius(t + h).unwrap() - law.radius(t - h).unwrap()) / (2. * h);
        small_circle_shift = small_circle_shift.max((r * dr / norm(velocity)).abs());
        for j in 0..=10 {
            let v = j as f64 / 10.;
            let q = result.surface().jet_ordered(t, v, 1).unwrap();
            let d = sub(q[0][0], p);
            envelope = envelope.max((dot(d, velocity) + r * dr).abs() / norm(velocity));
            radius = radius.max((norm(d) - r).abs());
            if j == 0 || j == 10 {
                let side = usize::from(j == 10);
                let uv = result.spans()[i].source_uv[side].jet(t).unwrap()[0];
                let actual = [&a, &b][side].jet_ordered(uv[0], uv[1], 1).unwrap();
                gap = gap.max(norm(sub(actual[0][0], q[0][0])));
                let n = cross(q[1][0], q[0][1]);
                let m = cross(actual[1][0], actual[0][1]);
                angle = angle.max(norm(cross(n, m)).atan2(dot(n, m).abs()).to_degrees());
            }
        }
    }
    assert!(small_circle_shift > 0.01);
    println!("independent FD envelope {envelope:e} mm, sphere radius {radius:e} mm, source UV lift {gap:e} mm angle {angle:e} degree, nonzero section plane shift {small_circle_shift:e} mm");
    assert!(envelope < 0.01 && radius < 0.01 && gap <= report.max_lift_bound_mm && angle < 0.1);
    assert!(matches!(
        build_variable_rolling_surface(&b, &a, &trace, &fit_grid, SweepOptions::default()),
        Err(SweepError::InvalidInput)
    ));
    assert!(build_variable_rolling_surface(
        &a,
        &b,
        &trace,
        &fit_grid,
        SweepOptions {
            tolerance_mm: 1e-11,
            ..SweepOptions::default()
        }
    )
    .is_err());
}
