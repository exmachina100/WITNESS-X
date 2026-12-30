use std::f64::consts::FRAC_1_SQRT_2;
use witness_x::{
    nurbs::{Axis, Surface},
    rolling_ball::{trace_variable_rolling_ball_contacts, ContactError, VariableContactRequest},
    variable_blend::VariableRadiusLaw,
};

fn cylinder(radius: f64, other: bool) -> Surface {
    let u = Axis::new(2, vec![2., 2., 2., 5., 5., 5.]).unwrap();
    let v = Axis::new(2, vec![-10., -10., -10., 0., 10., 10., 10.]).unwrap();
    let mut p = Vec::new();
    let mut w = Vec::new();
    for z in [-10., -5., 5., 10.] {
        for (x, y, weight) in [
            (radius, 0., 1.),
            (radius, radius, FRAC_1_SQRT_2),
            (0., radius, 1.),
        ] {
            p.push(if other { [x, z, y] } else { [x, y, z] });
            w.push(weight);
        }
    }
    Surface::new(u, v, p, w).unwrap()
}

fn law() -> VariableRadiusLaw {
    VariableRadiusLaw::new(
        Axis::new(2, vec![3.5, 3.5, 3.5, 4., 4.5, 4.5, 4.5]).unwrap(),
        vec![0.25, 0.35, 0.42, 0.65],
    )
    .unwrap()
}
fn norm(p: [f64; 3]) -> f64 {
    p[0].hypot(p[1]).hypot(p[2])
}
#[test]
fn varying_contact_and_continuous_replay_on_oblique_multispan_rational_cylinders() {
    let a = cylinder(5., false);
    let raw = cylinder(4., true);
    let (s, c) = 0.35_f64.sin_cos();
    let (u, v) = raw.axes();
    let b = Surface::new(
        u.clone(),
        v.clone(),
        raw.poles()
            .iter()
            .map(|p| [p[0], c * p[1] - s * p[2], s * p[1] + c * p[2]])
            .collect(),
        raw.weights().to_vec(),
    )
    .unwrap();
    let originals = (a.clone(), b.clone());
    let law = law();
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
    assert!(trace.matches_sources(&a, &b));
    assert_eq!(trace.contacts().len(), stations.len());
    let mut radius_err = 0_f64;
    let mut tangent_err = 0_f64;
    let mut center_err = 0_f64;
    let mut deriv_err = 0_f64;
    for i in 1..100 {
        let t = 3.5 + i as f64 * 0.01;
        let x = trace.evaluate_at(t).unwrap();
        let r = law.radius(t).unwrap();
        let p = x.contact.center;
        center_err = center_err
            .max((p[0].hypot(p[1]) - 5. - r).abs())
            .max((p[0].hypot(-s * p[1] + c * p[2]) - 4. - r).abs());
        for (k, surf) in [&a, &b].iter().enumerate() {
            let j = surf
                .jet(x.contact.parameters[2 * k], x.contact.parameters[2 * k + 1])
                .unwrap();
            let d = std::array::from_fn(|m| p[m] - j[0][0][m]);
            radius_err = radius_err.max((norm(d) - r).abs());
            for q in [j[1][0], j[0][1]] {
                tangent_err = tangent_err
                    .max(d.iter().zip(q).map(|(x, y)| x * y).sum::<f64>().abs() / norm(q));
            }
        }
        if (t - 4.).abs() > 1e-4 {
            let h = 1e-4;
            let lo = trace.evaluate_at(t - h).unwrap();
            let hi = trace.evaluate_at(t + h).unwrap();
            for k in 0..4 {
                deriv_err = deriv_err.max(
                    ((hi.contact.parameters[k] - lo.contact.parameters[k]) / (2. * h)
                        - x.parameter_derivatives[k])
                        .abs(),
                );
            }
            for k in 0..3 {
                deriv_err = deriv_err.max(
                    ((hi.contact.center[k] - lo.contact.center[k]) / (2. * h)
                        - x.center_derivative[k])
                        .abs(),
                );
            }
            assert!(
                ((law.radius(t + h).unwrap() - law.radius(t - h).unwrap()) / (2. * h)
                    - x.radius_derivative)
                    .abs()
                    < 1e-8
            );
        }
    }
    assert!(law.radius(4.5).unwrap() - law.radius(3.5).unwrap() > 0.35);
    println!("variable contact center {center_err:e}, radius {radius_err:e}, tangent {tangent_err:e}, derivative FD {deriv_err:e}");
    assert!(center_err < 1e-8 && radius_err < 1e-8 && tangent_err < 1e-8 && deriv_err < 1e-4);
    assert!(trace.evaluate_at(3.4).is_err());
    assert_eq!((a.clone(), b.clone()), originals);
    let mut shifted = b.poles().to_vec();
    shifted[0][0] += 0.01;
    let altered = Surface::new(
        b.axes().0.clone(),
        b.axes().1.clone(),
        shifted,
        b.weights().to_vec(),
    )
    .unwrap();
    assert!(!trace.matches_sources(&a, &altered));
    // Reverse continuation uses the same native law and derivative sign convention.
    let reverse: Vec<_> = stations.iter().rev().copied().collect();
    let rev = trace_variable_rolling_ball_contacts(
        &a,
        &b,
        VariableContactRequest {
            law: &law,
            normal_signs: [1., -1.],
            gauge: 0,
            seed: trace.contacts().last().unwrap().contact.parameters,
            stations: &reverse,
            max_chart_step: 0.45,
        },
    )
    .unwrap();
    for t in [3.6, 3.8, 4., 4.2, 4.4] {
        let x = trace.evaluate_at(t).unwrap();
        let y = rev.evaluate_at(t).unwrap();
        assert!(
            norm(std::array::from_fn(
                |i| x.contact.center[i] - y.contact.center[i]
            )) < 1e-8
        );
    }
}
#[test]
fn reject_bad_signs_station_order_and_focal() {
    let a = cylinder(5., false);
    let b = cylinder(4., true);
    let l = law();
    let req = VariableContactRequest {
        law: &l,
        normal_signs: [1., -1.],
        gauge: 0,
        seed: [3.5, 2., 3., 3.],
        stations: &[3.5, 4.5],
        max_chart_step: 0.5,
    };
    assert!(matches!(
        trace_variable_rolling_ball_contacts(
            &a,
            &b,
            VariableContactRequest {
                normal_signs: [1., 0.],
                ..req
            }
        ),
        Err(ContactError::InvalidInput)
    ));
    assert!(matches!(
        trace_variable_rolling_ball_contacts(
            &a,
            &b,
            VariableContactRequest {
                stations: &[3.5, 4.5, 4.],
                ..req
            }
        ),
        Err(ContactError::InvalidInput)
    ));
    let focal = VariableRadiusLaw::new(
        Axis::new(1, vec![3.5, 3.5, 4.5, 4.5]).unwrap(),
        vec![5., 5.1],
    )
    .unwrap();
    assert!(matches!(
        trace_variable_rolling_ball_contacts(
            &a,
            &b,
            VariableContactRequest {
                law: &focal,
                normal_signs: [-1., 1.],
                ..req
            }
        ),
        Err(ContactError::FocalOrReversed)
    ));
}
