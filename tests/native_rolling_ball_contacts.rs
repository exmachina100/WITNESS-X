use std::f64::consts::FRAC_1_SQRT_2;
use witness_x::{
    nurbs::{Axis, Surface},
    rolling_ball::{trace_rolling_ball_contacts, ContactError, ContactRequest},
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
#[test]
fn unequal_original_rational_cylinders() {
    let a = cylinder(5., false);
    let b = cylinder(4., true);
    let original = (a.clone(), b.clone());
    let targets = (0..9).map(|i| 3.5 + i as f64 * 0.125).collect::<Vec<_>>();
    let output = trace_rolling_ball_contacts(
        &a,
        &b,
        ContactRequest {
            signed_radii: [0.4, -0.4],
            gauge: 0,
            seed: [3.5, 2., 3., 3.],
            stations: &targets,
            max_chart_step: 0.5,
        },
    )
    .unwrap();
    assert!(output.matches_sources(&a, &b));
    assert_eq!((a.clone(), b.clone()), original);
    let mut error = 0.0_f64;
    for (i, c) in output.contacts().iter().enumerate() {
        assert_eq!(c.parameters[0], targets[i]);
        let center = c.center;
        error = error
            .max((center[0].hypot(center[1]) - 5.4).abs())
            .max((center[0].hypot(center[2]) - 4.4).abs());
        for side in 0..2 {
            let surface = if side == 0 { &a } else { &b };
            let p = surface
                .jet(c.parameters[side * 2], c.parameters[side * 2 + 1])
                .unwrap()[0][0];
            let d = std::array::from_fn::<_, 3, _>(|j| center[j] - p[j]);
            error = error.max((d[0].hypot(d[1]).hypot(d[2]) - 0.4).abs());
            for j in 0..3 {
                error = error.max((p[j] - c.points[side][j]).abs());
            }
        }
        assert!(c.center_gap_mm <= 1e-8);
    }
    println!("independent center-cylinder and surface radius error {error:e}");
    assert!(error < 1e-8);
}
#[test]
fn refused_focal_ambiguous_and_invalid() {
    let a = cylinder(5., false);
    let b = cylinder(4., true);
    let station = [3.5];
    let r = ContactRequest {
        signed_radii: [-5., 5.],
        gauge: 0,
        seed: [3.5, 2., 3.5, 2.],
        stations: &station,
        max_chart_step: 0.8,
    };
    assert!(matches!(
        trace_rolling_ball_contacts(&a, &b, r),
        Err(ContactError::FocalOrReversed)
    ));
    let r = ContactRequest {
        signed_radii: [0.4, 0.4],
        ..r
    };
    assert!(matches!(
        trace_rolling_ball_contacts(&a, &a, r),
        Err(ContactError::IllConditioned) | Err(ContactError::NoConvergence)
    ));
    let r = ContactRequest {
        signed_radii: [0.4, 0.5],
        ..r
    };
    assert!(matches!(
        trace_rolling_ball_contacts(&a, &b, r),
        Err(ContactError::InvalidInput)
    ));
}

#[test]
fn oblique_original_rational_contacts() {
    let a = cylinder(5., false);
    let unrotated = cylinder(4., true);
    let theta = 0.35_f64;
    let (s, c) = theta.sin_cos();
    let (u, v) = unrotated.axes();
    let b = Surface::new(
        u.clone(),
        v.clone(),
        unrotated
            .poles()
            .iter()
            .map(|p| [p[0], c * p[1] - s * p[2], s * p[1] + c * p[2]])
            .collect(),
        unrotated.weights().to_vec(),
    )
    .unwrap();
    let values = [3.5, 3.7, 3.9, 4.1, 4.3, 4.5];
    let result = trace_rolling_ball_contacts(
        &a,
        &b,
        ContactRequest {
            signed_radii: [0.4, -0.4],
            gauge: 0,
            seed: [3.5, 3.5, 3., 5.],
            stations: &values,
            max_chart_step: 0.45,
        },
    )
    .unwrap();
    let mut error = 0.0_f64;
    let mut tangent = 0.0_f64;
    for station in result.contacts() {
        let center = station.center;
        error = error
            .max((center[0].hypot(center[1]) - 5.4).abs())
            .max((center[0].hypot(-s * center[1] + c * center[2]) - 4.4).abs());
        for (i, surface) in [&a, &b].iter().enumerate() {
            let j = surface
                .jet(station.parameters[2 * i], station.parameters[2 * i + 1])
                .unwrap();
            let d = std::array::from_fn::<_, 3, _>(|k| center[k] - j[0][0][k]);
            error = error.max((d[0].hypot(d[1]).hypot(d[2]) - 0.4).abs());
            for q in [j[1][0], j[0][1]] {
                let product = d.iter().zip(q).map(|(x, y)| x * y).sum::<f64>();
                tangent = tangent.max(product.abs() / q[0].hypot(q[1]).hypot(q[2]));
            }
        }
    }
    println!("oblique center/radius discrepancy {error:e}, contact tangent projection {tangent:e}");
    assert!(error < 1e-8 && tangent < 1e-8);
}
