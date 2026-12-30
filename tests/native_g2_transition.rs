use witness_x::{
    differential::{compare_ordered, NormalAlignment},
    g2_transition::bridge_rational_g2,
    nurbs::{Axis, Surface},
};

fn source(right: bool) -> Surface {
    let u = Axis::new(
        3,
        vec![-2.; 4]
            .into_iter()
            .chain([0.3])
            .chain(vec![4.; 4])
            .collect(),
    )
    .unwrap();
    let v = Axis::new(
        2,
        if right {
            vec![7., 7., 7., 10., 10., 10.]
        } else {
            vec![-3., -3., -3., -1., -1., -1.]
        },
    )
    .unwrap();
    let mut p = Vec::new();
    let mut w = Vec::new();
    for j in 0..3 {
        for i in 0..5 {
            let x = i as f64;
            let y = if right {
                2.0 + j as f64
            } else {
                -2.0 + j as f64
            };
            p.push([x, y, 0.03 * x * x + 0.025 * y * y + 0.02 * x * y]);
            w.push(
                1.0 + 0.005 * x + 0.003 * y + if right { 0.002 * x * y } else { -0.001 * x * y },
            );
        }
    }
    Surface::new(u, v, p, w).unwrap()
}
#[test]
fn native_multispan_nonstationary_denominators() {
    let a = source(false);
    let b = source(true);
    let originals = (a.clone(), b.clone());
    // Verify actual transverse denominator slopes are neither zero nor
    // simply one repeated stationary row. Different U weight profiles.
    let mut slopes = Vec::new();
    for (source, t) in [(&a, -1.), (&b, 7.)] {
        let (u, v) = source.axes();
        let bu = u.basis_derivatives(1.0, 0).unwrap();
        let bv = v.basis_derivatives(t, 1).unwrap();
        let slope: f64 = bu
            .iter()
            .enumerate()
            .map(|(i, ub)| {
                bv.iter()
                    .enumerate()
                    .map(|(j, vb)| ub[0] * vb[1] * source.weights()[j * u.pole_count() + i])
                    .sum::<f64>()
            })
            .sum();
        assert!(slope.abs() > 1e-5);
        slopes.push(slope);
    }
    assert!((slopes[0] - slopes[1]).abs() > 1e-5);
    assert!((a.weights()[10] / a.weights()[14] - b.weights()[0] / b.weights()[4]).abs() > 1e-5);
    let out = bridge_rational_g2(&a, &b, [2., 3.], [0., 0., 1.]).unwrap();
    assert!(out.normal_lower_bound > 0.0);
    let mut worst = [0.0_f64; 3];
    for i in 0..=200 {
        let u = -2. + 6. * i as f64 / 200.;
        for (source, v, t, scale) in [(&a, -1., 0., 2.0_f64), (&b, 7., 1., 3.0_f64)] {
            let original = source.jet_ordered(u, v, 2).unwrap();
            let actual = out.surface.jet_ordered(u, t, 2).unwrap();
            let report = compare_ordered(&original, &actual, NormalAlignment::Same, 2).unwrap();
            worst[0] = worst[0].max(report.position_gap_mm);
            worst[1] = worst[1].max(report.normal_angle_deg.unwrap());
            worst[2] = worst[2].max(report.shape_operator_gap.unwrap());
            for du in 0..=2 {
                for dv in 0..=2 - du {
                    for k in 0..3 {
                        assert!(
                            (actual[du][dv][k] - original[du][dv][k] * scale.powi(dv as i32)).abs()
                                < 1e-10
                        );
                    }
                }
            }
        }
    }
    println!(
        "original 402 stations: gaps {worst:?}; normal lower {}",
        out.normal_lower_bound
    );
    assert!(worst[0] < 1e-8 && worst[1] < 0.1 && worst[2] < 1e-7);
    assert_eq!((a, b), originals);
}
#[test]
fn refuses_bad_direction_scale_and_basis() {
    let a = source(false);
    let b = source(true);
    assert!(bridge_rational_g2(&a, &b, [0., 2.], [0., 0., 1.]).is_err());
    assert!(bridge_rational_g2(&a, &b, [2., 3.], [0., 0., -1.]).is_err());
    assert!(bridge_rational_g2(&b, &a, [2., 3.], [0., 0., 1.]).is_err());
    let (_, v) = b.axes();
    let incompatible = Surface::new(
        Axis::new(3, vec![-2., -2., -2., -2., 0.4, 4., 4., 4., 4.]).unwrap(),
        v.clone(),
        b.poles().to_vec(),
        b.weights().to_vec(),
    )
    .unwrap();
    assert!(bridge_rational_g2(&a, &incompatible, [2., 3.], [0., 0., 1.]).is_err());
    let collapsed = |s: &Surface| {
        Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            s.poles().iter().map(|p| [0., p[1], p[1] * 0.1]).collect(),
            s.weights().to_vec(),
        )
        .unwrap()
    };
    assert!(bridge_rational_g2(&collapsed(&a), &collapsed(&b), [2., 3.], [0., 0., 1.]).is_err());
}
