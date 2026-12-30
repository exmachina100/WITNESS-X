use witness_x::{
    differential::{compare_ordered, NormalAlignment},
    g3_transition::bridge_rational_g3,
    nurbs::{Axis, Surface},
    refine::{insert_knot, Direction},
};

fn source(right: bool) -> Surface {
    let u = Axis::new(
        4,
        vec![-2.; 5]
            .into_iter()
            .chain([0.3])
            .chain(vec![4.; 5])
            .collect(),
    )
    .unwrap();
    let v = Axis::new(
        3,
        if right {
            vec![7., 7., 7., 7., 10., 10., 10., 10.]
        } else {
            vec![-3., -3., -3., -3., -1., -1., -1., -1.]
        },
    )
    .unwrap();
    let mut p = Vec::new();
    let mut w = Vec::new();
    for j in 0..4 {
        for i in 0..6 {
            let x = i as f64;
            let y = if right {
                2.0 + j as f64
            } else {
                -3.0 + j as f64
            };
            p.push([
                x,
                y,
                0.03 * x * x + 0.025 * y * y + 0.02 * x * y + 0.002 * y.powi(3),
            ]);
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
    assert!((a.weights()[18] / a.weights()[23] - b.weights()[0] / b.weights()[5]).abs() > 1e-5);
    let out = bridge_rational_g3(&a, &b, [2., 3.], [0., 0., 1.]).unwrap();
    assert!(out.normal_lower_bound > 0.0);
    assert!(out.matches_sources(&a, &b));
    assert!(!out.matches_sources(&b, &a));
    let mut worst = [0.0_f64; 4];
    let mut max_gradient: f64 = 0.;
    let mut jet_gap: f64 = 0.;
    for i in 0..=200 {
        let u = -2. + 6. * i as f64 / 200.;
        for (source, v, t, scale) in [(&a, -1., 0., 2.0_f64), (&b, 7., 1., 3.0_f64)] {
            let original = source.jet_ordered(u, v, 3).unwrap();
            let actual = out.surface.jet_ordered(u, t, 3).unwrap();
            max_gradient = max_gradient.max(
                witness_x::differential::analyze(&original)
                    .unwrap()
                    .curvature_gradient_norm,
            );
            let report = compare_ordered(&original, &actual, NormalAlignment::Same, 3).unwrap();
            worst[0] = worst[0].max(report.position_gap_mm);
            worst[1] = worst[1].max(report.normal_angle_deg.unwrap());
            worst[2] = worst[2].max(report.shape_operator_gap.unwrap());
            worst[3] = worst[3].max(report.curvature_gradient_gap.unwrap());
            for du in 0..=3 {
                for dv in 0..=3 - du {
                    for k in 0..3 {
                        let error =
                            (actual[du][dv][k] - original[du][dv][k] * scale.powi(dv as i32)).abs();
                        jet_gap = jet_gap.max(error);
                        assert!(error < 1e-10);
                    }
                }
            }
        }
    }
    println!(
        "original 402 stations: gaps {worst:?}; normal lower {}, coefficient pairs {}, source curvature gradient {max_gradient}, max chain jet {jet_gap}",
        out.normal_lower_bound, out.normal_pair_count
    );
    assert!(worst[0] < 1e-8 && worst[1] < 0.1 && worst[2] < 1e-7 && worst[3] < 1e-8);
    assert!(max_gradient > 1e-5);
    assert_eq!(out.normal_pair_count, 30240);
    assert_eq!((a, b), originals);
}
#[test]
fn refuses_bad_direction_scale_and_basis() {
    let a = source(false);
    let b = source(true);
    assert!(bridge_rational_g3(&a, &b, [0., 2.], [0., 0., 1.]).is_err());
    assert!(bridge_rational_g3(&a, &b, [2., 3.], [0., 0., -1.]).is_err());
    assert!(bridge_rational_g3(&b, &a, [2., 3.], [0., 0., 1.]).is_err());
    // Large scale with a nonstationary denominator causes a negative right control weight.
    assert!(bridge_rational_g3(&a, &b, [2., 1000.], [0., 0., 1.]).is_err());
    // Both axes are now compatible but the repeated knot no longer guarantees C3.
    let a_c2 = insert_knot(&a, Direction::U, 0.3).unwrap();
    let b_c2 = insert_knot(&b, Direction::U, 0.3).unwrap();
    assert!(bridge_rational_g3(&a_c2, &b_c2, [2., 3.], [0., 0., 1.]).is_err());
    let (_, v) = b.axes();
    let incompatible = Surface::new(
        Axis::new(4, vec![-2., -2., -2., -2., -2., 0.4, 4., 4., 4., 4., 4.]).unwrap(),
        v.clone(),
        b.poles().to_vec(),
        b.weights().to_vec(),
    )
    .unwrap();
    assert!(bridge_rational_g3(&a, &incompatible, [2., 3.], [0., 0., 1.]).is_err());
    let collapsed = |s: &Surface| {
        Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            s.poles().iter().map(|p| [0., p[1], p[1] * 0.1]).collect(),
            s.weights().to_vec(),
        )
        .unwrap()
    };
    assert!(bridge_rational_g3(&collapsed(&a), &collapsed(&b), [2., 3.], [0., 0., 1.]).is_err());
}

#[test]
fn reversed_original_along_chart_preserves_third_order() {
    fn reverse_u(s: &Surface) -> Surface {
        let (u, v) = s.axes();
        let [lo, hi] = u.domain();
        let rev = Axis::new(
            u.degree(),
            u.knots().iter().rev().map(|t| lo + hi - t).collect(),
        )
        .unwrap();
        let n = u.pole_count();
        Surface::new(
            rev,
            v.clone(),
            s.poles()
                .chunks_exact(n)
                .flat_map(|r| r.iter().rev().copied())
                .collect(),
            s.weights()
                .chunks_exact(n)
                .flat_map(|r| r.iter().rev().copied())
                .collect(),
        )
        .unwrap()
    }
    let a = reverse_u(&source(false));
    let b = reverse_u(&source(true));
    let out = bridge_rational_g3(&a, &b, [2., 3.], [0., 0., -1.]).unwrap();
    assert!(out.matches_sources(&a, &b));
    let mut max_gap = 0.0_f64;
    for k in 0..=120 {
        let u = -2. + 6. * k as f64 / 120.;
        for (src, v, t, scale) in [(&a, -1., 0., 2.0_f64), (&b, 7., 1., 3.0_f64)] {
            let orig = src.jet_ordered(u, v, 3).unwrap();
            let actual = out.surface.jet_ordered(u, t, 3).unwrap();
            let report = compare_ordered(&orig, &actual, NormalAlignment::Same, 3).unwrap();
            assert!(report.position_gap_mm < 1e-8);
            assert!(report.normal_angle_deg.unwrap() < 0.1);
            assert!(report.shape_operator_gap.unwrap() < 1e-7);
            max_gap = max_gap.max(report.curvature_gradient_gap.unwrap());
            for (du, row) in actual.iter().enumerate() {
                for (dv, p) in row.iter().enumerate().take(4 - du) {
                    for (component, value) in p.iter().enumerate() {
                        assert!(
                            (value - orig[du][dv][component] * scale.powi(dv as i32)).abs() < 1e-10
                        );
                    }
                }
            }
        }
    }
    assert!(max_gap < 1e-8);
    println!("reversed original 242 stations: max gradient gap {max_gap:e}");
}
