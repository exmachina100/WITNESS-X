use witness_x::{
    emotional_geometry::solve_center_character,
    nurbs::{Axis, Surface},
    Error, Point,
};
fn graph(rotated: bool, folded: bool, weights: Vec<f64>) -> Surface {
    let u = Axis::new(10, [vec![-2.; 11], vec![4.; 11]].concat()).unwrap();
    let v = Axis::new(10, [vec![3.; 11], vec![5.; 11]].concat()).unwrap();
    let q = |i: usize| i as f64 * (i as f64 - 1.) / 90. - i as f64 / 10. + 0.25;
    let mut poles = vec![];
    for j in 0..11 {
        for i in 0..11 {
            let p = [
                4. * i as f64 / 10. + if folded { 8. * q(i) } else { 0. },
                3. * j as f64 / 10.,
                0.4 * q(i) - 0.3 * q(j),
            ];
            poles.push(if rotated {
                [p[2] + 8., p[0] - 3., p[1] + 4.]
            } else {
                p
            });
        }
    }
    Surface::new(u, v, poles, weights).unwrap()
}
fn gap(a: Point, b: Point) -> f64 {
    a.into_iter()
        .zip(b)
        .map(|(x, y)| (x - y).abs())
        .fold(0., f64::max)
}
fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(a, b)| a * b).sum()
}
fn b(t: f64) -> f64 {
    (4. * t * (1. - t)).powi(4)
}
fn emit(case: usize, stage: &str, s: &Surface) {
    println!(
        "CHARACTER_AXES {case} {stage} {} {} {:?} {:?}",
        s.axes().0.degree(),
        s.axes().1.degree(),
        s.axes().0.knots(),
        s.axes().1.knots()
    );
    for (i, (p, w)) in s.poles().iter().zip(s.weights()).enumerate() {
        println!(
            "CHARACTER_POLE {case} {stage} {i} {:.17e} {:.17e} {:.17e} {:.17e}",
            p[0], p[1], p[2], w
        );
    }
}
#[test]
fn two_directional_curvatures_with_exact_center_and_complete_perimeter_three_jets() {
    for (case, (rotated, target)) in [(false, [0.12, -0.16]), (true, [-0.06, 0.09])]
        .into_iter()
        .enumerate()
    {
        let original = graph(rotated, false, vec![1.; 121]);
        let before = original.clone();
        let result = solve_center_character(&original, target, 3.).unwrap();
        let actual = &result.surface;
        assert_eq!(original, before);
        assert_eq!(actual.axes(), original.axes());
        assert_eq!(actual.weights(), original.weights());
        let n = if rotated { [1., 0., 0.] } else { [0., 0., 1.] };
        let x = (target[0] - 0.05) * 16. / 2.;
        let y = (target[1] + 0.6 / 9.) * 9. / 2.;
        let mut sample_gap = 0.0_f64;
        let mut perimeter = 0.0_f64;
        for j in 0..=16 {
            for i in 0..=16 {
                let u = i as f64 / 16.;
                let v = j as f64 / 16.;
                let base = original.jet(-2. + 6. * u, 3. + 2. * v).unwrap()[0][0];
                let z = b(u) * b(v) * (x * (u - 0.5).powi(2) + y * (v - 0.5).powi(2));
                let expected = std::array::from_fn(|k| base[k] + n[k] * z);
                sample_gap = sample_gap.max(gap(
                    expected,
                    actual.jet(-2. + 6. * u, 3. + 2. * v).unwrap()[0][0],
                ));
            }
        }
        assert!(sample_gap < 1e-8);
        let old = original.jet(1., 4.).unwrap();
        let new = actual.jet(1., 4.).unwrap();
        for (i, j) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
            assert!(gap(old[i][j], new[i][j]) < 1e-8);
        }
        let ku = dot(new[2][0], n) / dot(new[1][0], new[1][0]);
        let kv = dot(new[0][2], n) / dot(new[0][1], new[0][1]);
        assert!((ku - target[0]).abs() < 1e-8);
        assert!((kv - target[1]).abs() < 1e-8);
        for i in 0..=16 {
            let t = i as f64 / 16.;
            for (u, v) in [
                (-2., 3. + 2. * t),
                (4., 3. + 2. * t),
                (-2. + 6. * t, 3.),
                (-2. + 6. * t, 5.),
            ] {
                let a = original.jet(u, v).unwrap();
                let b = actual.jet(u, v).unwrap();
                for i in 0..=3 {
                    for j in 0..=3 - i {
                        perimeter = perimeter.max(gap(a[i][j], b[i][j]));
                    }
                }
            }
        }
        assert!(perimeter < 1e-8);
        for j in 0..11 {
            for i in 0..11 {
                if !(4..=6).contains(&i) || !(4..=6).contains(&j) {
                    assert_eq!(actual.poles()[j * 11 + i], original.poles()[j * 11 + i]);
                }
            }
        }
        assert!(result.projected_normal_lower_bound > 0.);
        assert!(result.max_pole_motion_mm <= 3.);
        assert!((result.achieved_curvatures_per_mm[0] - target[0]).abs() < 1e-8);
        assert!((result.achieved_curvatures_per_mm[1] - target[1]).abs() < 1e-8);
        println!("CHARACTER_CASE {case} target_u={} target_v={} actual_u={ku:.17e} actual_v={kv:.17e} sample={sample_gap:.17e} perimeter={perimeter:.17e} projected={} pole_motion={}",target[0],target[1],result.projected_normal_lower_bound,result.max_pole_motion_mm);
        emit(case, "original", &original);
        emit(case, "actual", actual);
    }
}
#[test]
fn unsupported_fold_nonfinite_and_overbudget_refused_without_mutation() {
    let s = graph(false, false, vec![1.; 121]);
    let old = s.clone();
    assert!(matches!(
        solve_center_character(&s, [f64::NAN, 0.], 1.),
        Err(Error::InvalidInput)
    ));
    assert!(matches!(
        solve_center_character(&s, [10., -10.], 0.001),
        Err(Error::ConstraintViolation)
    ));
    assert!(matches!(
        solve_center_character(&s, [0., 0.], 0.),
        Err(Error::InvalidInput)
    ));
    assert_eq!(s, old);
    let mut w = vec![1.; 121];
    w[60] = 0.9;
    assert!(matches!(
        solve_center_character(&graph(false, false, w), [0.1, -0.1], 3.),
        Err(Error::InvalidInput)
    ));
    let folded = graph(false, true, vec![1.; 121]);
    assert!(matches!(
        solve_center_character(&folded, [0.1, -0.1], 3.),
        Err(Error::ConstraintViolation | Error::Singular)
    ));
}

#[test]
fn outward_motion_bound_contains_exact_stored_dyadic_norm_at_budget_boundary() {
    let original = graph(false, false, vec![1.; 121]);
    // Proper rigid rotation with all nonzero components of the new normal.
    let poles = original
        .poles()
        .iter()
        .map(|&[x, y, z]| {
            [
                8. + (2. * x - 2. * y + z) / 3.,
                8. + (2. * x + y - 2. * z) / 3.,
                8. + (x + 2. * y + 2. * z) / 3.,
            ]
        })
        .collect();
    let (u, v) = original.axes();
    let s = Surface::new(u.clone(), v.clone(), poles, vec![1.; 121]).unwrap();
    // All represented coordinates and tested positive budgets here are exact
    // on a 2^-57 lattice; the integer squared sums fit in unsigned 128 bits.
    let dyadic = |v: f64| -> i128 {
        let scaled = v * 2_f64.powi(57);
        let i = scaled as i128;
        assert_eq!(i as f64, scaled);
        i
    };
    let mut underbudget_refusals = 0;
    for i in 0..32 {
        let target = [0.11 + i as f64 * 0.001, -0.17];
        let p = solve_center_character(&s, target, 3.).unwrap();
        let squared = p
            .surface
            .poles()
            .iter()
            .zip(s.poles())
            .map(|(a, b)| {
                (0..3)
                    .map(|k| (dyadic(a[k]) - dyadic(b[k])).unsigned_abs().pow(2))
                    .sum::<u128>()
            })
            .max()
            .unwrap();
        assert!(
            dyadic(p.max_pole_motion_mm).unsigned_abs().pow(2) >= squared,
            "reported motion understates exact stored dyadic norm at case {i}: {}",
            p.max_pole_motion_mm
        );
        println!("CHARACTER_MOTION_BOUND {i} {:.17e}", p.max_pole_motion_mm);
        for (j, (a, b)) in p.surface.poles().iter().zip(s.poles()).enumerate() {
            if a != b {
                println!(
                    "CHARACTER_MOTION_POLE {i} {j} {:.17e} {:.17e} {:.17e} {:.17e} {:.17e} {:.17e}",
                    a[0], a[1], a[2], b[0], b[1], b[2]
                );
            }
        }
        let below = p.max_pole_motion_mm.next_down();
        if matches!(
            solve_center_character(&s, target, below),
            Err(Error::ConstraintViolation)
        ) {
            underbudget_refusals += 1;
        }
        assert!(solve_center_character(&s, target, p.max_pole_motion_mm).is_ok());
    }
    assert_eq!(underbudget_refusals, 32);
}

#[test]
fn unrepresentable_native_midpoint_uses_true_normalized_chart_center() {
    use witness_x::differential::analyze;
    let axis = |a, b| Axis::new(10, [vec![a; 11], vec![b; 11]].concat()).unwrap();
    let a = 1e16;
    let b = a + 2.;
    assert_eq!(a + 0.5 * (b - a), a);
    let poles = (0..11)
        .flat_map(|j| {
            (0..11).map(move |i| {
                let i = i as f64;
                [10. * i, 6. * j as f64, i * (i - 1.) * (i - 2.) / 6.]
            })
        })
        .collect::<Vec<_>>();
    let native = Surface::new(axis(a, b), axis(-3., 5.), poles.clone(), vec![1.; 121]).unwrap();
    let normalized = |s: &Surface| {
        Surface::new(
            axis(0., 1.),
            axis(0., 1.),
            s.poles().to_vec(),
            s.weights().to_vec(),
        )
        .unwrap()
    };
    let curv = |s: &Surface| {
        let jet = normalized(s).jet(0.5, 0.5).unwrap();
        let n = analyze(&jet).unwrap().normal;
        dot(jet[2][0], n) / dot(jet[1][0], jet[1][0])
    };
    let old = curv(&native);
    assert!(old > 0.01);
    // A small true-center change should be admitted, even though the native
    // parameter midpoint is not itself representable as binary64.
    let target = old * 0.99;
    let p = solve_center_character(&native, [target, 0.], 100.).unwrap();
    assert_eq!(p.surface.axes(), native.axes());
    let actual = curv(&p.surface);
    assert!(
        (actual - target).abs() < 1e-8,
        "true normalized center curvature {actual}, requested {target}, native reported {}",
        p.achieved_curvatures_per_mm[0]
    );
    assert!((p.achieved_curvatures_per_mm[0] - actual).abs() < 1e-8);
    println!("CHARACTER_CASE 2 target_u={target:.17e} target_v=0 actual_u={actual:.17e} actual_v=0 projected={} pole_motion={}",p.projected_normal_lower_bound,p.max_pole_motion_mm);
    emit(2, "original", &native);
    emit(2, "actual", &p.surface);
    // A zero-curvature request must either solve at the true center or
    // explicitly refuse, not incorrectly report the rounded native endpoint.
    if let Ok(zero) = solve_center_character(&native, [0., 0.], 100.) {
        assert!(curv(&zero.surface).abs() < 1e-8);
    }

    let before = normalized(&native).jet(0.5, 0.5).unwrap();
    let after = normalized(&p.surface).jet(0.5, 0.5).unwrap();
    for (i, j) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
        assert!(gap(before[i][j], after[i][j]) < 1e-8);
    }
}
