use witness_x::{
    genome::{capture_rational_feature, signature, transplant_rational_feature},
    nurbs::{Axis, Surface},
    refine::{insert_knot, Direction},
    Error, Point,
};

fn patch(ax: f64, ay: f64, width: f64, height: f64, domain: [[f64; 2]; 2]) -> Surface {
    let axis = |[a, b]: [f64; 2]| Axis::new(8, [vec![a; 9], vec![b; 9]].concat()).unwrap();
    let square = |i: usize| i as f64 * (i as f64 - 1.0) / 56.0 - i as f64 / 8.0 + 0.25;
    let mut poles = vec![];
    let mut weights = vec![];
    for j in 0..9 {
        for i in 0..9 {
            poles.push([
                width * (i as f64 / 8.0 - 0.5),
                height * (j as f64 / 8.0 - 0.5),
                ax * width * width * square(i) + ay * height * height * square(j),
            ]);
            weights.push(
                1.0 - 0.04 * ((i as f64 - 4.0) / 4.0).powi(2)
                    - 0.03 * ((j as f64 - 4.0) / 4.0).powi(2),
            );
        }
    }
    Surface::new(axis(domain[0]), axis(domain[1]), poles, weights).unwrap()
}

fn split(s: &Surface, knots: &[(Direction, f64)]) -> Surface {
    knots
        .iter()
        .fold(s.clone(), |s, &(d, k)| insert_knot(&s, d, k).unwrap())
}

fn with_poles(s: &Surface, poles: Vec<Point>) -> Surface {
    Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        poles,
        s.weights().to_vec(),
    )
    .unwrap()
}

fn binom8(i: usize) -> f64 {
    [1., 8., 28., 56., 70., 56., 28., 8., 1.][i]
}

fn denom(s: &Surface, u: f64, v: f64) -> f64 {
    // Independent original single-span denominator, no candidate/model basis calls.
    let b = |t: f64, i: usize| binom8(i) * t.powi(i as i32) * (1.0 - t).powi((8 - i) as i32);
    (0..9)
        .flat_map(|j| (0..9).map(move |i| s.weights()[j * 9 + i] * b(u, i) * b(v, j)))
        .sum()
}

fn jet(s: &Surface, u: f64, v: f64) -> witness_x::Jet {
    let [a, b] = s.axes().0.domain();
    let [c, d] = s.axes().1.domain();
    s.jet(a + (b - a) * u, c + (d - c) * v).unwrap()
}

fn near(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} vs {b}, tol {tol}");
}

#[test]
fn actual_rational_multispan_feature_transplants_between_different_partitions() {
    let src = patch(0.08, 0.12, 5.0, 4.0, [[0.0, 1.0]; 2]);
    let mut edited = src.poles().to_vec();
    edited[40][2] += 0.9 / src.weights()[40];
    let src_edit = with_poles(&src, edited);
    // Donor and shaped donor are independently refined from different actual
    // original single-span geometries; no candidate API generated donor edit.
    let knots = [
        (Direction::U, 0.27),
        (Direction::U, 0.71),
        (Direction::V, 0.4),
    ];
    let donor = split(&src, &knots);
    let donor_edit = split(&src_edit, &knots);
    assert_ne!(donor.axes().0.pole_count(), 9);
    let feature = capture_rational_feature(&donor, &donor_edit).unwrap();
    let initial_dst = patch(-0.05, 0.17, 8.0, 5.0, [[-2., 4.], [2., 6.]]);
    let weights = (0..81)
        .map(|i| {
            1.0 - 0.025 * ((i % 9) as f64 - 4.).powi(2) / 16.
                - 0.055 * ((i / 9) as f64 - 4.).powi(2) / 16.
        })
        .collect();
    let original_dst = Surface::new(
        initial_dst.axes().0.clone(),
        initial_dst.axes().1.clone(),
        initial_dst.poles().to_vec(),
        weights,
    )
    .unwrap();
    let dst = split(
        &original_dst,
        &[
            (Direction::U, 1.1),
            (Direction::V, 3.2),
            (Direction::V, 4.9),
        ],
    );
    let rotated = with_poles(
        &dst,
        dst.poles()
            .iter()
            .map(|p| [p[2] + 8., p[0] - 3., p[1] + 4.])
            .collect(),
    );
    let source_peak = 0.9 * (70.0_f64 / 256.).powi(2) / denom(&src, 0.5, 0.5);
    near(
        feature.normalized_center_displacement(),
        source_peak / signature(&donor).unwrap().length_mm,
        1e-11,
    );
    let result =
        transplant_rational_feature(&feature, &rotated, 0.4, &[[0., 0.72], [0.33, 1.]]).unwrap();
    let candidate = &result.surface;
    assert_eq!(candidate.axes(), rotated.axes());
    assert_eq!(candidate.weights(), rotated.weights());
    let peak =
        source_peak * signature(&rotated).unwrap().length_mm / signature(&donor).unwrap().length_mm;
    let alpha = peak * denom(&original_dst, 0.5, 0.5) / (70.0_f64 / 256.).powi(2);
    near(result.center_displacement_mm, peak, 1e-10);
    let mut max_position = 0.0_f64;
    let mut max_boundary = 0.0_f64;
    for j in 0..=20 {
        for i in 0..=20 {
            let u = i as f64 / 20.;
            let v = j as f64 / 20.;
            let a = jet(&rotated, u, v);
            let b = jet(candidate, u, v);
            let beta = binom8(4).powi(2) * (u * (1. - u) * v * (1. - v)).powi(4);
            let expected = alpha * beta / denom(&original_dst, u, v);
            max_position = max_position.max((b[0][0][0] - a[0][0][0] - expected).abs());
            near(b[0][0][1], a[0][0][1], 1e-11);
            near(b[0][0][2], a[0][0][2], 1e-11);
            if i == 0 || i == 20 || j == 0 || j == 20 {
                for (du, row) in a.iter().enumerate() {
                    for (dv, p) in row.iter().enumerate().take(4 - du) {
                        for (x, y) in p.iter().zip(b[du][dv]) {
                            max_boundary = max_boundary.max((x - y).abs());
                        }
                    }
                }
            }
        }
    }
    assert!(max_position < 1e-10);
    assert!(max_boundary < 1e-9);
    assert!(result.projected_jacobian_lower_bound > 0.);
    assert!(result.displacement_upper_bound_mm >= peak);
    assert!(result.displacement_upper_bound_mm <= 0.4);
    println!("actual rational peak {peak:.12e} mm, analytic pos {max_position:.3e} mm, original boundary jets {max_boundary:.3e}, whole projected jacobian {:.8e}, movement bound {:.12e} mm, coeff residual {:.3e}",
    result.projected_jacobian_lower_bound,result.displacement_upper_bound_mm,result.homogeneous_residual_mm);
    let before = signature(&rotated).unwrap();
    let after = signature(candidate).unwrap();
    assert!(
        (before.stations[40].normalized_principal[0] - after.stations[40].normalized_principal[0])
            .abs()
            > 0.01
    );
}
#[test]
fn rational_transfer_refuses_incompatible_or_folded_profiles() {
    let src = patch(0.08, 0.12, 5., 4., [[0., 1.]; 2]);
    let mut edit = src.poles().to_vec();
    edit[40][2] += 0.9 / src.weights()[40];
    let changed = with_poles(&src, edit.clone());
    let f = capture_rational_feature(&src, &changed).unwrap();
    let original = src.clone();
    assert_eq!(
        transplant_rational_feature(&f, &src, 0.001, &[]).unwrap_err(),
        Error::ConstraintViolation
    );
    assert_eq!(
        transplant_rational_feature(&f, &src, 1., &[[0.1, 0.9]]).unwrap_err(),
        Error::ConstraintViolation
    );
    assert_eq!(src, original);
    edit[39][2] += 0.01;
    assert!(capture_rational_feature(&src, &with_poles(&src, edit)).is_err());
    let mut tangential = src.poles().to_vec();
    tangential[40][0] += 0.2;
    assert!(capture_rational_feature(&src, &with_poles(&src, tangential)).is_err());
    let bad = with_poles(
        &src,
        src.poles()
            .iter()
            .enumerate()
            .map(|(i, p)| {
                if i % 9 == 2 {
                    [p[0] - 8., p[1], p[2]]
                } else {
                    *p
                }
            })
            .collect(),
    );
    assert!(transplant_rational_feature(&f, &bad, 1., &[]).is_err());
    let twice = split(&src, &[(Direction::U, 0.5); 6]);
    assert!(transplant_rational_feature(&f, &twice, 1., &[]).is_err());
    let mut weights = src.weights().to_vec();
    weights[40] = 1e-11;
    let unstable = Surface::new(
        src.axes().0.clone(),
        src.axes().1.clone(),
        src.poles().to_vec(),
        weights,
    )
    .unwrap();
    assert!(transplant_rational_feature(&f, &unstable, 1., &[]).is_err());
}
