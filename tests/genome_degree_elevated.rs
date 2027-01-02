use witness_x::{
    genome::{
        capture_degree_elevated_rational_feature, capture_rational_feature, signature,
        transplant_degree_elevated_rational_feature, transplant_rational_feature,
    },
    nurbs::{Axis, Surface},
    refine::{insert_knot, Direction},
    Error, Point,
};

fn choose(n: usize, k: usize) -> f64 {
    if k > n {
        return 0.;
    }
    (0..k).fold(1., |a, i| a * (n - i) as f64 / (i + 1) as f64)
}
fn patch(
    degrees: [usize; 2],
    axes: [f64; 2],
    dimensions: [f64; 2],
    domain: [[f64; 2]; 2],
) -> Surface {
    let [p, q] = degrees;
    let native = |d: usize, [a, b]: [f64; 2]| {
        Axis::new(d, [vec![a; d + 1], vec![b; d + 1]].concat()).unwrap()
    };
    let square = |i: usize, d: usize| {
        i as f64 * (i as f64 - 1.) / (d * (d - 1)) as f64 - i as f64 / d as f64 + 0.25
    };
    let mut points = vec![];
    let mut weights = vec![];
    for j in 0..=q {
        for i in 0..=p {
            points.push([
                dimensions[0] * (i as f64 / p as f64 - 0.5),
                dimensions[1] * (j as f64 / q as f64 - 0.5),
                axes[0] * dimensions[0].powi(2) * square(i, p)
                    + axes[1] * dimensions[1].powi(2) * square(j, q),
            ]);
            weights.push(
                1. - 0.025 * (2. * i as f64 / p as f64 - 1.).powi(2)
                    - 0.035 * (2. * j as f64 / q as f64 - 1.).powi(2),
            );
        }
    }
    Surface::new(native(p, domain[0]), native(q, domain[1]), points, weights).unwrap()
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
fn split(s: &Surface, knots: &[(Direction, f64)]) -> Surface {
    knots
        .iter()
        .fold(s.clone(), |a, &(d, t)| insert_knot(&a, d, t).unwrap())
}
// Independent closed form elevated polynomial coefficient, not kernel API.
fn elevated(p: usize, i: usize) -> f64 {
    if i < 4 || i > p - 4 {
        0.
    } else {
        70. * choose(p - 8, i - 4) / choose(p, i)
    }
}
fn donor_edit(s: &Surface, alpha: f64) -> Surface {
    let (u, v) = s.axes();
    let (p, q) = (u.degree(), v.degree());
    let mut poles = s.poles().to_vec();
    for j in 0..=q {
        for i in 0..=p {
            let k = j * (p + 1) + i;
            poles[k][2] += alpha * elevated(p, i) * elevated(q, j) / s.weights()[k];
        }
    }
    with_poles(s, poles)
}
fn denom(s: &Surface, u: f64, v: f64) -> f64 {
    let (p, q) = (s.axes().0.degree(), s.axes().1.degree());
    let b = |t: f64, d: usize, i: usize| {
        choose(d, i) * t.powi(i as i32) * (1. - t).powi((d - i) as i32)
    };
    (0..=q)
        .flat_map(|j| (0..=p).map(move |i| s.weights()[j * (p + 1) + i] * b(u, p, i) * b(v, q, j)))
        .sum()
}
fn jet(s: &Surface, u: f64, v: f64) -> witness_x::Jet {
    let [a, b] = s.axes().0.domain();
    let [c, d] = s.axes().1.domain();
    s.jet(a + (b - a) * u, c + (d - c) * v).unwrap()
}
fn near(a: f64, b: f64, eps: f64) {
    assert!((a - b).abs() <= eps, "{a} vs {b}, eps {eps}");
}
const PEAK: f64 = (70. / 256.) * (70. / 256.);

#[test]
fn exact_same_feature_between_asymmetric_native_degrees_and_partitions() {
    let ds = patch([9, 10], [0.08, 0.12], [5., 4.], [[0., 1.]; 2]);
    let edited = donor_edit(&ds, 0.9);
    let dk = [
        (Direction::U, 0.27),
        (Direction::U, 0.71),
        (Direction::V, 0.4),
    ];
    let donor = split(&ds, &dk);
    let changed = split(&edited, &dk);
    assert!(capture_rational_feature(&donor, &changed).is_err());
    let feature = capture_degree_elevated_rational_feature(&donor, &changed).unwrap();
    println!("GENOME_ELEVATED_DONOR {{\"degrees\":[9,10],\"knots_u\":{:?},\"knots_v\":{:?},\"weights\":{:?},\"before\":{:?},\"after\":{:?},\"relative\":{:.17e},\"length\":{:.17e}}}",donor.axes().0.knots(),donor.axes().1.knots(),donor.weights(),donor.poles(),changed.poles(),feature.normalized_center_displacement(),feature.source_length_mm());
    let src_peak = 0.9 * PEAK / denom(&ds, 0.5, 0.5);
    near(
        feature.normalized_center_displacement(),
        src_peak / signature(&donor).unwrap().length_mm,
        1e-11,
    );
    let original = patch([12, 8], [-0.05, 0.17], [8., 5.], [[-2., 4.], [2., 6.]]);
    let dst = split(
        &original,
        &[
            (Direction::U, 1.1),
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
    assert!(transplant_rational_feature(&feature, &rotated, 0.5, &[]).is_err());
    let result = transplant_degree_elevated_rational_feature(
        &feature,
        &rotated,
        0.5,
        &[[0., 0.72], [0.33, 1.]],
    )
    .unwrap();
    let after = &result.surface;
    assert_eq!(after.axes(), rotated.axes());
    assert_eq!(after.weights(), rotated.weights());
    let peak =
        src_peak * signature(&rotated).unwrap().length_mm / signature(&donor).unwrap().length_mm;
    let alpha = peak * denom(&original, 0.5, 0.5) / PEAK;
    near(result.center_displacement_mm, peak, 1e-10);
    let mut max_pos = 0.0f64;
    let mut max_perimeter = 0.0f64;
    for j in 0..=20 {
        for i in 0..=20 {
            let u = i as f64 / 20.;
            let v = j as f64 / 20.;
            let a = jet(&rotated, u, v);
            let b = jet(after, u, v);
            let beta = 4900. * (u * (1. - u) * v * (1. - v)).powi(4);
            let expected = alpha * beta / denom(&original, u, v);
            max_pos = max_pos.max((b[0][0][0] - a[0][0][0] - expected).abs());
            near(b[0][0][1], a[0][0][1], 1e-11);
            near(b[0][0][2], a[0][0][2], 1e-11);
            if i == 0 || i == 20 || j == 0 || j == 20 {
                for (du, row) in a.iter().enumerate() {
                    for (dv, p) in row.iter().enumerate().take(4 - du) {
                        for (x, y) in p.iter().zip(b[du][dv]) {
                            max_perimeter = max_perimeter.max((x - y).abs());
                        }
                    }
                }
            }
        }
    }
    assert!(max_pos < 1e-10);
    assert_eq!(max_perimeter, 0.);
    assert!(result.projected_jacobian_lower_bound > 0.);
    assert!(
        result.displacement_upper_bound_mm >= peak && result.displacement_upper_bound_mm <= 0.5
    );
    let nu = rotated.axes().0.pole_count();
    let nv = rotated.axes().1.pole_count();
    for j in 0..nv {
        for i in 0..nu {
            if i < 4 || j < 4 || i >= nu - 4 || j >= nv - 4 {
                assert_eq!(after.poles()[j * nu + i], rotated.poles()[j * nu + i]);
            }
        }
    }
    println!("GENOME_ELEVATED {{\"degrees\":[12,8],\"knots_u\":{:?},\"knots_v\":{:?},\"weights\":{:?},\"before\":{:?},\"after\":{:?},\"alpha_reference\":{alpha:.17e},\"peak\":{peak:.17e},\"displacement_bound\":{:.17e},\"homogeneous_residual\":{:.17e},\"jacobian\":{:.17e},\"max_position\":{max_pos:.17e},\"max_boundary\":{max_perimeter:.17e}}}",after.axes().0.knots(),after.axes().1.knots(),after.weights(),rotated.poles(),after.poles(),result.displacement_upper_bound_mm,result.homogeneous_residual_mm,result.projected_jacobian_lower_bound);
}

#[test]
fn elevated_profile_refuses_without_widening_original_apis() {
    let src = patch([9, 10], [0.08, 0.12], [5., 4.], [[0., 1.]; 2]);
    let edit = donor_edit(&src, -0.9);
    let f = capture_degree_elevated_rational_feature(&src, &edit).unwrap();
    assert!(f.normalized_center_displacement() < 0.);
    let original = src.clone();
    assert_eq!(
        transplant_degree_elevated_rational_feature(&f, &src, 0.001, &[]).unwrap_err(),
        Error::ConstraintViolation
    );
    assert_eq!(
        transplant_degree_elevated_rational_feature(&f, &src, 1., &[[0.1, 0.9]]).unwrap_err(),
        Error::ConstraintViolation
    );
    assert_eq!(src, original);
    let mut wrong = edit.poles().to_vec();
    wrong[4 * (9 + 1) + 4][0] += 0.02;
    assert!(capture_degree_elevated_rational_feature(&src, &with_poles(&src, wrong)).is_err());
    let too_low = patch([7, 10], [0.08, 0.12], [5., 4.], [[0., 1.]; 2]);
    assert_eq!(
        transplant_degree_elevated_rational_feature(&f, &too_low, 1., &[]).unwrap_err(),
        Error::InvalidInput
    );
    let bad_knot = split(&src, &[(Direction::U, 0.5); 6]);
    assert!(transplant_degree_elevated_rational_feature(&f, &bad_knot, 1., &[]).is_err());
    let mut weights = src.weights().to_vec();
    weights[44] = 1e-11;
    let bad = Surface::new(
        src.axes().0.clone(),
        src.axes().1.clone(),
        src.poles().to_vec(),
        weights,
    )
    .unwrap();
    assert!(transplant_degree_elevated_rational_feature(&f, &bad, 1., &[]).is_err());
    let old = patch([8, 8], [0.08, 0.12], [5., 4.], [[0., 1.]; 2]);
    let changed = donor_edit(&old, 0.9);
    let old_feature = capture_rational_feature(&old, &changed).unwrap();
    assert_eq!(
        capture_degree_elevated_rational_feature(&old, &changed).unwrap(),
        old_feature
    );
    assert_eq!(
        transplant_degree_elevated_rational_feature(&old_feature, &old, 0.5, &[]).unwrap(),
        transplant_rational_feature(&old_feature, &old, 0.5, &[]).unwrap()
    );
}

#[test]
fn signed_degree_eleven_and_mixed_legacy_transfer() {
    let donor = patch([8, 8], [0.03, 0.07], [5., 4.], [[0., 1.]; 2]);
    let edit = donor_edit(&donor, -0.65);
    let feature = capture_rational_feature(&donor, &edit).unwrap();
    let dst = patch([11, 11], [-0.06, 0.11], [6., 5.], [[-3., 2.], [1., 4.]]);
    let dst = split(&dst, &[(Direction::U, -1.5), (Direction::V, 2.1)]);
    let result =
        transplant_degree_elevated_rational_feature(&feature, &dst, 0.5, &[[1., 0.3]]).unwrap();
    assert!(result.center_displacement_mm < 0.);
    assert_eq!(result.surface.axes(), dst.axes());
    assert_eq!(result.surface.weights(), dst.weights());
    assert_eq!(
        transplant_rational_feature(&feature, &dst, 0.5, &[]).unwrap_err(),
        Error::InvalidInput
    );
    let recaptured = capture_degree_elevated_rational_feature(&dst, &result.surface).unwrap();
    near(
        recaptured.normalized_center_displacement(),
        feature.normalized_center_displacement(),
        1e-11,
    );
    near(
        result.center_displacement_mm,
        feature.normalized_center_displacement() * signature(&dst).unwrap().length_mm,
        1e-10,
    );
}
