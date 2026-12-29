use witness_x::{
    boundary::{fit_projected_surface_guides, GuideFitError, GuideOptions},
    nurbs::{Axis, IsoCurve, Surface},
};
fn axis(d: usize, lo: f64, hi: f64) -> Axis {
    Axis::new(
        d,
        vec![lo; d + 1].into_iter().chain(vec![hi; d + 1]).collect(),
    )
    .unwrap()
}
fn seed(bow: f64) -> Surface {
    let ps = (0..4)
        .flat_map(|j| {
            (0..4).map(move |i| {
                [
                    10. * i as f64 / 3.,
                    12. * j as f64 / 3.,
                    if i == 1 && j == 2 { bow } else { 0. },
                ]
            })
        })
        .collect();
    Surface::new(axis(3, -2., 2.), axis(3, 10., 30.), ps, vec![1.; 16]).unwrap()
}
fn gap(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y).powi(2))
        .sum::<f64>()
        .sqrt()
}
fn choose(n: usize, k: usize) -> f64 {
    (0..k.min(n - k)).fold(1., |a, i| a * (n - i) as f64 / (i + 1) as f64)
}
fn mul(a: &[f64], b: &[f64]) -> Vec<f64> {
    let p = a.len() - 1;
    let q = b.len() - 1;
    let mut out = vec![0.; p + q + 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            out[i + j] += x * y * choose(p, i) * choose(q, j) / choose(p + q, i + j);
        }
    }
    out
}
/// Rational degree-four curve obtained independently by restricting the
/// polynomial height 6*u*(1-u)*v*(1-v) along a rational degree-one UV path.
fn lifted_rational_line() -> IsoCurve {
    let w = [1., 0.7];
    let u = [0.15, 0.85 * 0.7];
    let v = [0.2, 0.75 * 0.7];
    let w2 = mul(&w, &w);
    let w3 = mul(&w2, &w);
    let w4 = mul(&w3, &w);
    let x = mul(&u, &w3);
    let y = mul(&v, &w3);
    let cu = [w[0] - u[0], w[1] - u[1]];
    let cv = [w[0] - v[0], w[1] - v[1]];
    let z = mul(&mul(&u, &cu), &mul(&v, &cv));
    let poles = (0..5)
        .map(|i| [10. * x[i] / w4[i], 12. * y[i] / w4[i], 6. * z[i] / w4[i]])
        .collect();
    IsoCurve::new(axis(4, 4., 7.), poles, w4).unwrap()
}
fn check_curve(before: &Surface, curve: &IsoCurve, closed: bool) {
    let fit = fit_projected_surface_guides(before, &[curve], [0., 0., 1.], GuideOptions::default())
        .unwrap();
    let r = &fit.guides[0];
    assert_eq!(r.closed, closed);
    assert_eq!(r.uv_weights, curve.weights());
    assert!(r.min_composed_denominator > 0.);
    assert!(r.max_distance_bound_mm < 1e-8);
    assert!(r.max_sample_tangent_angle_deg < 1e-6);
    let uv_native = IsoCurve::new(
        curve.axis().clone(),
        r.uv_poles.iter().map(|p| [p[0], p[1], 0.]).collect(),
        r.uv_weights.clone(),
    )
    .unwrap();
    let [lo, hi] = curve.axis().domain();
    let mut moved = 0.0_f64;
    for k in 0..=64 {
        let t = lo + (hi - lo) * k as f64 / 64.;
        let [u, v, _] = uv_native.jet_ordered(t, 0).unwrap()[0];
        let c = curve.jet_ordered(t, 0).unwrap()[0];
        let got = fit.patch.surface.jet_ordered(u, v, 0).unwrap()[0][0];
        assert!(gap(got, c) < 1e-8);
        let old = before.jet_ordered(u, v, 0).unwrap()[0][0];
        moved = moved.max(gap(old, got));
    }
    assert!(moved > 1e-3, "must actually edit surface");
    for k in 0..=32 {
        let f = k as f64 / 32.;
        for [u, v] in [
            [-2., 10. + 20. * f],
            [2., 10. + 20. * f],
            [-2. + 4. * f, 10.],
            [-2. + 4. * f, 30.],
        ] {
            assert!(
                gap(
                    fit.patch.surface.jet_ordered(u, v, 0).unwrap()[0][0],
                    before.jet_ordered(u, v, 0).unwrap()[0][0]
                ) < 1e-8
            );
        }
    }
    assert!(fit.patch.projected_normal_lower_bound > 0.);
    println!("RATIONAL projected degree={} closed={} min_denominator={:.12e} bound_mm={:.12e} max_angle_deg={:.12e} actual_edit_mm={:.12e}",curve.axis().degree(),closed,r.min_composed_denominator,r.max_distance_bound_mm,r.max_sample_tangent_angle_deg,moved);
}
#[test]
fn rational_lifted_line_constrains_nonzero_height() {
    check_curve(&seed(0.), &lifted_rational_line(), false);
}
#[test]
fn rational_conic_and_closed_rational_loop_pull_bowed_support() {
    let conic = IsoCurve::new(
        axis(2, -7., -3.),
        vec![[3., 4., 0.], [6., 4., 0.], [6., 7., 0.]],
        vec![1., 0.5_f64.sqrt(), 1.],
    )
    .unwrap();
    check_curve(&seed(4.), &conic, false);
    let loop_curve = IsoCurve::new(
        axis(3, 2., 3.),
        vec![[3., 3., 0.], [8., 2., 0.], [3., 9., 0.], [3., 3., 0.]],
        vec![1., 0.8, 0.7, 1.],
    )
    .unwrap();
    check_curve(&seed(4.), &loop_curve, true);
}
#[test]
fn rational_infeasible_and_invalid_guides_refuse_without_fallback() {
    let input = seed(0.);
    let bad = IsoCurve::new(
        axis(1, 0., 1.),
        vec![[0., 2., 1.], [7., 8., 1.]],
        vec![1., 0.8],
    )
    .unwrap();
    assert!(matches!(
        fit_projected_surface_guides(&input, &[&bad], [0., 0., 1.], GuideOptions::default()),
        Err(GuideFitError::Solve { .. }) | Err(GuideFitError::Tolerance { .. })
    ));
    let outside = IsoCurve::new(
        axis(2, 0., 1.),
        vec![[3., 3., 0.], [-1., 5., 0.], [6., 7., 0.]],
        vec![1., 0.8, 1.],
    )
    .unwrap();
    assert!(matches!(
        fit_projected_surface_guides(&input, &[&outside], [0., 0., 1.], GuideOptions::default()),
        Err(GuideFitError::Unsupported { .. })
    ));
    let ill = IsoCurve::new(
        axis(1, 0., 1.),
        vec![[3., 3., 0.], [7., 8., 0.]],
        vec![1., 1e-4],
    )
    .unwrap();
    assert!(
        matches!(fit_projected_surface_guides(&input,&[&ill],[0.,0.,1.],GuideOptions::default()),Err(GuideFitError::Unsupported{feature,..}) if feature.contains("denominator"))
    );
    assert_eq!(input, seed(0.));
}
