use witness_x::{
    boundary::{
        fit_chart_surface_guides, fit_projected_surface_guides, ChartGuide, GuideFitError,
        GuideOptions, ProjectedChart, SurfaceGuide,
    },
    nurbs::{Axis, IsoCurve, Surface},
    refine::Direction,
};
fn bezier(d: usize, lo: f64, hi: f64) -> Axis {
    Axis::new(
        d,
        vec![lo; d + 1].into_iter().chain(vec![hi; d + 1]).collect(),
    )
    .unwrap()
}
fn seed(k: f64, bow: f64) -> Surface {
    let ps = (0..4)
        .flat_map(|j| {
            (0..4).map(move |i| {
                let u = i as f64 / 3.;
                let b = i as f64 * (3 - i) as f64 / 6.;
                [
                    10. * u,
                    12. * (j as f64 / 3. + k * b),
                    if i == 1 && j == 2 { bow } else { 0. },
                ]
            })
        })
        .collect();
    Surface::new(bezier(3, -2., 2.), bezier(3, 10., 30.), ps, vec![1.; 16]).unwrap()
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
/// Independently forward-compose H=6*u*(1-u)*v*(1-v) and the triangular
/// curved XY chart along a rational or polynomial native UV line.
fn lifted(k: f64, rational: bool) -> IsoCurve {
    let w = [1., if rational { 0.8 } else { 1. }];
    let a = [0.2, 0.8 * w[1]];
    let b = [0.25, 0.75 * w[1]];
    let ca = [w[0] - a[0], w[1] - a[1]];
    let cb = [w[0] - b[0], w[1] - b[1]];
    let w2 = mul(&w, &w);
    let w3 = mul(&w2, &w);
    let w4 = mul(&w3, &w);
    let x = mul(&a, &w3);
    let av = mul(&a, &ca);
    let by: Vec<_> = mul(&b, &w)
        .into_iter()
        .zip(av)
        .map(|(x, y)| x + k * y)
        .collect();
    let y = mul(&by, &w2);
    let z = mul(&mul(&a, &ca), &mul(&b, &cb));
    let poles = (0..5)
        .map(|i| [10. * x[i] / w4[i], 12. * y[i] / w4[i], 6. * z[i] / w4[i]])
        .collect();
    IsoCurve::new(
        bezier(4, 4., 9.),
        poles,
        if rational { w4 } else { vec![1.; 5] },
    )
    .unwrap()
}
fn check(k: f64, rational: bool) {
    let before = seed(k, 0.);
    let guide = lifted(k, rational);
    let fit =
        fit_projected_surface_guides(&before, &[&guide], [0., 0., 1.], GuideOptions::default())
            .unwrap();
    match fit.chart {
        ProjectedChart::TriangularQuadraticShear { coefficient } => {
            assert!((coefficient - k).abs() < 1e-12)
        }
        other => panic!("unexpected chart {other:?}"),
    }
    let r = &fit.guides[0];
    assert!(r.max_distance_bound_mm < 1e-8);
    assert!(r.max_sample_tangent_angle_deg < 1e-6);
    assert!(r.min_composed_denominator > 0.);
    let path = IsoCurve::new(
        Axis::new(r.uv_degree, r.uv_knots.clone()).unwrap(),
        r.uv_poles.iter().map(|p| [p[0], p[1], 0.]).collect(),
        r.uv_weights.clone(),
    )
    .unwrap();
    let mut edit = 0.0_f64;
    let mut inverse_error = 0.0_f64;
    for n in 0..=100 {
        let t = 4. + 5. * n as f64 / 100.;
        let actual_source = guide.jet_ordered(t, 0).unwrap()[0];
        let a = actual_source[0] / 10.;
        let b = actual_source[1] / 12. - k * a * (1. - a);
        let expected = [-2. + 4. * a, 10. + 20. * b, 0.];
        let actual = path.jet_ordered(t, 0).unwrap()[0];
        inverse_error = inverse_error.max(gap(expected, actual));
        let point = fit
            .patch
            .surface
            .jet_ordered(actual[0], actual[1], 0)
            .unwrap()[0][0];
        assert!(gap(point, actual_source) < 1e-8);
        edit = edit.max(gap(
            point,
            before.jet_ordered(actual[0], actual[1], 0).unwrap()[0][0],
        ));
    }
    assert!(edit > 0.1 && inverse_error < 1e-9);
    for i in 0..=32 {
        let f = i as f64 / 32.;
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
    println!("NONAFFINE k={k} rational={rational} inverse_native_uv_error={inverse_error:.12e} whole_bound_mm={:.12e} tangent_deg={:.12e} edit_mm={edit:.12e}",r.max_distance_bound_mm,r.max_sample_tangent_angle_deg);
}
#[test]
fn polynomial_and_rational_world_guides_use_exact_quadratic_chart_inverse() {
    check(0.25, false);
    check(-0.3, true);
}
#[test]
fn nonaffine_chart_shape_and_inverse_domain_refuse_explicitly() {
    let k = 0.25;
    let before = seed(k, 0.);
    let g = lifted(k, true);
    let mut poles = before.poles().to_vec();
    poles[5][0] += 0.1;
    let bad = Surface::new(
        before.axes().0.clone(),
        before.axes().1.clone(),
        poles,
        before.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        fit_projected_surface_guides(&bad, &[&g], [0., 0., 1.], GuideOptions::default()),
        Err(GuideFitError::Unsupported { .. })
    ));
    let outside = IsoCurve::new(
        bezier(1, 0., 1.),
        vec![[2., 0., 0.], [8., 0., 0.]],
        vec![1., 0.8],
    )
    .unwrap();
    assert!(matches!(
        fit_projected_surface_guides(&before, &[&outside], [0., 0., 1.], GuideOptions::default()),
        Err(GuideFitError::Unsupported { .. })
    ));
    let oversized = seed(0.7, 0.);
    assert!(matches!(
        fit_projected_surface_guides(&oversized, &[&g], [0., 0., 1.], GuideOptions::default()),
        Err(GuideFitError::Unsupported { .. })
    ));
    let mapped = ChartGuide::Mapped(SurfaceGuide {
        curve: &g,
        direction: Direction::U,
        fixed: 20.,
        span: [-1., 1.],
        reverse: false,
    });
    assert!(
        matches!(fit_chart_surface_guides(&before,&[mapped],[0.,0.,1.],GuideOptions::default()),
        Err(GuideFitError::Conflict{max_gap_mm,target_mm,..})if max_gap_mm>target_mm)
    );
    assert_eq!(before, seed(k, 0.));
}
