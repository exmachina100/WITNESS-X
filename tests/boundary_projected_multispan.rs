use witness_x::{
    boundary::{fit_projected_surface_guides, GuideFitError, GuideOptions},
    nurbs::{Axis, IsoCurve, Surface},
};
fn bezier(d: usize, lo: f64, hi: f64) -> Axis {
    Axis::new(
        d,
        vec![lo; d + 1].into_iter().chain(vec![hi; d + 1]).collect(),
    )
    .unwrap()
}
fn piecewise(d: usize, breaks: &[f64]) -> Axis {
    let mut knots = vec![breaks[0]; d + 1];
    for t in &breaks[1..breaks.len() - 1] {
        knots.extend(vec![*t; d]);
    }
    knots.extend(vec![breaks[breaks.len() - 1]; d + 1]);
    Axis::new(d, knots).unwrap()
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
fn elevated_line(a: [f64; 2], b: [f64; 2]) -> Vec<[f64; 3]> {
    let u = [a[0], b[0]];
    let v = [a[1], b[1]];
    let one = [1.; 4];
    let x = mul(&u, &one);
    let y = mul(&v, &one);
    let z = mul(
        &mul(&u, &[1. - u[0], 1. - u[1]]),
        &mul(&v, &[1. - v[0], 1. - v[1]]),
    );
    (0..5)
        .map(|i| [10. * x[i], 12. * y[i], 6. * z[i]])
        .collect()
}
fn check(input: &Surface, curve: &IsoCurve, breaks: &[f64], closed: bool) {
    let fit = fit_projected_surface_guides(input, &[curve], [0., 0., 1.], GuideOptions::default())
        .unwrap();
    assert_eq!(fit.guides.len(), 1);
    let r = &fit.guides[0];
    assert_eq!(r.guide_index, 0);
    assert_eq!(r.source_domain, [breaks[0], breaks[breaks.len() - 1]]);
    assert_eq!(r.closed, closed);
    assert_eq!(r.uv_degree, curve.axis().degree());
    assert_eq!(r.uv_knots, curve.axis().knots());
    assert_eq!(r.uv_weights, curve.weights());
    assert_eq!(r.spans.len(), breaks.len() - 1);
    assert_eq!(r.stations, (breaks.len() - 1) * 16 + 1);
    assert!(r.max_distance_bound_mm < 1e-8);
    let full_uv = IsoCurve::new(
        Axis::new(r.uv_degree, r.uv_knots.clone()).unwrap(),
        r.uv_poles.iter().map(|p| [p[0], p[1], 0.]).collect(),
        r.uv_weights.clone(),
    )
    .unwrap();
    let mut measured = 0.0_f64;
    let mut moved = 0.0_f64;
    for (i, span) in r.spans.iter().enumerate() {
        assert_eq!(span.source_domain, [breaks[i], breaks[i + 1]]);
        assert_eq!(span.stations, 17);
        assert!(span.min_composed_denominator > 0.);
        assert!(span.max_distance_bound_mm < 1e-8);
        let local_uv = IsoCurve::new(
            bezier(span.uv_degree, breaks[i], breaks[i + 1]),
            span.uv_poles.iter().map(|p| [p[0], p[1], 0.]).collect(),
            span.uv_weights.clone(),
        )
        .unwrap();
        for j in 0..=64 {
            let t = breaks[i] + (breaks[i + 1] - breaks[i]) * j as f64 / 64.;
            let target = curve.jet_ordered(t, 0).unwrap()[0];
            let [u, v, _] = full_uv.jet_ordered(t, 0).unwrap()[0];
            let local = local_uv.jet_ordered(t, 0).unwrap()[0];
            assert!(gap([u, v, 0.], local) < 1e-8);
            let actual = fit.patch.surface.jet_ordered(u, v, 0).unwrap()[0][0];
            let before = input.jet_ordered(u, v, 0).unwrap()[0][0];
            measured = measured.max(gap(actual, target));
            moved = moved.max(gap(actual, before));
        }
    }
    assert!(measured < 1e-8 && moved > 1e-3);
    assert!(fit.patch.projected_normal_lower_bound > 0.);
    assert!(fit.max_protected_boundary_pole_displacement_mm < 1e-8);
    println!("MULTISPAN closed={closed} spans={} original_stations={} whole_bound_mm={:.12e} original_sample_mm={:.12e} max_angle_deg={:.12e} actual_edit_mm={moved:.12e}",r.spans.len(),r.stations,r.max_distance_bound_mm,r.max_sample_distance_mm,r.max_sample_tangent_angle_deg);
}
#[test]
fn genuine_two_span_polynomial_open_guide_jointly_lifts_surface() {
    let a = [0.1, 0.2];
    let b = [0.55, 0.75];
    let c = [0.85, 0.45];
    let mut poles = elevated_line(a, b);
    poles.extend(elevated_line(b, c).into_iter().skip(1));
    let breaks = [2., 3.5, 8.];
    let curve = IsoCurve::new(piecewise(4, &breaks), poles, vec![1.; 9]).unwrap();
    check(&seed(0.), &curve, &breaks, false);
    // Another compatible guide is solved at the same time. The output
    // retains original input identity and domains, not per-span indices.
    let other = IsoCurve::new(
        bezier(4, -1., 1.),
        elevated_line([0.2, 0.8], [0.75, 0.3]),
        vec![1.; 5],
    )
    .unwrap();
    let both = fit_projected_surface_guides(
        &seed(0.),
        &[&curve, &other],
        [0., 0., 1.],
        GuideOptions::default(),
    )
    .unwrap();
    assert_eq!(both.guides.len(), 2);
    assert_eq!(
        (both.guides[0].guide_index, both.guides[0].spans.len()),
        (0, 2)
    );
    assert_eq!(
        (both.guides[1].guide_index, both.guides[1].spans.len()),
        (1, 1)
    );
    assert_eq!(both.guides[1].source_domain, [-1., 1.]);
    assert!(both.guides.iter().all(|r| r.max_distance_bound_mm < 1e-8));
}
#[test]
fn rational_four_span_closed_circle_pulls_surface_in_one_solve() {
    let poles = vec![
        [7., 6., 0.],
        [7., 8., 0.],
        [5., 8., 0.],
        [3., 8., 0.],
        [3., 6., 0.],
        [3., 4., 0.],
        [5., 4., 0.],
        [7., 4., 0.],
        [7., 6., 0.],
    ];
    let w = 0.5_f64.sqrt();
    let breaks = [3., 3.7, 5., 9., 10.];
    let curve = IsoCurve::new(
        piecewise(2, &breaks),
        poles,
        vec![1., w, 1., w, 1., w, 1., w, 1.],
    )
    .unwrap();
    check(&seed(4.), &curve, &breaks, true);
}
#[test]
fn contradictory_retraced_spans_fail_jointly_but_each_alone_is_feasible() {
    let a = [0., 6., 0.];
    let b = [10., 6., 0.];
    let up = [5., 6., 1.];
    let down = [5., 6., -1.];
    let input = seed(0.);
    let p = IsoCurve::new(bezier(2, 0., 1.), vec![a, up, b], vec![1.; 3]).unwrap();
    let q = IsoCurve::new(bezier(2, 1., 3.), vec![b, down, a], vec![1.; 3]).unwrap();
    for g in [&p, &q] {
        assert!(
            fit_projected_surface_guides(&input, &[g], [0., 0., 1.], GuideOptions::default())
                .is_ok()
        );
    }
    let both = IsoCurve::new(
        piecewise(2, &[0., 1., 3.]),
        vec![a, up, b, down, a],
        vec![1.; 5],
    )
    .unwrap();
    assert!(matches!(
        fit_projected_surface_guides(&input, &[&both], [0., 0., 1.], GuideOptions::default()),
        Err(GuideFitError::Solve { .. }) | Err(GuideFitError::Tolerance { .. })
    ));
    assert_eq!(input, seed(0.));
}

#[test]
fn rational_internal_simple_knot_requires_exact_bezier_extraction() {
    // One inserted knot is lower than the quadratic degree. Extracting
    // the two native spans must insert it again without changing source.
    let axis = bezier(2, 2., 6.);
    let poles = vec![[3., 4., 0.], [6., 4., 0.], [6., 7., 0.]];
    let weights = vec![1., 0.5_f64.sqrt(), 1.];
    let strip = Surface::new(
        axis,
        bezier(1, 0., 1.),
        poles.iter().chain(&poles).copied().collect(),
        weights.iter().chain(&weights).copied().collect(),
    )
    .unwrap();
    let refined =
        witness_x::refine::insert_knot(&strip, witness_x::refine::Direction::U, 3.2).unwrap();
    let source = refined
        .iso_curve(witness_x::refine::Direction::U, 0.)
        .unwrap();
    assert_eq!(
        source.axis().knots().iter().filter(|k| **k == 3.2).count(),
        1
    );
    check(&seed(4.), &source, &[2., 3.2, 6.], false);
}
