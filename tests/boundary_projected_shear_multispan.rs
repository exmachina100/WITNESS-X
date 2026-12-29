use witness_x::{
    boundary::{fit_projected_surface_guides, GuideOptions, ProjectedChart},
    nurbs::{Axis, IsoCurve, Surface},
    refine::{insert_knot, Direction},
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
    for &t in &breaks[1..breaks.len() - 1] {
        knots.extend(vec![t; d]);
    }
    knots.extend(vec![breaks[breaks.len() - 1]; d + 1]);
    Axis::new(d, knots).unwrap()
}
fn seed(k: f64) -> Surface {
    let ps = (0..4)
        .flat_map(|j| {
            (0..4).map(move |i| {
                [
                    10. * i as f64 / 3.,
                    12. * (j as f64 / 3. + k * i as f64 * (3 - i) as f64 / 6.),
                    if i == 1 && j == 2 { 4. } else { 0. },
                ]
            })
        })
        .collect();
    Surface::new(bezier(3, -2., 2.), bezier(3, 10., 30.), ps, vec![1.; 16]).unwrap()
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
fn gap(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y).powi(2))
        .sum::<f64>()
        .sqrt()
}

/// Forward-compose an exact rational quadratic UV arc into curved
/// world chart coordinates using an independent homogeneous product.
fn world_arc(k: f64, uv: [[f64; 2]; 3]) -> (Vec<[f64; 3]>, Vec<f64>) {
    let w = [1., 0.5_f64.sqrt(), 1.];
    let a = [uv[0][0], uv[1][0] * w[1], uv[2][0]];
    let b = [uv[0][1], uv[1][1] * w[1], uv[2][1]];
    let ca = [w[0] - a[0], w[1] - a[1], w[2] - a[2]];
    let d = mul(&w, &w);
    let x = mul(&a, &w);
    let y: Vec<_> = mul(&b, &w)
        .into_iter()
        .zip(mul(&a, &ca))
        .map(|(x, y)| x + k * y)
        .collect();
    (
        (0..5)
            .map(|i| [10. * x[i] / d[i], 12. * y[i] / d[i], 0.])
            .collect(),
        d,
    )
}
fn check(k: f64, source: &IsoCurve, breaks: &[f64], closed: bool) {
    let input = seed(k);
    let fit =
        fit_projected_surface_guides(&input, &[source], [0., 0., 1.], GuideOptions::default())
            .unwrap();
    assert!(
        matches!(fit.chart,ProjectedChart::TriangularQuadraticShear{coefficient}if (coefficient-k).abs()<1e-12)
    );
    let r = &fit.guides[0];
    assert_eq!(r.closed, closed);
    assert_eq!(r.spans.len(), breaks.len() - 1);
    assert_eq!(r.source_domain, [breaks[0], breaks[breaks.len() - 1]]);
    assert_eq!(r.stations, (breaks.len() - 1) * 16 + 1);
    assert_eq!(r.uv_degree, 8);
    for t in &breaks[1..breaks.len() - 1] {
        assert_eq!(r.uv_knots.iter().filter(|x| *x == t).count(), 8);
    }
    assert!(r.uv_weights.iter().all(|w| *w > 0.));
    let full = IsoCurve::new(
        Axis::new(r.uv_degree, r.uv_knots.clone()).unwrap(),
        r.uv_poles.iter().map(|p| [p[0], p[1], 0.]).collect(),
        r.uv_weights.clone(),
    )
    .unwrap();
    let mut max_inverse = 0.0_f64;
    let mut moved = 0.0_f64;
    for (i, span) in r.spans.iter().enumerate() {
        assert_eq!(span.source_domain, [breaks[i], breaks[i + 1]]);
        if i > 0 {
            assert_eq!(r.spans[i - 1].uv_poles.last(), span.uv_poles.first());
        }
        let native = IsoCurve::new(
            bezier(span.uv_degree, breaks[i], breaks[i + 1]),
            span.uv_poles.iter().map(|p| [p[0], p[1], 0.]).collect(),
            span.uv_weights.clone(),
        )
        .unwrap();
        for j in 0..=64 {
            let t = if j == 64 {
                breaks[i + 1]
            } else {
                breaks[i] + (breaks[i + 1] - breaks[i]) * j as f64 / 64.
            };
            let xyz = source.jet_ordered(t, 0).unwrap()[0];
            let a = xyz[0] / 10.;
            let b = xyz[1] / 12. - k * a * (1. - a);
            let expected = [-2. + 4. * a, 10. + 20. * b, 0.];
            let uv = full.jet_ordered(t, 0).unwrap()[0];
            assert!(gap(uv, native.jet_ordered(t, 0).unwrap()[0]) < 1e-9);
            max_inverse = max_inverse.max(gap(expected, uv));
            let point = fit.patch.surface.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
            assert!(gap(point, xyz) < 1e-8);
            moved = moved.max(gap(
                point,
                input.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0],
            ));
        }
    }
    if closed {
        assert_eq!(r.uv_poles.first(), r.uv_poles.last());
    }
    assert!(r.max_distance_bound_mm < 1e-8 && max_inverse < 1e-9 && moved > 1e-3);
    assert!(fit.max_protected_boundary_pole_displacement_mm < 1e-8);
    assert!(fit.patch.projected_normal_lower_bound > 0.);
    println!("SHEAR-MULTISPAN closed={closed} spans={} original_stations={} inverse_uv_error={max_inverse:.12e} bound_mm={:.12e} tangent_deg={:.12e} edit_mm={moved:.12e}",r.spans.len(),r.stations,r.max_distance_bound_mm,r.max_sample_tangent_angle_deg);
}

#[test]
fn closed_four_span_rational_world_circle_inverts_into_one_native_uv_spline() {
    let k = 0.3;
    let arcs = [
        [[0.7, 0.5], [0.7, 0.7], [0.5, 0.7]],
        [[0.5, 0.7], [0.3, 0.7], [0.3, 0.5]],
        [[0.3, 0.5], [0.3, 0.3], [0.5, 0.3]],
        [[0.5, 0.3], [0.7, 0.3], [0.7, 0.5]],
    ];
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    for (i, arc) in arcs.into_iter().enumerate() {
        let (p, w) = world_arc(k, arc);
        poles.extend(p.into_iter().skip(usize::from(i > 0)));
        weights.extend(w.into_iter().skip(usize::from(i > 0)));
    }
    let breaks = [2., 3., 4.5, 8., 9.];
    let source = IsoCurve::new(piecewise(4, &breaks), poles, weights).unwrap();
    check(k, &source, &breaks, true);
}

#[test]
fn rational_open_simple_interior_knot_inverts_by_exact_native_span_extraction() {
    let k = -0.25;
    let (p, w) = world_arc(k, [[0.3, 0.4], [0.65, 0.4], [0.65, 0.7]]);
    let strip = Surface::new(
        bezier(4, -5., 7.),
        bezier(1, 0., 1.),
        p.iter().chain(&p).copied().collect(),
        w.iter().chain(&w).copied().collect(),
    )
    .unwrap();
    let source = insert_knot(&strip, Direction::U, -0.7)
        .unwrap()
        .iso_curve(Direction::U, 0.)
        .unwrap();
    assert_eq!(
        source.axis().knots().iter().filter(|k| **k == -0.7).count(),
        1
    );
    check(k, &source, &[-5., -0.7, 7.], false);
}
