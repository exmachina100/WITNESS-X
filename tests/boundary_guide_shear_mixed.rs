use witness_x::{
    boundary::{
        fit_chart_surface_guides, ChartGuide, ChartGuidePlacement, GuideFitError, GuideOptions,
        ProjectedChart, SurfaceGuide,
    },
    nurbs::{Axis, IsoCurve, Surface},
    refine::{insert_knot, Direction},
};
fn bezier(d: usize, a: f64, b: f64) -> Axis {
    Axis::new(
        d,
        vec![a; d + 1].into_iter().chain(vec![b; d + 1]).collect(),
    )
    .unwrap()
}
fn seed(k: f64) -> Surface {
    let poles = (0..4)
        .flat_map(|j| {
            (0..4).map(move |i| {
                [
                    10. * i as f64 / 3.,
                    12. * (j as f64 / 3. + k * i as f64 * (3 - i) as f64 / 6.),
                    0.,
                ]
            })
        })
        .collect();
    Surface::new(bezier(3, -2., 2.), bezier(3, 10., 30.), poles, vec![1.; 16]).unwrap()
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
    let mut c = vec![0.; p + q + 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            c[i + j] += x * y * choose(p, i) * choose(q, j) / choose(p + q, i + j);
        }
    }
    c
}
fn refine(c: &IsoCurve, t: f64) -> IsoCurve {
    let strip = Surface::new(
        c.axis().clone(),
        bezier(1, 0., 1.),
        c.poles().iter().chain(c.poles()).copied().collect(),
        c.weights().iter().chain(c.weights()).copied().collect(),
    )
    .unwrap();
    insert_knot(&strip, Direction::U, t)
        .unwrap()
        .iso_curve(Direction::U, 0.)
        .unwrap()
}
/// Exact H=8*u^2*(1-u)*v*(1-v) restricted to v=0.5, reverse u.
/// Rational re-expression of the polynomial world curve, then native knot insertion.
fn mapped_u(k: f64) -> IsoCurve {
    let w = [1., 0.9];
    let d = mul(&[1.; 4], &w);
    let x = mul(&[10., 20. / 3., 10. / 3., 0.], &w);
    let y = mul(&[6., 6. + 4. * k, 6. + 4. * k, 6.], &w);
    let z = mul(&[0., 2. / 3., 0., 0.], &w);
    let c = IsoCurve::new(
        bezier(4, 4., 7.),
        (0..5)
            .map(|i| [x[i] / d[i], y[i] / d[i], z[i] / d[i]])
            .collect(),
        d,
    )
    .unwrap();
    refine(&c, 5.1)
}
/// H at u=0.5 is v*(1-v); forward V iso map has constant shear.
fn mapped_v(k: f64, sign: f64) -> IsoCurve {
    IsoCurve::new(
        bezier(2, -1., 1.),
        vec![
            [5., 3. * k, 0.],
            [5., 6. + 3. * k, sign * 0.5],
            [5., 12. + 3. * k, 0.],
        ],
        vec![1.; 3],
    )
    .unwrap()
}
/// Independently forward-compose the same height H along a rational UV diagonal.
fn projected(k: f64) -> IsoCurve {
    let w = [1., 0.85];
    let a = [0.15, 0.85 * 0.85];
    let b = [0.2, 0.75 * 0.85];
    let ca = [w[0] - a[0], w[1] - a[1]];
    let cb = [w[0] - b[0], w[1] - b[1]];
    let w3 = (0..3).fold(vec![1.], |p, _| mul(&p, &w));
    let w4 = mul(&w3, &w);
    let d = mul(&w4, &w);
    let x = mul(&a, &w4);
    let y2: Vec<_> = mul(&b, &w)
        .into_iter()
        .zip(mul(&a, &ca))
        .map(|(x, y)| x + k * y)
        .collect();
    let y = mul(&y2, &w3);
    let z = mul(&mul(&mul(&a, &a), &ca), &mul(&b, &cb));
    let c = IsoCurve::new(
        bezier(5, 2., 8.),
        (0..6)
            .map(|i| [10. * x[i] / d[i], 12. * y[i] / d[i], 8. * z[i] / d[i]])
            .collect(),
        d,
    )
    .unwrap();
    refine(&c, 4.2)
}
fn u_spec(curve: &IsoCurve) -> SurfaceGuide<'_> {
    SurfaceGuide {
        curve,
        direction: Direction::U,
        fixed: 20.,
        span: [-2., 2.],
        reverse: true,
    }
}
fn v_spec(curve: &IsoCurve) -> SurfaceGuide<'_> {
    SurfaceGuide {
        curve,
        direction: Direction::V,
        fixed: 0.,
        span: [10., 30.],
        reverse: false,
    }
}
#[test]
fn mixed_world_guides_use_prescribed_uv_on_curved_chart_and_one_joint_solve() {
    let k = 0.25;
    let input = seed(k);
    let u = mapped_u(k);
    let v = mapped_v(k, 1.);
    let inferred = projected(k);
    let fit = fit_chart_surface_guides(
        &input,
        &[
            ChartGuide::Mapped(u_spec(&u)),
            ChartGuide::Projected(&inferred),
            ChartGuide::Mapped(v_spec(&v)),
        ],
        [0., 0., 1.],
        GuideOptions {
            protected_continuity: [1, 0, 0, 0],
            ..GuideOptions::default()
        },
    )
    .unwrap();
    assert!(
        matches!(fit.chart,ProjectedChart::TriangularQuadraticShear{coefficient}if (coefficient-k).abs()<1e-12)
    );
    assert_eq!(fit.guides.len(), 3);
    assert_eq!(
        fit.guides[0].placement,
        ChartGuidePlacement::Mapped {
            direction: Direction::U,
            fixed: 20.,
            span: [-2., 2.],
            reverse: true
        }
    );
    assert_eq!(fit.guides[1].placement, ChartGuidePlacement::Projected);
    assert_eq!(
        fit.guides[2].placement,
        ChartGuidePlacement::Mapped {
            direction: Direction::V,
            fixed: 0.,
            span: [10., 30.],
            reverse: false
        }
    );
    assert_eq!(fit.guides[0].uv_poles, vec![[2., 20.], [-2., 20.]]);
    assert_eq!(fit.guides[2].uv_poles, vec![[0., 10.], [0., 30.]]);
    assert_eq!(fit.guides[0].spans.len(), 2);
    assert_eq!(fit.guides[1].spans.len(), 2);
    let mut edit = 0.0_f64;
    for (i, (source, report)) in [&u, &inferred, &v].into_iter().zip(&fit.guides).enumerate() {
        assert_eq!(report.guide_index, i);
        assert!(report.max_distance_bound_mm < 1e-8);
        if i != 1 {
            assert!(report.max_mapping_error_bound_mm.unwrap() < 1e-8);
        }
        let uv = IsoCurve::new(
            Axis::new(report.uv_degree, report.uv_knots.clone()).unwrap(),
            report.uv_poles.iter().map(|p| [p[0], p[1], 0.]).collect(),
            report.uv_weights.clone(),
        )
        .unwrap();
        let [lo, hi] = source.axis().domain();
        for j in 0..=64 {
            let t = lo + (hi - lo) * j as f64 / 64.;
            let [a, b, _] = uv.jet_ordered(t, 0).unwrap()[0];
            let got = fit.patch.surface.jet_ordered(a, b, 0).unwrap()[0][0];
            assert!(gap(got, source.jet_ordered(t, 0).unwrap()[0]) < 1e-8);
            edit = edit.max(gap(got, input.jet_ordered(a, b, 0).unwrap()[0][0]));
        }
    }
    assert!(edit > 0.1);
    for j in 0..=32 {
        let v = 10. + 20. * j as f64 / 32.;
        let a = input.jet_ordered(-2., v, 1).unwrap();
        let b = fit.patch.surface.jet_ordered(-2., v, 1).unwrap();
        assert!(gap(a[0][0], b[0][0]) < 1e-8);
        assert!(gap(a[1][0], b[1][0]) < 1e-8);
    }
    assert!(fit.patch.projected_normal_lower_bound > 0.);
    println!("SHEAR-MIXED guides={} spans={} original_stations={} worst_bound_mm={:.12e} worst_map_bound_mm={:.12e} edit_mm={edit:.12e}",
       fit.guides.len(),fit.guides.iter().map(|g|g.spans.len()).sum::<usize>(),fit.guides.iter().map(|g|g.stations).sum::<usize>(),
       fit.guides.iter().map(|g|g.max_distance_bound_mm).fold(0.,f64::max),
       fit.guides.iter().filter_map(|g|g.max_mapping_error_bound_mm).fold(0.,f64::max));
}

#[test]
fn curved_prescribed_map_conflict_and_joint_crossing_refuse() {
    let k = -0.3;
    let input = seed(k);
    let source = mapped_u(k);
    let wrong = SurfaceGuide {
        fixed: 22.,
        ..u_spec(&source)
    };
    match fit_chart_surface_guides(
        &input,
        &[ChartGuide::Mapped(wrong)],
        [0., 0., 1.],
        GuideOptions::default(),
    ) {
        Err(GuideFitError::Conflict {
            guide_a: 0,
            guide_b: None,
            max_gap_mm,
            target_mm,
        }) => {
            assert!(max_gap_mm > 1.19 && max_gap_mm < 1.21);
            assert_eq!(target_mm, 1e-8);
        }
        other => panic!("expected numeric curved map conflict: {other:?}"),
    }
    let negative = mapped_v(k, -1.);
    let a = ChartGuide::Mapped(u_spec(&source));
    let b = ChartGuide::Projected(&negative);
    assert!(fit_chart_surface_guides(&input, &[a], [0., 0., 1.], GuideOptions::default()).is_ok());
    assert!(fit_chart_surface_guides(&input, &[b], [0., 0., 1.], GuideOptions::default()).is_ok());
    assert!(matches!(
        fit_chart_surface_guides(&input, &[a, b], [0., 0., 1.], GuideOptions::default()),
        Err(GuideFitError::Solve { .. }) | Err(GuideFitError::Tolerance { .. })
    ));
    assert_eq!(input, seed(k));
}
