use witness_x::{
    boundary::{
        fit_chart_surface_guides, fit_projected_surface_guides, ChartGuide, ChartGuidePlacement,
        GuideFitError, GuideOptions, ProjectedChart, SurfaceGuide,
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
fn seed(k: f64, l: f64) -> Surface {
    let poles = (0..4)
        .flat_map(|j| {
            (0..4).map(move |i| {
                [
                    10. * (i as f64 / 3. + k * j as f64 * (3 - j) as f64 / 6.),
                    12. * (j as f64 / 3. + l * i as f64 * (3 - i) as f64 / 6.),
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
/// H=8*u*(1-u)*v^2*(1-v) restricted to fixed u=0.5,
/// reversed V, with exact transposed curved world projection.
fn mapped_v(k: f64) -> IsoCurve {
    let w = [1., 0.9];
    let d = mul(&[1.; 4], &w);
    let x = mul(&[5., 5. + 10. * k / 3., 5. + 10. * k / 3., 5.], &w);
    let y = mul(&[12., 8., 4., 0.], &w);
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
fn mapped_u(k: f64, sign: f64) -> IsoCurve {
    IsoCurve::new(
        bezier(2, -1., 1.),
        vec![
            [2.5 * k, 6., 0.],
            [5. + 2.5 * k, 6., sign * 0.5],
            [10. + 2.5 * k, 6., 0.],
        ],
        vec![1.; 3],
    )
    .unwrap()
}
fn projected(k: f64) -> IsoCurve {
    let w = [1., 0.85];
    let a = [0.2, 0.75 * 0.85];
    let b = [0.15, 0.85 * 0.85];
    let ca = [w[0] - a[0], w[1] - a[1]];
    let cb = [w[0] - b[0], w[1] - b[1]];
    let w3 = (0..3).fold(vec![1.], |p, _| mul(&p, &w));
    let w4 = mul(&w3, &w);
    let d = mul(&w4, &w);
    let x2: Vec<_> = mul(&a, &w)
        .into_iter()
        .zip(mul(&b, &cb))
        .map(|(x, y)| x + k * y)
        .collect();
    let x = mul(&x2, &w3);
    let y = mul(&b, &w4);
    let z = mul(&mul(&a, &ca), &mul(&mul(&b, &b), &cb));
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
fn v_spec(curve: &IsoCurve) -> SurfaceGuide<'_> {
    SurfaceGuide {
        curve,
        direction: Direction::V,
        fixed: 0.,
        span: [10., 30.],
        reverse: true,
    }
}
fn u_spec(curve: &IsoCurve) -> SurfaceGuide<'_> {
    SurfaceGuide {
        curve,
        direction: Direction::U,
        fixed: 20.,
        span: [-2., 2.],
        reverse: false,
    }
}
#[test]
fn transposed_quadratic_joint_rational_multispan_maps_and_derivatives() {
    let k = -0.3;
    let input = seed(k, 0.);
    let v = mapped_v(k);
    let u = mapped_u(k, 1.);
    let inferred = projected(k);
    let fit = fit_chart_surface_guides(
        &input,
        &[
            ChartGuide::Mapped(v_spec(&v)),
            ChartGuide::Projected(&inferred),
            ChartGuide::Mapped(u_spec(&u)),
        ],
        [0., 0., 1.],
        GuideOptions {
            protected_continuity: [0, 0, 1, 0],
            ..GuideOptions::default()
        },
    )
    .unwrap();
    assert!(
        matches!(fit.chart,ProjectedChart::TransposedQuadraticShear{coefficient}if (coefficient-k).abs()<1e-12)
    );
    assert_eq!(
        fit.guides[0].placement,
        ChartGuidePlacement::Mapped {
            direction: Direction::V,
            fixed: 0.,
            span: [10., 30.],
            reverse: true
        }
    );
    assert_eq!(
        fit.guides[2].placement,
        ChartGuidePlacement::Mapped {
            direction: Direction::U,
            fixed: 20.,
            span: [-2., 2.],
            reverse: false
        }
    );
    assert_eq!(fit.guides[0].uv_poles, vec![[0., 30.], [0., 10.]]);
    assert_eq!(fit.guides[2].uv_poles, vec![[-2., 20.], [2., 20.]]);
    assert_eq!(fit.guides[0].spans.len(), 2);
    assert_eq!(fit.guides[1].spans.len(), 2);
    assert_eq!(fit.guides[1].placement, ChartGuidePlacement::Projected);
    let mut edit = 0.0_f64;
    let mut inverse = 0.0_f64;
    let mut derivative = 0.0_f64;
    let mut tangent = 0.0_f64;
    for (i, (source, r)) in [&v, &inferred, &u].into_iter().zip(&fit.guides).enumerate() {
        assert_eq!(r.guide_index, i);
        assert!(r.max_distance_bound_mm < 1e-8);
        if i != 1 {
            assert!(r.max_mapping_error_bound_mm.unwrap() < 1e-8);
        }
        let path = IsoCurve::new(
            Axis::new(r.uv_degree, r.uv_knots.clone()).unwrap(),
            r.uv_poles.iter().map(|p| [p[0], p[1], 0.]).collect(),
            r.uv_weights.clone(),
        )
        .unwrap();
        let [lo, hi] = source.axis().domain();
        for j in 0..=100 {
            let t = if j == 100 {
                hi
            } else {
                lo + (hi - lo) * j as f64 / 100.
            };
            let xyz = source.jet_ordered(t, 1).unwrap();
            let b = xyz[0][1] / 12.;
            let a = xyz[0][0] / 10. - k * b * (1. - b);
            let db = xyz[1][1] / 12.;
            let da = xyz[1][0] / 10. - k * (1. - 2. * b) * db;
            let uv = path.jet_ordered(t, 1).unwrap();
            inverse = inverse.max(gap(uv[0], [-2. + 4. * a, 10. + 20. * b, 0.]));
            derivative = derivative.max(gap(uv[1], [4. * da, 20. * db, 0.]));
            let surface = fit
                .patch
                .surface
                .jet_ordered(uv[0][0], uv[0][1], 1)
                .unwrap();
            let chain =
                std::array::from_fn(|d| surface[1][0][d] * uv[1][0] + surface[0][1][d] * uv[1][1]);
            tangent = tangent.max(gap(chain, xyz[1]));
            assert!(gap(surface[0][0], xyz[0]) < 1e-8);
            edit = edit.max(gap(
                surface[0][0],
                input.jet_ordered(uv[0][0], uv[0][1], 0).unwrap()[0][0],
            ));
        }
    }
    assert!(inverse < 1e-9 && derivative < 1e-8 && tangent < 1e-8 && edit > 0.1);
    for n in 0..=32 {
        let u = -2. + 4. * n as f64 / 32.;
        let a = input.jet_ordered(u, 10., 1).unwrap();
        let b = fit.patch.surface.jet_ordered(u, 10., 1).unwrap();
        assert!(gap(a[0][0], b[0][0]) < 1e-8 && gap(a[0][1], b[0][1]) < 1e-8);
    }
    assert!(fit.patch.projected_normal_lower_bound > 0.);
    println!("TRANSPOSED guides=3 spans=5 inverse_uv={inverse:.12e} inverse_derivative={derivative:.12e} world_tangent={tangent:.12e} bound_mm={:.12e} edit_mm={edit:.12e}",fit.guides.iter().map(|r|r.max_distance_bound_mm).fold(0.,f64::max));
}
#[test]
fn transposed_wrong_map_and_two_axis_projection_distortion_refuse() {
    let k = 0.25;
    let input = seed(k, 0.);
    let source = mapped_v(k);
    let wrong = SurfaceGuide {
        fixed: 0.4,
        ..v_spec(&source)
    };
    match fit_chart_surface_guides(
        &input,
        &[ChartGuide::Mapped(wrong)],
        [0., 0., 1.],
        GuideOptions::default(),
    ) {
        Err(GuideFitError::Conflict {
            max_gap_mm,
            target_mm,
            ..
        }) => {
            assert!(max_gap_mm > 0.99 && max_gap_mm < 1.01);
            assert_eq!(target_mm, 1e-8);
        }
        other => panic!("expected numeric transposed map conflict: {other:?}"),
    }
    let g = projected(k);
    assert!(matches!(
        fit_projected_surface_guides(&seed(k, 0.15), &[&g], [0., 0., 1.], GuideOptions::default()),
        Err(GuideFitError::Unsupported { .. })
    ));
    assert_eq!(input, seed(k, 0.));
}
