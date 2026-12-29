use witness_x::{
    boundary::{
        fit_chart_surface_guides, ChartGuide, ChartGuidePlacement, GuideFitError, GuideOptions,
        SurfaceGuide,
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
fn plane() -> Surface {
    Surface::new(
        bezier(3, -2., 2.),
        bezier(3, 10., 30.),
        (0..4)
            .flat_map(|j| (0..4).map(move |i| [10. * i as f64 / 3., 12. * j as f64 / 3., 0.]))
            .collect(),
        vec![1.; 16],
    )
    .unwrap()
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
/// Reexpress an exact polynomial reversed iso-guide with a positive
/// nonconstant rational denominator; its physical parameter remains affine.
fn mapped_rational() -> IsoCurve {
    let w = [1., 0.9];
    let d = mul(&[1.; 3], &w);
    let x = mul(&[10., 5., 0.], &w);
    let y = mul(&[6., 6., 6.], &w);
    let z = mul(&[0., 1., 0.], &w);
    let curve = IsoCurve::new(
        bezier(3, 4., 7.),
        (0..4)
            .map(|i| [x[i] / d[i], y[i] / d[i], z[i] / d[i]])
            .collect(),
        d,
    )
    .unwrap();
    refine(&curve, 5.2)
}
/// Independently restrict H=32*u*(1-u)*v^2*(1-v)^2 along a rational
/// diagonal UV line. VMin/VMax have exact zero first normal derivatives.
fn projected_rational() -> IsoCurve {
    let w = [1., 0.85];
    let u = [0.15, 0.85 * 0.85];
    let v = [0.25, 0.75 * 0.85];
    let cu = [w[0] - u[0], w[1] - u[1]];
    let cv = [w[0] - v[0], w[1] - v[1]];
    let wp = (0..5).fold(vec![1.], |a, _| mul(&a, &w));
    let d = mul(&wp, &w);
    let x = mul(&u, &wp);
    let y = mul(&v, &wp);
    let vz = mul(&v, &cv);
    let z = mul(&mul(&u, &cu), &mul(&vz, &vz));
    let curve = IsoCurve::new(
        bezier(6, -3., 5.),
        (0..7)
            .map(|i| [10. * x[i] / d[i], 12. * y[i] / d[i], 32. * z[i] / d[i]])
            .collect(),
        d,
    )
    .unwrap();
    refine(&curve, -0.7)
}
fn mapped_spec(curve: &IsoCurve) -> SurfaceGuide<'_> {
    SurfaceGuide {
        curve,
        direction: Direction::U,
        fixed: 20.,
        span: [-2., 2.],
        reverse: true,
    }
}
#[test]
fn mixed_rational_multispan_guides_share_one_constraint_solve_and_protect_jets() {
    let input = plane();
    let mapped = mapped_rational();
    let projected = projected_rational();
    let fit = fit_chart_surface_guides(
        &input,
        &[
            ChartGuide::Mapped(mapped_spec(&mapped)),
            ChartGuide::Projected(&projected),
        ],
        [0., 0., 1.],
        GuideOptions {
            protected_continuity: [0, 0, 1, 1],
            ..GuideOptions::default()
        },
    )
    .unwrap();
    assert_eq!(fit.guides.len(), 2);
    assert_eq!(fit.guides[0].guide_index, 0);
    assert_eq!(fit.guides[1].guide_index, 1);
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
    assert_eq!(fit.guides[0].spans.len(), 2);
    assert_eq!(fit.guides[1].spans.len(), 2);
    assert_eq!(fit.guides[0].uv_degree, 1);
    assert_eq!(fit.guides[0].uv_poles, vec![[2., 20.], [-2., 20.]]);
    assert!(fit.guides[0].max_mapping_error_bound_mm.unwrap() < 1e-8);
    assert_eq!(fit.guides[1].max_mapping_error_bound_mm, None);
    assert_eq!(fit.guides[0].spans[0].source_domain, [4., 5.2]);
    assert_eq!(fit.guides[0].spans[1].source_domain, [5.2, 7.]);
    assert!((fit.guides[0].spans[0].uv_poles[1][0] - 0.4).abs() < 1e-12);
    assert!((fit.guides[0].spans[1].uv_poles[0][0] - 0.4).abs() < 1e-12);
    assert!(fit.guides.iter().all(|r| r.max_distance_bound_mm < 1e-8));
    let mut edit = 0.0_f64;
    for (source, report) in [&mapped, &projected].into_iter().zip(&fit.guides) {
        let uv = IsoCurve::new(
            Axis::new(report.uv_degree, report.uv_knots.clone()).unwrap(),
            report.uv_poles.iter().map(|p| [p[0], p[1], 0.]).collect(),
            report.uv_weights.clone(),
        )
        .unwrap();
        let [lo, hi] = source.axis().domain();
        for j in 0..=100 {
            let t = lo + (hi - lo) * j as f64 / 100.;
            let [u, v, _] = uv.jet_ordered(t, 0).unwrap()[0];
            let a = fit.patch.surface.jet_ordered(u, v, 0).unwrap()[0][0];
            let b = source.jet_ordered(t, 0).unwrap()[0];
            assert!(gap(a, b) < 1e-8);
            edit = edit.max(gap(a, input.jet_ordered(u, v, 0).unwrap()[0][0]));
        }
    }
    assert!(edit > 0.1);
    for j in 0..=20 {
        let u = -2. + 4. * j as f64 / 20.;
        for v in [10., 30.] {
            let a = input.jet_ordered(u, v, 1).unwrap();
            let b = fit.patch.surface.jet_ordered(u, v, 1).unwrap();
            assert!(gap(a[0][0], b[0][0]) < 1e-8);
            assert!(gap(a[0][1], b[0][1]) < 1e-8);
        }
    }
    assert!(fit.patch.projected_normal_lower_bound > 0.);
    println!(
        "MIXED guides=2 spans=4 stations={} worst_bound_mm={:.12e} edit_mm={edit:.12e}",
        fit.guides.iter().map(|r| r.stations).sum::<usize>(),
        fit.guides
            .iter()
            .map(|r| r.max_distance_bound_mm)
            .fold(0., f64::max)
    );
    assert_eq!(input, plane());
}

#[test]
fn mixed_crossing_conflict_refuses_instead_of_sequential_drift() {
    let seed = plane();
    let a = IsoCurve::new(
        bezier(2, 0., 1.),
        vec![[0., 6., 0.], [5., 6., 1.], [10., 6., 0.]],
        vec![1.; 3],
    )
    .unwrap();
    let b = IsoCurve::new(
        bezier(2, 2., 3.),
        vec![[5., 0., 0.], [5., 6., -1.], [5., 12., 0.]],
        vec![1.; 3],
    )
    .unwrap();
    let ga = ChartGuide::Mapped(SurfaceGuide {
        curve: &a,
        direction: Direction::U,
        fixed: 20.,
        span: [-2., 2.],
        reverse: false,
    });
    let gb = ChartGuide::Projected(&b);
    assert!(fit_chart_surface_guides(&seed, &[ga], [0., 0., 1.], GuideOptions::default()).is_ok());
    assert!(fit_chart_surface_guides(&seed, &[gb], [0., 0., 1.], GuideOptions::default()).is_ok());
    assert!(matches!(
        fit_chart_surface_guides(&seed, &[ga, gb], [0., 0., 1.], GuideOptions::default()),
        Err(GuideFitError::Solve { .. }) | Err(GuideFitError::Tolerance { .. })
    ));
    assert_eq!(seed, plane());
}

#[test]
fn prescribed_native_map_mismatch_reports_numeric_conflict() {
    let source = mapped_rational();
    let wrong = SurfaceGuide {
        fixed: 22.,
        ..mapped_spec(&source)
    };
    match fit_chart_surface_guides(
        &plane(),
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
        other => panic!("expected explicit map conflict: {other:?}"),
    }
}
