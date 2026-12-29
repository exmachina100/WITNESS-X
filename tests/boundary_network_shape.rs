use witness_x::{
    boundary::{
        fit_network_chart_guides_with_shape, ChartGuide, GuideOptions, GuideQuality,
        NetworkChartGuide, NetworkShapeControls, SurfaceGuide,
    },
    network::{Edge, EdgeRef, Seam},
    nurbs::{Axis, IsoCurve, Surface},
    refine::Direction,
};
fn bezier(d: usize, a: f64, b: f64) -> Axis {
    Axis::new(
        d,
        vec![a; d + 1].into_iter().chain(vec![b; d + 1]).collect(),
    )
    .unwrap()
}
fn surfaces() -> Vec<Surface> {
    let a = (0..6)
        .flat_map(|j| {
            (0..6).map(move |i| {
                [
                    2. * i as f64,
                    2. * j as f64,
                    if i == 1 && j == 1 {
                        0.8
                    } else if i == 2 && j == 4 {
                        -0.6
                    } else {
                        0.
                    },
                ]
            })
        })
        .collect();
    let b = (0..6)
        .flat_map(|j| {
            (0..6).map(move |i| {
                [
                    10. + 2. * i as f64,
                    10. - 2. * j as f64,
                    if i == 4 && j == 2 { 0.6 } else { 0. },
                ]
            })
        })
        .collect();
    vec![
        Surface::new(bezier(5, -2., 2.), bezier(5, 10., 30.), a, vec![1.; 36]).unwrap(),
        Surface::new(bezier(5, 4., 8.), bezier(5, -3., 3.), b, vec![1.; 36]).unwrap(),
    ]
}
fn seam() -> Seam {
    Seam {
        a: EdgeRef {
            patch: 0,
            edge: Edge::UMax,
        },
        b: EdgeRef {
            patch: 1,
            edge: Edge::UMin,
        },
        reverse: true,
        order: 2,
        widths: [10., 10.],
    }
}
fn curve(lo: f64, hi: f64, poles: Vec<[f64; 3]>) -> IsoCurve {
    IsoCurve::new(bezier(2, lo, hi), poles, vec![1.; 3]).unwrap()
}
fn gap(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y).powi(2))
        .sum::<f64>()
        .sqrt()
}
#[test]
fn separate_real_shape_controls_tradeoff_on_joint_exact_guides() {
    let seeds = surfaces();
    let a = curve(2., 5., vec![[0., 5., 0.], [5., 5., 1.], [10., 5., 1.]]);
    let b = curve(-1., 3., vec![[10., 5., 1.], [15., 5., 1.], [20., 5., 0.]]);
    let guides = [
        NetworkChartGuide {
            patch: 0,
            guide: ChartGuide::Projected(&a),
        },
        NetworkChartGuide {
            patch: 1,
            guide: ChartGuide::Mapped(SurfaceGuide {
                curve: &b,
                direction: Direction::U,
                fixed: 0.,
                span: [4., 8.],
                reverse: false,
            }),
        },
    ];
    let options = GuideOptions {
        quality: GuideQuality::Max,
        flatness: 0.,
        tension: 0.,
        ..GuideOptions::default()
    };
    let fit = |controls| {
        fit_network_chart_guides_with_shape(
            &seeds,
            &[seam()],
            &guides,
            &[[0., 0., 1.], [0., 0., -1.]],
            options,
            controls,
        )
        .unwrap()
    };
    let baseline = fit(NetworkShapeControls {
        flatness: 0.,
        tension: 0.,
        fairness: 0.,
    });
    let configs = [
        NetworkShapeControls {
            flatness: 1.,
            tension: 0.,
            fairness: 0.,
        },
        NetworkShapeControls {
            flatness: 0.,
            tension: 1.,
            fairness: 0.,
        },
        NetworkShapeControls {
            flatness: 0.,
            tension: 0.,
            fairness: 1.,
        },
    ];
    for (i, c) in configs.into_iter().enumerate() {
        let result = fit(c);
        let report = result.shape.as_ref().unwrap();
        let before = [
            report.flatness_before,
            report.tension_before,
            report.fairness_before,
        ][i];
        let after = [
            report.flatness_after,
            report.tension_after,
            report.fairness_after,
        ][i];
        assert!(after < before - 1e-4, "objective {i}: {before} -> {after}");
        assert!(
            report.objective_history.len() > 1
                && report.objective_history.windows(2).all(|w| w[1] < w[0])
        );
        let delta = result
            .patches
            .iter()
            .zip(&baseline.patches)
            .flat_map(|(a, b)| {
                a.surface
                    .poles()
                    .iter()
                    .zip(b.surface.poles())
                    .map(|(&x, &y)| gap(x, y))
            })
            .fold(0., f64::max);
        assert!(delta > 1e-4);
        assert!(result.max_outer_gap_mm < 1e-8 && result.max_projected_chart_pole_gap_mm < 1e-8);
        assert!(result.seams[0].max_shape_operator_gap.unwrap() < 1e-7);
        assert!(result
            .guides
            .iter()
            .all(|x| x.path.max_distance_bound_mm < 1e-8));
        println!("NETWORK-SHAPE kind={i} geometry_delta={delta:.12e} metric={before:.12e}->{after:.12e} objective={:.12e}->{:.12e} bending={:.12e}->{:.12e} variation={:.12e}->{:.12e}",report.objective_history[0],report.objective_history.last().unwrap(),report.bending_before,report.bending_after,report.curvature_variation_before,report.curvature_variation_after);
    }
}
