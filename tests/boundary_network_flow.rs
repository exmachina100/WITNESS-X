use witness_x::{
    boundary::{
        fit_network_chart_guides_with_shape, BoundaryFlow, ChartGuide, GuideOptions, GuideQuality,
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
    let mut result = Vec::new();
    for p in 0..2 {
        let a = 10. * p as f64;
        let b = if p == 0 { 0. } else { 10. };
        let dy = if p == 0 { 10. } else { -10. };
        let mut poles = Vec::new();
        for j in 0..6 {
            for i in 0..6 {
                let (i, j) = (i as f64, j as f64);
                let x = a + 2. * i;
                let y = b + dy * j / 5.;
                let xx = a * a + 4. * a * i + 5. * i * (i - 1.);
                let yy = b * b + 2. * b * dy * j / 5. + dy * dy * j * (j - 1.) / 20.;
                let perturb = if p == 0 && i == 1. && j == 1. {
                    0.9
                } else if p == 0 && i == 2. && j == 4. {
                    -0.6
                } else if p == 1 && i == 4. && j == 2. {
                    0.6
                } else {
                    0.
                };
                poles.push([x, y, 0.012 * xx + 0.04 * yy + 0.02 * x * y + perturb]);
            }
        }
        let (u, v) = if p == 0 {
            (bezier(5, -2., 2.), bezier(5, 10., 30.))
        } else {
            (bezier(5, 4., 8.), bezier(5, -3., 3.))
        };
        result.push(Surface::new(u, v, poles, vec![1.; 36]).unwrap());
    }
    result
}
fn guide(a: f64, b: f64, bump: [f64; 3]) -> IsoCurve {
    let x = [a, (a + b) / 2., b];
    let xx = [a * a, a * b, b * b];
    curve(
        -2.,
        3.,
        (0..3)
            .map(|i| [x[i], 5., 0.012 * xx[i] + 1. + 0.1 * x[i] + bump[i]])
            .collect(),
    )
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
fn real_exterior_flow_choices_across_reversed_c2_seam() {
    let seeds = surfaces();
    let a = guide(0., 10., [0., 1., 1.]);
    let b = guide(10., 20., [1., 1., 0.]);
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
    let fit = |mode| {
        fit_network_chart_guides_with_shape(
            &seeds,
            &[seam()],
            &guides,
            &[[0., 0., 1.], [0., 0., -1.]],
            GuideOptions {
                quality: GuideQuality::Max,
                flatness: 0.,
                tension: 0.,
                boundary_flow: mode,
                ..GuideOptions::default()
            },
            NetworkShapeControls {
                flatness: 0.,
                tension: 0.,
                fairness: 0.,
            },
        )
        .unwrap()
    };
    let baseline = fit(BoundaryFlow::Natural);
    assert!(baseline.shape.as_ref().unwrap().flow.is_none());
    let delta = |a: &witness_x::boundary::NetworkChartGuideFit,
                 b: &witness_x::boundary::NetworkChartGuideFit| {
        a.patches
            .iter()
            .zip(&b.patches)
            .flat_map(|(a, b)| {
                a.surface
                    .poles()
                    .iter()
                    .zip(b.surface.poles())
                    .map(|(&x, &y)| gap(x, y))
            })
            .fold(0., f64::max)
    };
    let mut results = vec![];
    for mode in [
        BoundaryFlow::Normal,
        BoundaryFlow::Next,
        BoundaryFlow::Adjacent,
    ] {
        let r = fit(mode);
        let shape = r.shape.as_ref().unwrap();
        let report = shape.flow.as_ref().unwrap();
        assert_eq!(report.mode, mode);
        assert!(report.cross_seam_paths >= 8);
        assert!(report.objective_rows > 10);
        assert!(report.after_mm2 < report.before_mm2 - 1e-5);
        let movement = delta(&r, &baseline);
        assert!(movement > 1e-4);
        assert!(r.guides.iter().all(|x| x.path.max_distance_bound_mm < 1e-8));
        assert!(r.max_projected_chart_pole_gap_mm < 1e-8 && r.max_outer_gap_mm < 1e-8);
        assert!(r.seams[0].max_shape_operator_gap.unwrap() < 1e-7);
        println!("NETWORK-FLOW {:?} exterior_paths={} cross_seam={} rows={} geometry_delta_mm={:.12e} flow_mm2={:.12e}->{:.12e}",mode,report.exterior_paths,report.cross_seam_paths,report.objective_rows,movement,report.before_mm2,report.after_mm2);
        for other in &results {
            assert!(delta(&r, other) > 1e-4);
        }
        results.push(r);
    }
}
