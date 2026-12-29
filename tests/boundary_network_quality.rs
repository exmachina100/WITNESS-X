use witness_x::{
    boundary::{
        fit_adaptive_network_chart_guides, fit_network_chart_guides, ChartGuide, GuideOptions,
        NetworkAdaptiveQualityError, NetworkChartGuide, NetworkQualityBudget,
        NetworkQualityOutcome, SurfaceGuide,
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
    let a = (0..4)
        .flat_map(|j| (0..4).map(move |i| [10. * i as f64 / 3., 10. * j as f64 / 3., 0.]))
        .collect();
    let b = (0..4)
        .flat_map(|j| {
            (0..4).map(move |i| [10. + 10. * i as f64 / 3., 10. - 10. * j as f64 / 3., 0.])
        })
        .collect();
    vec![
        Surface::new(bezier(3, -2., 2.), bezier(3, 10., 30.), a, vec![1.; 16]).unwrap(),
        Surface::new(bezier(3, 4., 8.), bezier(3, -3., 3.), b, vec![1.; 16]).unwrap(),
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
// H=16*s²(1-s)² at y=5; x is global 20 mm coordinate. This
// polynomial restriction has degree four, irreducible on a cubic support.
fn quartic(a: f64, b: f64) -> IsoCurve {
    let x = [a / 20., b / 20.];
    let p = [
        x[0] * (1. - x[0]),
        (x[0] * (1. - x[1]) + x[1] * (1. - x[0])) / 2.,
        x[1] * (1. - x[1]),
    ];
    let c2 = [1., 2., 1.];
    let c4 = [1., 4., 6., 4., 1.];
    let mut z = [0.; 5];
    for i in 0..3 {
        for j in 0..3 {
            z[i + j] += 16. * p[i] * p[j] * c2[i] * c2[j] / c4[i + j];
        }
    }
    let poles = (0..5)
        .map(|i| [a + (b - a) * i as f64 / 4., 5., z[i]])
        .collect();
    IsoCurve::new(bezier(4, -2., 7.), poles, vec![1.; 5]).unwrap()
}
#[test]
fn cubic_refusal_escalates_to_exact_quartic_network_with_ranked_alternatives() {
    let seeds = surfaces();
    let original = seeds.clone();
    let a = quartic(0., 10.);
    let b = quartic(10., 20.);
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
    let normals = [[0., 0., 1.], [0., 0., -1.]];
    let opt = GuideOptions::default();
    assert!(fit_network_chart_guides(&seeds, &[seam()], &guides, &normals, opt).is_err());
    let fit = fit_adaptive_network_chart_guides(
        &seeds,
        &[seam()],
        &guides,
        &normals,
        opt,
        None,
        NetworkQualityBudget::default(),
    )
    .unwrap();
    assert_eq!(fit.attempts.len(), 4);
    assert!(matches!(
        fit.attempts[0].outcome,
        NetworkQualityOutcome::Refused(_)
    ));
    let NetworkQualityOutcome::Feasible(ref quartic) = fit.attempts[1].outcome else {
        panic!("{:?}", fit.attempts[1]);
    };
    assert_eq!(quartic.max_actual_degree, 4);
    let NetworkQualityOutcome::Feasible(ref selected) = fit.attempts[fit.selected_attempt].outcome
    else {
        panic!("must select feasible")
    };
    assert!(selected.total_poles <= 256 && selected.max_actual_degree >= 4);
    assert!(fit
        .selected
        .guides
        .iter()
        .all(|g| g.path.max_distance_bound_mm < 1e-8));
    assert!(
        fit.selected.max_outer_gap_mm < 1e-8 && fit.selected.max_projected_chart_pole_gap_mm < 1e-8
    );
    assert!(fit.selected.seams[0].max_shape_operator_gap.unwrap() < 1e-7);
    for i in 0..=64 {
        let f = i as f64 / 64.;
        let actual = fit.selected.patches[0]
            .surface
            .jet_ordered(-2. + 4. * f, 20., 0)
            .unwrap()[0][0];
        let target = a.jet_ordered(-2. + 9. * f, 0).unwrap()[0];
        assert!(gap(actual, target) < 1e-8);
    }
    assert_eq!(seeds, original);
    println!("NETWORK-QUALITY selected_floor={} selected_poles={} objective={:.12e} residual_ratio={:.12e} attempts={:?}",fit.attempts[fit.selected_attempt].degree_floor,selected.total_poles,selected.geometric_objective,selected.max_normalized_residual,fit.attempts);
}
#[test]
fn exact_quality_search_respects_degree_pole_and_attempt_budgets() {
    let seeds = surfaces();
    let a = quartic(0., 10.);
    let b = quartic(10., 20.);
    let guides = [
        NetworkChartGuide {
            patch: 0,
            guide: ChartGuide::Projected(&a),
        },
        NetworkChartGuide {
            patch: 1,
            guide: ChartGuide::Projected(&b),
        },
    ];
    let normals = [[0., 0., 1.], [0., 0., -1.]];
    for budget in [
        NetworkQualityBudget {
            max_degree: 3,
            max_attempts: 4,
            max_total_poles: 256,
        },
        NetworkQualityBudget {
            max_degree: 6,
            max_attempts: 1,
            max_total_poles: 256,
        },
        NetworkQualityBudget {
            max_degree: 6,
            max_attempts: 4,
            max_total_poles: 40,
        },
    ] {
        match fit_adaptive_network_chart_guides(
            &seeds,
            &[seam()],
            &guides,
            &normals,
            GuideOptions::default(),
            None,
            budget,
        ) {
            Err(NetworkAdaptiveQualityError::NoFeasible { attempts }) => {
                assert!(attempts.len() <= budget.max_attempts);
                assert!(attempts
                    .iter()
                    .all(|a| matches!(a.outcome, NetworkQualityOutcome::Refused(_))));
            }
            other => panic!("budget must not silently approximate: {other:?}"),
        }
    }
}
