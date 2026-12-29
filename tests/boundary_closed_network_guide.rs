use witness_x::{
    boundary::{
        fit_routed_closed_network_guide, GuideFitError, GuideOptions, GuideQuality,
        NetworkGuideFitError,
    },
    network::{Edge, EdgeRef, Seam},
    nurbs::{Axis, IsoCurve, Surface},
    Point,
};
fn axis(d: usize, [a, b]: [f64; 2]) -> Axis {
    Axis::new(d, [vec![a; d + 1], vec![b; d + 1]].concat()).unwrap()
}
fn gap(a: Point, b: Point) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y).powi(2))
        .sum::<f64>()
        .sqrt()
}
fn seeds() -> Vec<Surface> {
    let mut result = Vec::new();
    for p in 0..2 {
        let x0 = 10. * p as f64;
        let y0 = if p == 0 { 0. } else { 10. };
        let dy = if p == 0 { 10. } else { -10. };
        let mut poles = Vec::new();
        for j in 0..6 {
            for i in 0..6 {
                let a = x0 - 10.;
                let b = y0 - 5.;
                let u = i as f64;
                let v = j as f64;
                let xx = a * a + 4. * a * u + 5. * u * (u - 1.);
                let yy = b * b + 2. * b * dy * v / 5. + dy * dy * v * (v - 1.) / 20.;
                let perturb = if p == 0 && i == 2 && j == 2 {
                    0.9
                } else if p == 0 && i == 1 && j == 3 {
                    -0.6
                } else if p == 1 && i == 3 && j == 3 {
                    0.8
                } else {
                    0.
                };
                poles.push([
                    x0 + 2. * u,
                    y0 + dy * v / 5.,
                    0.04 * (9. - xx - yy) + perturb,
                ]);
            }
        }
        let (u, v) = if p == 0 {
            (axis(5, [-2., 2.]), axis(5, [10., 30.]))
        } else {
            (axis(5, [4., 8.]), axis(5, [-3., 3.]))
        };
        result.push(Surface::new(u, v, poles, vec![1.; 36]).unwrap());
    }
    result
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
fn circle(start: f64) -> IsoCurve {
    let a = [
        start,
        start + std::f64::consts::FRAC_PI_2,
        start + std::f64::consts::PI,
        start + 3. * std::f64::consts::FRAC_PI_2,
    ];
    let mut points = Vec::new();
    let mut w = Vec::new();
    let q = |a: f64| [a.cos(), a.sin()];
    for (i, &theta) in a.iter().enumerate() {
        let x = q(theta);
        let y = q(theta + std::f64::consts::FRAC_PI_2);
        let p = |u: [f64; 2]| [10. + 3. * u[0], 5. + 3. * u[1], 0.];
        points.push(p(x));
        points.push(p([x[0] + y[0], x[1] + y[1]]));
        w.push(1.);
        w.push(0.5_f64.sqrt());
        if i == 3 {
            points.push(points[0]);
            w.push(1.);
        }
    }
    IsoCurve::new(
        Axis::new(2, vec![2., 2., 2., 4., 4., 7., 7., 9., 9., 12., 12., 12.]).unwrap(),
        points,
        w,
    )
    .unwrap()
}
fn options() -> GuideOptions {
    GuideOptions {
        quality: GuideQuality::Max,
        flatness: 0.,
        tension: 0.,
        ..GuideOptions::default()
    }
}
#[test]
fn periodic_original_knot_crossing_returns_to_beginning_chart() {
    let seeds = seeds();
    let original = seeds.clone();
    let source = circle(std::f64::consts::FRAC_PI_2);
    let immutable = source.clone();
    let fit = fit_routed_closed_network_guide(
        &seeds,
        &[seam()],
        &source,
        &[[0., 0., 1.], [0., 0., -1.]],
        options(),
    )
    .unwrap();
    assert_eq!(fit.original_span_count, 4);
    assert_eq!(fit.segments.len(), 4);
    assert_eq!(fit.crossings.len(), 2);
    assert!(fit.crossings.iter().all(|r| r.at_original_knot));
    assert_eq!(
        fit.crossings.iter().filter(|r| r.periodic_closure).count(),
        1
    );
    assert!(fit.output_periodic_gap_mm < 1e-8 && fit.output_periodic_angle_deg < 1e-7);
    assert!(
        fit.max_original_sample_gap_mm < 1e-8
            && fit.max_original_sample_tangent_angle_deg < 1e-7
            && fit.max_segment_distance_bound_mm < 1e-8
    );
    assert_eq!(fit.original_stations, 260);
    assert!(
        fit.fit.max_outer_gap_mm < 1e-8 && fit.fit.seams[0].max_shape_operator_gap.unwrap() < 1e-7
    );
    let movement = fit
        .fit
        .patches
        .iter()
        .zip(&seeds)
        .flat_map(|(a, b)| {
            a.surface
                .poles()
                .iter()
                .zip(b.poles())
                .map(|(&x, &y)| gap(x, y))
        })
        .fold(0., f64::max);
    assert!(movement > 0.05);
    for k in 0..=128 {
        let t = 2. + 10. * k as f64 / 128.;
        let p = source.jet_ordered(t, 0).unwrap()[0];
        let (patch, u, v) = if p[0] <= 10. {
            (0, -2. + 4. * p[0] / 10., 10. + 2. * p[1])
        } else {
            (1, 4. + 4. * (p[0] - 10.) / 10., 3. - 0.6 * p[1])
        };
        let actual = fit.fit.patches[patch].surface.jet_ordered(u, v, 0).unwrap()[0][0];
        assert!(gap(actual, p) < 1e-8);
    }
    assert_eq!(seeds, original);
    assert_eq!(source, immutable);
    println!("CLOSED-GUIDE knots={} closure_crossing=1 edit_mm={movement:.12e} whole_bound_mm={:.12e} original_gap_mm={:.12e} periodic_gap_mm={:.12e} periodic_angle_deg={:.12e}",fit.original_span_count,fit.max_segment_distance_bound_mm,fit.max_original_sample_gap_mm,fit.output_periodic_gap_mm,fit.output_periodic_angle_deg);
}
#[test]
fn rotated_closed_rational_guide_splits_inside_original_spans() {
    let source = circle(std::f64::consts::PI / 6.);
    let fit = fit_routed_closed_network_guide(
        &seeds(),
        &[seam()],
        &source,
        &[[0., 0., 1.], [0., 0., -1.]],
        options(),
    )
    .unwrap();
    assert_eq!(fit.segments.len(), 6);
    assert_eq!(fit.crossings.len(), 2);
    assert!(fit
        .crossings
        .iter()
        .all(|r| !r.at_original_knot && !r.periodic_closure));
    assert_eq!(
        fit.segments.first().unwrap().segment.patch,
        fit.segments.last().unwrap().segment.patch
    );
    assert_eq!(fit.segments.first().unwrap().segment.source_domain[0], 2.);
    assert_eq!(fit.segments.last().unwrap().segment.source_domain[1], 12.);
    assert!(fit
        .segments
        .windows(2)
        .all(|w| w[0].segment.source_domain[1] == w[1].segment.source_domain[0]));
    assert!(fit.output_periodic_gap_mm < 1e-8 && fit.output_periodic_angle_deg < 1e-7);
    assert!(fit.max_original_sample_gap_mm < 1e-8 && fit.max_segment_distance_bound_mm < 1e-8);
    assert!(
        fit.fit.max_outer_gap_mm < 1e-8 && fit.fit.seams[0].max_shape_operator_gap.unwrap() < 1e-7
    );
    println!("CLOSED-GUIDE-INTERNAL spans={} parts={} original_gap_mm={:.12e} whole_bound_mm={:.12e} periodic_gap_mm={:.12e}",fit.original_span_count,fit.segments.len(),fit.max_original_sample_gap_mm,fit.max_segment_distance_bound_mm,fit.output_periodic_gap_mm);
}
#[test]
fn broken_periodicity_and_corner_refuse_before_any_surface() {
    let source = circle(std::f64::consts::PI / 6.);
    for i in [1, 8] {
        let mut points = source.poles().to_vec();
        points[i][0] += 0.02;
        let bad = IsoCurve::new(source.axis().clone(), points, source.weights().to_vec()).unwrap();
        let result = fit_routed_closed_network_guide(
            &seeds(),
            &[seam()],
            &bad,
            &[[0., 0., 1.], [0., 0., -1.]],
            options(),
        );
        match result {
            Err(NetworkGuideFitError::Guide(GuideFitError::Tolerance { .. })) => {}
            other => panic!("expected source smooth closure refusal, got {other:?}"),
        }
    }
}

fn chord(delta: f64) -> IsoCurve {
    IsoCurve::new(
        axis(2, [20., 24.]),
        vec![
            [6., 5., -0.28 + delta],
            [10., 5., 1. + delta],
            [14., 5., -0.28 + delta],
        ],
        vec![1.; 3],
    )
    .unwrap()
}

#[test]
fn simultaneous_independent_closed_and_open_originals() {
    use witness_x::boundary::{fit_multiple_routed_network_guides, RoutedOriginalNetworkGuide};
    let seeds = seeds();
    let immutable = seeds.clone();
    let closed = circle(std::f64::consts::FRAC_PI_2);
    let open = chord(0.);
    let result = fit_multiple_routed_network_guides(
        &seeds,
        &[seam()],
        &[
            RoutedOriginalNetworkGuide {
                source: &closed,
                closed: true,
            },
            RoutedOriginalNetworkGuide {
                source: &open,
                closed: false,
            },
        ],
        &[[0., 0., 1.], [0., 0., -1.]],
        options(),
    )
    .unwrap();
    assert_eq!(result.originals.len(), 2);
    assert_eq!(result.fit.guides.len(), 6);
    for (i, r) in result.originals.iter().enumerate() {
        assert_eq!(r.original_index, i);
        assert!(r.max_original_sample_gap_mm < 1e-8 && r.max_segment_distance_bound_mm < 1e-8);
        assert!(r.max_original_sample_tangent_angle_deg < 1e-7);
        assert_eq!(r.output_periodic.is_some(), i == 0);
        assert_eq!(
            r.original_source_domain,
            if i == 0 { [2., 12.] } else { [20., 24.] }
        );
    }
    assert!(
        result.fit.max_outer_gap_mm < 1e-8
            && result.fit.seams[0].max_shape_operator_gap.unwrap() < 1e-7
    );
    let movement = result
        .fit
        .patches
        .iter()
        .zip(&seeds)
        .flat_map(|(a, b)| {
            a.surface
                .poles()
                .iter()
                .zip(b.poles())
                .map(|(&x, &y)| gap(x, y))
        })
        .fold(0., f64::max);
    assert!(movement > 0.05);
    for k in 0..=128 {
        for source in [&closed, &open] {
            let [a, b] = source.axis().domain();
            let p = source
                .jet_ordered(a + (b - a) * k as f64 / 128., 0)
                .unwrap()[0];
            let (patch, u, v) = if p[0] <= 10. {
                (0, -2. + 4. * p[0] / 10., 10. + 2. * p[1])
            } else {
                (1, 4. + 4. * (p[0] - 10.) / 10., 3. - 0.6 * p[1])
            };
            assert!(
                gap(
                    result.fit.patches[patch]
                        .surface
                        .jet_ordered(u, v, 0)
                        .unwrap()[0][0],
                    p
                ) < 1e-8
            );
        }
    }
    assert_eq!(seeds, immutable);
    println!("MULTI-ROUTED originals=2 parts=6 movement={movement:.12e} bound={:.12e} original_gap={:.12e}",result.originals.iter().map(|r|r.max_segment_distance_bound_mm).fold(0.,f64::max),result.originals.iter().map(|r|r.max_original_sample_gap_mm).fold(0.,f64::max));
}

#[test]
fn conflicting_routed_crossing_refuses_transaction_deterministically() {
    use witness_x::boundary::{fit_multiple_routed_network_guides, RoutedOriginalNetworkGuide};
    let seeds = seeds();
    let immutable = seeds.clone();
    let closed = circle(std::f64::consts::FRAC_PI_2);
    let open = chord(0.1);
    let inputs = [
        RoutedOriginalNetworkGuide {
            source: &closed,
            closed: true,
        },
        RoutedOriginalNetworkGuide {
            source: &open,
            closed: false,
        },
    ];
    let run = || {
        fit_multiple_routed_network_guides(
            &seeds,
            &[seam()],
            &inputs,
            &[[0., 0., 1.], [0., 0., -1.]],
            options(),
        )
    };
    let err = run().unwrap_err();
    assert!(
        matches!(err, NetworkGuideFitError::Guide(GuideFitError::Solve {
        cause: witness_x::network::NetworkError::Solve(witness_x::constraints::SolveError::Infeasible),
        max_seed_guide_gap_mm,
    }) if (max_seed_guide_gap_mm-0.1).abs()<1e-10)
    );
    assert_eq!(err, run().unwrap_err());
    assert_eq!(seeds, immutable);
    println!("MULTI-ROUTED-CONFLICT {err:?}");
}

fn shear_seeds() -> Vec<Surface> {
    (0..2)
        .map(|p| {
            let mut poles = Vec::new();
            for j in 0..5 {
                for i in 0..5 {
                    let f = j as f64 / 4.;
                    let bend = 2. * (j * (4 - j)) as f64 / 12.;
                    let y = if p == 0 { 10. * f } else { 10. * (1. - f) };
                    let z = if p == 0 && i == 2 && j == 2 {
                        0.8
                    } else if p == 1 && i == 3 && j == 2 {
                        -0.7
                    } else {
                        0.
                    };
                    poles.push([10. * p as f64 + 2.5 * i as f64 + bend, y, z]);
                }
            }
            Surface::new(axis(4, [-1., 3.]), axis(4, [5., 15.]), poles, vec![1.; 25]).unwrap()
        })
        .collect()
}

#[test]
fn exact_rational_inverse_routes_across_a_curved_support_seam() {
    use witness_x::boundary::{
        fit_multiple_routed_network_guides, ProjectedChart, RoutedOriginalNetworkGuide,
    };
    let seeds = shear_seeds();
    let immutable = seeds.clone();
    let source = IsoCurve::new(
        axis(1, [20., 30.]),
        vec![[6., 5., 0.], [14., 5., 0.]],
        vec![1., 0.8],
    )
    .unwrap();
    let result = fit_multiple_routed_network_guides(
        &seeds,
        &[seam()],
        &[RoutedOriginalNetworkGuide {
            source: &source,
            closed: false,
        }],
        &[[0., 0., 1.], [0., 0., -1.]],
        GuideOptions {
            quality: GuideQuality::High,
            ..options()
        },
    )
    .unwrap();
    let r = &result.originals[0];
    assert_eq!(r.segments.len(), 2);
    assert_eq!(r.crossings.len(), 1);
    assert!(result.fit.guides.iter().all(|g|matches!(g.chart,ProjectedChart::TransposedQuadraticShear{coefficient} if (coefficient-0.2).abs()<1e-10)));
    let cross = &r.crossings[0].crossing;
    let p = source.jet_ordered(cross.source_parameter, 0).unwrap()[0];
    let y = p[1] / 10.;
    assert!((p[0] - 10. - 2. * y * (1. - y)).abs() < 1e-10);
    assert!((p[0] - 10.).abs() > 0.3);
    assert!(cross.max_normalized_projection_error < 1e-12);
    assert!(
        r.max_segment_distance_bound_mm < 1e-8
            && r.max_original_sample_gap_mm < 1e-8
            && r.max_original_sample_tangent_angle_deg < 1e-7
    );
    assert!(
        result.fit.max_outer_gap_mm < 1e-8
            && result.fit.seams[0].max_shape_operator_gap.unwrap() < 1e-7
    );
    let movement = result
        .fit
        .patches
        .iter()
        .zip(&seeds)
        .flat_map(|(a, b)| {
            a.surface
                .poles()
                .iter()
                .zip(b.poles())
                .map(|(&x, &y)| gap(x, y))
        })
        .fold(0., f64::max);
    assert!(movement > 0.05);
    for i in 0..=128 {
        let p = source.jet_ordered(20. + 10. * i as f64 / 128., 0).unwrap()[0];
        let y = p[1] / 10.;
        let x = p[0] - 2. * y * (1. - y);
        let (patch, u, v) = if x <= 10. {
            (0, -1. + 4. * x / 10., 5. + 10. * y)
        } else {
            (1, -1. + 4. * (x - 10.) / 10., 15. - 10. * y)
        };
        let q = result.fit.patches[patch]
            .surface
            .jet_ordered(u, v, 0)
            .unwrap()[0][0];
        assert!(gap(p, q) < 1e-8);
    }
    assert_eq!(seeds, immutable);
    println!("NONAFFINE-ROUTE seam_x={:.12e} t={:.12e} movement={movement:.12e} bound={:.12e} gap={:.12e}",p[0],cross.source_parameter,r.max_segment_distance_bound_mm,r.max_original_sample_gap_mm);
}

#[test]
fn nonaffine_retrace_or_exterior_fails_closed() {
    use witness_x::boundary::{fit_multiple_routed_network_guides, RoutedOriginalNetworkGuide};
    let seeds = shear_seeds();
    let immutable = seeds.clone();
    let source = IsoCurve::new(
        axis(2, [0., 1.]),
        vec![[6., 3., 0.], [20., 5., 0.], [6., 7., 0.]],
        vec![1.; 3],
    )
    .unwrap();
    let result = fit_multiple_routed_network_guides(
        &seeds,
        &[seam()],
        &[RoutedOriginalNetworkGuide {
            source: &source,
            closed: false,
        }],
        &[[0., 0., 1.], [0., 0., -1.]],
        options(),
    );
    assert!(matches!(
        result,
        Err(NetworkGuideFitError::Guide(
            GuideFitError::Unsupported { .. }
        ))
    ));
    assert_eq!(seeds, immutable);
}

#[test]
fn oblique_curved_chart_source_solver_conditioning_refuses_without_mutation() {
    use witness_x::boundary::{fit_multiple_routed_network_guides, RoutedOriginalNetworkGuide};
    let seeds = shear_seeds();
    let immutable = seeds.clone();
    let source = IsoCurve::new(
        axis(1, [20., 30.]),
        vec![[6., 3., 0.], [14., 7., 0.]],
        vec![1.; 2],
    )
    .unwrap();
    let result = fit_multiple_routed_network_guides(
        &seeds,
        &[seam()],
        &[RoutedOriginalNetworkGuide {
            source: &source,
            closed: false,
        }],
        &[[0., 0., 1.], [0., 0., -1.]],
        GuideOptions {
            quality: GuideQuality::High,
            ..options()
        },
    );
    assert!(
        matches!(result,Err(NetworkGuideFitError::Guide(GuideFitError::Solve{cause:witness_x::network::NetworkError::Solve(witness_x::constraints::SolveError::IllConditioned),max_seed_guide_gap_mm})) if max_seed_guide_gap_mm>0.05)
    );
    assert_eq!(seeds, immutable);
}
