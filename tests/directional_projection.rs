use witness_x::{
    nurbs::{Axis, IsoCurve, Surface},
    projection::{
        project_curve_directionally, DirectionalProjectionChart, DirectionalProjectionError,
        ProjectionRaySense,
    },
};

fn axis(d: usize, [a, b]: [f64; 2]) -> Axis {
    Axis::new(d, [vec![a; d + 1], vec![b; d + 1]].concat()).unwrap()
}
fn graph(mode: usize) -> Surface {
    let mut p = Vec::new();
    for j in 0..3 {
        for i in 0..3 {
            let mut x = 4. * i as f64;
            let mut y = 4. * j as f64;
            if mode == 1 && i == 1 {
                y += 1.;
            }
            if mode == 2 && j == 1 {
                x += 1.;
            }
            if mode == 3 && i == 1 && j == 1 {
                x += 0.25;
            }
            let z = 0.125 * (i * j) as f64 + 0.0625 * (i * i) as f64 + 0.25 * j as f64;
            p.push([x, y, z]);
        }
    }
    Surface::new(axis(2, [-2., 4.]), axis(2, [10., 20.]), p, vec![1.; 9]).unwrap()
}
fn source_quadratic() -> IsoCurve {
    IsoCurve::new(
        axis(2, [-3., 2.]),
        vec![[2., 2., 7.], [4., 6., 8.], [6., 3., 7.]],
        vec![1., 0.9, 1.],
    )
    .unwrap()
}
fn source_line() -> IsoCurve {
    IsoCurve::new(
        axis(1, [2., 7.]),
        vec![[2., 3., 5.], [6., 5., 6.]],
        vec![1., 0.8],
    )
    .unwrap()
}
fn gap(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.into_iter()
        .zip(b)
        .map(|(x, y)| (x - y).powi(2))
        .sum::<f64>()
        .sqrt()
}
#[test]
fn exact_directional_rational_curve_projection_returns_native_uv_and_editable_world_curve() {
    let a = source_quadratic();
    let s = graph(0);
    let saved = (a.clone(), s.clone());
    let r =
        project_curve_directionally(&a, &s, [0, 1, 2], ProjectionRaySense::NegativeHeight, 1e-5)
            .unwrap();
    assert_eq!(r.chart, DirectionalProjectionChart::Affine);
    assert_eq!(r.original_source_domain, [-3., 2.]);
    assert_eq!(r.original_support_domains, [[-2., 4.], [10., 20.]]);
    assert_eq!(r.native_uv.axis().domain(), a.axis().domain());
    assert_eq!(r.projected_curve.axis().domain(), a.axis().domain());
    assert_eq!(r.projected_curve.axis().degree(), 8);
    assert!(r.signed_travel_bounds_mm[1] < -5.);
    assert!(
        r.whole_original_surface_lift_bound_mm < 1e-5 && r.whole_perpendicular_gap_bound_mm < 1e-5
    );
    assert!(r.max_original_surface_gap_mm < 1e-8 && r.max_original_perpendicular_gap_mm < 1e-8);
    for i in 0..=128 {
        let t = -3. + 5. * i as f64 / 128.;
        let p = a.jet_ordered(t, 0).unwrap()[0];
        let uv = r.native_uv.jet(t).unwrap()[0];
        let q = r.projected_curve.jet_ordered(t, 0).unwrap()[0];
        let x = s.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
        assert!((p[0] - q[0]).hypot(p[1] - q[1]) < 1e-8 && gap(q, x) < 1e-8);
        assert!((uv[0] - (-2. + 6. * p[0] / 8.)).abs() < 1e-10);
        assert!((uv[1] - (10. + 10. * p[1] / 8.)).abs() < 1e-10);
    }
    assert_eq!((a, s), saved);
    println!(
        "DIRECTIONAL-AFFINE bound_mm={:.12e} lift_mm={:.12e} tangent_mm={:.12e} travel={:?}",
        r.whole_perpendicular_gap_bound_mm,
        r.whole_original_surface_lift_bound_mm,
        r.max_chain_rule_tangent_gap_mm,
        r.signed_travel_bounds_mm
    );
}
#[test]
fn nonlinear_shear_inverse_preserves_rational_original_and_direction() {
    for mode in [1, 2] {
        let a = source_line();
        let s = graph(mode);
        let saved = (a.clone(), s.clone());
        let r = project_curve_directionally(
            &a,
            &s,
            [0, 1, 2],
            ProjectionRaySense::NegativeHeight,
            1e-5,
        )
        .unwrap();
        let expected = if mode == 1 {
            DirectionalProjectionChart::TriangularQuadraticShear { coefficient: 0.25 }
        } else {
            DirectionalProjectionChart::TransposedQuadraticShear { coefficient: 0.25 }
        };
        assert_eq!(r.chart, expected);
        assert_eq!(r.native_uv.axis().degree(), 2);
        assert_eq!(r.projected_curve.axis().degree(), 8);
        assert!(r.native_uv.weights().iter().any(|&w| w < 1.));
        assert!(r.signed_travel_bounds_mm[1] < -3.);
        assert!(
            r.whole_original_surface_lift_bound_mm < 1e-5
                && r.whole_perpendicular_gap_bound_mm < 1e-5
        );
        for i in 0..=128 {
            let t = 2. + 5. * i as f64 / 128.;
            let p = a.jet_ordered(t, 0).unwrap()[0];
            let x = p[0] / 8.;
            let y = p[1] / 8.;
            let [u, v] = if mode == 1 {
                [x, y - 0.25 * x * (1. - x)]
            } else {
                [x - 0.25 * y * (1. - y), y]
            };
            let actual = r.native_uv.jet(t).unwrap()[0];
            assert!((actual[0] - (-2. + 6. * u)).hypot(actual[1] - (10. + 10. * v)) < 1e-8);
            let q = r.projected_curve.jet_ordered(t, 0).unwrap()[0];
            assert!(gap(q, s.jet_ordered(actual[0], actual[1], 0).unwrap()[0][0]) < 1e-8);
            assert!((q[0] - p[0]).hypot(q[1] - p[1]) < 1e-8);
        }
        let midpoint = r.native_uv.jet(4.5).unwrap()[0];
        let ends = r.native_uv.poles();
        // Nonaffine inverse at a rational midpoint, not a Cartesian-control
        // transformation or linear interpolation of the endpoint UV points.
        assert!(
            (midpoint[0] - 0.5 * (ends[0][0] + ends[2][0]))
                .hypot(midpoint[1] - 0.5 * (ends[0][1] + ends[2][1]))
                > 0.01
        );
        assert_eq!((a, s), saved);
        println!(
            "DIRECTIONAL-SHEAR {:?} original_mm={:.12e} lift_mm={:.12e} tangent_mm={:.12e}",
            r.chart,
            r.whole_perpendicular_gap_bound_mm,
            r.whole_original_surface_lift_bound_mm,
            r.max_chain_rule_tangent_gap_mm
        );
    }
}
#[test]
fn outside_chart_wrong_ray_nonadmitted_chart_and_degree_refuse_quantitatively() {
    let outside = IsoCurve::new(
        axis(1, [0., 1.]),
        vec![[-1., 3., 5.], [6., 5., 6.]],
        vec![1.; 2],
    )
    .unwrap();
    assert!(
        matches!(project_curve_directionally(&outside,&graph(0),[0,1,2],ProjectionRaySense::BothDirections,1e-5),Err(DirectionalProjectionError::OutsideChart{max_normalized_hull_violation})if max_normalized_hull_violation==0.125)
    );
    assert!(
        matches!(project_curve_directionally(&source_line(),&graph(1),[0,1,2],ProjectionRaySense::PositiveHeight,1e-5),Err(DirectionalProjectionError::DirectionRefusal{signed_travel_bounds_mm})if signed_travel_bounds_mm[1]<0.)
    );
    assert!(
        matches!(project_curve_directionally(&source_line(),&graph(3),[0,1,2],ProjectionRaySense::BothDirections,1e-5),Err(DirectionalProjectionError::UnsupportedChart{coefficient_gap_mm,..})if coefficient_gap_mm>0.1)
    );
    assert!(matches!(
        project_curve_directionally(
            &source_quadratic(),
            &graph(1),
            [0, 1, 2],
            ProjectionRaySense::BothDirections,
            1e-5
        ),
        Err(DirectionalProjectionError::CompositionBudget {
            required_degree: 16,
            maximum_degree: 12
        })
    ));
}
