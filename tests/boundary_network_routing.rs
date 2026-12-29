use witness_x::{
    boundary::{fit_routed_network_guide, GuideFitError, GuideOptions, NetworkGuideFitError},
    network::{Edge, EdgeRef, Seam},
    nurbs::{Axis, IsoCurve, Surface},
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
fn gap(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y).powi(2))
        .sum::<f64>()
        .sqrt()
}
fn diagonal(x: [f64; 2], y: [f64; 2], length: f64, r: f64) -> IsoCurve {
    let a = x.map(|p| p / length);
    let b = y.map(|p| p / 10.);
    let p = [
        a[0] * (1. - a[0]),
        (a[0] * (1. - a[1]) + a[1] * (1. - a[0])) / 2.,
        a[1] * (1. - a[1]),
    ];
    let q = [
        b[0] * (1. - b[0]),
        (b[0] * (1. - b[1]) + b[1] * (1. - b[0])) / 2.,
        b[1] * (1. - b[1]),
    ];
    let c2 = [1., 2., 1.];
    let c4 = [1., 4., 6., 4., 1.];
    let mut z = [0.; 5];
    for i in 0..3 {
        for j in 0..3 {
            z[i + j] += 16. * p[i] * q[j] * c2[i] * c2[j] / c4[i + j];
        }
    }
    let poles = (0..5)
        .map(|i| {
            let t = i as f64 / 4.;
            [x[0] + (x[1] - x[0]) * t, y[0] + (y[1] - y[0]) * t, z[i]]
        })
        .collect();
    IsoCurve::new(
        bezier(4, 2., 7.),
        poles,
        (0..5).map(|i| r.powi(i)).collect(),
    )
    .unwrap()
}
#[test]
fn original_rational_guide_routes_and_splits_across_reversed_native_seam() {
    let seeds = surfaces();
    let original = seeds.clone();
    let r = 0.7;
    let source = diagonal([2., 17.], [3., 8.], 20., r);
    let fit = fit_routed_network_guide(
        &seeds,
        &[seam()],
        &source,
        &[[0., 0., 1.], [0., 0., -1.]],
        GuideOptions::default(),
    )
    .unwrap();
    assert_eq!(fit.segments.len(), 2);
    assert_eq!(fit.crossings.len(), 1);
    let f = 8. / 15.;
    let t = f / (r + (1. - r) * f);
    let crossing = 2. + 5. * t;
    assert!((fit.crossings[0].source_parameter - crossing).abs() < 1e-12);
    assert_eq!(fit.segments[0].patch, 0);
    assert_eq!(fit.segments[1].patch, 1);
    assert_eq!(
        fit.segments[0].source_domain[1],
        fit.segments[1].source_domain[0]
    );
    assert_eq!(fit.original_source_domain, [2., 7.]);
    assert!(fit.crossings[0].max_normalized_projection_error < 1e-12);
    assert!(
        (fit.crossings[0].from_normalized_along + fit.crossings[0].to_normalized_along - 1.).abs()
            < 1e-12
    );
    assert!(
        fit.max_original_sample_gap_mm < 1e-8 && fit.max_original_sample_tangent_angle_deg < 1e-7
    );
    for k in 0..=80 {
        let f = k as f64 / 80.;
        let point = source.jet_ordered(2. + 5. * f, 0).unwrap()[0];
        let (patch, u, v) = if point[0] <= 10. {
            (0, -2. + 4. * point[0] / 10., 10. + 2. * point[1])
        } else {
            (1, 4. + 4. * (point[0] - 10.) / 10., 3. - 0.6 * point[1])
        };
        assert!(
            gap(
                fit.fit.patches[patch].surface.jet_ordered(u, v, 0).unwrap()[0][0],
                point
            ) < 1e-8
        );
    }
    assert!(fit.fit.seams[0].max_shape_operator_gap.unwrap() < 1e-7);
    assert!(fit.fit.max_outer_gap_mm < 1e-8);
    assert_eq!(seeds, original);
    println!("ROUTED-RATIONAL segments=2 source_t={:.12e} residual_mm={:.12e} angle_deg={:.12e} seam_projection={:.12e}",fit.crossings[0].source_parameter,fit.max_original_sample_gap_mm,fit.max_original_sample_tangent_angle_deg,fit.crossings[0].max_normalized_projection_error);
}
#[test]
fn one_original_guide_routes_across_three_native_supports() {
    let mut seeds = surfaces();
    let c = (0..4)
        .flat_map(|j| (0..4).map(move |i| [20. + 10. * i as f64 / 3., 10. * j as f64 / 3., 0.]))
        .collect();
    seeds.push(Surface::new(bezier(3, 1., 4.), bezier(3, -2., 3.), c, vec![1.; 16]).unwrap());
    let seams = [
        seam(),
        Seam {
            a: EdgeRef {
                patch: 1,
                edge: Edge::UMax,
            },
            b: EdgeRef {
                patch: 2,
                edge: Edge::UMin,
            },
            reverse: true,
            order: 2,
            widths: [10., 10.],
        },
    ];
    let source = diagonal([3., 27.], [3., 7.], 30., 1.);
    let fit = fit_routed_network_guide(
        &seeds,
        &seams,
        &source,
        &[[0., 0., 1.], [0., 0., -1.], [0., 0., 1.]],
        GuideOptions::default(),
    )
    .unwrap();
    assert_eq!(
        fit.segments.iter().map(|s| s.patch).collect::<Vec<_>>(),
        vec![0, 1, 2]
    );
    assert_eq!(fit.crossings.len(), 2);
    assert_eq!(fit.original_stations, 51);
    assert!((fit.crossings[0].source_parameter - (2. + 5. * 7. / 24.)).abs() < 1e-12);
    assert!((fit.crossings[1].source_parameter - (2. + 5. * 17. / 24.)).abs() < 1e-12);
    assert!(
        fit.max_original_sample_gap_mm < 1e-8 && fit.max_original_sample_tangent_angle_deg < 1e-7
    );
    assert!(fit
        .fit
        .seams
        .iter()
        .all(|s| s.max_shape_operator_gap.unwrap() < 1e-7));
    println!(
        "ROUTED-THREE supports=3 crossings=2 residual_mm={:.12e} angle_deg={:.12e}",
        fit.max_original_sample_gap_mm, fit.max_original_sample_tangent_angle_deg
    );
}
#[test]
fn route_refuses_exterior_exit_and_retraced_ambiguous_hull() {
    let seeds = surfaces();
    let normals = [[0., 0., 1.], [0., 0., -1.]];
    let outside = diagonal([2., 22.], [3., 8.], 20., 1.);
    let bad = IsoCurve::new(
        bezier(3, 2., 7.),
        vec![[2., 5., 0.], [15., 5., 0.], [15., 5., 0.], [3., 5., 0.]],
        vec![1.; 4],
    )
    .unwrap();
    for source in [&outside, &bad] {
        assert!(matches!(
            fit_routed_network_guide(&seeds, &[seam()], source, &normals, GuideOptions::default()),
            Err(NetworkGuideFitError::Guide(
                GuideFitError::Unsupported { .. }
            ))
        ));
    }
}
