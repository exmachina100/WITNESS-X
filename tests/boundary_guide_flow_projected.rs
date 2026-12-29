use witness_x::{
    boundary::{
        fit_projected_surface_guides, fit_surface_guides, BoundaryFlow, GuideFitError, GuideOptions,
    },
    nurbs::{Axis, IsoCurve, Surface},
};

fn axis(p: usize, a: f64, b: f64) -> Axis {
    Axis::new(
        p,
        vec![a; p + 1].into_iter().chain(vec![b; p + 1]).collect(),
    )
    .unwrap()
}
fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y).powi(2))
        .sum::<f64>()
        .sqrt()
}
fn seed(k: f64, shear: f64) -> Surface {
    let poles = (0..4)
        .flat_map(|j| {
            (0..4).map(move |i| {
                let u = i as f64 / 3.;
                let v = j as f64 / 3.;
                [
                    10. * u + shear * v,
                    12. * v,
                    if i == 1 && j == 2 { k } else { 0. },
                ]
            })
        })
        .collect();
    Surface::new(axis(3, -2., 2.), axis(3, 10., 30.), poles, vec![1.; 16]).unwrap()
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
fn elevate(a: &[f64], n: usize) -> Vec<f64> {
    mul(a, &vec![1.; n + 2 - a.len()])
}
fn guide(u: &[f64], v: &[f64], h: f64) -> IsoCurve {
    let a = mul(u, &u.iter().map(|x| 1. - x).collect::<Vec<_>>());
    let b = mul(v, &v.iter().map(|x| 1. - x).collect::<Vec<_>>());
    let z = mul(&a, &b);
    let d = z.len() - 1;
    let up = elevate(u, d);
    let vp = elevate(v, d);
    let poles = (0..=d)
        .map(|i| [10. * up[i], 12. * vp[i], h * z[i]])
        .collect();
    IsoCurve::new(axis(d, 4., 7.), poles, vec![1.; d + 1]).unwrap()
}

#[test]
fn twenty_flow_cases_are_effective_without_guides() {
    let mut min_delta = f64::INFINITY;
    for k in 1..=5 {
        let input = seed(k as f64 * 0.4, 0.7);
        let before = input.clone();
        let mut interior = Vec::new();
        for flow in [
            BoundaryFlow::Natural,
            BoundaryFlow::Normal,
            BoundaryFlow::Next,
            BoundaryFlow::Adjacent,
        ] {
            let out = fit_surface_guides(
                &input,
                &[],
                [0., 0., 1.],
                GuideOptions {
                    flatness: 0.1,
                    tension: 0.2,
                    boundary_flow: flow,
                    ..GuideOptions::default()
                },
            )
            .unwrap();
            interior.push(out.patch.surface.jet_ordered(-0.5, 22., 0).unwrap()[0][0]);
            assert!(out.patch.projected_normal_lower_bound > 0.);
            for i in 0..=16 {
                let f = i as f64 / 16.;
                for [u, v] in [
                    [-2., 10. + 20. * f],
                    [2., 10. + 20. * f],
                    [-2. + 4. * f, 10.],
                    [-2. + 4. * f, 30.],
                ] {
                    assert!(
                        distance(
                            out.patch.surface.jet_ordered(u, v, 0).unwrap()[0][0],
                            input.jet_ordered(u, v, 0).unwrap()[0][0]
                        ) < 1e-8
                    );
                }
            }
        }
        for a in 0..4 {
            for b in 0..a {
                min_delta = min_delta.min(distance(interior[a], interior[b]));
                assert!(
                    distance(interior[a], interior[b]) > 1e-6,
                    "{a} {b} {:?}",
                    interior
                );
            }
        }
        assert_eq!(input, before);
    }
    println!("FLOW cases=20 min_pairwise_interior_difference_mm={min_delta:.12e}");
}

#[test]
fn twenty_automatic_projected_guides_preserve_boundaries() {
    let before = seed(0., 0.);
    let mut max_bound = 0.0_f64;
    let mut max_angle = 0.0_f64;
    let mut max_boundary = 0.0_f64;
    let paths = [
        (vec![0.1, 0.9], vec![0.2, 0.8]),              // diagonal floating
        (vec![0.15, 0.6, 0.85], vec![0.3, 0.8, 0.25]), // curved floating
        (vec![0.25, 0.8, 0.25, 0.25], vec![0.25, 0.2, 0.8, 0.25]), // closed cubic
        (vec![0.9, 0.1], vec![0.2, 0.75]),             // reversed diagonal
    ];
    for (u, v) in paths {
        for i in 1..=5 {
            let curve = guide(&u, &v, i as f64 * 0.4);
            let fit = fit_projected_surface_guides(
                &before,
                &[&curve],
                [0., 0., 1.],
                GuideOptions::default(),
            )
            .unwrap_or_else(|e| panic!("{u:?} {v:?} {i}: {e:?}"));
            let report = &fit.guides[0];
            max_bound = max_bound.max(report.max_distance_bound_mm);
            max_angle = max_angle.max(report.max_sample_tangent_angle_deg);
            max_boundary = max_boundary.max(fit.max_protected_boundary_pole_displacement_mm);
            assert!(report.max_distance_bound_mm < 1e-8);
            assert!(fit.patch.projected_normal_lower_bound > 0.);
            assert_eq!(report.source_domain, [4., 7.]);
            assert_eq!(
                report.closed,
                u[0] == u[u.len() - 1] && v[0] == v[v.len() - 1]
            );
            for j in 0..=64 {
                let t = 4. + 3. * j as f64 / 64.;
                let point = curve.jet_ordered(t, 0).unwrap()[0];
                let uv = [-2. + 4. * point[0] / 10., 10. + 20. * point[1] / 12.];
                let actual = fit.patch.surface.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                assert!(distance(point, actual) < 1e-8);
            }
            for i in 0..=16 {
                let f = i as f64 / 16.;
                for [u, v] in [
                    [-2., 10. + 20. * f],
                    [2., 10. + 20. * f],
                    [-2. + 4. * f, 10.],
                    [-2. + 4. * f, 30.],
                ] {
                    assert!(
                        distance(
                            fit.patch.surface.jet_ordered(u, v, 0).unwrap()[0][0],
                            before.jet_ordered(u, v, 0).unwrap()[0][0]
                        ) < 1e-8
                    );
                }
            }
        }
    }
    println!("PROJECTED cases=20 max_curve_distance_bound_mm={max_bound:.12e} max_tangent_angle_deg={max_angle:.12e} max_protected_pole_gap_mm={max_boundary:.12e}");
}

#[test]
fn automatic_mapping_refuses_outside_chart() {
    let c = guide(&[-0.2, 0.7], &[0.2, 0.8], 0.4);
    assert!(matches!(
        fit_projected_surface_guides(&seed(0., 0.), &[&c], [0., 0., 1.], GuideOptions::default()),
        Err(GuideFitError::Unsupported { .. })
    ));
}
