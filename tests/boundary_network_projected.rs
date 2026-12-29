use witness_x::{
    boundary::{
        fit_network_chart_guides, ChartGuide, GuideFitError, GuideOptions, NetworkChartGuide,
        NetworkGuideFitError, SurfaceGuide,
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
fn diag(x: [f64; 2], y: [f64; 2], lift: f64) -> IsoCurve {
    let a = x.map(|p| p / 20.);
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
            [
                x[0] + (x[1] - x[0]) * t,
                y[0] + (y[1] - y[0]) * t,
                z[i] * (1. + lift),
            ]
        })
        .collect();
    IsoCurve::new(bezier(4, 2., 7.), poles, vec![1.; 5]).unwrap()
}
#[test]
fn joint_diagonals_and_map_move_shared_seam() {
    let seeds = surfaces();
    let a = diag([0., 10.], [3., 5.], 0.);
    let b = diag([10., 20.], [5., 7.], 0.);
    let c = curve(-2., 3., vec![[10., 5., 1.], [15., 5., 1.], [20., 5., 0.]]);
    let gs = [
        NetworkChartGuide {
            patch: 0,
            guide: ChartGuide::Projected(&a),
        },
        NetworkChartGuide {
            patch: 1,
            guide: ChartGuide::Projected(&b),
        },
        NetworkChartGuide {
            patch: 1,
            guide: ChartGuide::Mapped(SurfaceGuide {
                curve: &c,
                direction: Direction::U,
                fixed: 0.,
                span: [4., 8.],
                reverse: false,
            }),
        },
    ];
    let out = fit_network_chart_guides(
        &seeds,
        &[seam()],
        &gs,
        &[[0., 0., 1.], [0., 0., -1.]],
        GuideOptions::default(),
    )
    .unwrap();
    assert_eq!(out.guides.len(), 3);
    assert!(out
        .guides
        .iter()
        .all(|g| g.path.max_distance_bound_mm < 1e-8));
    assert!(out.max_projected_chart_pole_gap_mm < 1e-8 && out.max_outer_gap_mm < 1e-8);
    assert!(out.seams[0].max_shape_operator_gap.unwrap() < 1e-7);
    for i in 0..=60 {
        let f = i as f64 / 60.;
        let target = a.jet_ordered(2. + 5. * f, 0).unwrap()[0];
        let actual = out.patches[0]
            .surface
            .jet_ordered(-2. + 4. * f, 16. + 4. * f, 0)
            .unwrap()[0][0];
        assert!(gap(actual, target) < 1e-8);
    }
    assert!((out.patches[0].surface.jet_ordered(2., 20., 0).unwrap()[0][0][2] - 1.).abs() < 1e-8);
    println!("NETWORK-PROJECTED seam_edit_mm=1 chart_gap_mm={:.12e} outer_gap_mm={:.12e} guide_bound_mm={:.12e} shape_gap={:.12e}",out.max_projected_chart_pole_gap_mm,out.max_outer_gap_mm,out.guides.iter().map(|g|g.path.max_distance_bound_mm).fold(0.,f64::max),out.seams[0].max_shape_operator_gap.unwrap());
}
#[test]
fn incompatible_projected_shared_seam_refused() {
    let seeds = surfaces();
    let a = diag([0., 10.], [3., 5.], 0.);
    let b = diag([10., 20.], [5., 7.], 0.2);
    let gs = [
        NetworkChartGuide {
            patch: 0,
            guide: ChartGuide::Projected(&a),
        },
        NetworkChartGuide {
            patch: 1,
            guide: ChartGuide::Projected(&b),
        },
    ];
    match fit_network_chart_guides(
        &seeds,
        &[seam()],
        &gs,
        &[[0., 0., 1.], [0., 0., -1.]],
        GuideOptions::default(),
    ) {
        Err(NetworkGuideFitError::Guide(GuideFitError::Conflict {
            guide_a: 0,
            guide_b: Some(1),
            max_gap_mm,
            ..
        })) => assert!((max_gap_mm - 0.2).abs() < 1e-10),
        result => panic!("expected numeric oriented seam conflict, got {result:?}"),
    }
}
#[test]
fn rational_projected_path_and_polynomial_neighbor_remain_exact() {
    let seeds = surfaces();
    let p = diag([0., 10.], [3., 5.], 0.);
    let r: f64 = 0.7;
    let rational = IsoCurve::new(
        p.axis().clone(),
        p.poles().to_vec(),
        (0..5).map(|i| r.powi(i)).collect(),
    )
    .unwrap();
    let b = diag([10., 20.], [5., 7.], 0.);
    let guides = [
        NetworkChartGuide {
            patch: 0,
            guide: ChartGuide::Projected(&rational),
        },
        NetworkChartGuide {
            patch: 1,
            guide: ChartGuide::Projected(&b),
        },
    ];
    let out = fit_network_chart_guides(
        &seeds,
        &[seam()],
        &guides,
        &[[0., 0., 1.], [0., 0., -1.]],
        GuideOptions::default(),
    )
    .unwrap();
    assert!(out.guides[0]
        .path
        .uv_weights
        .iter()
        .any(|x| (*x - 1.).abs() > 1e-3));
    assert!(out.guides[0].path.max_distance_bound_mm < 1e-8);
    for i in 0..=40 {
        let f = i as f64 / 40.;
        let t = r * f / (1. - f + r * f);
        let target = rational.jet_ordered(2. + 5. * f, 0).unwrap()[0];
        let actual = out.patches[0]
            .surface
            .jet_ordered(-2. + 4. * t, 16. + 4. * t, 0)
            .unwrap()[0][0];
        assert!(gap(actual, target) < 1e-8);
    }
    println!(
        "NETWORK-PROJECTED-RATIONAL bound_mm={:.12e} angle_deg={:.12e} seam_gap_mm={:.12e}",
        out.guides[0].path.max_distance_bound_mm,
        out.guides[0].path.max_sample_tangent_angle_deg,
        out.seams[0].max_gap_mm
    );
}
