use witness_x::nurbs::{Axis, IsoCurve, Surface};
use witness_x_surfacing_adapter::*;
fn axis(d: usize, [a, b]: [f64; 2]) -> Axis {
    Axis::new(d, [vec![a; d + 1], vec![b; d + 1]].concat()).unwrap()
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
fn data(a: &Axis) -> AxisData {
    AxisData {
        degree: a.degree(),
        knots: a.knots().to_vec(),
    }
}
fn curve(c: &IsoCurve) -> CurveData {
    CurveData {
        axis: data(c.axis()),
        poles_mm: c.poles().to_vec(),
        weights: c.weights().to_vec(),
    }
}
fn request() -> MixedNetworkGuidePreviewRequest {
    let supports = seeds()
        .iter()
        .enumerate()
        .map(|(i, s)| NetworkGuideSupportInput {
            source_id: format!("native-panel-{i}"),
            surface: SurfaceData {
                u: data(s.axes().0),
                v: data(s.axes().1),
                poles_mm: s.poles().to_vec(),
                weights: s.weights().to_vec(),
            },
            normal_direction: if i == 0 { [0., 0., 1.] } else { [0., 0., -1.] },
        })
        .collect();
    let edge = |id: &str, side| NetworkGuideEdgeInput {
        patch_id: id.into(),
        side,
    };
    let closed = circle(std::f64::consts::FRAC_PI_2);
    let open = IsoCurve::new(
        axis(2, [20., 24.]),
        vec![[6., 5., -0.28], [10., 5., 1.], [14., 5., -0.28]],
        vec![1.; 3],
    )
    .unwrap();
    let mapped = IsoCurve::new(
        axis(2, [30., 31.]),
        vec![[6., 5., -0.28], [7., 5., 0.04], [8., 5., 0.2]],
        vec![1.; 3],
    )
    .unwrap();
    MixedNetworkGuidePreviewRequest {
        schema_version: 1,
        base_revision: "native-mixed-guide".into(),
        supports,
        seams: vec![NetworkGuideSeamInput {
            a: edge("native-panel-0", GridSide::UMax),
            b: edge("native-panel-1", GridSide::UMin),
            reverse: true,
            continuity: Continuity::G2,
            widths: [10., 10.],
        }],
        guides: vec![
            NetworkGuideSourceInput {
                source_id: "original-closed".into(),
                curve: curve(&closed),
                placement: NetworkGuidePlacementInput::Routed { closed: true },
            },
            NetworkGuideSourceInput {
                source_id: "original-mapped".into(),
                curve: curve(&mapped),
                placement: NetworkGuidePlacementInput::Mapped {
                    patch_id: "native-panel-0".into(),
                    direction: GuideDirection::U,
                    fixed: 20.,
                    span: [0.4, 1.2],
                    reverse: false,
                },
            },
            NetworkGuideSourceInput {
                source_id: "original-open".into(),
                curve: curve(&open),
                placement: NetworkGuidePlacementInput::Routed { closed: false },
            },
        ],
        options: NetworkGuidePreviewOptions {
            quality: Quality::Max,
            ..NetworkGuidePreviewOptions::default()
        },
    }
}
#[test]
fn original_mapped_open_and_closed_guides_in_one_actual_app_native_solve() {
    let req = request();
    let saved = req.clone();
    let response: MixedNetworkGuidePreviewResponse = serde_json::from_str(
        &preview_mixed_network_guides_json(&serde_json::to_string(&req).unwrap()),
    )
    .unwrap();
    let MixedNetworkGuidePreviewResponse::Success { result } = response else {
        panic!("{response:?}")
    };
    assert_eq!(
        result
            .guides
            .iter()
            .map(|g| g.source_id.as_str())
            .collect::<Vec<_>>(),
        vec!["original-closed", "original-mapped", "original-open"]
    );
    assert!(result.guides[0].periodic.unwrap()[0] < 1e-8);
    assert!(result.guides[1].mapping_bound_mm.unwrap() < 1e-8);
    assert_eq!(result.guides[1].paths[0].source_domain, [30., 31.]);
    assert!(result.guides[0].crossings.len() >= 2 && result.guides[2].crossings.len() == 1);
    assert!(result
        .guides
        .iter()
        .all(|g| g.original_gap_mm < 1e-8 && g.original_angle_deg <= 0.1));
    assert!(
        result.max_outer_gap_mm < 1e-8 && result.seams[0].max_shape_operator_gap.unwrap() < 1e-7
    );
    assert_ne!(
        result.patches[0].surface.poles_mm,
        req.supports[0].surface.poles_mm
    );
    assert_eq!(req, saved);
}
#[test]
fn conflicting_explicit_original_mapping_refuses_without_mutation() {
    let mut req = request();
    req.guides[1].curve.poles_mm[1][2] += 0.1;
    let saved = req.clone();
    assert!(preview_mixed_network_guides(&req).is_err());
    assert_eq!(req, saved);
}

#[test]
fn joint_network_flatness_tension_fairness_are_actual_geometry_controls() {
    let mut req = request();
    req.guides.remove(0);
    req.options.shape = Some(NetworkGuideShapeInput {
        flatness: 1.,
        tension: 0.,
        fairness: 0.,
    });
    let a = preview_mixed_network_guides(&req).unwrap();
    req.options.shape = Some(NetworkGuideShapeInput {
        flatness: 0.,
        tension: 1.,
        fairness: 0.6,
    });
    let b = preview_mixed_network_guides(&req).unwrap();
    assert_ne!(a.patches[0].surface.poles_mm, b.patches[0].surface.poles_mm);
    let am = a.shape.unwrap();
    let bm = b.shape.unwrap();
    assert!(am.flatness_after <= am.flatness_before + 1e-8);
    assert!(bm.objective_history.len() >= 2);
    assert!(bm.objective_history.last().unwrap() <= bm.objective_history.first().unwrap());
    for r in [&a.guides, &b.guides] {
        assert!(r
            .iter()
            .all(|g| g.original_gap_mm < 1e-8 && g.original_angle_deg <= 0.1));
    }
    assert!(a.max_outer_gap_mm < 1e-8 && b.max_outer_gap_mm < 1e-8);
    assert!(
        a.seams[0].max_shape_operator_gap.unwrap() < 1e-7
            && b.seams[0].max_shape_operator_gap.unwrap() < 1e-7
    );
}

#[test]
fn actual_network_flow_modes_produce_distinct_native_shapes_with_hard_constraints() {
    let mut req = request();
    req.guides.remove(0);
    req.options.shape = Some(NetworkGuideShapeInput {
        flatness: 0.,
        tension: 0.,
        fairness: 0.,
    });
    let baseline = preview_mixed_network_guides(&req).unwrap();
    assert!(baseline.shape.as_ref().unwrap().flow.is_none());
    let mut seen = vec![baseline.patches];
    for mode in [
        BoundaryFlow::Normal,
        BoundaryFlow::Next,
        BoundaryFlow::Adjacent,
    ] {
        req.options.boundary_flow = mode;
        let result = preview_mixed_network_guides(&req).unwrap();
        let flow = result.shape.as_ref().unwrap().flow.as_ref().unwrap();
        assert_eq!(flow.mode, mode);
        assert!(flow.cross_seam_paths > 0 && flow.exterior_paths > 0 && flow.objective_rows > 0);
        assert!(flow.after_mm2 < flow.before_mm2);
        assert!(seen.iter().all(|p| p != &result.patches));
        assert!(result
            .guides
            .iter()
            .all(|g| g.original_gap_mm < 1e-8 && g.original_angle_deg <= 0.1));
        assert!(
            result.max_outer_gap_mm < 1e-8
                && result.seams[0].max_shape_operator_gap.unwrap() < 1e-7
        );
        seen.push(result.patches);
    }
}
