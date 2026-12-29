use witness_x_surfacing_adapter::*;
fn request(i: usize) -> FillRequest {
    serde_json::from_str(
        include_str!("fixtures/top_box_requests.jsonl")
            .lines()
            .nth(i)
            .unwrap(),
    )
    .unwrap()
}
#[test]
fn impossible_box_requires_explicit_proposal_and_actual_measured_g0() {
    for idx in [1, 2] {
        let req = request(idx);
        let snapshot = req.clone();
        let strict = fill_surface(&req).unwrap_err();
        let proposal = propose_corner_approximation(&req).unwrap();
        assert_eq!(req, snapshot);
        assert_eq!(proposal.strict_refusal, strict);
        assert_eq!(proposal.incompatible_corners.len(), 4);
        for c in proposal.incompatible_corners {
            assert!((c.source_angle_deg - 90.).abs() < 1e-9);
            assert!((c.unavoidable_angle_deg - 45.).abs() < 1e-9);
        }
        for e in proposal.actual_edge_residuals {
            assert_eq!(
                e.requested,
                if idx == 1 {
                    Continuity::G1
                } else {
                    Continuity::G2
                }
            );
            assert_eq!(e.achieved, Continuity::G0);
            assert!(e.max_gap_mm < 1e-8);
            assert!((e.max_normal_angle_deg - 90.).abs() < 1e-9);
            assert!((e.max_endpoint_normal_angle_deg - 90.).abs() < 1e-9);
            assert!(e.max_shape_operator_gap < 1e-9);
            assert!(e.sampled_stations >= 65);
        }
        assert!(proposal.lower_order_result.patches[0].projected_normal_lower_bound > 0.);
        assert!(proposal
            .lower_order_result
            .boundaries
            .iter()
            .all(|e| e.requested_continuity == Continuity::G0));
        assert_eq!(fill_surface(&req).unwrap_err(), strict);
        let response = propose_corner_approximation_json(&serde_json::to_string(&req).unwrap());
        assert!(matches!(
            serde_json::from_str::<CornerApproximationResponse>(&response).unwrap(),
            CornerApproximationResponse::Approximation { .. }
        ));
    }
}
#[test]
fn never_returns_approximation_for_already_accepted_or_invalid_requests() {
    assert!(fill_surface(&request(0)).is_ok());
    assert!(propose_corner_approximation(&request(0)).is_err());
    let mut broken = request(1);
    broken.boundaries[0].neighbor = None;
    assert_eq!(
        propose_corner_approximation(&broken).unwrap_err().code,
        FailureCode::InvalidInput
    );
    assert!(matches!(
        serde_json::from_str::<CornerApproximationResponse>(&propose_corner_approximation_json(
            "{}"
        ))
        .unwrap(),
        CornerApproximationResponse::Refused { .. }
    ));
}

fn curvature_request(with_valid_map: bool) -> FillRequest {
    let p = [[0., 0., 0.], [3., 0., 0.], [3., 2., 0.], [0., 2., 0.]];
    let axis = AxisData {
        degree: 1,
        knots: vec![0., 0., 1., 1.],
    };
    let mut boundaries = (0..4)
        .map(|i| BoundaryInput {
            source_id: format!("curvature-original-edge:{i}"),
            curve: CurveData {
                axis: AxisData {
                    degree: 1,
                    knots: vec![2., 2., 7., 7.],
                },
                poles_mm: vec![p[i], p[(i + 1) % 4]],
                weights: vec![1.; 2],
            },
            continuity: Continuity::G0,
            neighbor: None,
        })
        .collect::<Vec<_>>();
    boundaries[0].continuity = Continuity::G2;
    boundaries[0].neighbor = Some(NeighborData::Grid {
        face_id: "plane".into(),
        surface: SurfaceData {
            u: axis.clone(),
            v: axis.clone(),
            poles_mm: vec![[0., -1., 0.], [3., -1., 0.], [0., 0., 0.], [3., 0., 0.]],
            weights: vec![1.; 4],
        },
        edge: GridSide::VMax,
        native_span: [0., 1.],
        reverse: false,
        mapping: NeighborMap {
            scale: if with_valid_map { 2. } else { 1. },
            ..Default::default()
        },
    });
    boundaries[1].continuity = Continuity::G2;
    boundaries[1].neighbor = Some(NeighborData::Grid {
        face_id: "curved".into(),
        surface: SurfaceData {
            u: axis,
            v: AxisData {
                degree: 2,
                knots: vec![0., 0., 0., 1., 1., 1.],
            },
            poles_mm: vec![
                [3., 0., 0.],
                [3., 2., 0.],
                [3.5, 0., 0.],
                [3.5, 2., 0.],
                [4., 0., 0.5],
                [4., 2., 0.5],
            ],
            weights: vec![1.; 6],
        },
        edge: GridSide::VMin,
        native_span: [0., 1.],
        reverse: false,
        mapping: NeighborMap {
            scale: if with_valid_map { 3. } else { 1. },
            ..Default::default()
        },
    });
    FillRequest {
        schema_version: 1,
        base_revision: "curvature-corner".into(),
        method: FillMethod::CoonsFour,
        boundaries,
        options: Default::default(),
    }
}
#[test]
fn explicit_g1_curvature_approximation_when_strict_g1_is_feasible() {
    let req = curvature_request(true);
    let snapshot = req.clone();
    let strict = fill_surface(&req).unwrap_err();
    assert_eq!(strict.unit.as_deref(), Some("1/mm"));
    assert!((strict.observed.unwrap() - 0.5).abs() < 1e-10);
    let proposal = propose_corner_approximation(&req).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(req, snapshot);
    assert_eq!(proposal.strict_refusal, strict);
    assert!(proposal.incompatible_corners.is_empty());
    assert_eq!(proposal.incompatible_curvature_corners.len(), 1);
    let c = &proposal.incompatible_curvature_corners[0];
    assert!(c.source_angle_deg < 1e-10);
    assert!((c.source_shape_operator_gap - 1.).abs() < 1e-10);
    assert!((c.unavoidable_shape_operator_gap - 0.5).abs() < 1e-10);
    assert_eq!(proposal.actual_edge_residuals.len(), 2);
    let mut max_endpoint = 0.0_f64;
    for e in &proposal.actual_edge_residuals {
        assert_eq!(e.requested, Continuity::G2);
        assert_eq!(e.achieved, Continuity::G1);
        assert!(e.max_gap_mm < 1e-8 && e.max_normal_angle_deg <= 0.1);
        max_endpoint = max_endpoint.max(e.max_endpoint_shape_operator_gap.unwrap());
        assert!(e.sampled_stations >= 65);
    }
    assert!(max_endpoint >= 0.5 - 1e-8);
    // Reconstitute native result and original retained supports; evaluate
    // actual endpoint world shape tensors again, independently of proposal metrics.
    let patch = proposal.lower_order_result.patches[0]
        .surface
        .native()
        .unwrap();
    let mut independent = 0.0_f64;
    for (i, report) in proposal
        .lower_order_result
        .boundaries
        .iter()
        .take(2)
        .enumerate()
    {
        let OutputLocation::Grid {
            patch: 0,
            side,
            native_span,
        } = report.segments[0].output
        else {
            panic!("grid mapping")
        };
        let NeighborData::Grid {
            surface,
            edge,
            native_span: source_span,
            ..
        } = req.boundaries[i].neighbor.as_ref().unwrap()
        else {
            panic!("original support")
        };
        let original = surface.native().unwrap();
        let at = |s: &witness_x::nurbs::Surface, side: GridSide, t: f64| {
            let [a, b] = s.axes().0.domain();
            let [c, d] = s.axes().1.domain();
            let [u, v] = match side {
                GridSide::UMin => [a, t],
                GridSide::UMax => [b, t],
                GridSide::VMin => [t, c],
                GridSide::VMax => [t, d],
            };
            s.jet_ordered(u, v, 2).unwrap()
        };
        for endpoint in 0..2 {
            let a = at(&patch, side, native_span[endpoint]);
            let b = at(&original, *edge, source_span[endpoint]);
            let alignment = if i == 0 {
                witness_x::differential::NormalAlignment::Same
            } else {
                witness_x::differential::NormalAlignment::Opposite
            };
            let q = witness_x::differential::compare_ordered(&a, &b, alignment, 2).unwrap();
            assert!(q.normal_angle_deg.unwrap() < 0.1);
            independent = independent.max(q.shape_operator_gap.unwrap());
        }
    }
    assert!((independent - max_endpoint).abs() < 1e-7);
    assert_eq!(proposal.lower_order_result.boundaries.len(), 4);
    assert!(proposal.lower_order_result.patches[0].projected_normal_lower_bound > 0.);
    assert_eq!(
        proposal
            .lower_order_result
            .boundaries
            .iter()
            .map(|b| b.requested_continuity)
            .collect::<Vec<_>>(),
        vec![
            Continuity::G1,
            Continuity::G1,
            Continuity::G0,
            Continuity::G0
        ]
    );
    assert_eq!(fill_surface(&req).unwrap_err(), strict);
    let response = propose_corner_approximation_json(&serde_json::to_string(&req).unwrap());
    assert!(matches!(
        serde_json::from_str::<CornerApproximationResponse>(&response).unwrap(),
        CornerApproximationResponse::Approximation { .. }
    ));
    eprintln!("actual endpoint G2 residual {max_endpoint} 1/mm with achieved G1");
}
#[test]
fn curvature_approximation_never_downgrades_again_when_g1_is_infeasible() {
    let req = curvature_request(false);
    let strict = fill_surface(&req).unwrap_err();
    let e = propose_corner_approximation(&req).unwrap_err();
    assert_eq!(e.code, strict.code);
    assert_eq!(e.unit, strict.unit);
    assert_eq!(e.observed, strict.observed);
    assert!(e.message.contains("G1 proposal could not be constructed"));
}
