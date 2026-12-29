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
