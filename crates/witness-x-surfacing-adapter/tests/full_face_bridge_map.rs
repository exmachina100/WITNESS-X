use witness_x_surfacing_adapter::*;

fn full_box() -> FillRequest {
    serde_json::from_str(
        include_str!("fixtures/top_box_requests.jsonl")
            .lines()
            .nth(1)
            .unwrap(),
    )
    .unwrap()
}

fn opposite(slope: bool) -> FillRequest {
    let mut req = full_box();
    req.method = FillMethod::RuledTwo;
    req.boundaries = vec![req.boundaries[0].clone(), req.boundaries[2].clone()];
    req.options.reverse_second = true;
    for (i, b) in req.boundaries.iter_mut().enumerate() {
        let Some(NeighborData::Grid {
            surface, mapping, ..
        }) = &mut b.neighbor
        else {
            panic!("original grid")
        };
        mapping.infer_corner_map = true;
        if slope {
            // Original full wall extends 75 mm in Y, 25 mm outward
            // in Z. Selected top edge and native parameter domain unchanged.
            for pole in &mut surface.poles_mm {
                if pole[1] == 0. {
                    pole[1] = -25.;
                    pole[2] += if i == 0 { 25. } else { -25. };
                }
            }
        }
    }
    req
}
fn run(req: &FillRequest) -> FillResponse {
    serde_json::from_str(&fill_surface_json(&serde_json::to_string(req).unwrap())).unwrap()
}

#[test]
fn original_complete_box_and_sloped_neighbor_faces_are_solved_through_app() {
    for slope in [false, true] {
        let req = opposite(slope);
        let before = req.clone();
        let response = run(&req);
        let FillResponse::Success { result } = response else {
            panic!("full original bridge slope {slope}: {response:?}")
        };
        assert_eq!(result.patches.len(), 1);
        for (boundary, report) in req.boundaries.iter().zip(&result.boundaries) {
            let map = report.free_bridge_map.as_ref().unwrap();
            assert_eq!(map.full_original_native_span, [0., 50.]);
            assert!(report.inferred_neighbor_maps.is_empty());
            assert!(map.chosen_scale > 0.);
            if slope {
                assert!((map.chosen_scale - 1.).abs() > 0.1);
            }
            assert_eq!(report.source_id, boundary.source_id);
            assert!(report.max_gap_mm < 1e-8);
            assert!(report.max_neighbor_gap_mm.unwrap() < 1e-8);
            assert!(report.max_neighbor_normal_angle_deg.unwrap() <= 0.1);
            assert!(report.neighbor_sampled_stations >= 33);
        }
        assert_eq!(req, before);
    }
}

#[test]
fn full_four_wall_corner_is_not_downgraded() {
    let req = full_box();
    let response = run(&req);
    let FillResponse::Refused { error } = response else {
        panic!("incompatible four-wall G1 was accepted")
    };
    assert!(error.observed.is_some_and(|x| x > 0.1));
    assert_eq!(error.unit.as_deref(), Some("degree"));
}

#[test]
fn full_face_bridge_controls_change_actual_native_handle_geometry() {
    let first = opposite(false);
    let mut second = first.clone();
    second.options.flatness = Some(0.2);
    second.options.tension = Some(0.1);
    let a = fill_surface(&first).unwrap();
    let b = fill_surface(&second).unwrap();
    assert_ne!(a.patches[0].surface.poles_mm, b.patches[0].surface.poles_mm);
    assert!(b
        .boundaries
        .iter()
        .all(
            |r| r.free_bridge_map.as_ref().unwrap().shape_handle_factor > 1.
                && r.max_neighbor_gap_mm.unwrap() < 1e-8
                && r.max_neighbor_normal_angle_deg.unwrap() <= 0.1
        ));
}
