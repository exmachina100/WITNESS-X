use witness_x::trim::TrimLocation;
use witness_x_surfacing_adapter::*;
fn fixtures() -> (Vec<SessionSource>, Vec<Native3dxCommand>) {
    let holes: SpatialHolesPreviewRequest = serde_json::from_str(
        include_str!("fixtures/spatial_holes_requests.jsonl")
            .lines()
            .next()
            .unwrap(),
    )
    .unwrap();
    let quads: RankedQuadPreviewRequest =
        serde_json::from_str(include_str!("fixtures/ranked_quad_request.json")).unwrap();
    let network: FillRequest =
        serde_json::from_str(include_str!("fixtures/fan_multispan_trim_request.json")).unwrap();
    let mut registry = vec![];
    for c in holes
        .outer
        .iter()
        .chain(holes.holes.iter().flat_map(|h| &h.curves))
    {
        registry.push(SessionSource::boundary(BoundaryInput {
            source_id: c.source_id.clone(),
            curve: c.curve.clone(),
            continuity: Continuity::G0,
            neighbor: None,
        }));
    }
    for c in &quads.boundaries {
        registry.push(SessionSource::boundary(BoundaryInput {
            source_id: c.source_id.clone(),
            curve: c.curve.clone(),
            continuity: Continuity::G0,
            neighbor: None,
        }));
    }
    for b in &network.boundaries {
        registry.push(SessionSource::boundary(b.clone()));
    }
    let ops = vec![
        Native3dxCommand::SpatialHoles(Native3dxSpatialHolesCommand {
            outer: holes.outer.map(|c| c.source_id),
            holes: holes
                .holes
                .into_iter()
                .map(|h| Native3dxLoopPick {
                    loop_id: h.loop_id,
                    source_ids: h.curves.into_iter().map(|c| c.source_id).collect(),
                })
                .collect(),
            frame: holes.frame,
        }),
        Native3dxCommand::RankedQuads(Native3dxRankedQuadCommand {
            boundaries: quads
                .boundaries
                .into_iter()
                .map(|c| BoundaryPick {
                    source_id: c.source_id,
                    continuity: c.continuity,
                })
                .collect(),
            options: quads.options,
            selected_rank: 1,
        }),
        Native3dxCommand::Fill(BatchPreviewItem {
            command: PreviewCommand {
                method: network.method,
                boundaries: network
                    .boundaries
                    .into_iter()
                    .map(|b| BoundaryPick {
                        source_id: b.source_id,
                        continuity: b.continuity,
                    })
                    .collect(),
                guides: vec![],
                projected_guides: vec![],
                options: network.options,
            },
            selected_faces: vec![],
        }),
    ];
    (registry, ops)
}
#[test]
fn actual_mixed_multiloop_ranked_quad_and_g2_network_transaction() {
    let (sources, commands) = fixtures();
    let mut d = Native3dxSession::new(sources).unwrap();
    let originals = d.sources().clone();
    let p = d.preview(&commands).unwrap();
    assert_eq!(p.base_revision(), d.revision_token());
    assert_eq!(p.commands(), commands);
    assert_eq!(p.requests().len(), 3);
    assert_eq!(p.results().len(), 3);
    assert_eq!(d.revision(), 0);
    assert!(d.committed().is_empty());
    let stale = d.preview(&commands).unwrap();
    let raw = serde_json::to_string(&p).unwrap();
    let wire: Native3dxPreview = serde_json::from_str(&raw).unwrap();
    let receipt = d.commit(wire).unwrap();
    assert_eq!(receipt.operation_ids, vec![1, 2, 3]);
    assert_eq!(receipt.revision, 1);
    assert_eq!(d.transaction_count(), 1);
    let Native3dxOperation::SpatialHoles(h) = &d.committed()[0] else {
        panic!("actual multi-loop")
    };
    assert_eq!(h.id().fill_id, 1);
    assert_eq!(h.region().loops().len(), 3);
    assert_eq!(h.links().len(), 12);
    assert_eq!(
        h.region().classify([-0.5, 15.]).unwrap(),
        TrimLocation::Outside
    );
    assert_eq!(
        h.region().classify([2.5, 15.]).unwrap(),
        TrimLocation::Outside
    );
    assert_eq!(
        h.region().classify([1., 15.]).unwrap(),
        TrimLocation::Inside
    );
    assert!(h
        .links()
        .iter()
        .all(|m| originals.contains_key(&m.source_id) && m.lift_gap_bound_mm <= 1e-8));
    let Native3dxOperation::RankedQuads(q) = &d.committed()[1] else {
        panic!("actual selected quad")
    };
    assert_eq!(q.id(), 2);
    assert_eq!(q.selected_rank(), 1);
    assert_eq!(q.result().ranked[0].patches.len(), 3);
    assert_eq!(q.candidate().patches.len(), 18);
    assert_eq!(q.patches().len(), 18);
    assert!(q
        .patches()
        .iter()
        .all(|p| p.id().fill_id == 2 && p.trim_arcs().is_empty()));
    assert!(!q.candidate().diagonals.is_empty() && !q.candidate().spokes.is_empty());
    assert!(q
        .links()
        .iter()
        .all(|l| originals.contains_key(&l.source_id)));
    let Native3dxOperation::Fill(f) = &d.committed()[2] else {
        panic!("actual G2 network")
    };
    assert_eq!(f.id(), 3);
    assert_eq!(f.result().fan_joins.len(), 4);
    assert_eq!(
        f.result().boundaries[0].requested_continuity,
        Continuity::G2
    );
    assert!(
        f.result().boundaries[0]
            .max_neighbor_shape_operator_gap
            .unwrap()
            <= 1e-7
    );
    assert!(f
        .links()
        .iter()
        .all(|l| originals.contains_key(&l.source_id)));
    let committed = d.committed().to_vec();
    assert!(matches!(d.commit(stale), Err(SessionError::StaleProposal)));
    assert_eq!(d.undo().unwrap().operation_ids, vec![1, 2, 3]);
    assert!(d.committed().is_empty());
    assert_eq!(d.redo().unwrap().operation_ids, vec![1, 2, 3]);
    assert_eq!(d.committed(), committed);
    assert_eq!(*d.sources(), originals);
    assert_eq!(d.revision(), 3);
}
#[test]
fn no_partial_preview_or_commit_on_infeasible_rank_higher_orders_or_tampered_mixed_ticket() {
    let (sources, commands) = fixtures();
    let mut d = Native3dxSession::new(sources.clone()).unwrap();
    let mut c = commands.clone();
    let Native3dxCommand::RankedQuads(q) = &mut c[1] else {
        panic!()
    };
    q.selected_rank = 99;
    assert!(matches!(
        d.preview(&c),
        Err(SessionError::InvalidCommand(_))
    ));
    assert_eq!(d.revision(), 0);
    assert!(d.committed().is_empty());
    let mut c = commands.clone();
    let Native3dxCommand::RankedQuads(q) = &mut c[1] else {
        panic!()
    };
    q.boundaries[0].continuity = Continuity::G1;
    assert!(
        matches!(d.preview(&c),Err(SessionError::Kernel(e)) if e.code==FailureCode::Unsupported)
    );
    let mut c = commands.clone();
    let Native3dxCommand::SpatialHoles(h) = &mut c[0] else {
        panic!()
    };
    h.holes[0].source_ids[0] = "missing".into();
    assert!(matches!(
        d.preview(&c),
        Err(SessionError::MissingSourceId(_))
    ));
    let p = d.preview(&commands).unwrap();
    assert_eq!(p.ticket_id(), "3dx:1");
    let mut foreign = Native3dxSession::new(sources).unwrap();
    assert!(matches!(
        foreign.commit(p.clone()),
        Err(SessionError::ForeignProposal)
    ));
    for change in 0..4 {
        let mut v = serde_json::to_value(&p).unwrap();
        match change {
            0 => v["commands"][1]["data"]["selected_rank"] = serde_json::json!(0),
            1 => v["results"][0]["data"]["surface"]["poles_mm"][0][0] = serde_json::json!(42.),
            2 => v["results"].as_array_mut().unwrap().swap(1, 2),
            _ => {
                v["requests"].as_array_mut().unwrap().pop();
            }
        }
        assert!(matches!(
            d.commit(serde_json::from_value(v).unwrap()),
            Err(SessionError::TamperedProposal)
        ));
    }
    assert_eq!(d.revision(), 0);
    assert!(d.committed().is_empty());
    assert!(foreign.committed().is_empty());
    let receipt = d.commit(p).unwrap();
    assert_eq!(receipt.operation_ids, vec![1, 2, 3]);
}
