use witness_x_surfacing_adapter::*;
fn axis(a: f64, b: f64) -> AxisData {
    AxisData {
        degree: 1,
        knots: vec![a, a, b, b],
    }
}
fn boundary(id: &str, a: [f64; 3], b: [f64; 3]) -> BoundaryInput {
    BoundaryInput {
        source_id: id.into(),
        curve: CurveData {
            axis: axis(2., 7.),
            poles_mm: vec![a, b],
            weights: vec![1.; 2],
        },
        continuity: Continuity::G0,
        neighbor: None,
    }
}
fn sources() -> Vec<SessionSource> {
    let mut out = vec![];
    for (prefix, x) in [("a", 0.), ("b", 10.)] {
        let p = [[x, 0., 0.], [x + 3., 0., 0.], [x + 3., 2., 0.], [x, 2., 0.]];
        for i in 0..4 {
            out.push(SessionSource::boundary(boundary(
                &format!("{prefix}:{i}"),
                p[i],
                p[(i + 1) % 4],
            )));
        }
    }
    out
}
fn command(prefix: &str, method: FillMethod) -> PreviewCommand {
    let mut options = FillOptions::default();
    if method == FillMethod::PlanarLoop {
        options.plane = Some(PlaneData {
            origin_mm: [0.; 3],
            u_direction: [1., 0., 0.],
            v_direction: [0., 1., 0.],
        });
    }
    PreviewCommand {
        method,
        boundaries: (0..4)
            .map(|i| BoundaryPick {
                source_id: format!("{prefix}:{i}"),
                continuity: Continuity::G0,
            })
            .collect(),
        guides: vec![],
        projected_guides: vec![],
        options,
    }
}
fn commands() -> Vec<BatchPreviewItem> {
    vec![
        BatchPreviewItem {
            command: command("a", FillMethod::CoonsFour),
            selected_faces: vec![],
        },
        BatchPreviewItem {
            command: command("b", FillMethod::PlanarLoop),
            selected_faces: vec![],
        },
    ]
}
#[test]
fn actual_disjoint_coons_and_trimmed_planar_fills_are_one_atomic_transaction() {
    let mut d = PreviewSession::new(sources()).unwrap();
    let immutable = d.sources().clone();
    let p = d.preview_batch(&commands()).unwrap();
    assert_eq!(p.items().len(), 2);
    assert_eq!(p.base_revision(), d.revision_token());
    assert!(p
        .items()
        .iter()
        .all(|s| s.base_revision() == p.base_revision()));
    assert!(d.committed().is_empty());
    assert_eq!(d.transaction_count(), 0);
    assert_eq!(d.revision(), 0);
    assert!(matches!(
        d.commit(p.items()[0].clone()),
        Err(SessionError::UnknownProposal)
    ));
    assert!(matches!(
        d.discard(&p.items()[1]),
        Err(SessionError::UnknownProposal)
    ));
    let encoded = serde_json::to_string(&p).unwrap();
    let wire = serde_json::from_str::<BatchPreviewProposal>(&encoded).unwrap();
    let saved = p
        .items()
        .iter()
        .map(|s| s.result().clone())
        .collect::<Vec<_>>();
    let r = d.commit_batch(wire).unwrap();
    assert_eq!(r.fill_ids, vec![1, 2]);
    assert_eq!(r.revision, 1);
    assert_eq!(d.transaction_count(), 1);
    assert_eq!(d.committed().len(), 2);
    for (i, f) in d.committed().iter().enumerate() {
        assert_eq!(f.id(), r.fill_ids[i]);
        assert_eq!(f.result(), &saved[i]);
        assert_eq!(f.links().len(), 4);
        assert!(f.links().iter().all(|l| l.source_id.starts_with(if i == 0 {
            "a:"
        } else {
            "b:"
        })));
        assert_eq!(f.patches()[0].id().fill_id, f.id());
    }
    assert!(d.committed()[0].patches()[0].trim_arcs().is_empty());
    assert_eq!(d.committed()[1].patches()[0].trim_arcs().len(), 4);
    let applied = d.committed().to_vec();
    assert!(matches!(d.undo(), Err(SessionError::BatchHistoryRequired)));
    assert_eq!(d.revision(), 1);
    let u = d.undo_transaction().unwrap();
    assert_eq!(u.fill_ids, vec![1, 2]);
    assert_eq!(u.revision, 2);
    assert!(d.committed().is_empty());
    assert_eq!(d.transaction_count(), 0);
    assert!(matches!(d.redo(), Err(SessionError::BatchHistoryRequired)));
    let rr = d.redo_transaction().unwrap();
    assert_eq!(rr.fill_ids, vec![1, 2]);
    assert_eq!(rr.revision, 3);
    assert_eq!(d.committed(), applied);
    assert_eq!(*d.sources(), immutable);
    // Legacy single-fill history remains a separate transaction.
    let s = d.preview(&command("a", FillMethod::CoonsFour)).unwrap();
    let r = d.commit(s).unwrap();
    assert_eq!(r.fill_id, 3);
    assert_eq!(d.transaction_count(), 2);
    assert_eq!(d.undo().unwrap().fill_id, 3);
    assert_eq!(d.undo_transaction().unwrap().fill_ids, vec![1, 2]);
    assert_eq!(d.redo_transaction().unwrap().fill_ids, vec![1, 2]);
    assert_eq!(d.redo().unwrap().fill_id, 3);
    assert_eq!(
        d.committed()
            .iter()
            .map(CommittedFill::id)
            .collect::<Vec<_>>(),
        vec![1, 2, 3]
    );
}
#[test]
fn refused_member_issues_no_batch_or_partial_geometry_and_consumes_no_ticket() {
    let mut d = PreviewSession::new(sources()).unwrap();
    let mut c = commands();
    c[1].command.boundaries[0].continuity = Continuity::G1;
    assert!(matches!(d.preview_batch(&c), Err(SessionError::Kernel(_))));
    assert!(d.committed().is_empty());
    assert_eq!(d.transaction_count(), 0);
    assert_eq!(d.revision(), 0);
    let mut c = commands();
    c[1].command.boundaries[0].source_id = "unknown".into();
    assert!(matches!(
        d.preview_batch(&c),
        Err(SessionError::MissingSourceId(_))
    ));
    assert!(matches!(
        d.preview_batch(&commands()[..1]),
        Err(SessionError::InvalidCommand(_))
    ));
    let single = d.preview(&command("a", FillMethod::CoonsFour)).unwrap();
    assert_eq!(single.proposal_id(), "p:1");
    assert_eq!(d.commit(single).unwrap().fill_id, 1);
}
#[test]
fn tampered_member_order_missing_member_foreign_discard_and_stale_batch_are_atomic() {
    let mut d = PreviewSession::new(sources()).unwrap();
    let mut foreign = PreviewSession::new(sources()).unwrap();
    let a = d.preview_batch(&commands()).unwrap();
    assert!(matches!(
        foreign.commit_batch(a.clone()),
        Err(SessionError::ForeignProposal)
    ));
    for change in 0..4 {
        let mut value = serde_json::to_value(&a).unwrap();
        match change {
            0 => {
                value["items"][1]["result"]["patches"][0]["surface"]["poles_mm"][0][0] =
                    serde_json::json!(42.)
            }
            1 => value["items"].as_array_mut().unwrap().swap(0, 1),
            2 => {
                value["items"].as_array_mut().unwrap().pop();
            }
            _ => {
                value["items"][1] = value["items"][0].clone();
            }
        }
        let forged = serde_json::from_value::<BatchPreviewProposal>(value).unwrap();
        assert!(matches!(
            d.commit_batch(forged),
            Err(SessionError::TamperedProposal)
        ));
    }
    let b = d.preview_batch(&commands()).unwrap();
    d.discard_batch(&b).unwrap();
    assert!(matches!(
        d.commit_batch(b),
        Err(SessionError::UnknownProposal)
    ));
    assert!(d.committed().is_empty());
    assert_eq!(d.revision(), 0);
    assert_eq!(d.transaction_count(), 0);
    let other = d.preview_batch(&commands()).unwrap();
    let r = d.commit_batch(a).unwrap();
    assert_eq!(r.fill_ids, vec![1, 2]);
    assert!(matches!(
        d.commit_batch(other),
        Err(SessionError::StaleProposal)
    ));
    assert_eq!(d.committed().len(), 2);
    assert_eq!(d.revision(), 1);
    assert!(foreign.committed().is_empty());
}
#[test]
fn batch_replays_explicit_original_multi_face_selection() {
    let mut s = sources();
    let original = boundary("a:0", [0., 0., 0.], [3., 0., 0.]);
    let support = |face: &str, z: f64| NeighborData::Grid {
        face_id: face.into(),
        surface: SurfaceData {
            u: axis(2., 7.),
            v: axis(2., 7.),
            poles_mm: vec![[0., -2., z], [3., -2., z], [0., 0., 0.], [3., 0., 0.]],
            weights: vec![1.; 4],
        },
        edge: GridSide::VMax,
        native_span: [2., 7.],
        reverse: false,
        mapping: Default::default(),
    };
    s[0] = SessionSource::multi_face_boundary(MultiFaceBoundarySource {
        source_id: original.source_id,
        curve: original.curve,
        adjacent_faces: vec![support("chosen", 0.), support("other", 0.5)],
    });
    let mut d = PreviewSession::new(s).unwrap();
    let snapshot = d.sources().clone();
    let mut cmds = commands();
    cmds[0].command.boundaries[0].continuity = Continuity::G1;
    cmds[0].selected_faces.push(NeighborFacePick {
        source_id: "a:0".into(),
        face_id: "chosen".into(),
    });
    let p = d.preview_batch(&cmds).unwrap();
    assert_eq!(p.items()[0].selected_faces(), &cmds[0].selected_faces);
    let mut forged = serde_json::to_value(&p).unwrap();
    forged["items"][0]["selected_faces"][0]["face_id"] = serde_json::json!("other");
    assert!(matches!(
        d.commit_batch(serde_json::from_value(forged).unwrap()),
        Err(SessionError::TamperedProposal)
    ));
    d.commit_batch(p).unwrap();
    assert_eq!(d.committed()[0].links()[0].source_id, "a:0");
    assert_eq!(
        d.committed()[0].links()[0].neighbor_face_id.as_deref(),
        Some("chosen")
    );
    assert_eq!(
        d.committed()[0].links()[0].requested_continuity,
        Continuity::G1
    );
    d.undo_transaction().unwrap();
    d.redo_transaction().unwrap();
    assert_eq!(
        d.committed()[0].links()[0].neighbor_face_id.as_deref(),
        Some("chosen")
    );
    assert_eq!(*d.sources(), snapshot);
}
