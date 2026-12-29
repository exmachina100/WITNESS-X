use witness_x_surfacing_adapter::{native_3dx_dispatch::*, *};
fn fixture() -> (Native3dxOpenRequest, Native3dxCommand) {
    let vertices = [[0., 0., 0.], [10., 0., 0.], [10., 10., 0.], [0., 10., 0.]];
    let bounds = (0..4)
        .map(|i| {
            let a = vertices[i];
            let b = vertices[(i + 1) % 4];
            BoundaryInput {
                source_id: format!("original-regen-{i}"),
                curve: CurveData {
                    axis: AxisData {
                        degree: 2,
                        knots: vec![0., 0., 0., 1., 1., 1.],
                    },
                    poles_mm: vec![
                        a,
                        [
                            (a[0] + b[0]) * 0.5,
                            (a[1] + b[1]) * 0.5,
                            0.2 * (i + 1) as f64,
                        ],
                        b,
                    ],
                    weights: vec![1.; 3],
                },
                continuity: Continuity::G0,
                neighbor: None,
            }
        })
        .collect::<Vec<_>>();
    let command = Native3dxCommand::Fill(BatchPreviewItem {
        command: PreviewCommand {
            method: FillMethod::CoonsFour,
            boundaries: bounds
                .iter()
                .map(|b| BoundaryPick {
                    source_id: b.source_id.clone(),
                    continuity: b.continuity,
                })
                .collect(),
            guides: vec![],
            projected_guides: vec![],
            options: FillOptions::default(),
        },
        selected_faces: vec![],
    });
    (
        Native3dxOpenRequest {
            schema_version: 1,
            sources: bounds.into_iter().map(SessionSource::boundary).collect(),
        },
        command,
    )
}
#[test]
fn actual_fill_regeneration_preserves_original_ids_and_transaction_history() {
    let (open, command) = fixture();
    let mut session = Native3dxSession::new(open.sources).unwrap();
    let sources = session.sources().clone();
    let p = session.preview(std::slice::from_ref(&command)).unwrap();
    let receipt = session.commit(p).unwrap();
    let id = receipt.operation_ids[0];
    let before = session.committed()[0].clone();
    let Native3dxCommand::Fill(mut item) = command else {
        panic!("fill")
    };
    item.command.options.flatness = Some(0.2);
    item.command.options.tension = Some(0.1);
    let revised = Native3dxCommand::Fill(item.clone());
    let p = session.preview_regenerate(id, revised.clone()).unwrap();
    assert_eq!(session.committed(), std::slice::from_ref(&before));
    let receipt = session.commit(p).unwrap();
    assert_eq!(receipt.operation_ids, vec![id]);
    let after = session.committed()[0].clone();
    let (Native3dxOperation::Fill(a), Native3dxOperation::Fill(b)) = (&before, &after) else {
        panic!("native fill")
    };
    assert_eq!(a.patches()[0].id(), b.patches()[0].id());
    assert_ne!(a.patches()[0].surface(), b.patches()[0].surface());
    let x = a.patches()[0].surface().jet_ordered(0.5, 0.5, 0).unwrap()[0][0];
    let y = b.patches()[0].surface().jet_ordered(0.5, 0.5, 0).unwrap()[0][0];
    assert!((x[0] - y[0]).hypot(x[1] - y[1]).hypot(x[2] - y[2]) > 1e-8);
    assert_eq!(a.links(), b.links());
    assert_eq!(session.transaction_count(), 2);
    let stale = session.preview_regenerate(id, revised).unwrap();
    session.undo().unwrap();
    assert_eq!(session.committed(), std::slice::from_ref(&before));
    assert_eq!(session.commit(stale), Err(SessionError::StaleProposal));
    session.undo().unwrap();
    assert!(session.committed().is_empty());
    session.redo().unwrap();
    assert_eq!(session.committed(), &[before]);
    session.redo().unwrap();
    assert_eq!(session.committed(), std::slice::from_ref(&after));
    item.command.boundaries.swap(0, 1);
    assert!(session
        .preview_regenerate(id, Native3dxCommand::Fill(item))
        .is_err());
    assert_eq!(session.committed(), &[after]);
    assert_eq!(session.sources(), &sources);
}
#[test]
fn actual_dispatch_regenerate_uses_stable_decimal_original_id() {
    let (open, command) = fixture();
    let mut session = Native3dxDispatcher::open(open).unwrap();
    let base = session.snapshot();
    let call = |s: &mut Native3dxDispatcher, command| {
        s.dispatch(Native3dxDispatchRequest {
            schema_version: 1,
            command,
        })
    };
    let Native3dxDispatchReply::Success {
        result: Native3dxDispatchResult::Preview { token, .. },
        ..
    } = call(
        &mut session,
        Native3dxDispatchCommand::Preview {
            base_revision: base.revision_token,
            commands: vec![command.clone()],
        },
    )
    else {
        panic!("initial preview")
    };
    let Native3dxDispatchReply::Success {
        result: Native3dxDispatchResult::Receipt(r),
        snapshot,
        ..
    } = call(&mut session, Native3dxDispatchCommand::Commit { token })
    else {
        panic!("initial commit")
    };
    let Native3dxCommand::Fill(mut item) = command else {
        panic!("fill")
    };
    item.command.options.flatness = Some(0.2);
    let Native3dxDispatchReply::Success {
        result: Native3dxDispatchResult::Preview { token, .. },
        snapshot: preserved,
        ..
    } = call(
        &mut session,
        Native3dxDispatchCommand::Regenerate {
            base_revision: snapshot.revision_token.clone(),
            operation_id: r.operation_ids[0].clone(),
            command: Box::new(Native3dxCommand::Fill(item)),
        },
    )
    else {
        panic!("actual regeneration preview")
    };
    assert_eq!(snapshot, preserved);
    let Native3dxDispatchReply::Success {
        result: Native3dxDispatchResult::Receipt(revised),
        snapshot,
        ..
    } = call(&mut session, Native3dxDispatchCommand::Commit { token })
    else {
        panic!("actual regenerated commit")
    };
    assert_eq!(r.operation_ids, revised.operation_ids);
    assert_eq!(snapshot.committed.len(), 1);
    assert_eq!(snapshot.transaction_count, 2);
}
