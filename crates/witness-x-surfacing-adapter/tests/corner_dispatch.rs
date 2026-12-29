use witness_x_surfacing_adapter::{native_3dx_dispatch::*, *};

#[test]
fn actual_dispatch_corner_proposal_requires_separate_revised_strict_commit() {
    let req: FillRequest = serde_json::from_str(
        include_str!("fixtures/top_box_requests.jsonl")
            .lines()
            .nth(1)
            .unwrap(),
    )
    .unwrap();
    let mut session = Native3dxDispatcher::open(Native3dxOpenRequest {
        schema_version: 1,
        sources: req
            .boundaries
            .iter()
            .cloned()
            .map(SessionSource::boundary)
            .collect(),
    })
    .unwrap();
    let base = session.snapshot();
    let item = BatchPreviewItem {
        command: PreviewCommand {
            method: req.method,
            boundaries: req
                .boundaries
                .iter()
                .map(|b| BoundaryPick {
                    source_id: b.source_id.clone(),
                    continuity: b.continuity,
                })
                .collect(),
            guides: vec![],
            projected_guides: vec![],
            options: req.options,
        },
        selected_faces: vec![],
    };
    let preview = Native3dxDispatchCommand::Preview {
        base_revision: base.revision_token.clone(),
        commands: vec![Native3dxCommand::Fill(item.clone())],
    };
    let mut call = |command| {
        session.dispatch(Native3dxDispatchRequest {
            schema_version: 1,
            command,
        })
    };
    let Native3dxDispatchReply::Refused {
        error, snapshot, ..
    } = call(preview)
    else {
        panic!("strict impossibility accepted")
    };
    assert_eq!(snapshot, base);
    assert_eq!(
        error.kernel_failure.unwrap().unit.as_deref(),
        Some("degree")
    );
    let command = Native3dxDispatchCommand::ProposeCornerApproximation {
        base_revision: base.revision_token.clone(),
        item: Box::new(item),
    };
    let Native3dxDispatchReply::Success {
        result:
            Native3dxDispatchResult::CornerApproximation {
                proposal,
                revised_command,
            },
        snapshot,
        ..
    } = call(command.clone())
    else {
        panic!("no explicit proposal")
    };
    assert_eq!(snapshot, base);
    assert!(!proposal.incompatible_corners.is_empty());
    assert!(revised_command
        .command
        .boundaries
        .iter()
        .all(|b| b.continuity == Continuity::G0));
    let Native3dxDispatchReply::Success {
        result: Native3dxDispatchResult::Preview { token, .. },
        snapshot,
        ..
    } = call(Native3dxDispatchCommand::Preview {
        base_revision: base.revision_token.clone(),
        commands: vec![Native3dxCommand::Fill(*revised_command)],
    })
    else {
        panic!("explicit strict preview failed")
    };
    assert_eq!(snapshot, base);
    let Native3dxDispatchReply::Success { snapshot, .. } =
        call(Native3dxDispatchCommand::Commit { token })
    else {
        panic!("explicit strict commit failed")
    };
    assert_eq!(snapshot.committed.len(), 1);
    assert!(
        matches!(call(command),Native3dxDispatchReply::Refused{error,..} if error.code==Native3dxDispatchCode::StaleProposal)
    );
}
