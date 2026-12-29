use witness_x_surfacing_adapter::{native_3dx_dispatch::*, *};
fn fixture() -> (Native3dxOpenRequest, Native3dxCommand) {
    let r: ClosedTrimPreviewRequest = serde_json::from_str(
        include_str!("fixtures/closed_trim_ring_requests.jsonl")
            .lines()
            .next()
            .unwrap(),
    )
    .unwrap();
    let arc = &r.neighbor_rings[r.hole_ring][0];
    let native_span = [
        arc.axis.knots[arc.axis.degree],
        arc.axis.knots[arc.poles_uv.len()],
    ];
    let original = BoundaryInput {
        source_id: r.source_id.clone(),
        curve: r.curve,
        continuity: Continuity::G2,
        neighbor: Some(NeighborData::Trimmed {
            face_id: r.neighbor_face_id.clone(),
            surface: r.neighbor_surface,
            rings: r.neighbor_rings,
            ring: r.hole_ring,
            arc: 0,
            native_span,
            reverse: false,
            mapping: NeighborMap::default(),
            uv_offset: [0.1, 0.],
        }),
    };
    let command = Native3dxCommand::ClosedTrim(Native3dxClosedTrimCommand {
        source_id: r.source_id,
        neighbor_face_id: r.neighbor_face_id,
        hole_ring: r.hole_ring,
        correspondence: r.correspondence,
        frame: r.frame,
        center_uv: r.center_uv,
        inner_scale: r.inner_scale,
    });
    (
        Native3dxOpenRequest {
            schema_version: 1,
            sources: vec![SessionSource::boundary(original)],
        },
        command,
    )
}
#[test]
fn actual_closed_original_trim_sheet_is_native_committed_geometry() {
    let (open, command) = fixture();
    let mut session = Native3dxSession::new(open.sources).unwrap();
    let sources = session.sources().clone();
    let proposal = session.preview(&[command]).unwrap();
    assert_eq!(session.committed().len(), 0);
    let receipt = session.commit(proposal).unwrap();
    assert_eq!(receipt.operation_ids.len(), 1);
    let Native3dxOperation::ClosedTrim(c) = &session.committed()[0] else {
        panic!("closed trim native operation")
    };
    assert_eq!(c.patches().len(), c.result().boundary.len() + 1);
    assert_eq!(c.cap().loops().len(), 1);
    assert_eq!(c.links().len(), c.result().boundary.len());
    assert!(!c.cap().loops()[0].is_empty());
    assert_eq!(
        c.cap().surface(),
        c.patches()[c.result().cap_patch].surface()
    );
    assert!(
        c.result().max_original_curve_gap_mm < 1e-8 && c.result().max_cap_shape_operator_gap < 1e-7
    );
    session.undo().unwrap();
    assert!(session.committed().is_empty());
    session.redo().unwrap();
    assert_eq!(session.committed()[0].id(), receipt.operation_ids[0]);
    assert_eq!(session.sources(), &sources);
}
#[test]
fn actual_disposable_dispatch_exposes_sheet_trim_arcs_and_stable_patch_ids() {
    let (open, c) = fixture();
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
            commands: vec![c],
        },
    )
    else {
        panic!("closed original sheet preview")
    };
    let Native3dxDispatchReply::Success {
        result: Native3dxDispatchResult::Receipt(r),
        ..
    } = call(&mut session, Native3dxDispatchCommand::Commit { token })
    else {
        panic!("closed original sheet commit")
    };
    let Native3dxDispatchReply::Success {
        result: Native3dxDispatchResult::Operation(op),
        ..
    } = call(
        &mut session,
        Native3dxDispatchCommand::GetOperation {
            operation_id: r.operation_ids[0].clone(),
        },
    )
    else {
        panic!("native sheet query")
    };
    let Native3dxResult::ClosedTrim(result) = op.result else {
        panic!("native closed trim result")
    };
    assert_eq!(op.native_patch_ids.len(), result.patches.len());
    assert_eq!(op.native_patch_links.len(), result.boundary.len());
    assert!(!result.patches[result.cap_patch].trim_arcs.is_empty());
}
