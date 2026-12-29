use witness_x_surfacing_adapter::{native_3dx_dispatch::*, *};

fn fixture() -> (Native3dxOpenRequest, Vec<Native3dxCommand>) {
    let fill: FillRequest = serde_json::from_str(
        include_str!("fixtures/top_box_requests.jsonl")
            .lines()
            .next()
            .unwrap(),
    )
    .unwrap();
    let mut sources: Vec<_> = fill
        .boundaries
        .iter()
        .cloned()
        .map(SessionSource::boundary)
        .collect();
    let graph = |id: &str, upper: bool| {
        let square = [1., 2., 4.];
        let yy = [0., 0., 4.];
        let mut poles = Vec::new();
        for (j, &y2) in yy.iter().enumerate() {
            for (i, &x2) in square.iter().enumerate() {
                let x = 1. + 0.5 * i as f64;
                poles.push([
                    x,
                    j as f64,
                    2. + x2 / 8. + y2 / 16. + if upper { (x - 1.) / 2. } else { -(x - 1.) / 2. },
                ]);
            }
        }
        SessionSource::native_face(NativeFaceSource {
            source_id: id.into(),
            surface: SurfaceData {
                u: AxisData {
                    degree: 2,
                    knots: vec![0.5, 0.5, 0.5, 1., 1., 1.],
                },
                v: AxisData {
                    degree: 2,
                    knots: vec![0., 0., 0., 1., 1., 1.],
                },
                poles_mm: poles,
                weights: vec![1.; 9],
            },
        })
    };
    sources.extend([
        graph("dispatch-lower", false),
        graph("dispatch-upper", true),
    ]);
    let commands = vec![
        Native3dxCommand::Fill(BatchPreviewItem {
            command: PreviewCommand {
                method: fill.method,
                boundaries: fill
                    .boundaries
                    .into_iter()
                    .map(|b| BoundaryPick {
                        source_id: b.source_id,
                        continuity: b.continuity,
                    })
                    .collect(),
                guides: vec![],
                projected_guides: vec![],
                options: fill.options,
            },
            selected_faces: vec![],
        }),
        Native3dxCommand::GraphWedge(Native3dxGraphWedgeCommand {
            lower_source_id: "dispatch-lower".into(),
            upper_source_id: "dispatch-upper".into(),
            projection_axes: [0, 1, 2],
            tolerance_mm: 1e-8,
        }),
    ];
    (
        Native3dxOpenRequest {
            schema_version: NATIVE_3DX_DISPATCH_VERSION,
            sources,
        },
        commands,
    )
}
fn request(c: Native3dxDispatchCommand) -> Native3dxDispatchRequest {
    Native3dxDispatchRequest {
        schema_version: NATIVE_3DX_DISPATCH_VERSION,
        command: c,
    }
}
fn success(reply: Native3dxDispatchReply) -> (Native3dxDispatchSnapshot, Native3dxDispatchResult) {
    match reply {
        Native3dxDispatchReply::Success {
            snapshot, result, ..
        } => (snapshot, result),
        x => panic!("unexpected dispatch: {x:?}"),
    }
}
fn refused(reply: Native3dxDispatchReply, expected: Native3dxDispatchCode) {
    match reply {
        Native3dxDispatchReply::Refused { error, .. } => assert_eq!(error.code, expected),
        x => panic!("expected typed refusal: {x:?}"),
    }
}
fn preview(s: &mut Native3dxDispatcher, commands: Vec<Native3dxCommand>) -> String {
    let base = s.snapshot().revision_token;
    let (_, r) = success(s.dispatch(request(Native3dxDispatchCommand::Preview {
        base_revision: base,
        commands,
    })));
    let Native3dxDispatchResult::Preview { proposal, token } = r else {
        panic!("preview result")
    };
    assert!(matches!(&proposal.results()[0],Native3dxResult::Fill(f) if f.patches.len()==1));
    assert!(
        matches!(&proposal.results()[1],Native3dxResult::GraphWedge(w) if w.enclosure_verified&&w.faces.len()==5&&w.edges==9)
    );
    token
}
#[test]
fn typed_and_json_dispatch_actual_mixed_geometry_stale_foreign_tamper_and_undo_redo() {
    let (open, commands) = fixture();
    let mut s = Native3dxDispatcher::open(open.clone()).unwrap();
    let mut foreign = Native3dxDispatcher::open(open).unwrap();
    let initial = s.snapshot();
    let t = preview(&mut s, commands.clone());
    let stale = preview(&mut s, commands.clone());
    assert_eq!(s.snapshot(), initial);
    refused(
        foreign.dispatch(request(Native3dxDispatchCommand::Commit {
            token: t.clone(),
        })),
        Native3dxDispatchCode::ForeignProposal,
    );
    let mut altered: serde_json::Value = serde_json::from_str(&t).unwrap();
    altered["results"][1]["data"]["collapsed_side"] = serde_json::json!(0);
    refused(
        s.dispatch(request(Native3dxDispatchCommand::Commit {
            token: altered.to_string(),
        })),
        Native3dxDispatchCode::TamperedProposal,
    );
    assert_eq!(s.snapshot(), initial);
    let raw =
        serde_json::to_string(&request(Native3dxDispatchCommand::Commit { token: t })).unwrap();
    let (committed, result) = success(serde_json::from_str(&s.dispatch_json(&raw)).unwrap());
    let Native3dxDispatchResult::Receipt(r) = result else {
        panic!("commit")
    };
    assert_eq!(r.operation_ids, ["1", "2"]);
    assert_eq!(committed.revision, "1");
    assert_eq!(committed.transaction_count, 1);
    assert_eq!(committed.original_source_ids, initial.original_source_ids);
    refused(
        s.dispatch(request(Native3dxDispatchCommand::Commit { token: stale })),
        Native3dxDispatchCode::StaleProposal,
    );
    let (_, op) = success(s.dispatch(request(Native3dxDispatchCommand::GetOperation {
        operation_id: "1".into(),
    })));
    let Native3dxDispatchResult::Operation(fill) = op else {
        panic!("actual surface")
    };
    assert_eq!(fill.native_patch_ids[0].operation_id, "1");
    assert_eq!(fill.native_patch_links.len(), 4);
    let (_, op) = success(s.dispatch(request(Native3dxDispatchCommand::GetOperation {
        operation_id: "2".into(),
    })));
    let Native3dxDispatchResult::Operation(solid) = op else {
        panic!("actual solid")
    };
    assert!(
        matches!(&solid.result,Native3dxResult::GraphWedge(w) if w.enclosure_verified&&w.faces.len()==5&&w.vertices==6&&w.source_links[0].source_id=="dispatch-lower")
    );
    refused(
        s.dispatch(request(Native3dxDispatchCommand::Undo {
            base_revision: initial.revision_token,
        })),
        Native3dxDispatchCode::StaleProposal,
    );
    let (undone, _) = success(s.dispatch(request(Native3dxDispatchCommand::Undo {
        base_revision: committed.revision_token,
    })));
    assert!(undone.committed.is_empty());
    refused(
        s.dispatch(request(Native3dxDispatchCommand::GetOperation {
            operation_id: "2".into(),
        })),
        Native3dxDispatchCode::UnknownCommittedOperation,
    );
    let (redone, _) = success(s.dispatch(request(Native3dxDispatchCommand::Redo {
        base_revision: undone.revision_token,
    })));
    assert_eq!(redone.revision, "3");
    let (_, op) = success(s.dispatch(request(Native3dxDispatchCommand::GetOperation {
        operation_id: "2".into(),
    })));
    assert_eq!(op, Native3dxDispatchResult::Operation(solid));
    let (_, op) = success(s.dispatch(request(Native3dxDispatchCommand::GetOperation {
        operation_id: "1".into(),
    })));
    assert_eq!(op, Native3dxDispatchResult::Operation(fill));
    let pending = preview(&mut s, commands);
    success(s.dispatch(request(Native3dxDispatchCommand::Discard {
        token: pending.clone(),
    })));
    refused(
        s.dispatch(request(Native3dxDispatchCommand::Commit { token: pending })),
        Native3dxDispatchCode::UnknownProposal,
    );
    refused(
        serde_json::from_str(&s.dispatch_json("{")).unwrap(),
        Native3dxDispatchCode::InvalidJson,
    );
    assert_eq!(s.snapshot(), redone);
}
#[test]
fn real_standalone_cli_dispatches_and_queries_native_solid_and_surface() {
    use std::{
        io::{BufRead, BufReader, Write},
        process::{Command, Stdio},
    };
    let (open, commands) = fixture();
    let mut child = Command::new(env!("CARGO_BIN_EXE_witness-3dx-disposable"))
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut input = child.stdin.take().unwrap();
    let mut output = BufReader::new(child.stdout.take().unwrap());
    let mut call = |payload: serde_json::Value| {
        writeln!(input, "{}", payload).unwrap();
        input.flush().unwrap();
        let mut line = String::new();
        assert!(output.read_line(&mut line).unwrap() > 0);
        serde_json::from_str::<Native3dxDispatchReply>(&line).unwrap()
    };
    let (initial, _) = success(call(serde_json::to_value(open).unwrap()));
    let (_, p) = success(call(
        serde_json::to_value(request(Native3dxDispatchCommand::Preview {
            base_revision: initial.revision_token,
            commands,
        }))
        .unwrap(),
    ));
    let Native3dxDispatchResult::Preview { token, .. } = p else {
        panic!("preview")
    };
    let (committed, _) = success(call(
        serde_json::to_value(request(Native3dxDispatchCommand::Commit { token })).unwrap(),
    ));
    assert_eq!(committed.committed.len(), 2);
    let (_, op) = success(call(
        serde_json::to_value(request(Native3dxDispatchCommand::GetOperation {
            operation_id: "2".into(),
        }))
        .unwrap(),
    ));
    let Native3dxDispatchResult::Operation(solid) = op else {
        panic!("solid")
    };
    assert!(
        matches!(solid.result,Native3dxResult::GraphWedge(w) if w.enclosure_verified&&w.faces.len()==5)
    );
    let (undone, _) = success(call(
        serde_json::to_value(request(Native3dxDispatchCommand::Undo {
            base_revision: committed.revision_token,
        }))
        .unwrap(),
    ));
    assert!(undone.committed.is_empty());
    drop(input);
    assert!(child.wait().unwrap().success());
}
