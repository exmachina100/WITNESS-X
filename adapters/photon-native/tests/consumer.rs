use serde_json::{json, Value};
use std::io::{BufRead, BufReader, Write};
use std::process::{Command, Stdio};
use witness_photon_native_consumer::*;
fn fixture() -> (Open, Edit) {
    (
        serde_json::from_str(include_str!("../fixtures/g3_document.json")).unwrap(),
        serde_json::from_str(include_str!("../fixtures/g3_edit.json")).unwrap(),
    )
}
#[test]
fn native_consumer_admits_raw_json_preserves_sources_and_replays() {
    let (source, edit) = fixture();
    let mut session = Session::open(source.clone()).unwrap();
    let original = session.snapshot().unwrap();
    assert_eq!(original.panels, source.panels);
    let proposal = session.preview(&original.revision, edit.clone()).unwrap();
    assert_eq!(session.snapshot().unwrap(), original);
    assert!(proposal.views.iter().all(|v| v.after < v.before * 0.05
        && v.independently_measured_max_ray_error_mm < 1e-8
        && v.independently_measured_max_projection_error_px < 1e-8));
    assert_eq!(proposal.moved_seams[0].order, 3);
    assert!(proposal.moved_seams[0].center_displacement_mm.abs() > 0.05);
    assert!(
        proposal.moved_seams[0]
            .curvature_gradient_gap_per_mm2
            .unwrap()
            < 1e-8
    );
    assert_eq!(proposal.rank, 3);
    for (a, b) in original.panels.iter().zip(&proposal.candidate_panels) {
        assert_eq!(a.source_id, b.source_id);
        assert_eq!(a.holes, b.holes);
        assert_eq!(a.outer, b.outer);
        assert_eq!(a.u, b.u);
        assert_eq!(a.v, b.v);
        assert_eq!(a.weights, b.weights);
    }
    assert_ne!(
        proposal.candidate_panels[0].poles_mm,
        original.panels[0].poles_mm
    );
    assert_eq!(proposal.candidate_panels[2], original.panels[2]);
    let mut foreign = Session::open(source).unwrap();
    assert_eq!(
        foreign.commit(&proposal.token).unwrap_err().code,
        "stale_revision"
    );
    let mut tampered = proposal.token.clone();
    tampered.serial += 1;
    assert_eq!(
        session.commit(&tampered).unwrap_err().code,
        "invalid_proposal"
    );
    assert_eq!(session.snapshot().unwrap(), original);
    let committed = session.commit(&proposal.token).unwrap();
    assert_eq!(committed.panels, proposal.candidate_panels);
    assert_eq!(committed.revision.revision, 1);
    assert_eq!(
        session.commit(&proposal.token).unwrap_err().code,
        "stale_revision"
    );
    let undo = session.undo(&committed.revision).unwrap();
    assert_eq!(undo.panels, original.panels);
    let redo = session.redo(&undo.revision).unwrap();
    assert_eq!(redo.panels, committed.panels);
    eprintln!(
        "PHOTON-019 raw JSON native G3: {:?}; {:?}; rank {}; source view audits {}",
        proposal
            .views
            .iter()
            .map(|v| (
                &v.view_id,
                v.before,
                v.after,
                v.independently_measured_max_ray_error_mm,
                v.independently_measured_max_projection_error_px
            ))
            .collect::<Vec<_>>(),
        proposal.moved_seams,
        proposal.rank,
        proposal.source_views.len()
    );
}
#[test]
fn cli_roundtrip_is_revision_safe_and_refuses_untrusted_geometry() {
    let mut child = Command::new(env!("CARGO_BIN_EXE_witness-photon-native-consumer"))
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let mut stdout = BufReader::new(child.stdout.take().unwrap());
    let mut request = |v: Value| -> Value {
        serde_json::to_writer(&mut stdin, &v).unwrap();
        stdin.write_all(b"\n").unwrap();
        stdin.flush().unwrap();
        let mut row = String::new();
        stdout.read_line(&mut row).unwrap();
        serde_json::from_str(&row).unwrap()
    };
    let (document, edit) = fixture();
    let opened = request(json!({"command":"open","document":document}));
    assert_eq!(opened["ok"], true, "{opened}");
    let base = opened["result"]["revision"].clone();
    let original = opened["result"]["panels"].clone();
    let mut wrong = edit.clone();
    if let Controls::TwoPanel { sources, .. } = &mut wrong.controls {
        sources[0].source_id = "unselected-source".into();
    }
    let refused = request(json!({"command":"preview","base":base,"edit":wrong}));
    assert_eq!(refused["ok"], false);
    let p = request(json!({"command":"preview","base":base,"edit":edit}));
    assert_eq!(p["ok"], true, "{}", p["error"]);
    let token = p["result"]["token"].clone();
    let fabricated = request(json!({"command":"commit","token":token,"candidate_panels":[]}));
    assert_eq!(fabricated["error"]["code"], "invalid_json");
    assert_eq!(
        request(json!({"command":"snapshot"}))["result"]["panels"],
        original
    );
    let committed = request(json!({"command":"commit","token":token}));
    assert_eq!(committed["ok"], true);
    assert_eq!(
        committed["result"]["panels"],
        p["result"]["candidate_panels"]
    );
    assert_eq!(
        request(json!({"command":"commit","token":token}))["error"]["code"],
        "stale_revision"
    );
    let undone = request(json!({"command":"undo","base":committed["result"]["revision"]}));
    assert_eq!(undone["result"]["panels"], original);
    let redone = request(json!({"command":"redo","base":undone["result"]["revision"]}));
    assert_eq!(redone["result"]["panels"], committed["result"]["panels"]);
    drop(stdin);
    assert!(child.wait().unwrap().success());
}

#[test]
fn all_previous_native_profiles_are_real_json_consumers() {
    let cases = [
        (
            "g2",
            include_str!("../fixtures/g2_document.json"),
            include_str!("../fixtures/g2_edit.json"),
            1,
        ),
        (
            "three",
            include_str!("../fixtures/three_document.json"),
            include_str!("../fixtures/three_edit.json"),
            2,
        ),
        (
            "oriented",
            include_str!("../fixtures/oriented_document.json"),
            include_str!("../fixtures/oriented_edit.json"),
            2,
        ),
    ];
    for (name, source, edit, count) in cases {
        let document: Open = serde_json::from_str(source).unwrap();
        let edit: Edit = serde_json::from_str(edit).unwrap();
        let mut session = Session::open(document.clone()).unwrap();
        let original = session.snapshot().unwrap();
        assert_eq!(original.panels, document.panels);
        let proposal = session
            .preview(&original.revision, edit.clone())
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(proposal.moved_seams.len(), count);
        assert!(proposal.moved_seams.iter().all(|s| s.order == 2
            && s.center_displacement_mm.abs() > 0.02
            && s.shape_gap_per_mm < 1e-8));
        assert!(proposal.views.iter().all(|v| v.after < v.before * 0.05
            && v.independently_measured_max_ray_error_mm < 1e-8
            && v.independently_measured_max_projection_error_px < 1e-8));
        assert_eq!(session.snapshot().unwrap(), original);
        let prev = if name == "g2" {
            assert_eq!(session.discard(&proposal.token).unwrap(), original);
            assert_eq!(
                session.commit(&proposal.token).unwrap_err().code,
                "invalid_proposal"
            );
            session.preview(&original.revision, edit).unwrap()
        } else {
            proposal
        };
        let committed = session.commit(&prev.token).unwrap();
        assert_eq!(committed.panels, prev.candidate_panels);
        assert_eq!(
            session.undo(&committed.revision).unwrap().panels,
            original.panels
        );
        let undo_base = session.revision();
        assert_eq!(session.redo(&undo_base).unwrap().panels, committed.panels);
        eprintln!(
            "PHOTON-019 manual {name}: {:?}; {:?}",
            prev.views
                .iter()
                .map(|v| (
                    &v.view_id,
                    v.independently_measured_rms_before,
                    v.independently_measured_rms_after,
                    v.independently_measured_max_ray_error_mm
                ))
                .collect::<Vec<_>>(),
            prev.moved_seams
        );
    }
}

#[test]
fn failed_document_admission_preserves_current_session() {
    let (original, _) = fixture();
    let mut consumer = Consumer::default();
    let snapshot = consumer
        .execute(witness_photon_native_consumer::Command::Open {
            document: original.clone(),
        })
        .unwrap();
    let mut duplicate = original.clone();
    duplicate.panels[1].source_id = duplicate.panels[0].source_id.clone();
    assert_eq!(
        consumer
            .execute(witness_photon_native_consumer::Command::Open {
                document: duplicate
            })
            .unwrap_err()
            .code,
        "duplicate_source"
    );
    let mut bad_seam = original.clone();
    bad_seam.seams[0].a.source_id = "missing".into();
    assert_eq!(
        consumer
            .execute(witness_photon_native_consumer::Command::Open { document: bad_seam })
            .unwrap_err()
            .code,
        "unknown_source"
    );
    let mut noncanonical = original;
    noncanonical.panels[0]
        .weights
        .iter_mut()
        .for_each(|w| *w *= 2.);
    assert_eq!(
        consumer
            .execute(witness_photon_native_consumer::Command::Open {
                document: noncanonical
            })
            .unwrap_err()
            .code,
        "noncanonical_weights"
    );
    assert_eq!(
        consumer
            .execute_json(&vec![b' '; MAX_REQUEST_BYTES + 1])
            .unwrap_err()
            .code,
        "limit"
    );
    assert_eq!(
        consumer
            .execute(witness_photon_native_consumer::Command::Snapshot)
            .unwrap(),
        snapshot
    );
}
