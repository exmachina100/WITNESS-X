//! Independent command-process replay using only raw admitted JSON fixtures.
use serde_json::{json, Value};
use std::io::{BufRead, BufReader, Write};
use std::process::{Command, Stdio};

#[test]
fn all_four_profiles_use_real_revision_safe_cli_processes() {
    let cases = [
        (
            "g2",
            include_str!("../fixtures/g2_document.json"),
            include_str!("../fixtures/g2_edit.json"),
            1,
            2,
        ),
        (
            "three",
            include_str!("../fixtures/three_document.json"),
            include_str!("../fixtures/three_edit.json"),
            2,
            2,
        ),
        (
            "oriented",
            include_str!("../fixtures/oriented_document.json"),
            include_str!("../fixtures/oriented_edit.json"),
            2,
            2,
        ),
        (
            "g3",
            include_str!("../fixtures/g3_document.json"),
            include_str!("../fixtures/g3_edit.json"),
            1,
            3,
        ),
    ];
    for (name, raw_document, raw_edit, seam_count, order) in cases {
        let document: Value = serde_json::from_str(raw_document).unwrap();
        let edit: Value = serde_json::from_str(raw_edit).unwrap();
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
            assert!(stdout.read_line(&mut row).unwrap() > 0, "{name} CLI closed");
            serde_json::from_str(&row).unwrap()
        };
        let opened = request(json!({"command":"open","document":document}));
        assert_eq!(opened["ok"], true, "{name}: {opened}");
        let original = opened["result"].clone();
        assert_eq!(original["panels"], document["panels"]);
        assert_eq!(original["profile"], document["profile"]);
        assert_eq!(original["seams"], document["seams"]);
        let base = original["revision"].clone();
        let mut wrong = edit.clone();
        if wrong["controls"]["kind"] == "two_panel" {
            wrong["controls"]["sources"][0]["source_id"] = json!("unselected-source");
        } else {
            wrong["controls"]["source_ids"][0] = json!("unselected-source");
        }
        assert_eq!(
            request(json!({"command":"preview","base":base,"edit":wrong}))["ok"],
            false
        );
        assert_eq!(request(json!({"command":"snapshot"}))["result"], original);
        let prev = request(json!({"command":"preview","base":base,"edit":edit}));
        assert_eq!(prev["ok"], true, "{name}: {}", prev["error"]);
        let prev = &prev["result"];
        let token = prev["token"].clone();
        let selected = document["profile"]["editable_source_ids"]
            .as_array()
            .unwrap();
        let before = original["panels"].as_array().unwrap();
        let after = prev["candidate_panels"].as_array().unwrap();
        assert_eq!(before.len(), after.len());
        let mut changed = 0;
        for (a, b) in before.iter().zip(after) {
            for key in ["source_id", "u", "v", "weights", "outer", "holes"] {
                assert_eq!(a[key], b[key], "{name}: {key} changed");
            }
            if !selected.contains(&a["source_id"]) {
                assert_eq!(a, b, "{name}: fixed support changed");
            } else if a["poles_mm"] != b["poles_mm"] {
                changed += 1;
            }
        }
        assert!(changed > 0);
        let mut table = Vec::new();
        for view in prev["views"].as_array().unwrap() {
            let n = |key: &str| view[key].as_f64().unwrap();
            let a = n("independently_measured_rms_before");
            let b = n("independently_measured_rms_after");
            let ray = n("independently_measured_max_ray_error_mm");
            let projection = n("independently_measured_max_projection_error_px");
            assert!(a.is_finite() && a > 0. && b >= 0. && b < a * 0.05);
            assert!((0. ..1e-8).contains(&ray) && (0. ..1e-8).contains(&projection));
            let input = edit["views"]
                .as_array()
                .unwrap()
                .iter()
                .find(|v| v["view_id"] == view["view_id"])
                .unwrap();
            let count = input["samples"].as_array().unwrap().len();
            for field in ["source_hits", "original_uv", "candidate_uv"] {
                assert_eq!(view[field].as_array().unwrap().len(), count);
            }
            for hit in view["source_hits"].as_array().unwrap() {
                assert!(before.iter().any(|p| &p["source_id"] == hit));
            }
            table.push((view["view_id"].as_str().unwrap(), a, b, ray, projection));
        }
        assert_eq!(table.len(), edit["views"].as_array().unwrap().len());
        let source_views = prev["source_views"].as_array().unwrap();
        assert!(!source_views.is_empty());
        for audit in source_views {
            assert!(before.iter().any(|p| p["source_id"] == audit["source_id"]));
            assert!(edit["views"]
                .as_array()
                .unwrap()
                .iter()
                .any(|v| v["view_id"] == audit["view_id"]));
            let old = audit["before"].as_f64().unwrap();
            let new = audit["after"].as_f64().unwrap();
            assert!(old.is_finite() && new.is_finite() && old >= 0. && new >= 0.);
            assert!(new <= old + 1e-8);
        }
        let seams = prev["moved_seams"].as_array().unwrap();
        assert_eq!(seams.len(), seam_count);
        for seam in seams {
            assert_eq!(seam["order"], order);
            assert!(seam["center_displacement_mm"].as_f64().unwrap().abs() > 0.02);
            assert!(seam["shape_gap_per_mm"].as_f64().unwrap() < 1e-8);
            if order == 3 {
                assert!(seam["curvature_gradient_gap_per_mm2"].as_f64().unwrap() < 1e-8);
            }
        }
        assert_eq!(request(json!({"command":"snapshot"}))["result"], original);
        assert_eq!(
            request(json!({"command":"commit","token":token,"candidate_panels":[]}))["error"]
                ["code"],
            "invalid_json"
        );
        assert_eq!(request(json!({"command":"snapshot"}))["result"], original);
        let committed = request(json!({"command":"commit","token":token}));
        assert_eq!(committed["ok"], true);
        assert_eq!(committed["result"]["panels"], prev["candidate_panels"]);
        assert_eq!(committed["result"]["revision"]["revision"], 1);
        assert_eq!(
            request(json!({"command":"commit","token":token}))["error"]["code"],
            "stale_revision"
        );
        assert_eq!(
            request(json!({"command":"preview","base":base,"edit":edit}))["error"]["code"],
            "stale_revision"
        );
        assert_eq!(
            request(json!({"command":"snapshot"}))["result"],
            committed["result"]
        );
        let undone = request(json!({"command":"undo","base":committed["result"]["revision"]}));
        assert_eq!(undone["ok"], true);
        assert_eq!(undone["result"]["panels"], original["panels"]);
        assert_eq!(undone["result"]["seams"], original["seams"]);
        assert_eq!(undone["result"]["revision"]["revision"], 2);
        let redone = request(json!({"command":"redo","base":undone["result"]["revision"]}));
        assert_eq!(redone["ok"], true);
        assert_eq!(redone["result"]["panels"], committed["result"]["panels"]);
        assert_eq!(redone["result"]["seams"], committed["result"]["seams"]);
        assert_eq!(redone["result"]["revision"]["revision"], 3);
        eprintln!("PHOTON C39 CLI {name}: {table:?}; seams {seams:?}; source panels {} changed {changed}; revisions 0→1→2→3; stale/refused unchanged",before.len());
        drop(stdin);
        assert!(child.wait().unwrap().success());
    }
}
