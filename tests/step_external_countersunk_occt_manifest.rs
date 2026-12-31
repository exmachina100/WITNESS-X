//! Native Rust verification harness for real OCCT/XDE-exported countersunk prism
//! STEP manifests (`tools/occt_countersunk_prism_verify.py`).
//!
//! - Always verifies the native admission + editable bridge + re-export contract
//!   against any OCCT manifest passed via `WITNESS_X_OCCT_COUNTERSUNK_MANIFEST`.
//! - When `WITNESS_X_OCCT_COUNTERSUNK_MANIFEST` is unset (e.g. local containers
//!   without Python OCP), explicitly reports the OCCT manifest check as unrun
//!   and verifies the manifest parser on an in-memory contract test.

use std::env;
use std::fs;
use witness_x::shell_boolean::measure_shell;
use witness_x::step::{
    export_edited_shell, export_external_analytic_solid, ExternalAnalyticSolidKind, StepFile,
};

fn extract_str_field<'a>(obj: &'a str, key: &str) -> Option<&'a str> {
    let needle = format!("\"{key}\"");
    let idx = obj.find(&needle)?;
    let rest = &obj[idx + needle.len()..];
    let colon = rest.find(':')?;
    let after = rest[colon + 1..].trim_start();
    let after = after.strip_prefix('"')?;
    let end = after.find('"')?;
    Some(&after[..end])
}

fn extract_bool_field(obj: &str, key: &str) -> Option<bool> {
    let needle = format!("\"{key}\"");
    let idx = obj.find(&needle)?;
    let rest = &obj[idx + needle.len()..];
    let colon = rest.find(':')?;
    let after = rest[colon + 1..].trim_start();
    if after.starts_with("true") {
        Some(true)
    } else if after.starts_with("false") {
        Some(false)
    } else {
        None
    }
}

fn extract_f64_field(obj: &str, key: &str) -> Option<f64> {
    let needle = format!("\"{key}\"");
    let idx = obj.find(&needle)?;
    let rest = &obj[idx + needle.len()..];
    let colon = rest.find(':')?;
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| {
            !c.is_ascii_digit() && c != '.' && c != '-' && c != '+' && c != 'e' && c != 'E'
        })
        .unwrap_or(after.len());
    after[..end].parse::<f64>().ok()
}

fn extract_vec3_field(obj: &str, key: &str) -> Option<[f64; 3]> {
    let needle = format!("\"{key}\"");
    let idx = obj.find(&needle)?;
    let rest = &obj[idx + needle.len()..];
    let lb = rest.find('[')?;
    let rb = rest[lb + 1..].find(']')?;
    let nums: Vec<f64> = rest[lb + 1..lb + 1 + rb]
        .split(',')
        .map(|s| s.trim().parse::<f64>().ok())
        .collect::<Option<Vec<_>>>()?;
    if nums.len() == 3 {
        Some([nums[0], nums[1], nums[2]])
    } else {
        None
    }
}

fn split_fixture_blocks(manifest: &str) -> Vec<&str> {
    let Some(idx) = manifest.find("\"fixtures\"") else {
        return Vec::new();
    };
    let rest = &manifest[idx..];
    let Some(lb) = rest.find('[') else {
        return Vec::new();
    };
    let bytes = rest.as_bytes();
    let mut blocks = Vec::new();
    let mut depth = 0usize;
    let mut start = None;
    for i in (lb + 1)..bytes.len() {
        match bytes[i] {
            b'{' => {
                if depth == 0 {
                    start = Some(i);
                }
                depth += 1;
            }
            b'}' => {
                depth = depth.saturating_sub(1);
                if depth == 0 {
                    if let Some(s) = start.take() {
                        blocks.push(&rest[s..=i]);
                    }
                }
            }
            b']' if depth == 0 => break,
            _ => {}
        }
    }
    blocks
}

#[test]
fn manifest_parser_contract_handles_valid_and_invalid_entries() {
    let sample = r#"{
      "fixtures": [
        {
          "name": "sample_valid",
          "expect_admit": true,
          "expected_genus": 2,
          "step_path": "/tmp/sample.stp",
          "occt_source": {
            "volume_mm3": 12345.678,
            "area_mm2": 4567.89,
            "centroid_mm": [1.5, -2.5, 3.25]
          }
        },
        {
          "name": "sample_invalid",
          "expect_admit": false,
          "step_path": "/tmp/invalid.stp"
        }
      ]
    }"#;
    let blocks = split_fixture_blocks(sample);
    assert_eq!(blocks.len(), 2);
    assert_eq!(extract_str_field(blocks[0], "name"), Some("sample_valid"));
    assert_eq!(extract_bool_field(blocks[0], "expect_admit"), Some(true));
    assert_eq!(extract_f64_field(blocks[0], "expected_genus"), Some(2.0));
    assert_eq!(extract_f64_field(blocks[0], "volume_mm3"), Some(12345.678));
    assert_eq!(
        extract_vec3_field(blocks[0], "centroid_mm"),
        Some([1.5, -2.5, 3.25])
    );
    assert_eq!(extract_bool_field(blocks[1], "expect_admit"), Some(false));
}

#[test]
fn verify_real_occt_countersunk_manifest_when_provided() {
    let Ok(manifest_path) = env::var("WITNESS_X_OCCT_COUNTERSUNK_MANIFEST") else {
        eprintln!(
            "UNRUN: WITNESS_X_OCCT_COUNTERSUNK_MANIFEST is unset (requires OCCT/OCP export step)."
        );
        return;
    };
    let manifest_text =
        fs::read_to_string(&manifest_path).expect("failed to read OCCT countersunk manifest");
    let blocks = split_fixture_blocks(&manifest_text);
    assert!(
        blocks.len() == 9,
        "expected exactly 9 OCCT countersunk fixtures (3 valid + 6 refusals), got {}",
        blocks.len()
    );

    let mut valid_checked = 0usize;
    let mut invalid_checked = 0usize;
    let mut split_ring_checked = false;

    for block in blocks {
        let name = extract_str_field(block, "name").expect("missing fixture name");
        let expect_admit = extract_bool_field(block, "expect_admit").expect("missing expect_admit");
        let step_path = extract_str_field(block, "step_path").expect("missing step_path");
        let step_text = fs::read_to_string(step_path)
            .unwrap_or_else(|e| panic!("failed to read {step_path}: {e}"));
        let parsed = StepFile::parse(&step_text)
            .unwrap_or_else(|e| panic!("failed to parse OCCT STEP {name}: {e:?}"));
        let solid_id = *parsed
            .solid_ids()
            .first()
            .unwrap_or_else(|| panic!("no solid in OCCT STEP {name}"));

        if expect_admit {
            let expected_vol = extract_f64_field(block, "volume_mm3").expect("missing volume_mm3");
            let expected_area = extract_f64_field(block, "area_mm2").expect("missing area_mm2");
            let expected_com =
                extract_vec3_field(block, "centroid_mm").expect("missing centroid_mm");
            let expected_genus = extract_f64_field(block, "expected_genus")
                .expect("missing expected_genus") as usize;

            let solid = parsed
                .external_analytic_solid(solid_id)
                .unwrap_or_else(|e| panic!("valid OCCT fixture {name} rejected: {e:?}"));
            let r = solid.report();
            assert_eq!(
                r.kind,
                ExternalAnalyticSolidKind::PlanarCountersunkPrism,
                "{name}: unexpected solid kind"
            );
            assert!(r.max_boundary_gap_mm <= 1e-6, "{name}: gap > 1e-6");
            assert!(
                (r.volume_mm3 - expected_vol).abs() <= 1e-4,
                "{name}: analytic vol mismatch"
            );
            assert!(
                (r.area_mm2 - expected_area).abs() <= 1e-3,
                "{name}: analytic area mismatch"
            );
            let com_err = ((r.centroid_mm[0] - expected_com[0]).powi(2)
                + (r.centroid_mm[1] - expected_com[1]).powi(2)
                + (r.centroid_mm[2] - expected_com[2]).powi(2))
            .sqrt();
            assert!(com_err <= 1e-5, "{name}: analytic centroid err {com_err}");

            let bridged = solid
                .to_editable_native_shell()
                .unwrap_or_else(|e| panic!("editable bridge failed on {name}: {e:?}"));
            assert_eq!(bridged.shell.genus(), expected_genus, "{name}: genus");
            assert!(bridged.max_support_deviation_mm <= 1e-6);
            let m = measure_shell(&bridged.shell).unwrap();
            assert!((m.volume_mm3 - expected_vol).abs() <= 1e-4);
            assert!((m.area_mm2 - expected_area).abs() <= 1e-3);

            // Round-trip both analytic and edited STEP exports natively.
            let analytic_re = export_external_analytic_solid(&solid).unwrap();
            let re_f = StepFile::parse(&analytic_re).unwrap();
            let re_s = re_f.external_analytic_solid(re_f.solid_ids()[0]).unwrap();
            assert!((re_s.report().volume_mm3 - expected_vol).abs() <= 1e-4);

            let edited_re = export_edited_shell(&bridged.shell).unwrap();
            let re_ed = StepFile::parse(&edited_re.text)
                .unwrap()
                .edited_native_shell(edited_re.solid_id)
                .unwrap();
            assert_eq!(re_ed.genus(), expected_genus);
            assert!((measure_shell(&re_ed).unwrap().volume_mm3 - expected_vol).abs() <= 1e-4);

            valid_checked += 1;
        } else {
            let res = parsed.external_analytic_solid(solid_id);
            assert!(
                res.is_err(),
                "invalid OCCT fixture {name} was unexpectedly admitted"
            );
            invalid_checked += 1;
            if name == "unsupported_original_split_transition_ring" {
                split_ring_checked = true;
            }
        }
    }

    assert_eq!(valid_checked, 3, "expected 3 valid OCCT fixtures");
    assert_eq!(invalid_checked, 6, "expected 6 refusal OCCT fixtures");
    assert!(
        split_ring_checked,
        "original split transition ring was not verified"
    );
    println!(
        "VERIFIED real OCCT countersunk manifest: {valid_checked} valid admitted/bridged/roundtripped, {invalid_checked} invalid rejected"
    );
}
