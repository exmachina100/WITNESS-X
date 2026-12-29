#!/usr/bin/env python3
"""B40a: separately audited B35 interchange evidence; original B40 unchanged."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import wx_k100_matched_coverage as base

ROOT = Path(__file__).resolve().parents[1]
BASE_SHA256 = "7564dd3939757be770dfb53a554b6a13feff086ccc1b687fb7abd86f30c4a2ee"
BASE_CSV_SHA256 = "e4a3257ff8f4ffcdd098815d8919bc142d499f600456eb53557b5fd4e849c33e"
B35_SUMMARY_SHA256 = "7d87b0be537eda9401a9eac1f23db153501ba5413c3600d64eb7c820ed27402b"
B35_DOC_SHA256 = "9baef4e694edde92397de30ef11314c0e1f781a95f3ec0fb88408abaf7d58991"
B35_SOURCE_COMMIT = "b23b0f2deb37c22662b96ae7e562532573152eff"
B35_IMPLEMENTATION_COMMIT = "7dab9323055ef03a28a2c628ff72302d2ac7bc1b"
B35_WORKFLOW_BLOB = "8f6c306794548c3eac03d5755f7523a506e4afcc"
B35_SOURCE_BLOBS = {
    "tools/occt_fused_blend_reference.py": "88ad13cfb8b01c2507be75de29534000e5c0875b",
    "examples/wx_k100_fused_blend_reference.rs": "6e6c9002c400881c0b4d9506958645ff23da4e2c",
}
B35_SUMMARY = ROOT / "docs/evidence/x04-occt-fused-blend-summary.json"
B35_DOC = ROOT / "docs/x04-occt-fused-blend-reference.md"
B40_JSON = ROOT / "docs/evidence/wx-k100-matched-coverage-v1.json"
B40_CSV = ROOT / "docs/evidence/wx-k100-matched-coverage-v1.csv"
B35_FIELDS = {
    "source_commit", "workflow_run_id", "job_id", "version", "files", "accepted",
    "stations", "max_gap_mm", "max_analytic_volume_error_mm3", "max_interval_exceedance_mm3",
    "load_diagnostic_files", "transfer_diagnostic_files", "scope",
}


def git_blob(path):
    data = path.read_bytes()
    return hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()


def verified_base():
    """Recompute the original B40 result and prove the two published outputs untouched."""
    base.require(base.digest(B40_JSON) == BASE_SHA256, "B40 published JSON changed")
    base.require(base.digest(B40_CSV) == BASE_CSV_SHA256, "B40 published CSV changed")
    computed = base.aggregate(
        ROOT / "docs/fixtures/results/wxpanel-v1-release-20261229-trials.csv",
        ROOT / "docs/fixtures/results/wxpanel-v1-release-20261229-summary.json",
        ROOT / "docs/evidence/x04-matched-trim-metrics.json",
        ROOT / "crates/witness-x-surfacing-adapter/tests/fixtures/closed_trim_ring_requests.jsonl",
        ROOT / "docs/wx-k100-protocol.md",
    )
    published = B40_JSON.read_bytes()
    rendered = (json.dumps(computed, indent=2, allow_nan=False) + "\n").encode()
    base.require(rendered == published, "B40 regeneration differs from published bytes")
    base.require(computed["official_score"] is None and computed["rank"] is None, "unexpected B40 scoring state")
    return {
        "published_json_sha256": BASE_SHA256,
        "published_csv_sha256": BASE_CSV_SHA256,
        "byte_identical_regeneration": True,
        "requirement_provider_records": len(computed["records"]),
        "matched_input_acceptance_observations": len(computed["matched_requirements"]),
        "original_categories": computed["categories"],
        "official_score": None,
        "rank": None,
    }


def b35_readback(summary_path=B35_SUMMARY, doc_path=B35_DOC):
    """Consume exactly the pinned actual aggregate; per-case raw artifact not ingested."""
    base.require(base.digest(summary_path) == B35_SUMMARY_SHA256, "B35 recorded summary hash mismatch")
    base.require(base.digest(doc_path) == B35_DOC_SHA256, "B35 acceptance documentation hash mismatch")
    source_blobs = {}
    for path, expected_blob in B35_SOURCE_BLOBS.items():
        file = ROOT / path
        base.require(git_blob(file) == expected_blob, f"B35 pinned source blob mismatch: {path}")
        source_blobs[path] = {"git_blob_sha1": expected_blob, "sha256": base.digest(file)}
    data = base.load_json(summary_path)
    base.require(set(data) == B35_FIELDS, "B35 unexpected summary fields")
    base.require(data["source_commit"] == B35_SOURCE_COMMIT and data["version"] == "7.8.1.1",
                 "B35 historical source/toolchain identity mismatch")
    base.require(data["workflow_run_id"] == 52513315432 and data["job_id"] == 162464215952,
                 "B35 historical run identity mismatch")
    for key in ("files", "accepted", "stations", "load_diagnostic_files", "transfer_diagnostic_files"):
        base.require(type(data[key]) is int and data[key] >= 0, f"B35 invalid integer {key}")
    base.require(data["files"] == 10 and data["accepted"] == 10 and data["stations"] == 2808,
                 "B35 actual aggregate not accepted/incomplete")
    max_gap = base.number(data["max_gap_mm"], "B35 world gap")
    volume = base.number(data["max_analytic_volume_error_mm3"], "B35 analytic volume error")
    interval = base.number(data["max_interval_exceedance_mm3"], "B35 interval exceedance")
    base.require(max_gap <= .001 and data["load_diagnostic_files"] == data["transfer_diagnostic_files"] == 0,
                 "B35 gap or diagnostic acceptance failed")
    return {
        "selected_evidence_id": "B35-STEP-FUSED-BLEND-OCCT001-aggregate",
        "provider": "occt-independent-step-readback",
        "provider_version": data["version"],
        "evidence_kind": "actual independent OCCT STEP readback of native exported solids",
        "scope": data["scope"],
        "granularity": "one recorded aggregate; no case IDs or per-case results reconstructed",
        "categories": ["Interoperability", "Topology", "Mathematical accuracy"],
        "aggregate_observations": 1,
        "reported_files": data["files"],
        "reported_accepted": data["accepted"],
        "reported_original_face_stations": data["stations"],
        "status": "pass",
        "absolute_metrics": {
            "max_world_gap": {"value": max_gap, "unit": "mm", "limit": .001},
            "max_analytic_volume_error": {"value": volume, "unit": "mm^3", "limit": None},
            "max_native_interval_exceedance": {"value": interval, "unit": "mm^3", "limit": None},
            "load_diagnostic_files": {"value": data["load_diagnostic_files"], "unit": "files", "limit": 0},
            "transfer_diagnostic_files": {"value": data["transfer_diagnostic_files"], "unit": "files", "limit": 0},
        },
        "acceptance": {
            "closed_valid_topology_exact_inventory": "reported passed for all ten by pinned reader",
            "max_world_gap_mm": .001,
            "relative_analytic_volume_error_limit": 1e-9,
            "relative_volume_acceptance": "reported passed by pinned reader; aggregate has no denominators for independent recomputation",
            "native_volume_interval_exceedance": "reported absolute observation, no new threshold inferred",
            "original_face_assignment": "one-to-one actual trimmed face assignment, 26 stations per source face",
        },
        "provenance": {
            "summary_sha256": B35_SUMMARY_SHA256,
            "reference_document_sha256": B35_DOC_SHA256,
            "historical_execution_source_commit": B35_SOURCE_COMMIT,
            "implementation_source_commit": B35_IMPLEMENTATION_COMMIT,
            "historical_workflow_blob_sha1": B35_WORKFLOW_BLOB,
            "source_blobs": source_blobs,
            "workflow_run_id": data["workflow_run_id"],
            "job_id": data["job_id"],
            "workflow_run_url": "https://github.com/exmachina100/WITNESS-X/actions/runs/52513315432",
            "raw_case_artifact_ingested": False,
        },
        "matched_modeling_operation": False,
        "matched_timing": False,
        "comparison_ready": False,
        "rank": None,
        "normative_complete": False,
    }



B39_SOURCE_COMMIT = "0f67c4f9306c5a0d1094fd4ef6ed159c79dbedc0"
B39_SOURCE_BLOBS = {
    "tools/wxpanel_stability.py": "21f46c0b015975d96801828390dc7825c73460ba",
    "tools/wxpanel_stability_body.rs": "9a909b53c441171677bc5715dddbeb76e96539a6",
    "docs/evidence/wxpanel-stability-v1-release.json": "19545279020393a8db319b9baa97e130772429ad",
}
B39_REPORT_SHA256 = "d0b12bf3b8487bb50947f621df9448a6dd876418106768ef07934fc0ca4f195b"
B39_BODY_SHA256 = "d1986bbc9274790ff8f826e55f7d35a1597a220edddb544d1508f4e36b91daae"
B39_RUNNER_SHA256 = "6e340e96938dac0d01f39ebad5226af466fdcf855be5ea21f1eb0b3776f7b075"
B39_GENERATED_SHA256 = "8fae483735bcf75a355635b6eea4d0cd1decc880e78d4dbf451a9abfa17aef44"
B39_REPORT = ROOT / "docs/evidence/wxpanel-stability-v1-release.json"
B39_FROZEN_SHA256 = "0ad63d02834b4df83b8ad3a8d46cae67546ba375b3685ce8e4a288b2b193950f"


def sha_hex(value):
    return isinstance(value, str) and len(value) == 64 and all(c in "0123456789abcdef" for c in value)


def verified_metrics(metrics, expected):
    base.require(isinstance(metrics, dict) and set(metrics) == set(expected), "B39 metric names mismatch")
    for name, (unit, limit) in expected.items():
        m = metrics[name]
        base.require(set(m) == {"unit", "value", "limit", "pass"}, f"B39 metric fields {name}")
        base.require(m["unit"] == unit and base.number(m["limit"], "B39 limit") == limit,
                     f"B39 metric unit/limit mismatch {name}")
        value = base.number(m["value"], f"B39 {name}")
        base.require(m["pass"] is True and value <= limit, f"B39 metric fails target {name}")


def wanted_stability(fid, variant):
    wanted = {}
    if variant in ("identity", "repeat"):
        wanted["bitwise_repeat_mismatch"] = ("boolean", 0.)
    if fid != "WXPANEL-V1-N001":
        wanted["physical_position_drift"] = ("mm", .2 if variant == "perturb" else 1e-7)
        if variant != "perturb" or fid not in ("WXPANEL-V1-P003", "WXPANEL-V1-P004"):
            wanted.update(invariant_position_gap=("mm", 1e-7),
                          invariant_first_jet_gap=("mm/native_parameter", 1e-7),
                          invariant_second_jet_gap=("mm/native_parameter_squared", 1e-7))
    return wanted


def b39_stability(report_path=B39_REPORT):
    """Pinned actual native-only release variants; never B38 matched measurements."""
    base.require(base.digest(report_path) == B39_REPORT_SHA256, "B39 actual report hash mismatch")
    body_path = ROOT / "tools/wxpanel_stability_body.rs"
    runner_path = ROOT / "tools/wxpanel_stability.py"
    base.require(base.digest(body_path) == B39_BODY_SHA256, "B39 transformation-body source hash mismatch")
    base.require(base.digest(runner_path) == B39_RUNNER_SHA256, "B39 generator source hash mismatch")
    for path, expected_blob in B39_SOURCE_BLOBS.items():
        actual = report_path if path.startswith("docs/") else ROOT / path
        base.require(git_blob(actual) == expected_blob, f"B39 final source blob mismatch: {path}")
    # Import only the exact prevalidated generator; recreate the harness bytes
    # without running native operations or mixing changed inputs into B38.
    import wxpanel_stability
    generated, frozen, body_hash = wxpanel_stability.harness(ROOT)
    base.require(frozen == B39_FROZEN_SHA256 and body_hash == B39_BODY_SHA256
                 and hashlib.sha256(generated).hexdigest() == B39_GENERATED_SHA256,
                 "B39 generated native harness fingerprint mismatch")
    x = base.load_json(report_path)
    base.require(x["schema"] == "WXPANEL-STABILITY-V1" and x["profile"] == "release"
                 and x["strict_lint_requested"] is True and x["native_exit_code"] == 0
                 and x["passed"] is True and x["errors"] == [] and x["score_claim"] is None,
                 "B39 actual release evidence incomplete")
    base.require(x["original_fixture_input_sha256"] == frozen
                 and x["transformation_body_sha256"] == body_hash
                 and x["generated_harness_sha256"] == B39_GENERATED_SHA256
                 and x["transformations"] == wxpanel_stability.VARIANTS,
                 "B39 variant or provenance mismatch")
    expected_pairs = {(fid, variant) for fid in base.panel.SPECS for variant in wxpanel_stability.VARIANTS}
    cases = x["cases"]
    actual_pairs = {(c["fixture_id"], c["variant"]) for c in cases}
    base.require(len(cases) == len(expected_pairs) == 20 and actual_pairs == expected_pairs,
                 "B39 duplicate/missing variants")
    by_pair = {(c["fixture_id"], c["variant"]): c for c in cases}
    accepted = refused = 0
    maxima = {}
    variant_records = []
    for fid, variant in sorted(expected_pairs):
        c = by_pair[fid, variant]
        expected, metrics = base.panel.SPECS[fid]
        result = c["result"]
        base.require(c["pass"] is True and result["expected"] == result["observed"] == expected
                     and result["valid"] is True and type(result["stations"]) is int and result["stations"] > 0
                     and type(c["actual_input_words"]) is int and c["actual_input_words"] > 0
                     and sha_hex(c["actual_input_sha256"]), "B39 case validity/disposition/hash invalid")
        verified_metrics(c["metrics"], metrics)
        verified_metrics(c["stability_metrics"], wanted_stability(fid, variant))
        if expected == "refuse":
            base.require(c["refusal_kind"] == "InvalidInput" and result["geometry_positions"] == 0
                         and result["geometry_jets"] == 0, "B39 negative case missing typed refusal")
            refused += 1
        else:
            base.require("refusal_kind" not in c and type(result["geometry_positions"]) is int
                         and type(result["geometry_jets"]) is int and result["geometry_positions"] > 0
                         and result["geometry_jets"] > 0, "B39 accepted geometry proof missing")
            accepted += 1
        for name, m in c["stability_metrics"].items():
            key = f"{variant}:{name}"
            previous = maxima.get(key)
            if previous is None or m["value"] > previous["value"]:
                maxima[key] = {**m, "fixture_id": fid}
        variant_records.append(c)
    repeats = x["frozen_repeat"]
    base.require(set(repeats) == set(base.panel.SPECS), "B39 frozen repeat set changed")
    for fid, (expected, metrics) in base.panel.SPECS.items():
        a, b, r, p = (by_pair[fid, v] for v in ("identity", "repeat", "rigid", "perturb"))
        f = repeats[fid]
        base.require(f["pass"] is True and f["actual_input_repeat_pass"] is True
                     and f["actual_input_transform_pass"] is True and f["frozen_identity_metric_match"] is True
                     and f["result"]["bitwise_repeat_pass"] is True and f["result"]["expected"] == expected,
                     "B39 frozen repeat evidence incomplete")
        verified_metrics(f["metrics"]["first"], metrics)
        verified_metrics(f["metrics"]["second"], metrics)
        base.require(f["metrics"]["first"] == f["metrics"]["second"] == a["metrics"]
                     and a["actual_input_sha256"] == b["actual_input_sha256"]
                     and a["actual_input_words"] == b["actual_input_words"] == r["actual_input_words"] == p["actual_input_words"],
                     "B39 baseline metrics/input repeat mismatch")
        base.require((r["actual_input_sha256"] != a["actual_input_sha256"]) == (expected == "accept")
                     and p["actual_input_sha256"] != a["actual_input_sha256"],
                     "B39 transformed input identity mismatch")
    base.require((accepted, refused) == (16, 4), "B39 expected dispositions changed")
    return {
        "selected_evidence_id": "B39-WXPANEL-STABILITY-V1-release",
        "provider": "witness-x-native", "provider_version": "Rust 1.101.0 release",
        "evidence_kind": "actual native re-execution with independent analytic/invariance metrics",
        "scope": "Selected deterministic identity/repeat/rigid/perturb variants; not arbitrary numerical stability or external parity.",
        "granularity": "one selected aggregate, 20 explicitly preserved variant rows and five frozen repeats; not B38 matched timings",
        "categories": ["Numerical stability"], "aggregate_observations": 1,
        "variant_cases": 20, "variant_passed": 20, "expected_accepts": accepted,
        "expected_typed_refusals": refused, "frozen_identity_repeats": len(repeats), "status": "pass",
        "absolute_stability_metrics_by_variant": maxima, "variant_records": variant_records,
        "transformations": x["transformations"], "frozen_repeat": repeats,
        "provenance": {"source_commit": B39_SOURCE_COMMIT, "source_git_blobs": B39_SOURCE_BLOBS,
                       "report_sha256": B39_REPORT_SHA256, "transformation_body_sha256": body_hash,
                       "generator_sha256": B39_RUNNER_SHA256, "generated_harness_sha256": B39_GENERATED_SHA256,
                       "original_fixture_input_sha256": frozen, "strict_lint_requested": True,
                       "profile": "release"},
        "matched_modeling_operation": False, "matched_timing": False,
        "comparison_ready": False, "rank": None, "normative_complete": False,
    }

def additional_categories(records):
    """Separate aggregate observations, not merged/deduplicated into B40 requirements."""
    return [
        {
            "category": category,
            "normative_weight_metadata": base.CATEGORIES[category],
            "normative_complete": False,
            "selected_observations": [
                {
                    "selected_evidence_id": r["selected_evidence_id"],
                    "provider": r["provider"],
                    "status": r["status"],
                    "aggregate_observations": r["aggregate_observations"],
                    "reported_case_count": r.get("reported_files", r.get("variant_cases")),
                    "reported_accepted_or_passed": r.get("reported_accepted", r.get("variant_passed")),
                    "granularity": r["granularity"],
                    "matched_modeling_operation": r["matched_modeling_operation"],
                    "matched_timing": r["matched_timing"],
                }
                for r in records if category in r["categories"]
            ],
        }
        for category in base.CATEGORIES if any(category in r["categories"] for r in records)
    ]


def build_report(include_stability=False):
    original = verified_base()
    records = [b35_readback()]
    if include_stability:
        records.append(b39_stability())
    return {
        "schema": "WX-K100-additive-selected-coverage-v1",
        "official_score": None,
        "rank": None,
        "normative_complete": False,
        "reason": "Separate selected evidence; not a complete matched normative suite or commercial-kernel parity/ranking.",
        "original_B40_unchanged": original,
        "additional_records": records,
        "additional_categories": additional_categories(records),
        "counting_policy": "B35 recorded aggregate is one observation, 10 reported files, not 10 reconstructed per-case rows. Never sum this with B40 requirement counts or protocol weights.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--include-stability", action="store_true", help="Add the separately audited actual B39 native release subset")
    args = parser.parse_args()
    report = build_report(args.include_stability)
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output/"additive-coverage.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    fields = ["category", "normative_weight_metadata", "normative_complete", "selected_evidence_id", "provider",
              "status", "aggregate_observations", "reported_case_count", "reported_accepted_or_passed",
              "granularity", "matched_modeling_operation", "matched_timing"]
    with (args.output/"additive-coverage.csv").open("w", newline="") as handle:
        writer=csv.DictWriter(handle,fieldnames=fields)
        writer.writeheader()
        for category in report["additional_categories"]:
            for r in category["selected_observations"]:
                writer.writerow({**{k:category[k] for k in ("category","normative_weight_metadata","normative_complete")},**r})
    print("B40 original published output byte-identical; official_score=null rank=null")
    for r in report["additional_records"]:
        if "reported_files" in r:
            print(r["selected_evidence_id"],r["status"],"aggregate",r["aggregate_observations"],
                  "reported files",r["reported_files"],"accepted",r["reported_accepted"],"stations",r["reported_original_face_stations"])
        else:
            print(r["selected_evidence_id"],r["status"],"variant cases",r["variant_cases"],
                  "passed",r["variant_passed"],"typed refusals",r["expected_typed_refusals"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
