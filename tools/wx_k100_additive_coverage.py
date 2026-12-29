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


def build_report():
    original = verified_base()
    records = [b35_readback()]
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
    args = parser.parse_args()
    report = build_report()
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
        print(r["selected_evidence_id"],r["status"],"aggregate",r["aggregate_observations"],
              "reported files",r["reported_files"],"accepted",r["reported_accepted"],"stations",r["reported_original_face_stations"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
