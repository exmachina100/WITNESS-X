#!/usr/bin/env python3
"""B39 actual frozen-panel re-execution; separate from B38 or any score."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
FROZEN_HASH = "0ad63d02834b4df83b8ad3a8d46cae67546ba375b3685ce8e4a288b2b193950f"
IDS = [f"WXPANEL-V1-P{i:03}" for i in range(1, 5)] + ["WXPANEL-V1-N001"]
VARIANTS = {
    "identity": {"perm": [0, 1, 2], "translation_mm": [0, 0, 0], "height_scale": 1, "uv_delta": 0, "ribbon_weight_scale": 1},
    "repeat": {"perm": [0, 1, 2], "translation_mm": [0, 0, 0], "height_scale": 1, "uv_delta": 0, "ribbon_weight_scale": 1},
    "rigid": {"perm": [2, 0, 1], "translation_mm": [64, -128, 256], "height_scale": 1, "uv_delta": 0, "ribbon_weight_scale": 1},
    "perturb": {"perm": [2, 0, 1], "translation_mm": [64.00390625, -128.0078125, 256.001953125], "height_scale": 1.000244140625, "uv_delta": 0.000030517578125, "ribbon_weight_scale": 1.000244140625},
}
def sha(data):
    return hashlib.sha256(data).hexdigest()

def harness(root=ROOT):
    source = (root / "examples/wx_k100_panel_fixture_matrix.rs").read_bytes()
    definition, marker, _ = source.partition(b"\nfn main()")
    if not marker:
        raise ValueError("frozen definition marker missing")
    digest = sha(b"WXPANEL-V1\0" + (root / "docs/fixtures/wxpanel-v1.csv").read_bytes() + b"\0"
                 + (root / "docs/fixtures/wxpanel-v1.md").read_bytes() + b"\0" + definition)
    if digest != FROZEN_HASH:
        raise ValueError(f"frozen geometry definition changed: {digest}")
    # Extract the inline P004 constructor from the actual frozen source.
    _, sep, remaining = definition.partition(b"fn trim_ribbon() -> Result<Row, String> {\n")
    if not sep:
        raise ValueError("frozen P004 input marker missing")
    inputs, sep, _ = remaining.partition(b"    let immutable = face.clone();\n")
    if not sep or not inputs.startswith(b"    let poles ="):
        raise ValueError("frozen P004 input terminator missing")
    helper = b"\nfn stability_frozen_ribbon_face() -> Result<FreeTrimRegion, String> {\n" + inputs + b"    Ok(face)\n}\n"
    body = (root / "tools/wxpanel_stability_body.rs").read_bytes()
    return definition + helper + b"\n" + body, digest, sha(body)

def metric_record(unit, value, limit):
    value, limit = float(value), float(limit)
    if not math.isfinite(value) or not math.isfinite(limit) or value < 0 or limit < 0:
        return {"unit": unit, "value": None, "limit": limit if math.isfinite(limit) and limit >= 0 else None, "pass": False}
    return {"unit": unit, "value": value, "limit": limit, "pass": value <= limit}

def parse(stdout, returncode):
    frozen, rows, errors = {}, {}, []
    def insert(mapping, key, value):
        if key in mapping:
            raise ValueError(f"duplicate evidence: {key}")
        mapping[key] = value
    def baseline(fid):
        if fid not in IDS:
            raise ValueError(f"invalid frozen fixture {fid}")
        return frozen.setdefault(fid, {"metrics": {"first": {}, "second": {}}})
    def row(fid, variant):
        if fid not in IDS or variant not in VARIANTS:
            raise ValueError(f"invalid stability case {fid}/{variant}")
        return rows.setdefault((fid, variant), {"fixture_id": fid, "variant": variant, "metrics": {}, "stability_metrics": {}})
    def flag(s):
        if s not in ("true", "false"):
            raise ValueError(f"invalid boolean {s}")
        return s == "true"
    for line in stdout.splitlines():
        parts = line.split("\t")
        kind = parts[0]
        if kind == "FROZEN" and len(parts) == 5:
            _, fid, expected, count, ok = parts
            insert(baseline(fid), "result", {"expected": expected, "stations": int(count), "bitwise_repeat_pass": flag(ok)})
        elif kind == "BASEMETRIC" and len(parts) == 7:
            _, fid, trial, name, unit, val, limit = parts
            if trial not in ("first", "second"):
                raise ValueError("invalid frozen repeat trial")
            insert(baseline(fid)["metrics"][trial], name, metric_record(unit, val, limit))
        elif kind == "ROW" and len(parts) == 9:
            _, fid, variant, expected, observed, valid, n, positions, jets = parts
            insert(row(fid, variant), "result", {"expected": expected, "observed": observed, "valid": flag(valid), "stations": int(n), "geometry_positions": int(positions), "geometry_jets": int(jets)})
        elif kind == "INPUT" and len(parts) == 4:
            _, fid, variant, bits = parts
            if not bits or len(bits) % 16:
                raise ValueError("bad actual input coefficient words")
            insert(row(fid, variant), "actual_input_sha256", sha(bytes.fromhex(bits)))
            insert(row(fid, variant), "actual_input_words", len(bits) // 16)
        elif kind == "REFUSAL" and len(parts) == 4:
            _, fid, variant, refusal = parts
            insert(row(fid, variant), "refusal_kind", refusal)
        elif kind in ("METRIC", "STABILITY") and len(parts) == 7:
            _, fid, variant, name, unit, val, limit = parts
            insert(row(fid, variant)["metrics" if kind == "METRIC" else "stability_metrics"], name, metric_record(unit, val, limit))
        elif kind == "ERROR" and len(parts) >= 4:
            errors.append({"fixture_id": parts[1], "variant": parts[2], "reason": "\t".join(parts[3:])})
        else:
            raise ValueError(f"unrecognized native output: {line[:180]}")
    passed = returncode == 0 and not errors
    for fid in IDS:
        b = baseline(fid)
        expected = "refuse" if fid.endswith("N001") else "accept"
        r = b.get("result", {})
        b["pass"] = (r.get("expected") == expected and r.get("stations", 0) > 0 and r.get("bitwise_repeat_pass") is True
                     and bool(b["metrics"]["first"]) and b["metrics"]["first"] == b["metrics"]["second"]
                     and all(m["pass"] for m in b["metrics"]["first"].values()))
        passed &= b["pass"]
        for variant in VARIANTS:
            q = row(fid, variant)
            if "result" not in q:
                found = next((e for e in errors if e["fixture_id"] == fid and e["variant"] == variant), None)
                q["result"] = {"expected": expected, "observed": "operation_error" if found else "not_measured", "valid": False}
                if found:
                    q["reason"] = found["reason"]
            result, metrics, stability = q["result"], q["metrics"], q["stability_metrics"]
            correct_schema = set(metrics) == set(b["metrics"]["first"]) and all(
                metrics[k]["unit"] == m["unit"] and metrics[k]["limit"] == m["limit"] for k, m in b["metrics"]["first"].items())
            wanted = set()
            if variant in ("identity", "repeat"):
                wanted.add("bitwise_repeat_mismatch")
            if expected == "accept":
                wanted.add("physical_position_drift")
                if variant != "perturb" or fid not in (IDS[2], IDS[3]):
                    wanted.update(("invariant_position_gap", "invariant_first_jet_gap", "invariant_second_jet_gap"))
            limits = {"bitwise_repeat_mismatch": ("boolean", 0), "physical_position_drift": ("mm", 0.2 if variant == "perturb" else 1e-7), "invariant_position_gap": ("mm", 1e-7), "invariant_first_jet_gap": ("mm/native_parameter", 1e-7), "invariant_second_jet_gap": ("mm/native_parameter_squared", 1e-7)}
            stability_schema = set(stability) == wanted and all((m["unit"], m["limit"]) == limits[k] for k,m in stability.items())
            q["pass"] = (result.get("expected") == expected and result.get("observed") == expected and result.get("valid") is True
                         and result.get("stations", 0) > 0 and q.get("actual_input_words", 0) > 0 and correct_schema and stability_schema
                         and all(m["pass"] for m in [*metrics.values(), *stability.values()])
                         and ((expected == "refuse" and q.get("refusal_kind") == "InvalidInput") or (expected == "accept" and "refusal_kind" not in q and result.get("geometry_positions", 0) > 0 and result.get("geometry_jets", 0) > 0)))
            passed &= q["pass"]
        identity, repeat, rigid, perturb = (row(fid, k) for k in VARIANTS)
        same = bool(identity.get("actual_input_sha256")) and identity.get("actual_input_sha256") == repeat.get("actual_input_sha256")
        changed = (rigid.get("actual_input_sha256") != identity.get("actual_input_sha256")) if expected == "accept" else (rigid.get("actual_input_sha256") == identity.get("actual_input_sha256"))
        perturbed = perturb.get("actual_input_sha256") != identity.get("actual_input_sha256") and bool(perturb.get("actual_input_sha256"))
        b["frozen_identity_metric_match"] = identity["metrics"] == b["metrics"]["first"]
        b["actual_input_repeat_pass"] = same
        b["actual_input_transform_pass"] = changed and perturbed
        passed &= same and changed and perturbed and b["frozen_identity_metric_match"]
    return {"passed": bool(passed), "native_exit_code": returncode, "frozen_repeat": frozen, "cases": list(rows.values()), "errors": errors}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--profile", choices=("debug", "release"), default="release")
    parser.add_argument("--timeout", type=int, default=600)
    parser.add_argument("--lint", action="store_true", help="Strict Clippy on the exact generated native harness before measurement")
    args = parser.parse_args()
    if not 1 <= args.timeout <= 3600:
        parser.error("timeout must be between 1 and 3600 seconds")
    generated, input_hash, body_hash = harness()
    with tempfile.TemporaryDirectory(prefix="wxpanel-stability-") as td:
        path = Path(td)
        (path / "src").mkdir()
        (path / "src/main.rs").write_bytes(generated)
        (path / "Cargo.toml").write_text('[package]\nname="wxpanel-stability"\nversion="0.1.0"\nedition="2021"\npublish=false\n[dependencies]\nwitness-x={path=' + json.dumps(str(ROOT)) + '}\n')
        command = ["cargo", "run", "--quiet", "--offline", "--manifest-path", str(path / "Cargo.toml"), "--target-dir", str(ROOT / "target/wxpanel-stability")]
        if args.profile == "release":
            command.append("--release")
        try:
            if args.lint:
                lint = ["cargo", "clippy", "--quiet", "--offline", "--manifest-path", str(path / "Cargo.toml"), "--target-dir", str(ROOT / "target/wxpanel-stability")]
                if args.profile == "release":
                    lint.append("--release")
                lint.extend(("--", "-D", "warnings"))
                checked = subprocess.run(lint, capture_output=True, text=True, timeout=args.timeout, check=False)
                if checked.returncode:
                    raise RuntimeError("generated harness strict Clippy failed:\n" + checked.stderr)
            proc = subprocess.run(command, capture_output=True, text=True, timeout=args.timeout, check=False)
            report = parse(proc.stdout, proc.returncode)
            if proc.stderr:
                report["native_stderr"] = proc.stderr
        except subprocess.TimeoutExpired:
            report = {"passed": False, "errors": [{"reason": "native compile/execution timeout"}], "cases": []}
    report.update(strict_lint_requested=args.lint, schema="WXPANEL-STABILITY-V1", original_fixture_input_sha256=input_hash, transformation_body_sha256=body_hash, generated_harness_sha256=sha(generated), profile=args.profile, transformations=VARIANTS, score_claim=None, measurement="actual native re-execution, independent analytic metrics and sampled geometry invariance")
    text = json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(text)
    else:
        print(text, end="")
    return 0 if report["passed"] else 1

if __name__ == "__main__":
    raise SystemExit(main())
