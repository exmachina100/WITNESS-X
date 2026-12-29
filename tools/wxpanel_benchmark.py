#!/usr/bin/env python3
"""B38: matched-operation benchmark harness for frozen WXPANEL-V1.

Only actual subprocess measurements are native evidence. External CSV rows
are imported attestations and never silently ranked against native evidence.
"""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import shlex
import signal
import statistics
import subprocess
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]
VERSION = "WXPANEL-V1"
GAP = 1e-7
SPECS = {
    "WXPANEL-V1-P001": ("accept", {
        "analytic_surface_gap": ("mm", GAP), "perimeter_gap": ("mm", GAP),
        "center_crown_error": ("mm", GAP)}),
    "WXPANEL-V1-P002": ("accept", {
        "original_guide_sample_gap": ("mm", GAP), "whole_guide_bound": ("mm", GAP),
        "guide_tangent": ("deg", GAP), "seam_gap": ("mm", GAP),
        "seam_normal": ("deg", GAP), "seam_shape": ("1/mm", GAP),
        "exterior_gap": ("mm", GAP), "chart_drift": ("mm", GAP)}),
    "WXPANEL-V1-P003": ("accept", {
        "lifted_trim_gap": ("mm", GAP), "ellipse_equation_residual": ("dimensionless", 1e-10)}),
    "WXPANEL-V1-P004": ("accept", {
        "source_position_gap": ("mm", GAP), "first_jet_gap": ("mm/native_parameter", GAP),
        "second_transverse_jet_gap": ("mm/native_parameter_squared", GAP)}),
    "WXPANEL-V1-N001": ("refuse", {"invalid_geometry_accepted": ("boolean", 0.0)}),
}
FIELDS = (
    "provider", "provider_version", "fixture_id", "fixture_input_sha256",
    "acceptance_sha256", "trial", "status", "expected", "observed", "valid",
    "stations", "metrics_json", "wall_ns", "peak_rss_kib", "os", "arch",
    "cpu", "toolchain", "profile", "measurement", "environment_id",
    "artifact_sha256", "evidence", "reason",
)
GNU_METHOD = "process-wall-perf_counter_ns+gnu-time-maxrss-kib"
WAIT4_METHOD = "process-wall-perf_counter_ns+linux-posix_spawn-wait4-maxrss-kib"
STATUSES = {"measured", "failed", "unsupported", "unavailable"}

def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)

def sha(data):
    return hashlib.sha256(data).hexdigest()

def hashes():
    csv_bytes = (ROOT / "docs/fixtures/wxpanel-v1.csv").read_bytes()
    doc_bytes = (ROOT / "docs/fixtures/wxpanel-v1.md").read_bytes()
    rows = list(csv.DictReader(csv_bytes.decode().splitlines()))
    if [(r["fixture_id"], r["expected"]) for r in rows] != [
        (fid, spec[0]) for fid, spec in SPECS.items()
    ]:
        raise ValueError("frozen fixture roster/dispositions do not match runner")
    fixture_source = (ROOT / "examples/wx_k100_panel_fixture_matrix.rs").read_bytes()
    # Freeze exact geometry-producing code, not the command-line wrapper.
    definition, marker, _ = fixture_source.partition(b"\nfn main()")
    if not marker:
        raise ValueError("native fixture definition marker missing")
    input_hash = sha(VERSION.encode() + b"\0" + csv_bytes + b"\0" + doc_bytes + b"\0" + definition)
    return input_hash, {
        fid: sha(canonical({"fixture": fid, "expected": expected, "metrics": metrics}).encode())
        for fid, (expected, metrics) in SPECS.items()
    }

def nonnegative_number(value, label):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{label} must be numeric")
    if not math.isfinite(value) or value < 0:
        raise ValueError(f"{label} must be finite and nonnegative")
    return float(value)

def integer(text, label, minimum=0):
    if not text or not text.isascii() or not text.isdigit() or int(text) < minimum:
        raise ValueError(f"{label} must be integer >= {minimum}")
    return int(text)

def strict_json(text):
    def unique(pairs):
        out = {}
        for key, value in pairs:
            if key in out:
                raise ValueError(f"duplicate metric JSON key {key}")
            out[key] = value
        return out
    return json.loads(text, object_pairs_hook=unique, parse_constant=lambda x: (_ for _ in ()).throw(ValueError(x)))

def metric_pass(fid, metrics):
    expected = SPECS[fid][1]
    if not isinstance(metrics, dict) or set(metrics) != set(expected):
        raise ValueError(f"{fid}: incorrect metric names")
    passed = True
    for name, (unit, limit) in expected.items():
        m = metrics[name]
        if not isinstance(m, dict) or set(m) != {"unit", "value", "limit"}:
            raise ValueError(f"{fid}:{name}: incorrect metric record")
        if m["unit"] != unit or nonnegative_number(m["limit"], "limit") != limit:
            raise ValueError(f"{fid}:{name}: mismatched unit/limit")
        passed &= nonnegative_number(m["value"], name) <= limit
    return passed

def keyvals(line):
    parts = shlex.split(line)
    result = {}
    for part in parts:
        if part == "metric":
            continue
        k, sep, v = part.partition("=")
        if not sep or k in result:
            raise ValueError(f"invalid fixture output field {part}")
        result[k] = v
    return result

def parse_native(fid, stdout):
    rows = [keyvals(x) for x in stdout.splitlines() if x.startswith("fixture=")]
    metrics_rows = [keyvals(x) for x in stdout.splitlines() if x.startswith("metric fixture=")]
    if len(rows) != 1:
        raise ValueError(f"{fid}: expected exactly one fixture output")
    row = rows[0]
    if row.get("fixture") != fid or row.get("expected") != SPECS[fid][0]:
        raise ValueError(f"{fid}: mismatched fixture ID/disposition")
    if row.get("status") != "PASS" or row.get("valid") != "true":
        raise ValueError(f"{fid}: native fixture failed: {row}")
    metrics = {}
    for m in metrics_rows:
        if set(m) != {"fixture", "name", "unit", "value", "limit"} or m["fixture"] != fid or m["name"] in metrics:
            raise ValueError(f"{fid}: duplicate or invalid metric line")
        metrics[m["name"]] = {"unit": m["unit"], "value": float(m["value"]), "limit": float(m["limit"])}
    if not metric_pass(fid, metrics):
        raise ValueError(f"{fid}: native metrics exceed frozen tolerances")
    return integer(row["stations"], "stations", 1), metrics

def version(command):
    try:
        return subprocess.check_output(command, text=True, stderr=subprocess.STDOUT, timeout=5).strip()
    except (OSError, subprocess.SubprocessError):
        return "unavailable"

def provenance(profile, binary, time_bin, rss_method):
    cpu = platform.processor() or "unreported"
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                cpu = line.split(":", 1)[1].strip()
                break
    except OSError:
        pass
    info = {
        "os": platform.platform(), "arch": platform.machine(), "cpu": cpu,
        "toolchain": version(["rustc", "--version"]), "profile": profile,
        "measurement": WAIT4_METHOD if rss_method == "wait4" else GNU_METHOD,
    }
    env = {
        **info, "logical_cpus": os.cpu_count(), "python": platform.python_version(),
        "rss_backend": ("linux posix_spawn + wait4 per-child ru_maxrss KiB" if rss_method == "wait4" else version([time_bin, "--version"]).splitlines()[0]),
        "affinity_cpus": len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None,
    }
    info["environment_id"] = sha(canonical(env).encode())
    # Stream the executable hash; retaining its entire binary in the
    # launcher could inflate the child pre-exec RSS on fork-based systems.
    if binary.is_file():
        digest = hashlib.sha256()
        with binary.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1024*1024), b""):
                digest.update(chunk)
        info["artifact_sha256"] = digest.hexdigest()
    else:
        info["artifact_sha256"] = ""
    return info, env

def blank_row(provider, provider_version, fid, input_hash, acceptance, **fields):
    result = {name: "" for name in FIELDS}
    result.update(provider=provider, provider_version=provider_version, fixture_id=fid,
                  fixture_input_sha256=input_hash, acceptance_sha256=acceptance[fid],
                  expected=SPECS[fid][0])
    result.update(fields)
    return result

def run_linux_wait4(command, timeout):
    """Reap this exact child and read its kernel peak RSS, not cumulative
    RUSAGE_CHILDREN. Linux specifies ru_maxrss in KiB. Temporary streams
    avoid pipe deadlock, and a process-scoped alarm enforces the deadline.
    """
    with tempfile.TemporaryFile() as stdout, tempfile.TemporaryFile() as stderr:
        start = time.perf_counter_ns()
        pid = os.posix_spawn(command[0], command, os.environ, file_actions=[
            (os.POSIX_SPAWN_DUP2, stdout.fileno(), 1),
            (os.POSIX_SPAWN_DUP2, stderr.fileno(), 2),
        ])
        def alarm(_signum, _frame):
            raise TimeoutError("native benchmark child timeout")
        previous = signal.signal(signal.SIGALRM, alarm)
        previous_timer = signal.setitimer(signal.ITIMER_REAL, timeout)
        try:
            try:
                _, status, usage = os.wait4(pid, 0)
            except TimeoutError:
                try:
                    os.kill(pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                _, status, _ = os.wait4(pid, 0)
                raise subprocess.TimeoutExpired(command, timeout)
            code = os.waitstatus_to_exitcode(status)
            wall = time.perf_counter_ns() - start
        finally:
            signal.setitimer(signal.ITIMER_REAL, 0.)
            signal.signal(signal.SIGALRM, previous)
            signal.setitimer(signal.ITIMER_REAL, *previous_timer)
        stdout.seek(0)
        stderr.seek(0)
        return code, stdout.read().decode(), stderr.read().decode(), wall, int(usage.ru_maxrss)

def run_once(binary, fid, time_bin, timeout, rss_method):
    command = [str(binary), "--fixture", fid]
    if rss_method == "wait4":
        code, stdout, stderr, wall, rss = run_linux_wait4(command, timeout)
    else:
        with tempfile.TemporaryDirectory() as directory:
            rss_path = Path(directory) / "rss"
            start = time.perf_counter_ns()
            p = subprocess.run(
                [time_bin, "-f", "%M", "-o", str(rss_path), *command],
                text=True, capture_output=True, timeout=timeout, check=False,
            )
            wall = time.perf_counter_ns() - start
            code, stdout, stderr = p.returncode, p.stdout, p.stderr
            rss = integer(rss_path.read_text().strip(), "GNU time peak RSS", 1) if code == 0 else 0
    if code:
        raise ValueError(f"native executable exit {code}: {stdout[-700:]} {stderr[-300:]}")
    if rss <= 0:
        raise ValueError("native peak RSS unavailable")
    stations, metrics = parse_native(fid, stdout)
    return wall, rss, stations, metrics

def native_rows(args, input_hash, acceptance):
    binary = args.native_binary.resolve()
    info, env = provenance(args.profile, binary, args.time_bin, args.rss_method)
    rows = []
    time_ok = (platform.system() == "Linux" and hasattr(os,"wait4") and hasattr(os,"posix_spawn") and hasattr(signal,"setitimer")) if args.rss_method == "wait4" else "gnu time" in env["rss_backend"].lower()
    for fid in SPECS:
        base = blank_row("witness-x-native", args.native_version, fid, input_hash, acceptance,
                         evidence="local_subprocess", **info)
        if not binary.is_file() or not time_ok:
            rows.append({**base, "trial": "0", "status": "unavailable",
                         "reason": "native executable missing" if not binary.is_file() else f"{args.rss_method} peak RSS unavailable"})
            continue
        try:
            for _ in range(args.warmups):
                run_once(binary, fid, args.time_bin, args.timeout, args.rss_method)
        except (OSError, ValueError, subprocess.SubprocessError) as e:
            rows.append({**base, "trial": "0", "status": "failed", "reason": f"warmup: {e}"})
            continue
        for trial in range(1, args.trials + 1):
            try:
                wall, rss, stations, metrics = run_once(binary, fid, args.time_bin, args.timeout, args.rss_method)
                rows.append({**base, "trial": str(trial), "status": "measured", "observed": SPECS[fid][0],
                             "valid": "true", "stations": str(stations), "metrics_json": canonical(metrics),
                             "wall_ns": str(wall), "peak_rss_kib": str(rss)})
            except (OSError, ValueError, subprocess.SubprocessError) as e:
                rows.append({**base, "trial": str(trial), "status": "failed", "reason": str(e)})
    return rows, env

def import_rows(paths, input_hash, acceptance):
    rows = []
    seen = set()
    for path in paths:
        with path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            if tuple(reader.fieldnames or []) != FIELDS:
                raise ValueError(f"{path}: exact CSV header required")
            for row in reader:
                if None in row or any(v is None for v in row.values()):
                    raise ValueError(f"{path}: incorrect CSV field count")
                fid = row["fixture_id"]
                if fid not in SPECS or not row["provider"] or row["provider"] == "witness-x-native" or not row["provider_version"]:
                    raise ValueError(f"{path}: unknown fixture or invalid independent provider")
                if row["fixture_input_sha256"] != input_hash or row["acceptance_sha256"] != acceptance[fid] or row["expected"] != SPECS[fid][0]:
                    raise ValueError(f"{path}:{fid}: unmatched geometry or acceptance schema")
                status = row["status"]
                if status not in STATUSES or row["evidence"] != "external_csv":
                    raise ValueError(f"{path}:{fid}: invalid external evidence/status")
                trial = integer(row["trial"], "trial")
                key = (row["provider"], fid, trial)
                if key in seen:
                    raise ValueError(f"{path}: duplicate trial {key}")
                seen.add(key)
                if status == "measured":
                    if trial < 1 or row["observed"] != row["expected"] or row["valid"] != "true":
                        raise ValueError(f"{path}:{fid}: invalid measured disposition")
                    integer(row["wall_ns"], "wall_ns", 1)
                    integer(row["peak_rss_kib"], "peak_rss_kib", 1)
                    integer(row["stations"], "stations", 1)
                    if not all(row[k] for k in ("os","arch","cpu","toolchain","profile","measurement","environment_id","artifact_sha256")):
                        raise ValueError(f"{path}:{fid}: missing external measurement provenance")
                    if not all(len(row[k]) == 64 and all(c in "0123456789abcdef" for c in row[k]) for k in ("environment_id","artifact_sha256")):
                        raise ValueError(f"{path}:{fid}: invalid provenance hash")
                    if not metric_pass(fid, strict_json(row["metrics_json"])):
                        raise ValueError(f"{path}:{fid}: measured fixture exceeds thresholds")
                else:
                    if not row["reason"] or any(row[k] for k in ("wall_ns","peak_rss_kib","metrics_json","observed","valid","stations")):
                        raise ValueError(f"{path}:{fid}: non-measured row must explain absence, not invent metrics")
                    if status != "failed" and trial != 0:
                        raise ValueError(f"{path}:{fid}: unsupported/unavailable requires trial zero")
                rows.append(row)
    for provider,fid in {(r["provider"],r["fixture_id"]) for r in rows}:
        group=[r for r in rows if r["provider"]==provider and r["fixture_id"]==fid]
        if len(group)>1 and any(r["status"] in {"unavailable","unsupported"} for r in group):
            raise ValueError(f"{provider}:{fid}: absence cannot coexist with trial records")
    return rows

def missing_reference_rows(rows, input_hash, acceptance):
    known = {
        "occt-existing-reference": ("unsupported", "existing OCCT graph-lens/slab/reference fixtures are not WXPANEL-V1; no equivalent adapter supplied"),
        "parasolid": ("unavailable", "no authorized matched WXPANEL-V1 external result supplied"),
        "xnurbs": ("unavailable", "no authorized matched WXPANEL-V1 external result supplied"),
    }
    providers = set(known) | {r["provider"] for r in rows if r["provider"] != "witness-x-native"}
    result = []
    for provider in sorted(providers):
        for fid in SPECS:
            if not any(r["provider"] == provider and r["fixture_id"] == fid for r in rows):
                status, reason = known.get(provider, ("unavailable", "external CSV contains no row for this fixture"))
                result.append(blank_row(provider, "not-reported", fid, input_hash, acceptance,
                                        trial="0", status=status, evidence="availability_only", reason=reason))
    return result

def summaries(rows):
    result = []
    for provider, fid in sorted({(r["provider"], r["fixture_id"]) for r in rows}):
        group = [r for r in rows if r["provider"] == provider and r["fixture_id"] == fid]
        measured = [r for r in group if r["status"] == "measured"]
        statuses = sorted({r["status"] for r in group})
        provenance_keys = ("provider_version","os","arch","cpu","toolchain","profile","measurement","environment_id","artifact_sha256")
        provenance_count = len({tuple(r[k] for k in provenance_keys) for r in measured})
        complete = len(measured) == len(group) and provenance_count == 1
        times = sorted(int(r["wall_ns"]) for r in measured) if complete else []
        result.append({
            "provider": provider, "fixture_id": fid, "statuses": statuses, "measured_trials": len(measured),
            "wall_median_ms": statistics.median(times) / 1e6 if times else None,
            "wall_p95_nearest_rank_ms": times[math.ceil(.95 * len(times)) - 1] / 1e6 if times else None,
            "peak_rss_kib": max(int(r["peak_rss_kib"]) for r in measured) if times else None,
            "evidence": sorted({r["evidence"] for r in group}),
            "provenance_count": provenance_count, "ranking": "none",
            "reason": "; ".join(sorted({r["reason"] for r in group if r["reason"]})),
        })
    return result

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--native-binary", type=Path, default=ROOT/"target/release/examples/wx_k100_panel_fixture_matrix")
    p.add_argument("--native-version", default="unknown")
    p.add_argument("--profile", choices=["release","debug"], default="release")
    p.add_argument("--time-bin", default="/usr/bin/time")
    p.add_argument("--rss-method", choices=["wait4","gnu-time"], default="wait4")
    p.add_argument("--warmups", type=int, default=3)
    p.add_argument("--trials", type=int, default=10)
    p.add_argument("--timeout", type=float, default=120.)
    p.add_argument("--external-csv", type=Path, action="append", default=[])
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    if not 0 <= args.warmups <= 10 or not 1 <= args.trials <= 100 or not 1 <= args.timeout <= 600:
        p.error("warmups 0..10, trials 1..100, timeout 1..600 seconds")
    input_hash, acceptance = hashes()
    imported = import_rows(args.external_csv, input_hash, acceptance)
    native, env = native_rows(args, input_hash, acceptance)
    rows = native + imported
    rows += missing_reference_rows(rows, input_hash, acceptance)
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output/"trials.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    summary = {
        "fixture_version": VERSION, "fixture_input_sha256": input_hash, "acceptance_sha256": acceptance,
        "native_environment": env, "warmups":args.warmups,"trials":args.trials,
        "measurement_scope":"wall time of isolated executable process, including launch and output; per-child Linux wait4 or GNU time max RSS, as recorded",
        "comparison_policy":"No rank; external CSV data is reported as independent-provider attestations, not locally verified runtime.",
        "results":summaries(rows),
    }
    (args.output/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    print(json.dumps(summary,indent=2,allow_nan=False))
    return 0 if all(r["status"]=="measured" for r in native) and len(native)==len(SPECS)*args.trials else 1

if __name__ == "__main__":
    raise SystemExit(main())
