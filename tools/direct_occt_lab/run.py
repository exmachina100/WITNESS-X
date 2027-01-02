#!/usr/bin/env python3
"""Isolated, fail-closed direct OCCT comparison for frozen ACC-001/TOP-001.
No runtime dependency, source mutation, score or commercial ranking.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path, PurePosixPath
import platform
import re
import statistics
import subprocess
import tarfile
import time
import zipfile

HERE = Path(__file__).resolve().parent
BASE = "a70c0dbb5ff923701f8cdd7387c90e7b4722b778"
TREE = "8845947c3e8318bcc399797e19eabeed8c77a259"
OCCT_TAG = "bd2a789f15235755ce4d1a3b07379a2e062fdc2e"
OCCT_ARCHIVE = "7321af48c34dc253bf8aae3f0430e8cb10976961d534d8509e72516978aa82f5"
RECORDED = {
    "acc": "7402a4ef069de783740971545f663f141ef2b1dd26ee72d3e4673fae174b8220",
    "top": "efa6f3271aaad0fca45470c5d99ceef94dbbbe203ef60f15a75fdcda6dfe81fb",
}
NATIVE = {"acc": "wx_k100", "top": "wx_k100_topology"}
DIRECT = {"acc": "acc001_occt_direct", "top": "top001_occt_direct"}
LIBS = {
    "acc": ["TKGeomBase", "TKG3d", "TKMath", "TKernel"],
    "top": ["TKTopAlgo", "TKBRep", "TKGeomAlgo", "TKGeomBase", "TKG3d", "TKG2d", "TKMath", "TKernel"],
}
RUNTIME_LIBS = {
    "acc": {"TKG3d", "TKG2d", "TKMath", "TKernel"},
    "top": {"TKTopAlgo", "TKBRep", "TKGeomAlgo", "TKGeomBase", "TKG3d", "TKG2d", "TKMath", "TKernel"},
}
LAB_PATHS = {"docs/direct-occt-lab.md"} | {
    "tools/direct_occt_lab/" + p for p in ("acc001_occt_direct.cpp", "top001_occt_direct.cpp",
                                           "measure_process.c", "run.py", "test_run.py")}
BOOL_PATHS = {"tools/direct_occt_lab/" + p for p in
              ("bool001_occt_direct.cpp", "bool001_replay.py", "test_bool001_replay.py")}
RESIDUALS = ("radial_mm", "axial_mm", "tangency_mm2", "curvature_inv_mm")
METRICS = {
    "acc": ("median_ms", "p95_ms", "min_ms", "max_ms"),
    "top": ("admission_median_ms", "admission_p95_ms", "classification_median_ms", "classification_p95_ms"),
}

def require(condition, message):
    if not condition:
        raise ValueError(message)

def sha(data):
    return hashlib.sha256(data).hexdigest()

def file_sha(path):
    return sha(path.read_bytes())

def fields(text, roster):
    """Exact provider-specific line/token grammar, no ignored text."""
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    require(len(lines) == len(roster), "unexpected output line count")
    out = {}
    for line, keys in zip(lines, roster):
        tokens = line.split(" ")
        require(len(tokens) == len(keys), "unexpected output token count")
        for token, key in zip(tokens, keys):
            match = re.fullmatch(r"([A-Za-z_0-9]+)=([^\s=]+)", token)
            require(match is not None and match[1] == key and key not in out,
                    f"unexpected output token, expected {key}: {token!r}")
            out[key] = match[2]
    return out


def expect(values, **expected):
    for key, value in expected.items():
        require(values.get(key) == str(value), f"{key}: expected {value}, got {values.get(key)}")

def numeric(values, key, positive=False):
    try:
        require(re.fullmatch(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?", values[key]) is not None, f"invalid numeric token {key}")
        value = float(values[key])
    except (KeyError, ValueError, TypeError) as error:
        raise ValueError(f"invalid {key}") from error
    require(math.isfinite(value) and (value > 0 if positive else value >= 0), f"invalid {key} {value}")
    return value

def parse_workload(kind, text, provider):
    require(kind in NATIVE and provider in ("native", "occt"), "unknown comparison route")
    if kind == "acc":
        last = ("competitor_comparison",) if provider == "native" else (
            "direct_occt_D3", "independently_derived_full_differential")
        roster = [("fixture","radius_mm","length_mm"), ("kernel","status","samples_per_trial","warmups","trials"),
                  RESIDUALS, METRICS["acc"], ("timed_operation",) + last]
    else:
        last = ("competitor_comparison",) if provider == "native" else (
            "provider","setup_scope","prepared_exact_box_broadphase")
        roster = [("fixture","status","samples_per_trial","inside","warmups","trials"),
                  METRICS["top"][:2], METRICS["top"][2:], ("mismatches",) + last]
    v = fields(text, roster)
    expect(v, status="pass", warmups=3, trials=10)
    if kind == "acc":
        expect(v, fixture="WX-K100-ACC-001", radius_mm=100, length_mm=200,
               samples_per_trial=1024, timed_operation="jet_plus_differential_plus_validation")
        if provider == "native":
            expect(v, kernel="WITNESS-X", competitor_comparison="untested")
        else:
            expect(v, kernel="OCCT-7.8.1-direct", direct_occt_D3="true",
                   independently_derived_full_differential="true")
        result = {k: numeric(v, k) for k in RESIDUALS}
        require(all(x <= 1e-8 for x in result.values()), "ACC residual exceeded frozen tolerance")
        result.update({k: numeric(v, k, True) for k in METRICS[kind]})
        require(result["min_ms"] <= result["median_ms"] <= result["p95_ms"] == result["max_ms"],
                "inconsistent ACC timing summary")
    else:
        expect(v, fixture="WX-K100-TOP-001", samples_per_trial=4096, inside=1740, mismatches=0)
        if provider == "native":
            expect(v, competitor_comparison="untested")
        else:
            expect(v, provider="OCCT-7.8.1-direct", setup_scope="full_brep_not_uv_admission",
                   prepared_exact_box_broadphase="true")
        result = {k: numeric(v, k, True) for k in METRICS[kind]}
        require(result["admission_median_ms"] <= result["admission_p95_ms"] and
                result["classification_median_ms"] <= result["classification_p95_ms"],
                "inconsistent TOP timing summary")
    return result

def parse_rss(text, cpu):
    v = fields(text, [("child_exit","cpu","whole_process_peak_RSS_KiB","user_ms","sys_ms","wall_process_ms")])
    expect(v, child_exit=0, cpu=cpu)
    peak = numeric(v, "whole_process_peak_RSS_KiB", True)
    require(peak.is_integer(), "RSS is not a whole KiB count")
    return dict(process_peak_RSS_KiB=int(peak), process_wall_ms=numeric(v, "wall_process_ms", True),
                process_cpu_user_ms=numeric(v, "user_ms"), process_cpu_system_ms=numeric(v, "sys_ms"))

def parse_proof(kind, text):
    if kind == "acc":
        v = fields(text, [("verification","count","normal_error","shape_error","gradient_error","mean_error","gaussian_error")])
        expect(v, verification="full_D3_differential_analytic", count=1024)
        for k in ("normal_error", "shape_error", "gradient_error", "mean_error", "gaussian_error"):
            require(numeric(v, k) <= 1e-8, f"complete differential proof failed: {k}")
    elif kind == "top":
        v = fields(text, [("verification","grid","inside","cardinal","pcurves","faces","wires","vertices","mismatches")])
        expect(v, verification="exact_prepared_box_stock_vs_default_classifier", grid=4096,
               inside=1740, cardinal=4, pcurves=12, faces=1, wires=2, vertices=12, mismatches=0)
    else:
        raise ValueError("unknown proof kind")
    return v

def safe_member(name):
    p = PurePosixPath(name)
    return (not p.is_absolute() and bool(p.parts) and ".." not in p.parts
            and str(p) == name and "\\" not in name)

def checked_zip(path, digest):
    require(file_sha(path) == digest, "archive SHA256 differs from recorded identity")
    with zipfile.ZipFile(path) as z:
        names = z.namelist()
        require(len(names) == len(set(names)) and all(safe_member(n) for n in names), "unsafe/duplicate ZIP name")
        require(z.testzip() is None, "ZIP CRC failure")
        members = {n: z.read(n) for n in names}
    manifest = json.loads(members.pop("EVIDENCE-SHA256SUMS.json"))
    require(set(manifest) == set(members), "archive inventory incomplete")
    require(all(sha(members[n]) == h for n, h in manifest.items()), "archive member hash mismatch")
    return members

def clean_env():
    # Remove build overrides, compiler wrappers, loader injection and git
    # repository redirection. Toolchain locations are retained explicitly.
    env = os.environ.copy()
    exact = {"CC", "CXX", "CPP", "CFLAGS", "CXXFLAGS", "CPPFLAGS", "LDFLAGS", "AR",
             "CPATH", "C_INCLUDE_PATH", "CPLUS_INCLUDE_PATH", "LIBRARY_PATH", "COMPILER_PATH",
             "GCC_EXEC_PREFIX", "GCC_COMPARE_DEBUG", "RUSTDOC", "RUSTDOCFLAGS", "RUSTUP_TOOLCHAIN",
             "MAKEFLAGS", "MFLAGS", "RUSTFLAGS"}
    for k in list(env):
        if k in exact or k.startswith(("LD_", "RUSTC", "GIT_", "CC_", "CXX_", "AR_", "CFLAGS_", "CXXFLAGS_")) or (
                k.startswith("CARGO_") and k != "CARGO_HOME"):
            env.pop(k)
    return env


def verify_no_cargo_config(repo, env):
    # Cargo consults .cargo/config[.toml] in cwd and each ancestor as well
    # as CARGO_HOME. No repository-specific config is needed by this lab.
    folders = {p / ".cargo" for p in (repo, *repo.parents)}
    folders.add(Path(env.get("CARGO_HOME", str(Path.home() / ".cargo"))).resolve())
    for folder in folders:
        for name in ("config","config.toml"):
            path = folder / name
            require(not path.exists() and not path.is_symlink(), f"unexpected Cargo config: {path}")


def command(args, *, cwd=None, env=None, log=None):
    p = subprocess.run([str(a) for a in args], cwd=cwd, env=env or clean_env(), capture_output=True, text=True)
    if log:
        log.write_text(p.stdout + p.stderr)
    require(p.returncode == 0, f"command failed ({p.returncode}): {args[0]}; log {log}\n{p.stderr[-1000:]}")
    return p.stdout

def verify_source(repo):
    repo = repo.resolve()
    require(repo == HERE.parent.parent.resolve(), "--repo must identify this exact lab source checkout")
    verify_no_cargo_config(repo, clean_env())
    def git(*args):
        return command(["git", "-C", repo, *args]).strip()
    require(Path(git("rev-parse", "--show-toplevel")).resolve() == repo, "wrong git source root")
    require(git("rev-parse", BASE + "^{tree}") == TREE, "wrong frozen a70 tree")
    require(not command(["git", "-C", repo, "merge-base", "--is-ancestor", BASE, "HEAD"]).strip(), "wrong a70 ancestry")
    require(not git("diff", "--name-only", "HEAD"), "tracked source must be clean")
    changes = git("diff", "--name-only", BASE).splitlines()
    require(set(changes) in (LAB_PATHS, LAB_PATHS | BOOL_PATHS),
            "checkout must differ from a70 by exactly the approved six or nine lab-only paths")
    require(all((repo/p).is_file() and not (repo/p).is_symlink() for p in changes),
            "unexpected lab source type")
    return dict(base=BASE, base_tree=TREE, checkout=git("rev-parse", "HEAD"), checkout_tree=git("rev-parse", "HEAD^{tree}"),
                native_examples={n: file_sha(repo / "examples" / (n + ".rs")) for n in NATIVE.values()},
                laboratory_source={p: file_sha(repo / p) for p in changes})

def extract_headers(archive, out):
    require(file_sha(archive) == OCCT_ARCHIVE, "OCCT V7_8_1 archive hash differs")
    allowed = {".hxx", ".lxx", ".gxx", ".h", ".hpp", ".inc", ".inl", ".pxx"}
    with tarfile.open(archive, "r:gz") as tar:
        members = []
        for m in tar:
            p = PurePosixPath(m.name)
            if not m.isfile() or not safe_member(m.name) or not p.parts or p.parts[0] != "OCCT-7_8_1":
                continue
            if ((len(p.parts) >= 3 and p.parts[1] == "src" and p.suffix in allowed)
                or (len(p.parts) == 2 and p.name in ("LICENSE_LGPL_21.txt", "OCCT_LGPL_EXCEPTION.txt"))):
                members.append(m)
        tar.extractall(out, members=members, filter="data")
    root = out / "OCCT-7_8_1"
    version = (root / "src/Standard/Standard_Version.hxx").read_text()
    require(re.search(r'#define\s+OCC_VERSION_COMPLETE\s+"7\.8\.1"', version) is not None, "incorrect OCCT headers")
    require((root / "LICENSE_LGPL_21.txt").is_file() and (root / "OCCT_LGPL_EXCEPTION.txt").is_file(), "missing official license")
    return root / "src"

def library_paths(libdir, binary, out, kind, recorded=None):
    ldd = command(["ldd", binary], log=out / f"{kind}-ldd.log")
    require("not found" not in ldd, "unresolved dynamic library")
    found = {}
    expected = {"lib" + name + ".so.7.8.1" for name in RUNTIME_LIBS[kind]}
    for line in ldd.splitlines():
        if not line.strip().startswith("libTK"):
            continue
        match = re.fullmatch(r"\s*(libTK\w+\.so\.[\d.]+)\s+=>\s+(\S+)\s+\(0x[0-9a-fA-F]+\)\s*", line)
        require(match is not None, "unexpected OCCT runtime line: " + line)
        name, path = match.groups()
        actual = Path(path).resolve()
        require(actual.parent == libdir.resolve() and actual.name in expected,
                f"unapproved OCCT runtime library {name} => {actual}")
        require(actual.name not in found, "duplicate loaded OCCT runtime")
        found[actual.name] = dict(path=str(actual), sha256=file_sha(actual))
    require(set(found) == expected, "exact stock OCCT runtime roster differs")
    if recorded is not None:
        for name, v in found.items():
            require(recorded.get(name) == v["sha256"], "recorded binary runtime differs: " + name)
    return found

def historical_records(kind, members, repo):
    require(members[DIRECT[kind] + ".cpp"] == (HERE / (DIRECT[kind] + ".cpp")).read_bytes(), "recorded adapter source differs")
    launch = "measure_process.c" if kind == "acc" else "measurement-launcher/measure_process.c"
    require(members[launch] == (HERE / "measure_process.c").read_bytes(), "recorded launcher source differs")
    require(members["exact-native/" + NATIVE[kind] + ".rs"] == (repo / "examples" / (NATIVE[kind] + ".rs")).read_bytes(),
            "recorded native fixture differs")
    report_name = "matched-performance-report.json" if kind == "acc" else "matched-top-performance-report.json"
    original = json.loads(members[report_name])
    historical = original["measured_process_pairs"] if kind == "acc" else original["measured_pairs"]
    require(len(historical) == (8 if kind == "acc" else 6), "recorded pair count differs")
    cpu = original["hardware"]["cpu"]
    proof_log = "runs/occt_full_differential_untimed_proof.stdout.log" if kind == "acc" else "runs/occt_prepared_box_parity.stdout.log"
    parse_proof(kind, members[proof_log].decode())
    for index, pair in enumerate(historical, 1):
        wanted_order = ["native", "occt_direct"] if index % 2 == 1 else ["occt_direct", "native"]
        require(pair["pair"] == index and pair["order"] == wanted_order, "recorded pair order differs")
        for provider, label in (("native", "native"), ("occt", "occt_direct")):
            key = f"runs/{index:02d}-{label}"
            parsed = parse_workload(kind, members[key + ".stdout.log"].decode(), provider)
            parsed.update(parse_rss(members[key + ".stderr.log"].decode(), cpu))
            require(parsed == pair["results"][label], f"recorded raw metrics differ in {key}")
    libs = {name: h for h, name in re.findall(r"([0-9a-f]{64})  \S*/(libTK\w+\.so\.7\.8\.1)", members["runtime-provenance.txt"].decode())}
    return dict(recorded_pairs=len(historical), raw_timings_and_proof_verified=True, recorded_runtime_hashes=libs)

def materialize_recorded(repo, out, acc, top):
    members = {"acc": checked_zip(acc, RECORDED["acc"]), "top": checked_zip(top, RECORDED["top"])}
    checks = {k: historical_records(k, m, repo) for k, m in members.items()}
    binaries = out / "bin"; binaries.mkdir()
    for kind, m in members.items():
        for name, source in [(NATIVE[kind], "exact-native/" + NATIVE[kind]), (DIRECT[kind], DIRECT[kind])]:
            p = binaries / name; p.write_bytes(m[source]); p.chmod(0o755)
    launcher = members["acc"]["measure_process"]
    require(launcher == members["top"]["measurement-launcher/measure_process"], "recorded launchers differ")
    p = binaries / "measure_process"; p.write_bytes(launcher); p.chmod(0o755)
    return binaries, checks

def build(repo, out, archive, libdir):
    headers = extract_headers(archive, out / "official-headers")
    binaries = out / "bin"; binaries.mkdir()
    includes = ["-I" + str(p) for p in sorted(headers.iterdir()) if p.is_dir()]
    env = clean_env()
    verify_no_cargo_config(repo, env)
    env.update(CARGO_TARGET_DIR=str(out / "cargo-target"), CARGO_INCREMENTAL="0", CARGO_BUILD_JOBS="2",
               CARGO_PROFILE_RELEASE_DEBUG="0")
    rust = command(["rustc", "+1.101.0", "-vV"], env=env, log=out / "rustc.log")
    require("release: 1.101.0" in rust, "incorrect pinned Rust")
    env["RUSTUP_TOOLCHAIN"] = "1.101.0"
    command(["cargo", "+1.101.0", "build", "--release", "--example", NATIVE["acc"], "--example", NATIVE["top"]],
            cwd=repo, env=env, log=out / "native-build.log")
    for kind in NATIVE:
        p = binaries / NATIVE[kind]; p.write_bytes((out / "cargo-target/release/examples" / NATIVE[kind]).read_bytes()); p.chmod(0o755)
        libs = [libdir / ("lib" + lib + ".so.7.8.1") for lib in LIBS[kind]]
        require(all(p.is_file() for p in libs), "required exact stock OCCT libraries unavailable")
        command(["g++", "-O3", "-std=c++17", "-DNDEBUG", "-ffp-contract=off", *includes,
                 HERE / (DIRECT[kind] + ".cpp"), *libs, "-Wl,-rpath," + str(libdir), "-o", binaries / DIRECT[kind]],
                log=out / (kind + "-direct-build.log"))
    command(["cc", "-O2", "-Wall", "-Wextra", "-Werror", HERE / "measure_process.c", "-o", binaries / "measure_process"],
            log=out / "launcher-build.log")
    return binaries, {}

def measured_child(binaries, raw, cpu, kind, provider, label, proof=False):
    executable = binaries / (NATIVE[kind] if provider == "native" else DIRECT[kind])
    extra = (["--verify-full-differential"] if kind == "acc" else ["--verify-stock-route-parity"]) if proof else []
    cmd = [binaries / "measure_process", str(cpu), executable, *extra]
    p = subprocess.run([str(a) for a in cmd], env=clean_env(), capture_output=True, text=True)
    (raw / (label + ".stdout.log")).write_text(p.stdout)
    (raw / (label + ".stderr.log")).write_text(p.stderr)
    require(p.returncode == 0, f"actual child failure {label}; raw logs retained")
    rss = parse_rss(p.stderr, cpu)
    if proof:
        return dict(proof=parse_proof(kind, p.stdout), **rss)
    result = parse_workload(kind, p.stdout, provider)
    result.update(rss)
    return result

def summary(kind, records):
    keys = METRICS[kind] + ("process_peak_RSS_KiB",)
    return {k: dict(median=statistics.median(x[k] for x in records),
                    range=[min(x[k] for x in records), max(x[k] for x in records)]) for k in keys}

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repo", type=Path, default=HERE.parent.parent)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--occt-lib-dir", type=Path, required=True)
    ap.add_argument("--occt-archive", type=Path)
    ap.add_argument("--reuse-acc", type=Path)
    ap.add_argument("--reuse-top", type=Path)
    ap.add_argument("--cpu", type=int, default=max(os.sched_getaffinity(0)))
    ap.add_argument("--acc-pairs", type=int, default=8)
    ap.add_argument("--top-pairs", type=int, default=6)
    a = ap.parse_args()
    repo, out, libdir = a.repo.resolve(), a.out.resolve(), a.occt_lib_dir.resolve()
    require(not out.is_relative_to(repo), "comparison outputs must be outside repository")
    require(0 <= a.cpu < 1024 and a.cpu in os.sched_getaffinity(0), "selected CPU unavailable")
    require(all(2 <= n <= 16 and n % 2 == 0 for n in (a.acc_pairs, a.top_pairs)), "need even AB/BA sequence of 2..16 pairs")
    source = verify_source(repo)
    out.mkdir(exist_ok=False, parents=True)
    reused = a.reuse_acc is not None or a.reuse_top is not None
    if reused:
        require(a.reuse_acc and a.reuse_top and not a.occt_archive, "reuse requires both exact prior archives, not archive build mode")
        binaries, history = materialize_recorded(repo, out, a.reuse_acc, a.reuse_top)
    else:
        require(a.occt_archive is not None, "fresh build requires pinned official OCCT source archive")
        binaries, history = build(repo, out, a.occt_archive, libdir)
    linked = {k: library_paths(libdir, binaries / DIRECT[k], out, k,
                               history[k]["recorded_runtime_hashes"] if reused else None) for k in NATIVE}
    raw = out / "raw"; raw.mkdir()
    # All actual correctness preflights must pass before ANY measured pair.
    # Original native examples include their 13 timed batches by design;
    # preflight measurements are retained separately and never summarized.
    preflight = {}
    for kind in NATIVE:
        preflight[kind] = {
            "native_original": measured_child(binaries, raw, a.cpu, kind, "native", kind + "-native-preflight"),
            "occt_full_proof": measured_child(binaries, raw, a.cpu, kind, "occt", kind + "-occt-proof", proof=True),
            "occt_original": measured_child(binaries, raw, a.cpu, kind, "occt", kind + "-occt-preflight"),
        }
    (out / "correctness-gate.json").write_text(json.dumps(preflight, indent=2) + "\n")
    pairs = {}; aggregates = {}
    start = time.time()
    for kind, count in (("acc", a.acc_pairs), ("top", a.top_pairs)):
        pairs[kind] = []; values = {"native": [], "occt": []}
        for i in range(count):
            order = ["native", "occt"] if i % 2 == 0 else ["occt", "native"]
            pair = dict(pair=i + 1, order=order, results={})
            for provider in order:
                result = measured_child(binaries, raw, a.cpu, kind, provider, f"{kind}-{i+1:02}-{provider}")
                values[provider].append(result); pair["results"][provider] = result
            pairs[kind].append(pair)
        all_metrics = {provider: summary(kind, rows) for provider, rows in values.items()}
        if kind == "top":
            aggregates[kind] = {
                "matched_classification_timing": {provider: {k:v for k,v in m.items() if k.startswith("classification_")} for provider,m in all_metrics.items()},
                "NONMATCHED_admission_and_process_RSS_diagnostics": {provider: {k:v for k,v in m.items() if not k.startswith("classification_")} for provider,m in all_metrics.items()},
            }
        else:
            aggregates[kind] = all_metrics
    require(verify_source(repo) == source, "source changed during benchmark")
    hardware = dict(platform=platform.platform(), cpu=a.cpu, affinity=sorted(os.sched_getaffinity(0)),
                    cpu_model=next(l.split(":",1)[1].strip() for l in Path("/proc/cpuinfo").read_text().splitlines() if l.startswith("model name")),
                    exclusive_core=False, start_unix=start, end_unix=time.time())
    toolchain = {"python": platform.python_version(),
                 "native_rustc": ("recorded exact Rust 1.101.0 binary" if reused else (out / "rustc.log").read_text()),
                 "cxx": ("recorded stock comparator g++ 14.2.0 binary" if reused else command(["g++", "--version"]).splitlines()[0])}
    report = dict(schema="WX-K100-direct-occt-bounded-workloads-v1", source=source, toolchain=toolchain, official_occt_tag=OCCT_TAG,
                  official_header_archive_sha256=OCCT_ARCHIVE, linked_occt_runtime=linked,
                  binaries={p.name:file_sha(p) for p in sorted(binaries.iterdir())}, hardware=hardware,
                  recorded_reuse=reused, historical_archive_verification=history, preflight=preflight,
                  actual_pairs=pairs, summary=aggregates,
                  scope={
                      "ACC-001": "Same exact fixed D3 evaluation and full differential/principal/shape/covariant gradient semantics plus frozen checks. OCCT supplies direct stock D3 and independent differential consumer; not stock all-in-one differential implementation. Whole-process RSS is descriptive including library/runtime overhead.",
                      "TOP-001": "Only original classification query on actual admitted identical UV rational pcurves is matched. Admission is NONMATCHED (native UV vs OCCT full B-rep); process RSS NONMATCHED, fuller representation/library overhead, diagnostic only.",
                      "latency": "Each child 3 warmups and 10 measured batches; adjacent AB/BA same CPU not exclusive. Medians of process medians/p95, not pooled percentiles.",
                      "benchmark": "No aggregate score, criteria change, Parasolid result or general commercial kernel ranking.",
                  }, formal_wx_k100_score=None, formal_rank=None)
    path = out / "report.json"; path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(aggregates, indent=2, sort_keys=True))
    print("report_sha256", file_sha(path))

if __name__ == "__main__":
    main()
