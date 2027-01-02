"""Reproduce the historical selected stock-OCCT outcome matrix, never a score.

Uses only the standard library. Fresh OCP runs are deliberately separate from
archived observations so a numerical failure cannot be silently relabelled.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT_EVIDENCE = HERE.parent.parent / "docs/evidence/wx-k100-stock-geometry-v1"
SCHEMA = "WX-K100-stock-geometry-v1"
BASE = "a70c0dbb5ff923701f8cdd7387c90e7b4722b778"
BASE_TREE = "8845947c3e8318bcc399797e19eabeed8c77a259"
PACKAGE = "cadquery-ocp==7.8.1.1.post1"
FIXTURE_BLOBS = {
    "docs/wx-k100-protocol.md": "e5acbd1d1579f14a0a919dd141317608ab005271",
    "examples/wx_k100_closed_intersection.rs": "96cadb3f4ea9d14889b7c5abf20a00a0783c17d8",
    "examples/wx_k100_curve_pairs.rs": "7ca50194fb7d53f6f6c54a273136b6d29560be4f",
    "examples/wx_k100_graph_section.rs": "5f16c6e1adcdfc78681f29ad172e3ebd3b29da8d",
    "examples/wx_k100_intersections.rs": "e82282a774cd891127a2c5aad2ccef6cc7e573da",
    "examples/wx_k100_nonlinear_correspondence.rs": "6358af92e44cf7efe7a095d0708c387dce93cc38",
    "examples/wx_k100_ordered_extraction.rs": "1cea060fc3d74966bda5113bec0ee56f3fa2ed6e",
    "examples/wx_k100_paired_trace.rs": "0c45ad2d5d55d04288db0e66d1afbbf1684f0c0e",
    "examples/wx_k100_parameter_simplification.rs": "6faf48e31cc4d0011ead6b43f320b3bced12377d",
    "examples/wx_k100_plane_section.rs": "28836f017e618e7af4d8689930c3e18bbcf5c4c3",
    "examples/wx_k100_seed_search.rs": "6413397ccb82deed4607fea048c582fd0876fc4e",
    "examples/wx_k100_surface_pair.rs": "93c7aa4e1f27f966109fc7c3a68751a202a87392",
    "examples/wx_k100_surface_plane.rs": "1f3607ad39e2902aac3f7539d631b6aed77f75b0"
}
FRESH_GUARD = b'# Fail closed before importing/executing stock OCP with assertions disabled.\nif not __debug__:\n    raise RuntimeError("stock comparator requires enabled Python assertions")\nfrom importlib.metadata import version as _package_version\nif _package_version("cadquery-ocp") != "7.8.1.1.post1":\n    raise RuntimeError("stock comparator requires cadquery-ocp 7.8.1.1.post1")\n\n'
PROVIDER = "OCCT/OCP7.8.1.1"
EPS = 1e-8
GROUPS = {"int001_002", "int003_005", "map_int006", "trace_seed_loop", "eval_refine"}


def require(cond, message):
    if not cond:
        raise ValueError(message)


def number(value):
    require(type(value) in (int, float) and math.isfinite(value) and value >= 0,
            "expected finite nonnegative numeric evidence")
    return value


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_digest(path, expected):
    require(len(expected) == 64 and digest(path) == expected,
            "archive/script SHA256 drift: " + str(path))


def git_blob(path):
    data = path.read_bytes()
    return hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()


def strict_object(pairs):
    out = {}
    for key, value in pairs:
        require(key not in out, "duplicate JSON field: " + key)
        out[key] = value
    return out


def strict_loads(text):
    return json.loads(text, object_pairs_hook=strict_object)


def final_json(text):
    """Parse concatenated complete JSON progress and final reports, not regex."""
    decoder = json.JSONDecoder(object_pairs_hook=strict_object)
    objects = []
    pos = 0
    while True:
        while pos < len(text) and text[pos].isspace():
            pos += 1
        if pos == len(text):
            break
        obj, pos = decoder.raw_decode(text, pos)
        require(isinstance(obj, dict), "invalid raw report record")
        objects.append(obj)
    require(objects, "missing final report")
    return objects[-1]


def report_group(raw, ids):
    require(raw["provider"] == PROVIDER and raw["trials"] == 13
            and raw["warmups"] == 3 and raw["measured_trials"] == 10,
            "provider/trial inventory drift")
    require(raw.get("timing_comparable", raw.get("same_hardware_timing_comparable")) is False,
            "invalid timing comparability claim")
    require(raw["formal_score"] is None and raw["formal_rank"] is None,
            "prohibited formal score/rank")
    if "reports" in raw:
        require(len(raw["reports"]) == len(ids), "duplicate or missing raw report ID")
        reports = {x["fixture"]: x for x in raw["reports"]}
    elif "eval" in raw:
        reports = {x["fixture"]: x for x in (raw["eval"], raw["refine"])}
    else:
        return None
    require(len(reports) == len(ids) and set(reports) == set(ids),
            "fixture roster drift")
    return reports


def build_matrix(groups):
    """Validate fixed archived dispositions, unchanged limits and actual metrics."""
    require(set(groups) == GROUPS, "group roster drift")
    rows = []

    def row(id, state, scope, metrics, limit):
        values = {k: number(v) for k, v in metrics.items()}
        rows.append({"fixture": id, "native": "pass", "stock_or_adapter_disposition": state,
                     "scope": scope, "metrics": values, "original_limits": limit})

    v = groups["int001_002"]
    report_group(v, [])
    require(len(v["fixtures"]) == 2 and set(v["fixtures"]) == {"INT-001", "INT-002"} and v["status"] == "pass"
            and v["counts"] == {"line_roots": 1664, "graph_roots": 1664, "segment_hits": 832}
            and v["limits"] == {"line_and_graph_bracket_width": 1e-10, "segment_width": 1e-8},
            "INT001/002 inventory/criteria drift")
    m = v["metrics"]
    require(number(m["line_width"]) <= 1e-10 and number(m["graph_width"]) <= 1e-10
            and number(m["edge_curve_width"]) <= 1e-10
            and number(m["segment_width"]) <= 1e-8, "invalid bracket width")
    row("INT-001", "same_input_correctness_match",
        "actual stock root parameters, independently outward-bracketed with original rational sign checks; not stock interval certification",
        {k: m[k] for k in ("line_width", "line_param_error", "line_position_residual")},
        {"max_bracket_width": 1e-10})
    row("INT-002", "same_input_correctness_match",
        "actual stock rational graph and finite segment roots, independent original sign/parameter brackets; no stock interval claim",
        {k: m[k] for k in ("graph_width", "graph_param_error", "graph_second_param_error",
                           "graph_position_residual", "edge_curve_width", "edge_curve_param_error",
                           "segment_width", "segment_param_error", "edge_position_residual")},
        {"graph_max_bracket_width": 1e-10, "segment_max_width": 1e-8})

    g = report_group(groups["int003_005"], ["INT-003", "INT-004", "INT-005"])
    v = g["INT-003"]
    require(v["status"] == "pass" and v["roots"] == 832
            and v["limits"] == {"width": 2e-10, "midpoint_residual_mm": EPS}
            and number(v["max_width"]) <= 2e-10 and number(v["max_residual_mm"]) <= EPS,
            "INT003 disposition/limit drift")
    row("INT-003", "same_input_correctness_match",
        "actual stock refined iso-curve/plane root, independent original rational endpoint sign and outward bracket validation",
        {k: v[k] for k in ("max_width", "max_residual_mm", "max_actual_returned_point_gap_mm")},
        {"max_bracket_width": 2e-10, "max_midpoint_residual_mm": EPS})
    for id in ("INT-004", "INT-005"):
        v = g[id]
        require(v["status"] == "measured_nonmatch" and v["samples"] == 1677
                and v["actual_stock_intersection_lines"] == 1 and v["limit"] == EPS
                and 0 < v["mismatched_samples"] <= 1677, "invalid stock section disposition")
        order = [number(x) for x in v["max_order_errors"]]
        require(len(order) == 4 and max(order) > EPS, "nonmatch without failed original criterion")
        metrics = {f"order_{i}_error": x for i, x in enumerate(order)}
        if id == "INT-004":
            metrics["max_plane_residual_mm"] = v["max_plane_residual_mm"]
        else:
            metrics.update({k: v[k] for k in ("max_pair_position_gap_mm", "max_pair_jet_gap",
                                             "max_analytic_error")})
        row(id, "stock_named_path_nonmatch",
            "stock GeomAPI_IntSS fitted curve, actual curve-plane y/v inversion and derivative-chain reparameterization; bounded native implicit section is not the same solver",
            metrics, {"max_original_residual": EPS})

    g = report_group(groups["map_int006"], ["MAP-001", "INT-006"])
    v = g["MAP-001"]
    keys = ("max_analytic_map_error", "max_xyz_jet_error", "max_projection_residual_mm")
    require(v["status"] == "bespoke_adapter_pass_not_stock_map_api"
            and v["actual_stock_projection_samples"] == 832 and v["limit"] == EPS
            and max(number(v[k]) for k in keys) <= EPS, "MAP001 adapter status/limit drift")
    row("MAP-001", "bespoke_adapter_pass_not_stock_match",
        "stock point projection followed by fixture-specific inverse/chain derivatives of actual original stock jets; no full stock correspondence-map API established",
        {k: v[k] for k in keys}, {"max_original_residual": EPS})
    v = g["INT-006"]
    require(v["status"] == "measured_nonmatch" and v["samples"] == 221
            and v["actual_stock_intersection_lines"] == 1 and v["limit"] == EPS
            and 0 < v["mismatched_samples"] <= 221
            and max(number(v["max_analytic_jet_error"]), number(v["max_pair_jet_gap"])) > EPS,
            "INT006 nonmatch status/limit drift")
    row("INT-006", "stock_named_path_nonmatch",
        "stock fitted IntSS curve, world-y inversion and original-support lift via stock UV projection; independent derivative chain",
        {k: v[k] for k in ("max_analytic_jet_error", "max_pair_jet_gap", "max_stock_curve_vs_lift_gap",
                           "max_xy_inverse_position_residual_mm", "mismatched_samples")},
        {"max_original_residual": EPS})

    g = report_group(groups["trace_seed_loop"], ["INT-TRACE001", "INT-SEED001", "INT-LOOP001"])
    v = g["INT-TRACE001"]
    require(v["status"] == "measured_nonmatch_or_incomplete" and not v["failed_fixtures"]
            and v["actual_stock_surface_pairs_attempted"] == 520 and v["actual_paired_stations"] == 8840
            and 0 < v["mismatched_stations"] <= 8840 and number(v["max_gap_mm"]) > EPS,
            "TRACE001 nonmatch/inventory drift")
    row("INT-TRACE001", "stock_named_path_nonmatch",
        "unseeded fitted stock intersection sampled at original AU gauges; not the known-seed native corrector/trace",
        {k: v[k] for k in ("max_gap_mm", "max_transverse_parameter_error", "max_au_gauge_error",
                           "min_normalized_gauge_determinant", "mismatched_stations")},
        {"max_source_gap_mm": EPS, "max_transverse_parameter_error": EPS})
    v = g["INT-SEED001"]
    require(v["status"] == "measured_nonmatch_or_incomplete" and not v["failed_fixtures"]
            and v["actual_stock_surface_pairs_attempted"] == 520 and v["sampled_stock_curve_points"] == 7280
            and 0 < v["mismatched_samples"] <= 7280
            and max(number(v["max_pair_gap_mm"]), number(v["max_circle_equation_error"])) > EPS,
            "SEED001 surrogate nonmatch/inventory drift")
    row("INT-SEED001", "stock_named_path_nonmatch",
        "sampled actual unseeded stock complete curve in four quadrants; seed-surrogate only, no equivalent native seed output or subdivision/correction counts",
        {k: v[k] for k in ("max_pair_gap_mm", "max_circle_equation_error",
                           "min_acute_crossing_angle_deg", "mismatched_samples")},
        {"max_source_gap_mm": EPS, "max_circle_equation_error": EPS})
    v = g["INT-LOOP001"]
    require(v["status"] == "measured_nonmatch_or_incomplete" and not v["failed_fixtures"]
            and v["actual_stock_closed_curves_evaluated"] == 520 and v["actual_paired_uv_stations"] == 39520
            and 0 < v["mismatched_samples"] <= 39520
            and max(number(v["max_pair_gap_mm"]), number(v["max_circle_equation_error"])) > EPS
            and number(v["max_world_closure_mm"]) <= EPS
            and number(v["max_normalized_uv_closure"]) <= 1e-7
            and number(v["max_abs_winding_error_rad"]) < 0.01
            and number(v["min_tangent_alignment"]) > 0, "LOOP001 evidence drift")
    row("INT-LOOP001", "stock_named_path_nonmatch",
        "sampled actual closed stock curve, original support lifts, winding and closure; not native pseudo-arclength continuation; closure/winding pass but source residual nonmatch",
        {k: v[k] for k in ("max_pair_gap_mm", "max_circle_equation_error", "max_world_closure_mm",
                           "max_normalized_uv_closure", "max_abs_winding_error_rad",
                           "min_tangent_alignment", "mismatched_samples")},
        {"max_source_gap_mm": EPS, "max_circle_equation_error": EPS, "max_world_closure_mm": EPS,
         "max_normalized_uv_closure": 1e-7, "max_abs_winding_error_rad": 0.01})

    g = report_group(groups["eval_refine"], ["EVAL-001", "REFINE-001"])
    v = g["EVAL-001"]
    require(v["status"] == "partial_nonmatch" and v["geometry_extraction_pass"] is True
            and v["samples"] == 1664 and v["requested_order_checks"] == 6656
            and v["extraction_limit"] == EPS and 0 < v["exact_requested_order_mismatches"] <= 6656
            and number(v["max_requested_order_difference"]) > 0
            and number(v["max_extracted_jet_component_error"]) <= EPS,
            "EVAL001 exact-order nonmatch drift")
    row("EVAL-001", "stock_named_path_nonmatch",
        "stock extraction geometry passes; actual D0 versus D3 requested-value exact-equality failure, no material geometric error inferred; stock API omits unrequested entries",
        {k: v[k] for k in ("exact_requested_order_mismatches", "requested_order_checks",
                           "max_requested_order_difference", "max_extracted_jet_component_error")},
        {"max_extracted_jet_component_error": EPS, "max_exact_requested_order_difference": 0})
    v = g["REFINE-001"]
    keys = ("max_cumulative_reinserted_world_bound_mm", "max_final_compatible_world_bound_mm",
            "max_native_jet_component_error")
    require(v["status"] == "pass" and v["maps"] == 104 and v["samples"] == 1664
            and v["removed_knots_per_trial"] == 3 and v["limit"] == EPS
            and v["control_hull_and_directional_range_exact"] is True
            and max(number(v[k]) for k in keys) <= EPS, "REFINE001 disposition/limit drift")
    row("REFINE-001", "same_input_correctness_match",
        "actual stock knot insertion/removal and all signed maps, exact independent positive-weight coefficient-space bound",
        {k: v[k] for k in keys}, {"max_original_bound_or_jet_error": EPS})

    require(len(rows) == 12 and len({r["fixture"] for r in rows}) == 12,
            "duplicate or missing fixture")
    return {"schema": SCHEMA, "source_commit": BASE, "provider": PROVIDER,
            "normative_complete": False, "formal_score": None, "formal_rank": None,
            "timing_memory_comparable": False,
            "scope": "Selected original fixed fixture observations only. Independent adapter postprocessing and named stock route nonmatches are explicit; no score weights or general kernel superiority.",
            "rows": rows}


def load_archives(evidence, script_root=HERE, source_root=None):
    p = strict_loads((evidence / "provenance.json").read_text())
    require(p["schema"] == SCHEMA and p["native_source_commit"] == BASE and p["provider"] == PROVIDER
            and p["native_ci_run"] == 53280448683 and p["native_ci_job"] == 165001714741
            and p["native_source_tree"] == BASE_TREE and p["actual_package"] == PACKAGE,
            "provenance drift")
    require(set(p["groups"]) == GROUPS and p["inputs"] == FIXTURE_BLOBS, "exact original source inventory drift")
    check_digest(evidence / "native-ci-excerpts.json", p["native_ci_excerpts_sha256"])
    native = strict_loads((evidence / "native-ci-excerpts.json").read_text())
    groups = {}
    for k, v in p["groups"].items():
        check_digest(script_root / v["script"], v["script_sha256"])
        body = (script_root / v["script"]).read_bytes()
        require(body.startswith(FRESH_GUARD)
                and hashlib.sha256(body[len(FRESH_GUARD):]).hexdigest() == v["historical_script_sha256"],
                "fresh guard or original actual stock script body drift")
        check_digest(evidence / v["stock_raw_log"], v["stock_raw_sha256"])
        groups[k] = final_json((evidence / v["stock_raw_log"]).read_text())
    matrix = build_matrix(groups)
    require(set(native) == {r["fixture"] for r in matrix["rows"]}, "native CI roster drift")
    for id, log in native.items():
        require(id in log.splitlines()[0] and "Exit status: 0" in log,
                "native fixture excerpt not a successful recorded execution")
    if source_root is not None:
        for path, expected in p["inputs"].items():
            require(git_blob(source_root / path) == expected, "original fixture blob drift: " + path)
    return matrix


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--evidence", type=Path, default=DEFAULT_EVIDENCE)
    parser.add_argument("--source-root", type=Path, required=True,
                        help="verify exact original fixture and protocol blob identities")
    args = parser.parse_args()
    matrix = load_archives(args.evidence, HERE, args.source_root)
    require(matrix == strict_loads((args.evidence / "matrix.json").read_text()),
            "archived matrix does not reproduce from pinned raw evidence")
    print("Verified 12 original fixture observations; formal score/rank null.")


if __name__ == "__main__":
    main()
