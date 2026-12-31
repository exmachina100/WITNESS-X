"""Same original G18 input through existing eccentric native route; separate evidence.

Reuse original independent OCP validator and thresholds verbatim. Never
replace or aggregate the frozen v2 historical refusal record.
"""
import hashlib
import json
import math
import sys
from pathlib import Path

import OCP
from occt_prism_cylinder_difference_reference import (
    CLASS_TOL, GAP, REL_VOL, actual_cap_boundary_volume, classify,
    compare_stage, difference, rows, vals,
)


def main(root):
    if OCP.__version__ != "7.8.1.1":
        raise ValueError("unfrozen independent OCCT version")
    cs = rows(root, "cases.csv")
    if len(cs) != 1:
        raise ValueError("exactly one historical G18 replay required")
    r = cs[0]
    if (r["id"], r["operation"], r["native_status"], r["route"]) != (
        "G18-offset-refused", "difference", "accepted", "offset_cylinder_through_difference"
    ):
        raise ValueError("successor case identity/route mismatch")
    if vals(r, ("cx", "cy", "outer", "inner", "zlo", "zhi",
                "tool_cx", "tool_cy", "tolerance_mm")) != (0., 0., 2., 1., 0., 3., .5, 0., 1e-7):
        raise ValueError("changed frozen G18 input")
    if tuple(int(r[k]) for k in ("faces", "edges", "vertices", "euler", "genus")) != (10, 24, 16, 0, 1):
        raise ValueError("native topology mismatch")
    if (GAP, REL_VOL, CLASS_TOL) != (1e-8, 1e-9, 1e-7):
        raise ValueError("changed original independent thresholds")
    sf = rows(root, "surface.csv")
    bd = rows(root, "boundary.csv")
    cl = rows(root, "classification.csv")
    if any(x["id"] != r["id"] for x in sf + bd + cl):
        raise ValueError("foreign case data")
    if set(x["stage"] for x in sf) != {"target", "tool", "result"} or set(x["stage"] for x in bd) != {"target", "tool", "result"}:
        raise ValueError("incomplete native stage inventory")

    # Original independent constructor already encodes the exact +0.5
    # tool displacement for this historical ID.
    shape, a, b = difference(r)
    stages = {}
    for name, operand, radius in (("target", a, 2.), ("tool", b, 1.)):
        _, stage = compare_stage(r, name, operand,
                                 [x for x in sf if x["stage"] == name],
                                 [x for x in bd if x["stage"] == name])
        analytical = math.pi * radius * radius * 3.
        if abs(stage["topology"]["adaptive_volume_mm3"] - analytical) / analytical > REL_VOL:
            raise ValueError("actual independent original cylinder operand mass")
        stages[name] = stage
    solid, stage = compare_stage(r, "result", shape,
                                 [x for x in sf if x["stage"] == "result"],
                                 [x for x in bd if x["stage"] == "result"])
    top = stage["topology"]
    if tuple(top[k] for k in ("solids", "shells", "faces", "edges", "vertices", "inner_rings", "euler", "genus")) != (1, 1, 4, 6, 4, 2, 0, 1):
        raise ValueError("actual independent OCCT periodic quotient topology")
    stages["result"] = stage
    exact, lo, hi = vals(r, ("analytic_volume_mm3", "native_volume_min_mm3", "native_volume_max_mm3"))
    if exact != 9. * math.pi or not lo <= exact <= hi:
        raise ValueError("native volume certificate mismatch")
    volume = actual_cap_boundary_volume(shape, (0., 0., 1.))
    actual = volume["volume_mm3"]
    err = abs(actual - exact) / exact
    if err > REL_VOL:
        raise ValueError("actual independent modeled cap mass mismatch")
    classes = classify(solid, cl)
    built_in_error = abs(top["adaptive_volume_mm3"] - exact) / exact
    report = dict(
        schema="WX-G18-eccentric-existing-route-successor-v1",
        historical_case_id=r["id"], historical_native_status="refused-axis-mismatch",
        successor_route=r["route"], native_status="accepted", occt_status="accepted", matched=True,
        occt_version=OCP.__version__,
        fixed_thresholds=dict(position_mm=GAP, relative_volume=REL_VOL, classifier_mm=CLASS_TOL),
        analytic_volume_mm3=exact, native_volume_bounds_mm3=[lo, hi],
        actual_volume_relative_error=err, independent_actual_volume=volume,
        occt_builtin_volume_relative_error=built_in_error,
        occt_builtin_volume_passed_fixed_limit=built_in_error <= REL_VOL,
        classifications=classes, stages=stages,
        native_sha256={n: hashlib.sha256((root/n).read_bytes()).hexdigest()
                       for n in ("cases.csv", "surface.csv", "boundary.csv", "classification.csv")},
        frozen_v2_unchanged=True, formal_wx_k100_score=None, formal_rank=None,
    )
    (root/"successor-report.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: python tools/occt_g18_eccentric_successor_reference.py EVIDENCE_DIR")
    main(Path(sys.argv[1]))
