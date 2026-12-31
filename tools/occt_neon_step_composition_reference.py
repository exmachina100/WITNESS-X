"""Actual AP242 header + analytic geometry + distinct metadata cross-profile proof."""
import hashlib
import json
import math
import sys
from pathlib import Path
import OCP
from occt_external_analytic_actual_reference import (
    metric, read_shape, sampled_support_gap,
)
def check(original, reexport):
    a, b = read_shape(original), read_shape(reexport)
    x, y = metric(a), metric(b)
    assert x["valid"] and y["valid"] and x["topology"] == y["topology"]
    assert sorted(x["face_kinds"]) == sorted(y["face_kinds"])
    assert x["degenerate_edges"] == y["degenerate_edges"]
    vg = abs(x["volume_mm3"] - y["volume_mm3"])
    ag = abs(x["area_mm2"] - y["area_mm2"])
    cg = math.dist(x["centroid_mm"], y["centroid_mm"])
    sg = max(sampled_support_gap(a, b), sampled_support_gap(b, a))
    assert x["volume_mm3"] > 0 and y["volume_mm3"] > 0
    assert vg <= 1e-5 and ag <= 1e-4 and cg <= 1e-5 and sg <= 1e-6
    return dict(original=x, reexport=y, volume_gap_mm3=vg, area_gap_mm2=ag,
                centroid_gap_mm=cg, sampled_support_gap_mm=sg,
                original_sha256=hashlib.sha256(original.read_bytes()).hexdigest(),
                reexport_sha256=hashlib.sha256(reexport.read_bytes()).hexdigest())
def main(fixtures, outputs):
    cases = {
        "inch-ap242": fixtures / "external_analytic_actual/box_ap242_inch.step",
        "xde-ap242": fixtures / "external_analytic_actual/xde_box_ap242.step",
        "pmi-box": fixtures / "semantic_pmi/box.step",
        "pmi-cylinder": fixtures / "semantic_pmi/cylinder.step",
    }
    return {"occt_version": OCP.__version__,
            "profile": "explicit analytic geometry only; metadata separately verified",
            "results": {name: check(original, outputs / (name + ".step"))
                        for name, original in cases.items()}}
if __name__ == "__main__":
    print(json.dumps(main(Path(sys.argv[1]), Path(sys.argv[2])), indent=2))
