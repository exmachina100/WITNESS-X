"""Fresh OCCT analytic primitives for standalone oblique through-cuts."""
import argparse
import json
import math
from pathlib import Path
from occt_raw_scale_reference import measure, OCP

CASES = {
    "round-cylinder-small": ([600.0,600.0,100.0],[300.0,300.0,-50.0],[0.2,0.3,1.0],[100.0,100.0],300.0),
    "round-cylinder-large": ([1000.0,1000.0,500.0],[500.0,500.0,-100.0],[0.4,0.3,1.0],[150.0,150.0],1000.0),
    "round-frustum-large": ([2500.0,2500.0,200.0],[1250.0,1250.0,-500.0],[0.3,0.2,1.0],[300.0,200.0],1400.0),
    "round-oblique-73": ([201.0204822941356,284.3312361781791,87.4526897585562],[90.02389445400655,181.53536166102904,32.75090206204627],[-0.18066713704180537,-0.231990575051092,0.48920745344351446],[21.437780302761727,21.437780302761727],338.4611724668299),
}
OPS = ("Union", "Difference", "Intersection")


def reference():
    return {"occt": OCP.__version__, "cases": {
        name: {"geometry": geom, "measurements": measure(*geom)}
        for name, geom in CASES.items()
    }}


def check(fresh, stored):
    assert fresh["occt"] == stored["occt"]
    assert fresh["cases"].keys() == stored["cases"].keys()
    for name, value in fresh["cases"].items():
        for op in OPS:
            a = value["measurements"][op]
            b = stored["cases"][name]["measurements"][op]
            assert a["valid"] and a["topology"] == b["topology"]
            assert a["euler"] == b["euler"] and a["genus"] == b["genus"]
            for field in ("volume_mm3", "area_mm2"):
                assert abs(a[field]-b[field]) <= 2e-8*max(abs(b[field]),1.0)
            assert math.dist(a["centroid_mm"],b["centroid_mm"]) <= 1e-5


def compare(fresh, log):
    rows = {}
    chart_rows = {}
    for line in log.splitlines():
        if line.startswith("RAW_SCALE_ROUND "):
            row = json.loads(line[len("RAW_SCALE_ROUND "):])
            key = row["case"], row["operation"]
            assert key not in rows
            rows[key] = row
        if line.startswith("ROUND_CHART "):
            values = dict(x.split("=") for x in line.split()[1:])
            key = list(CASES)[int(values["case"])], values["operation"]
            assert key not in chart_rows
            chart_rows[key] = values
    expected = {(name, op): value["measurements"][op]
                for name, value in fresh["cases"].items() for op in OPS}
    assert set(rows) == set(expected) == set(chart_rows)
    result = []
    for key, ref in expected.items():
        a = rows[key]
        chart = chart_rows[key]
        assert ref["valid"] and a["shells"] == ref["topology"][1]
        assert a["euler"] == ref["euler"] and a["genus"] == ref["genus"]
        vol = abs(a["volume_mm3"]-ref["volume_mm3"])
        area = abs(a["area_mm2"]-ref["area_mm2"])
        center = math.dist(a["centroid_mm"],ref["centroid_mm"])
        assert vol <= 5e-8*max(abs(ref["volume_mm3"]),1.0)
        assert area <= 5e-8*max(abs(ref["area_mm2"]),1.0)
        assert center <= 1e-6 and a["max_edge_bound_mm"] <= 1e-6
        assert int(chart["max_arcs"]) <= 32
        assert int(chart["rational_cubic"]) > 0 and int(chart["rational_quadratic"]) > 0
        result.append({"case":key[0],"operation":key[1],"native":a,"occt":ref,
                       "chart":chart,"volume_gap_mm3":vol,"area_gap_mm2":area,"centroid_gap_mm":center})
    return {"occt":fresh["occt"], "cases":len(CASES), "operations":len(expected), "results":result}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", type=Path)
    parser.add_argument("--native-log", type=Path)
    args = parser.parse_args()
    fresh = reference()
    if args.check:
        check(fresh, json.loads(args.check.read_text()))
    print(json.dumps(compare(fresh, args.native_log.read_text()) if args.native_log else fresh, indent=2))
