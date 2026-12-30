#!/usr/bin/env python3
"""Independent analytic operand reference for the two app-reported failures.

Run with cadquery-ocp==7.8.1.1. No OCCT runtime is linked by WITNESS X.
Lengths are the original part-size world mm, not the app's scaled coordinates.
"""
import argparse
import json
import OCP
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import (
    BRepPrimAPI_MakeBox,
    BRepPrimAPI_MakeCone,
    BRepPrimAPI_MakeCylinder,
)
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_SHELL, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt

CASES = {
    "thin_slanted_cone": {
        "box": [215.21537295936304, 194.7669868516167, 178.940684177091],
        "start": [19.46696115195782, 177.4617344153959, 121.87405001755813],
        "direction": [0.500899255564867, -0.8506537632081155, 0.11519830343589632],
        "radii": [2.3702287369193726, 1.5179860863113963],
        "length": 205.2362484362435,
        "app_power_of_two": 256,
    },
    "oblique_cylinder_crosses_box_edge": {
        "box": [289.878079374189, 118.37096883445784, 97.10752955435024],
        "start": [277.2097581840488, 29.543940550056305, 96.8194983871023],
        "direction": [0.15793091201031095, -0.9918723108934584, 0.7976457514374753],
        "radii": [47.08146370575957, 47.08146370575957],
        "length": 368.55418068134395,
        "app_power_of_two": 512,
    },
}


def count(shape, kind):
    exp = TopExp_Explorer(shape, kind)
    n = 0
    while exp.More():
        n += 1
        exp.Next()
    return n


def reference():
    rows = []
    for case, data in CASES.items():
        a = BRepPrimAPI_MakeBox(*data["box"]).Shape()
        axis = gp_Ax2(gp_Pnt(*data["start"]), gp_Dir(*data["direction"]))
        r1, r2 = data["radii"]
        b = (
            BRepPrimAPI_MakeCylinder(axis, r1, data["length"]).Shape()
            if r1 == r2
            else BRepPrimAPI_MakeCone(axis, r1, r2, data["length"]).Shape()
        )
        for name, method in (
            ("Union", BRepAlgoAPI_Fuse),
            ("Intersection", BRepAlgoAPI_Common),
            ("Difference", BRepAlgoAPI_Cut),
        ):
            for swap in (False, True):
                args = (b, a) if swap else (a, b)
                shape = method(*args).Shape()
                v, area = GProp_GProps(), GProp_GProps()
                ve = BRepGProp.VolumeProperties_s(shape, v, 1e-11)
                ae = BRepGProp.SurfaceProperties_s(shape, area, 1e-11)
                row = {
                    "case": case,
                    "operation": name,
                    "swapped": swap,
                    "valid": BRepCheck_Analyzer(shape).IsValid(),
                    "solids": count(shape, TopAbs_SOLID),
                    "shells": count(shape, TopAbs_SHELL),
                    "volume_mm3": v.Mass(),
                    "area_mm2": area.Mass(),
                    "volume_relative_estimate": ve,
                    "area_relative_estimate": ae,
                }
                assert row["valid"], row
                rows.append(row)
    return {
        "schema": "claude-oblique-round-tool-occt-reference-v1",
        "occt_version": OCP.__version__,
        "source": "WITNESS-3DX 0475ce3 docs/KERNEL-REQUIREMENTS.md",
        "geometry": "original analytic unscaled axis-aligned box and normalized-axis round tool",
        "integration_relative_epsilon": 1e-11,
        "cases": CASES,
        "results": rows,
    }


def verify(actual, expected):
    for key in ("schema", "occt_version", "source", "geometry",
                "integration_relative_epsilon", "cases"):
        assert actual[key] == expected[key], key
    assert len(actual["results"]) == len(expected["results"]) == 12
    for row, baseline in zip(actual["results"], expected["results"]):
        for key in ("case", "operation", "swapped", "valid", "solids", "shells"):
            assert row[key] == baseline[key], (key, row, baseline)
        assert abs(row["volume_mm3"] - baseline["volume_mm3"]) <= 1e-6, row
        assert abs(row["area_mm2"] - baseline["area_mm2"]) <= 1e-7, row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", help="compare fresh results to the recorded reference")
    args = parser.parse_args()
    actual = reference()
    if args.check:
        with open(args.check, encoding="utf-8") as file:
            verify(actual, json.load(file))
    print(json.dumps(actual, indent=2, allow_nan=False))
