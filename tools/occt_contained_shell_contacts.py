"""Matched actual native contained-contact union vs independent OCCT Fuse.

Input is the JSON emitted by wx_contained_shell_contacts; OCCT receives
only original fixture dimensions, never native output geometry or trims.
"""
import json
import math
import sys

import OCP
from OCP.gp import gp_Pnt, gp_Dir, gp_Ax2
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder
from OCP.BRepAlgoAPI import BRepAlgoAPI_Fuse
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_SOLID
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp


def box(lo, hi):
    return BRepPrimAPI_MakeBox(gp_Pnt(*lo), gp_Pnt(*hi)).Shape()


def boss(kind, dims):
    if kind == "rect":
        return box(dims["lo"], dims["hi"])
    if kind != "round":
        raise ValueError(kind)
    x, y = dims["center"]
    lo, hi = dims["z"]
    phase = dims["phase"]
    axis = gp_Ax2(
        gp_Pnt(x, y, lo),
        gp_Dir(0, 0, 1),
        gp_Dir(math.cos(phase), math.sin(phase), 0),
    )
    return BRepPrimAPI_MakeCylinder(axis, dims["radius"], hi - lo).Shape()


def main():
    assert OCP.__version__ == "7.8.1.1"
    with open(sys.argv[1]) as f:
        cases = json.load(f)
    assert sorted((c["kind"], c["reversed"]) for c in cases) == [
        ("rect", False), ("rect", True), ("round", False), ("round", True)
    ]
    rows = []
    for case in cases:
        plate = box(case["plate_lo"], case["plate_hi"])
        other = boss(case["kind"], case["boss"])
        pair = (other, plate) if case["reversed"] else (plate, other)
        op = BRepAlgoAPI_Fuse(*pair)
        op.Build()
        assert op.IsDone()
        s = op.Shape()
        explorer = TopExp_Explorer(s, TopAbs_SOLID)
        count = 0
        while explorer.More():
            count += 1
            explorer.Next()
        valid = count == 1 and BRepCheck_Analyzer(s).IsValid()
        v, a = GProp_GProps(), GProp_GProps()
        BRepGProp.VolumeProperties_s(s, v)
        BRepGProp.SurfaceProperties_s(s, a)
        centroid = v.CentreOfMass()
        native = case["native"]
        row = dict(
            kind=case["kind"], reversed=case["reversed"], occt_valid=bool(valid),
            native_volume_mm3=native["volume"], native_area_mm2=native["area"],
            occt_volume_mm3=v.Mass(), occt_area_mm2=a.Mass(),
            volume_gap_mm3=abs(v.Mass() - native["volume"]),
            area_gap_mm2=abs(a.Mass() - native["area"]),
            centroid_gap_mm=math.dist([centroid.X(), centroid.Y(), centroid.Z()], native["centroid"]),
            whole_edge_bound_mm=native["whole_edge_bound_mm"],
        )
        row["matched"] = bool(
            valid and native["faces"] == 11 and native["edges"] == 24
            and native["vertices"] == 16 and native["euler"] == 2 and native["genus"] == 0
            and row["volume_gap_mm3"] <= 1e-8
            and row["area_gap_mm2"] <= 1e-8
            and row["centroid_gap_mm"] <= 1e-8
            and 0 <= row["whole_edge_bound_mm"] <= 1e-6
        )
        rows.append(row)
        print(row)
    report = dict(
        schema="contained-shell-contact-occt-v1", occt_version=OCP.__version__,
        matched=sum(r["matched"] for r in rows), total=len(rows), rows=rows,
    )
    with open(sys.argv[2], "w") as f:
        json.dump(report, f, indent=2)
    print(f"matched {report['matched']}/{report['total']}")
    sys.exit(report["matched"] != report["total"])


if __name__ == "__main__":
    main()
