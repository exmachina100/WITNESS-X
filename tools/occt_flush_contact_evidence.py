"""Independent same-original-support OCCT Fuse of overhanging round and decimal triangle flush cap contacts."""
import json
import math
import sys

import OCP
from OCP.BRepAlgoAPI import BRepAlgoAPI_Fuse
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_SOLID
from occt_general_shell_boolean_reference import solid, measure


def main():
    assert OCP.__version__ == "7.8.1.1"
    with open(sys.argv[1]) as f:
        cases = json.load(f)
    assert sorted((c["kind"], c["reversed"]) for c in cases) == [
        ("decimal-triangle", False), ("decimal-triangle", True), ("overhanging-round", False), ("overhanging-round", True)
    ]
    rows = []
    for case in cases:
        # Reconstruct both original analytic NURBS operands, never
        # consume native output shape or its partitioned contact trims.
        a, b = solid(case["a"]), solid(case["b"])
        fuse = BRepAlgoAPI_Fuse(a, b)
        fuse.Build()
        assert fuse.IsDone()
        shape = fuse.Shape()
        e = TopExp_Explorer(shape, TopAbs_SOLID)
        count = 0
        while e.More():
            count += 1
            e.Next()
        valid = count == 1 and BRepCheck_Analyzer(shape).IsValid()
        v, area, c = measure(shape)
        n = case["native"]
        row = dict(
            kind=case["kind"], reversed=case["reversed"],
            occt_valid=bool(valid), native_faces=n["faces"],
            native_edges=n["edges"], native_vertices=n["vertices"],
            native_volume_mm3=n["volume"], native_area_mm2=n["area"],
            occt_volume_mm3=v, occt_area_mm2=area,
            volume_gap_mm3=abs(v - n["volume"]),
            area_gap_mm2=abs(area - n["area"]),
            centroid_gap_mm=math.dist(c, n["centroid"]),
            whole_edge_bound_mm=n["whole_edge_bound_mm"],
        )
        row["matched"] = bool(
            valid and n["euler"] == 2 and n["genus"] == 0 and n["faces"] > 0
            and row["volume_gap_mm3"] <= 1e-6
            and row["area_gap_mm2"] <= 1e-5
            and row["centroid_gap_mm"] <= 1e-5
            and 0 <= row["whole_edge_bound_mm"] <= 1e-6
        )
        rows.append(row)
        print(row)
    report = dict(
        schema="flush-contact-evidence-occt-v1", occt_version=OCP.__version__,
        matched=sum(r["matched"] for r in rows), total=len(rows), rows=rows,
    )
    with open(sys.argv[2], "w") as f:
        json.dump(report, f, indent=2)
    print(f"matched {report['matched']}/{report['total']}")
    sys.exit(report["matched"] != report["total"])


if __name__ == "__main__":
    main()
