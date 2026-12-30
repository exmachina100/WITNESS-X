"""Same original operands, independent OCCT Boolean, compared with native results.

cargo run --release --example wx_general_shell_boolean > cases.json
python tools/occt_general_shell_boolean_reference.py cases.json report.json

Needs cadquery-ocp. OCCT receives only operand surfaces and outlines. Its own
sewing and Boolean run at its own tolerances; no native cut is supplied.
"""
import json
import math
import sys

from OCP.BRep import BRep_Tool
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import (
    BRepBuilderAPI_MakeEdge,
    BRepBuilderAPI_MakeFace,
    BRepBuilderAPI_MakeSolid,
    BRepBuilderAPI_MakeWire,
    BRepBuilderAPI_Sewing,
)
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepLib import BRepLib
from OCP.Geom import Geom_BSplineSurface
from OCP.Geom2d import Geom2d_BezierCurve
from OCP.GeomAbs import GeomAbs_C2
from OCP.gp import gp_Pnt, gp_Pnt2d
from OCP.GProp import GProp_GProps
from OCP.TColgp import TColgp_Array1OfPnt2d, TColgp_Array2OfPnt
from OCP.TColStd import (
    TColStd_Array1OfInteger,
    TColStd_Array1OfReal,
    TColStd_Array2OfReal,
)
from OCP.TopAbs import TopAbs_SHELL
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS

VOLUME_LIMIT = 1e-6
AREA_LIMIT = 1e-5
CENTROID_LIMIT = 1e-5


def reals(values):
    a = TColStd_Array1OfReal(1, len(values))
    for i, x in enumerate(values):
        a.SetValue(i + 1, x)
    return a


def knots(full):
    unique = sorted(set(full))
    m = TColStd_Array1OfInteger(1, len(unique))
    for i, x in enumerate(unique):
        m.SetValue(i + 1, full.count(x))
    return reals(unique), m


def face(f):
    p, q = f["degrees"]
    nu, nv = len(f["u"]) - p - 1, len(f["v"]) - q - 1
    poles, weights = TColgp_Array2OfPnt(1, nu, 1, nv), TColStd_Array2OfReal(1, nu, 1, nv)
    for j in range(nv):
        for i in range(nu):
            poles.SetValue(i + 1, j + 1, gp_Pnt(*f["poles"][j * nu + i]))
            weights.SetValue(i + 1, j + 1, f["weights"][j * nu + i])
    (ku, mu), (kv, mv) = knots(f["u"]), knots(f["v"])
    surface = Geom_BSplineSurface(poles, weights, ku, kv, mu, mv, p, q)
    wire = BRepBuilderAPI_MakeWire()
    for c in f["outer"]:
        pts = TColgp_Array1OfPnt2d(1, len(c["poles"]))
        for i, uv in enumerate(c["poles"]):
            pts.SetValue(i + 1, gp_Pnt2d(*uv))
        curve = Geom2d_BezierCurve(pts, reals(c["weights"]))
        wire.Add(BRepBuilderAPI_MakeEdge(curve, surface).Edge())
    made = BRepBuilderAPI_MakeFace(surface, wire.Wire(), True).Face()
    # OCCT's default edge approximation (1e-5) is coarser than its sewing.
    BRepLib.BuildCurves3d_s(made, 1e-9, GeomAbs_C2, 14, 200)
    return made


def solid(faces):
    sew = BRepBuilderAPI_Sewing(1e-7)
    for f in faces:
        sew.Add(face(f))
    sew.Perform()
    ex = TopExp_Explorer(sew.SewedShape(), TopAbs_SHELL)
    s = BRepBuilderAPI_MakeSolid(TopoDS.Shell_s(ex.Current())).Solid()
    BRepLib.OrientClosedSolid_s(s)
    assert BRep_Tool.IsClosed_s(TopoDS.Shell_s(ex.Current())) and BRepCheck_Analyzer(s).IsValid()
    return s


def measure(shape):
    v, a = GProp_GProps(), GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, v, 1e-10)
    BRepGProp.SurfaceProperties_s(shape, a, 1e-10)
    c = v.CentreOfMass()
    return v.Mass(), a.Mass(), [c.X(), c.Y(), c.Z()]


def main():
    cases = json.load(open(sys.argv[1]))
    operators = dict(Union=BRepAlgoAPI_Fuse, Intersection=BRepAlgoAPI_Common, Difference=BRepAlgoAPI_Cut)
    rows, passed = [], 0
    for case in cases:
        a, b = solid(case["a"]), solid(case["b"])
        for r in case["results"]:
            op = operators[r["op"]](a, b)
            ok = op.IsDone() and BRepCheck_Analyzer(op.Shape()).IsValid()
            v, s, c = measure(op.Shape()) if ok else (math.nan, math.nan, [math.nan] * 3)
            row = dict(
                case=case["case"],
                op=r["op"],
                occt_valid=bool(ok),
                volume_gap_mm3=abs(v - r["volume"]),
                area_gap_mm2=abs(s - r["area"]),
                centroid_gap_mm=math.dist(c, r["centroid"]),
                native_ms=r["ms"],
            )
            row["matched"] = bool(
                ok
                and row["volume_gap_mm3"] <= VOLUME_LIMIT
                and row["area_gap_mm2"] <= AREA_LIMIT
                and row["centroid_gap_mm"] <= CENTROID_LIMIT
            )
            passed += row["matched"]
            rows.append(row)
            print(row)
    report = dict(schema="general-shell-boolean-occt-v1", matched=passed, total=len(rows), rows=rows)
    json.dump(report, open(sys.argv[2], "w"), indent=2)
    print(f"matched {passed}/{len(rows)}")
    sys.exit(passed != len(rows))


if __name__ == "__main__":
    main()
