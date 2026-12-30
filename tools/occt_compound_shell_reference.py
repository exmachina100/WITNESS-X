"""Independent solid Boolean replay of the 24 deterministic compound fixtures.

Run the native test with --nocapture --test-threads=1; pass its log and
the desired JSON output path. The native result topology is checked natively;
OCCT uses its own analytic boxes/cylinders, not the native result boundaries.
"""
import json
import math
import re
import sys
from pathlib import Path

import OCP
from OCP.BRep import BRep_Builder
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_SHELL, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS_Compound
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt

TOL = 1e-7


def box(lo, hi):
    return BRepPrimAPI_MakeBox(gp_Pnt(*lo), gp_Pnt(*hi)).Shape()


def cyl(x, y, r, z0, z1):
    return BRepPrimAPI_MakeCylinder(
        gp_Ax2(gp_Pnt(x, y, z0), gp_Dir(0, 0, 1)), r, z1 - z0
    ).Shape()


def run(op, a, b):
    fn = {"union": BRepAlgoAPI_Fuse, "difference": BRepAlgoAPI_Cut,
          "intersection": BRepAlgoAPI_Common}[op]
    result = fn(a, b)
    result.Build()
    assert result.IsDone(), op
    return result.Shape()


def empty():
    e = TopoDS_Compound()
    BRep_Builder().MakeCompound(e)
    return e


def shapes(shape, kind):
    e = TopExp_Explorer(shape, kind)
    while e.More():
        yield e.Current()
        e.Next()


def measure(shape):
    v = GProp_GProps()
    a = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, v)
    BRepGProp.SurfaceProperties_s(shape, a)
    return v.Mass(), a.Mass()


def main():
    assert OCP.__version__ == "7.8.1.1"
    source = Path(sys.argv[1]).read_text()
    assert re.search(r"test result: ok\. 5 passed; 0 failed", source)
    records = re.findall(
        r"compound shells=(\d+) volume=([\d.-]+) analytic=([\d.-]+) "
        r"area=([\d.-]+) analytic=([\d.-]+)", source
    )
    assert len(records) == 24
    a = run("difference", box((0.,)*3, (1.,)*3), cyl(.5,.5,.2,.25,.75))
    b = run("difference", box((.05,.05,.1),(.25,.25,.3)),
            box((.1,.1,.15),(.2,.2,.25)))
    r = run("difference", a,b)
    island_tool = box((.12,.12,.17),(.14,.14,.19))
    e = empty()
    cases = [
        ("nested-hollows-difference","difference",a,b,2,2),
        ("nested-hollows-union","union",a,b,1,1),
        ("nested-hollows-intersection","intersection",a,b,1,1),
        ("nested-island-reuse","intersection",r,island_tool,1,0),
        ("empty-empty-union","union",e,e,0,0),
        ("empty-hollow-union","union",e,b,1,1),
        ("hollow-empty-difference","difference",b,e,1,1),
    ]
    vtool = cyl(.5,.5,.08,.4,.6)
    mtool = box((.05,.05,.1),(.15,.15,.2))
    far = box((2.,0.,0.),(3.,1.,1.))
    cases.extend([
        ("void-island-union","union",a,vtool,2,1),
        ("void-island-intersection","intersection",a,vtool,0,0),
        ("void-island-difference","difference",a,vtool,1,1),
        ("material-extra-hole","difference",a,mtool,1,2),
        ("material-union","union",a,mtool,1,1),
        ("material-intersection","intersection",a,mtool,1,0),
        ("disconnected-union","union",far,a,2,1),
    ])
    outside = cyl(.17,.17,.08,.8,1.2)
    inner_cap = cyl(.5,.5,.08,.6,.9)
    for name,tool in [("outer-crossing",outside),("cavity-crossing",inner_cap)]:
        cases.extend((name+"-"+op,op,a,tool,1,0 if op=="intersection" else 1)
                     for op in ["difference","union","intersection"])
    c = run("difference",box((.15,)*3,(.85,)*3),cyl(.5,.5,.08,.6,.8))
    cases.extend([
        ("two-inward-union","union",a,c,1,1),
        ("two-inward-union-reversed","union",c,a,1,1),
        ("two-inward-intersection","intersection",a,c,1,1),
        ("two-inward-difference","difference",a,c,2,1),
    ])
    assert len(cases) == len(records)
    rows = []
    for (name,op,x,y,pos,neg), raw in zip(cases, records):
        n_shells = int(raw[0])
        nv,ev,na,ea = map(float,raw[1:])
        shape = run(op,x,y)
        v, area = measure(shape)
        shells = list(shapes(shape,TopAbs_SHELL))
        solids = len(list(shapes(shape,TopAbs_SOLID)))
        signed = [measure(s)[0] for s in shells]
        actual = (sum(w>0 for w in signed), sum(w<0 for w in signed))
        valid = BRepCheck_Analyzer(shape).IsValid()
        row = dict(
            case=name, operation=op, expected_positive_shells=pos,
            expected_negative_shells=neg, native_shells=n_shells,
            occt_solids=solids, occt_shells=len(shells),
            occt_positive_shells=actual[0], occt_negative_shells=actual[1],
            occt_valid=bool(valid), analytic_volume_mm3=ev,
            analytic_area_mm2=ea, native_volume_mm3=nv, native_area_mm2=na,
            occt_volume_mm3=v, occt_area_mm2=area,
            volume_gap_mm3=abs(v-nv), area_gap_mm2=abs(area-na),
        )
        row["matched"] = bool(
            valid and solids == pos and n_shells == len(shells) == pos+neg
            and actual == (pos,neg) and all(s.Closed() for s in shells)
            and all(math.isfinite(q) for q in (v,area,nv,na,ev,ea))
            and max(abs(v-ev),abs(nv-ev),row["volume_gap_mm3"]) <= TOL
            and max(abs(area-ea),abs(na-ea),row["area_gap_mm2"]) <= TOL
        )
        rows.append(row)
        print(name, row["matched"], actual, row["volume_gap_mm3"], row["area_gap_mm2"])
    report = dict(schema="compound-signed-shell-independent-v1",
                  occt_version=OCP.__version__, tolerance=TOL,
                  matched=sum(r["matched"] for r in rows), total=len(rows), rows=rows,
                  formal_benchmark_score=None)
    Path(sys.argv[2]).write_text(json.dumps(report,indent=2)+"\n")
    print(f"matched {report['matched']}/{report['total']}")
    return report["matched"] != report["total"]


if __name__ == "__main__":
    sys.exit(main())
