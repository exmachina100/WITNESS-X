"""Actual same-input translated and part-scale native box fillet reference."""
import math
import pathlib
import re
import sys
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_EDGE, TopAbs_SOLID, TopAbs_SHELL
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt


def parts(shape,kind,cast):
    it=TopExp_Explorer(shape,kind)
    found=[]
    while it.More():
        v=cast(it.Current())
        if not any(v.IsSame(o) for o in found):
            found.append(v)
        it.Next()
    return found


def observe(tag,values,points):
    if tag=="RAW_BOX_TOP":
        x,y,z,a,b,c,r,nv,na,lift=values
        upper=z+c
        av=a*b*c-(1-math.pi/4)*r*r*2*(a+b)+8*(5/6-math.pi/4)*r**3
        aa=a*b+(a-2*r)*(b-2*r)+2*(a+b)*(c-r+r*math.pi/2)-8*r*r*(math.pi/2-1)
        count=4
    else:
        a,b,c,r,nv,na,lift=values
        x=y=z=0.
        upper=c
        A,B,C=a-2*r,b-2*r,c-2*r
        av=A*B*C+2*r*(A*B+A*C+B*C)+math.pi*r*r*(A+B+C)+4*math.pi*r**3/3
        aa=2*(A*B+A*C+B*C)+2*math.pi*r*(A+B+C)+4*math.pi*r*r
        count=12
    assert lift<=1e-7
    shape=BRepPrimAPI_MakeBox(gp_Pnt(x,y,z),gp_Pnt(x+a,y+b,z+c)).Shape()
    operator=BRepFilletAPI_MakeFillet(shape)
    picked=[]
    for e in parts(shape,TopAbs_EDGE,TopoDS.Edge_s):
        curve=BRepAdaptor_Curve(e)
        p,q=curve.Value(curve.FirstParameter()),curve.Value(curve.LastParameter())
        if count==12 or (abs(p.Z()-upper)<1e-10 and abs(q.Z()-upper)<1e-10):
            operator.Add(r,e);picked.append(e)
    assert len(picked)==count
    operator.Build()
    assert operator.IsDone()
    result=operator.Shape()
    solids=parts(result,TopAbs_SOLID,TopoDS.Solid_s)
    assert len(solids)==1 and BRepCheck_Analyzer(solids[0]).IsValid()
    v,area=GProp_GProps(),GProp_GProps()
    BRepGProp.VolumeProperties_s(solids[0],v,1e-12)
    BRepGProp.SurfaceProperties_s(solids[0],area,1e-12)
    for observed in (nv,v.Mass()):
        assert abs(observed-av)<=1e-5,(observed,av)
    for observed in (na,area.Mass()):
        assert abs(observed-aa)<=1e-4,(observed,aa)
    [shell]=parts(solids[0],TopAbs_SHELL,TopoDS.Shell_s)
    worst=0.
    for p in points:
        e=BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(gp_Pnt(*p)).Vertex(),shell)
        e.Perform()
        assert e.IsDone()
        worst=max(worst,e.Value())
    assert worst<=1e-6,worst
    return nv,na,v.Mass(),area.Mass(),abs(nv-v.Mass()),abs(na-area.Mass()),len(points),worst


# libtest --nocapture may concatenate its status text with the next
# complete println record (observed "… okRAW_BOX_P large …"). Capture
# the exact full marker row without inferring/reconstructing missing data.
_MARKER = re.compile(r"RAW_BOX_(?:TWELVE|TOP|P)")
_STATUS_PREFIX = re.compile(r"test [A-Za-z0-9_:]+ \.\.\. (?:ok)?")
_CASES = {"translated": "RAW_BOX_TOP", "mid": "RAW_BOX_TOP",
          "large": "RAW_BOX_TOP", "all12": "RAW_BOX_TWELVE"}
_LENGTHS = {"RAW_BOX_TOP": 10, "RAW_BOX_TWELVE": 7, "RAW_BOX_P": 3}


def parse_record(line):
    marks = list(_MARKER.finditer(line))
    if not marks:
        return None
    assert len(marks) == 1, "ambiguous native record"
    prefix = line[:marks[0].start()]
    assert not prefix or _STATUS_PREFIX.fullmatch(prefix), "invalid native record prefix"
    row = line[marks[0].start():].split()
    assert len(row) >= 2, "partial native record"
    tag, case, *v = row
    assert tag in _LENGTHS and case in _CASES, "invalid native record identity"
    assert len(v) == _LENGTHS[tag], "malformed or partial native record"
    assert tag == "RAW_BOX_P" or _CASES[case] == tag, "case/record mismatch"
    values = tuple(map(float, v))
    assert all(math.isfinite(x) for x in values), "nonfinite native record"
    return tag, case, values


def parse_capture(lines):
    cases = {}
    points = {}
    point_sets = {}
    for line in lines:
        record = parse_record(line)
        if record is None:
            continue
        tag, case, v = record
        if tag == "RAW_BOX_P":
            seen = point_sets.setdefault(case, set())
            assert v not in seen, "duplicate native landmark"
            seen.add(v)
            points.setdefault(case, []).append(v)
        else:
            assert case not in cases, "duplicate native case report"
            cases[case] = (tag, v)
    assert set(cases) == set(points) == set(_CASES)
    for case in cases:
        assert len(points[case]) >= (250 if case == "all12" else 64)
    return cases, points


def main(path):
    cases, points = parse_capture(pathlib.Path(path).read_text().splitlines())
    for case, (tag, v) in cases.items():
        print(case, "actual OCCT valid native fillet independent", observe(tag, v, points[case]))

if __name__=="__main__":
    main(sys.argv[1])
