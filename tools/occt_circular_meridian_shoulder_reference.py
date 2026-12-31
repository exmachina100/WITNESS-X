"""Independent actual original line + circular-arc meridian, revolved BRep.

Without a log, validates the provider fixture against independently
computed physical meridian metrics only. With a native log, also checks all
64 original station-labelled native landmarks against actual fillet.
Raw default and separately explicit tight reference remain distinct.
"""
import math
import re
import sys
from OCP.gp import gp_Pnt, gp_Ax1, gp_Dir
from OCP.GC import GC_MakeArcOfCircle
from OCP.BRepBuilderAPI import (
    BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeWire, BRepBuilderAPI_MakeFace,
    BRepBuilderAPI_MakeVertex,
)
from OCP.BRepPrimAPI import BRepPrimAPI_MakeRevol
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_EDGE, TopAbs_SOLID, TopAbs_SHELL
from OCP.TopoDS import TopoDS
from occt_rotational_shoulder_reference import parts


def fixture(tight):
    def p(r,z):
        return gp_Pnt(r,0,z)
    arc=GC_MakeArcOfCircle(p(4,3),p(5/math.sqrt(2),5/math.sqrt(2)),p(3,4)).Value()
    wire=BRepBuilderAPI_MakeWire()
    for edge in [
        BRepBuilderAPI_MakeEdge(p(0,0),p(4,0)).Edge(),
        BRepBuilderAPI_MakeEdge(p(4,0),p(4,3)).Edge(),
        BRepBuilderAPI_MakeEdge(arc).Edge(),
        BRepBuilderAPI_MakeEdge(p(3,4),p(0,4)).Edge(),
        BRepBuilderAPI_MakeEdge(p(0,4),p(0,0)).Edge(),
    ]:
        wire.Add(edge)
    assert wire.IsDone()
    face=BRepBuilderAPI_MakeFace(wire.Wire()).Face()
    builder=BRepPrimAPI_MakeRevol(face,gp_Ax1(p(0,0),gp_Dir(0,0,1)),2*math.pi,True)
    assert builder.IsDone()
    original=builder.Shape()
    assert BRepCheck_Analyzer(original).IsValid()
    selected=[]
    for edge in parts(original,TopAbs_EDGE,TopoDS.Edge_s):
        c=BRepAdaptor_Curve(edge)
        if "Circle" in str(c.GetType()):
            circle=c.Circle()
            if abs(circle.Location().Z()-3)<1e-8 and abs(circle.Radius()-4)<1e-8:
                selected.append(edge)
    assert len(selected)==1
    fillet=BRepFilletAPI_MakeFillet(original)
    if tight:
        fillet.SetParams(1e-8,1e-8,1e-8,1e-8,1e-8,1e-6)
    fillet.Add(.25,selected[0])
    fillet.Build()
    assert fillet.IsDone()
    shape=fillet.Shape()
    assert BRepCheck_Analyzer(shape).IsValid()
    solids=parts(shape,TopAbs_SOLID,TopoDS.Solid_s)
    assert len(solids)==1
    shells=parts(solids[0],TopAbs_SHELL,TopoDS.Shell_s)
    assert len(shells)==1
    return solids[0],shells[0]


def analytic():
    z=math.sqrt(8.5)
    h=5*z/4.75
    t=math.atan2(z,3.75)
    r=.25
    c=3.75
    sn=math.sin(t)
    vb=math.pi*r*(c*c*sn+c*r*(t+sn*math.cos(t))+r*r*(sn-sn**3/3))
    ab=2*math.pi*r*(c*t+r*sn)
    return (16*math.pi*z+vb+math.pi*(25*(4-h)-(64-h**3)/3),
            8*math.pi*z+ab+10*math.pi*(4-h)+25*math.pi)


def read_native(path):
    result=None
    points={}
    marker=re.compile(r"CURVED_SHOULDER_(?:RESULT|P)")
    prefix=re.compile(r"test [A-Za-z0-9_:]+ \.\.\. (?:ok)?")
    for line in open(path):
        m=list(marker.finditer(line))
        if not m:
            continue
        assert len(m)==1 and (not line[:m[0].start()] or prefix.fullmatch(line[:m[0].start()]))
        t=line[m[0].start():].split()
        if t[0]=="CURVED_SHOULDER_RESULT":
            assert result is None and len(t)==3
            result=tuple(map(float,t[1:]))
            assert all(map(math.isfinite,result))
        else:
            assert t[0]=="CURVED_SHOULDER_P" and len(t)==7
            key=tuple(map(int,t[1:4]))
            assert key not in points
            points[key]=tuple(map(float,t[4:]))
            assert all(map(math.isfinite,points[key]))
    assert result is not None
    assert set(points)=={(i,a,b) for i in range(4) for a in (0,4,8,12) for b in (0,4,8,12)}
    return result,points


def main(path=None, explicit_tight=False):
    target=analytic()
    result,points=read_native(path) if path else (target,{})
    for tight in ((False,True) if explicit_tight or path is None else (False,)):
        solid,shell=fixture(tight)
        v,a=GProp_GProps(),GProp_GProps()
        BRepGProp.VolumeProperties_s(solid,v,1e-10)
        BRepGProp.SurfaceProperties_s(solid,a,1e-10)
        dv,da=abs(v.Mass()-result[0]),abs(a.Mass()-result[1])
        worst=0.
        for x in points.values():
            m=BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(gp_Pnt(*x)).Vertex(),shell)
            m.Perform()
            assert m.IsDone()
            worst=max(worst,m.Value())
        passed=dv<=1e-5 and da<=1e-4 and worst<=1e-6
        print(f"method={'tight' if tight else 'default'} actual_valid_solid=True "
              f"mode={'native' if path else 'analytic-fixture-only'} V={v.Mass():.17g} A={a.Mass():.17g} "
              f"targetV={target[0]:.17g} targetA={target[1]:.17g} dV={dv:.12g} dA={da:.12g} "
              f"landmarks={len(points)} max_gap={worst:.12g} result={'PASS' if passed else 'RED'}")
        if tight or (path is not None and not explicit_tight):
            assert passed

if __name__=="__main__":
    args=[arg for arg in sys.argv[1:] if arg!="--tight"]
    assert len(args)<=1
    main(args[0] if args else None, "--tight" in sys.argv[1:])
