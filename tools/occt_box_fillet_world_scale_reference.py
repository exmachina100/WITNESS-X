"""Actual same-input translated and part-scale native box fillet reference."""
import math
import pathlib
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


def main(path):
    cases={}
    points={}
    for line in pathlib.Path(path).read_text().splitlines():
        if line.startswith(("RAW_BOX_TOP ","RAW_BOX_TWELVE ")):
            tag,case,*v=line.split()
            cases[case]=(tag,list(map(float,v)))
        elif line.startswith("RAW_BOX_P "):
            _,case,*v=line.split()
            points.setdefault(case,[]).append(tuple(map(float,v)))
    assert set(cases)=={"translated","mid","large","all12"}
    for case,(tag,v) in cases.items():
        assert len(points[case])>= (250 if case=="all12" else 64)
        print(case,"actual OCCT valid native fillet independent",observe(tag,v,points[case]))

if __name__=="__main__":
    main(sys.argv[1])
