"""Independently execute selected intersecting top-edge fillet operations."""
import math
import sys
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
from OCP.GeomAbs import GeomAbs_Line
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_EDGE, TopAbs_SOLID, TopAbs_SHELL
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt


def compare(args, points):
    x,y,z,X,Y,Z,r,mask,volume,area=args
    mask=int(mask)
    chosen=[bool(mask&(1<<k)) for k in range(4)]
    shape=BRepPrimAPI_MakeBox(gp_Pnt(x,y,z),gp_Pnt(X,Y,Z)).Shape()
    operator=BRepFilletAPI_MakeFillet(shape)
    edges=TopExp_Explorer(shape,TopAbs_EDGE)
    seen=[]
    picked=[]
    while edges.More():
        e=TopoDS.Edge_s(edges.Current())
        if not any(e.IsSame(other) for other in seen):
            seen.append(e)
            c=BRepAdaptor_Curve(e)
            assert c.GetType()==GeomAbs_Line
            a,b=c.Value(c.FirstParameter()),c.Value(c.LastParameter())
            if abs(a.Z()-Z)<1e-10 and abs(b.Z()-Z)<1e-10:
                matches=[
                    abs(a.Y()-y)+abs(b.Y()-y)<1e-10,
                    abs(a.X()-X)+abs(b.X()-X)<1e-10,
                    abs(a.Y()-Y)+abs(b.Y()-Y)<1e-10,
                    abs(a.X()-x)+abs(b.X()-x)<1e-10,
                ]
                assert sum(matches)==1
                k=matches.index(True)
                if chosen[k]:
                    operator.Add(r,e)
                    picked.append(k)
        edges.Next()
    assert sorted(picked)==[k for k in range(4) if chosen[k]]
    operator.Build()
    assert operator.IsDone()
    result=operator.Shape()
    solids=TopExp_Explorer(result,TopAbs_SOLID)
    assert solids.More()
    solid=solids.Current()
    solids.Next()
    assert not solids.More() and BRepCheck_Analyzer(solid).IsValid()
    v,a=GProp_GProps(),GProp_GProps()
    BRepGProp.VolumeProperties_s(solid,v,1e-10)
    BRepGProp.SurfaceProperties_s(solid,a,1e-10)
    A,B,H=X-x,Y-y,Z-z
    nx=int(chosen[1])+int(chosen[3])
    ny=int(chosen[0])+int(chosen[2])
    ix=r*r*(1-math.pi/4)
    ix2=r**3*(5/3-math.pi/2)
    av=A*B*H-(nx*B+ny*A)*ix+nx*ny*ix2
    aa=A*B+(A-nx*r)*(B-ny*r)
    for k in range(4):
        L=A if k%2==0 else B
        n=int(chosen[(k+1)%4])+int(chosen[(k+3)%4])
        if chosen[k]:
            aa+=L*(H-r)+math.pi*r*L/2-n*r*r*(math.pi/2-1)
        else:
            aa+=L*H-n*ix
    for observed in volume,v.Mass():
        assert abs(observed-av)<=1e-5
    for observed in area,a.Mass():
        assert abs(observed-aa)<=1e-4
    shells=TopExp_Explorer(solid,TopAbs_SHELL)
    assert shells.More()
    shell=shells.Current()
    shells.Next()
    assert not shells.More()
    assert len(points)==45*len(picked)
    worst=0.
    for point in points:
        vertex=BRepBuilderAPI_MakeVertex(gp_Pnt(*point)).Vertex()
        d=BRepExtrema_DistShapeShape(vertex,shell)
        assert d.IsDone()
        worst=max(worst,d.Value())
    assert worst<=1e-6
    print("OCCT matched top fillet chain",picked,"native",volume,area,"OCCT",v.Mass(),a.Mass(),
          "analytic",av,aa,"landmarks",len(points),"max gap mm",worst)

args=None
points=[]
cases=0
with open(sys.argv[1],encoding="utf-8") as native:
    for line in native:
        tag,*numbers=line.split()
        if tag=="CASE":
            if args is not None:
                compare(args,points)
                cases+=1
            args=list(map(float,numbers))
            points=[]
        elif tag=="P":
            points.append(tuple(map(float,numbers)))
        else:
            raise ValueError(tag)
if args is not None:
    compare(args,points)
    cases+=1
assert cases==5
