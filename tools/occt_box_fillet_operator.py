"""Same-input all-edge OCCT box fillet independently executed, not STEP readback."""
import math
import sys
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

with open(sys.argv[1], encoding="utf-8") as native:
    x,y,z,X,Y,Z,r,volume,area=map(float,native.readline().split())
    points=[tuple(map(float,line.split())) for line in native]
assert len(points)>300
original=BRepPrimAPI_MakeBox(gp_Pnt(x,y,z),gp_Pnt(X,Y,Z)).Shape()
operator=BRepFilletAPI_MakeFillet(original)
edges=TopExp_Explorer(original, TopAbs_EDGE)
seen=[]
while edges.More():
    e=TopoDS.Edge_s(edges.Current())
    if not any(e.IsSame(other) for other in seen):
        seen.append(e)
        operator.Add(r,e)
    edges.Next()
assert len(seen)==12
operator.Build()
assert operator.IsDone()
shape=operator.Shape()
solids=TopExp_Explorer(shape, TopAbs_SOLID)
assert solids.More()
solid=solids.Current()
solids.Next()
assert not solids.More()
assert BRepCheck_Analyzer(solid).IsValid()
v,a=GProp_GProps(),GProp_GProps()
BRepGProp.VolumeProperties_s(solid,v,1e-10)
BRepGProp.SurfaceProperties_s(solid,a,1e-10)
A,B,C=X-x-2*r,Y-y-2*r,Z-z-2*r
analytic_volume=A*B*C+2*r*(A*B+A*C+B*C)+math.pi*r*r*(A+B+C)+4*math.pi*r**3/3
analytic_area=2*(A*B+A*C+B*C)+2*math.pi*r*(A+B+C)+4*math.pi*r*r
for observed in volume,v.Mass():
    assert abs(observed-analytic_volume)<=1e-5
for observed in area,a.Mass():
    assert abs(observed-analytic_area)<=1e-4
shells=TopExp_Explorer(solid, TopAbs_SHELL)
assert shells.More()
shell=shells.Current()
shells.Next()
assert not shells.More()
worst=0.
for point in points:
    vertex=BRepBuilderAPI_MakeVertex(gp_Pnt(*point)).Vertex()
    d=BRepExtrema_DistShapeShape(vertex,shell)
    assert d.IsDone()
    worst=max(worst,d.Value())
assert worst<=1e-6
print("OCCT matched box fillet, 12 edges, native",volume,area,
      "OCCT",v.Mass(),a.Mass(),"analytic",analytic_volume,analytic_area,
      "landmarks",len(points),"max gap mm",worst)
