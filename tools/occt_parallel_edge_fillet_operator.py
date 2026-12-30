"""Independent matched OCCT partial-edge selective radii, not STEP readback."""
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
    x,y,z,X,Y,Z,r0,r1,r2,r3,volume,area=args
    corners=[(x,y),(X,y),(X,Y),(x,Y)]
    radii=[r0,r1,r2,r3]
    original=BRepPrimAPI_MakeBox(gp_Pnt(x,y,z),gp_Pnt(X,Y,Z)).Shape()
    operator=BRepFilletAPI_MakeFillet(original)
    edges=TopExp_Explorer(original,TopAbs_EDGE)
    seen=[]
    selected=[]
    while edges.More():
        e=TopoDS.Edge_s(edges.Current())
        if not any(e.IsSame(other) for other in seen):
            seen.append(e)
            c=BRepAdaptor_Curve(e)
            assert c.GetType()==GeomAbs_Line
            a,b=c.Value(c.FirstParameter()),c.Value(c.LastParameter())
            if abs(a.X()-b.X())<1e-10 and abs(a.Y()-b.Y())<1e-10 and abs(abs(a.Z()-b.Z())-(Z-z))<1e-10:
                matches=[k for k,(cx,cy) in enumerate(corners) if abs(a.X()-cx)<1e-10 and abs(a.Y()-cy)<1e-10]
                assert len(matches)==1
                k=matches[0]
                if radii[k]>0:
                    operator.Add(radii[k],e)
                    selected.append(k)
        edges.Next()
    assert sorted(selected)==[k for k,r in enumerate(radii) if r>0]
    operator.Build()
    assert operator.IsDone()
    shape=operator.Shape()
    solids=TopExp_Explorer(shape,TopAbs_SOLID)
    assert solids.More()
    solid=solids.Current()
    solids.Next()
    assert not solids.More() and BRepCheck_Analyzer(solid).IsValid()
    v,a=GProp_GProps(),GProp_GProps()
    BRepGProp.VolumeProperties_s(solid,v,1e-10)
    BRepGProp.SurfaceProperties_s(solid,a,1e-10)
    section=(X-x)*(Y-y)-(1-math.pi/4)*sum(r*r for r in radii)
    perimeter=2*((X-x)+(Y-y))-(2-math.pi/2)*sum(radii)
    av=section*(Z-z)
    aa=2*section+perimeter*(Z-z)
    for observed in volume,v.Mass():
        assert abs(observed-av)<=1e-5
    for observed in area,a.Mass():
        assert abs(observed-aa)<=1e-4
    shells=TopExp_Explorer(solid,TopAbs_SHELL)
    assert shells.More()
    shell=shells.Current()
    shells.Next()
    assert not shells.More()
    assert len(points)==45*len(selected)
    worst=0.
    for point in points:
        vertex=BRepBuilderAPI_MakeVertex(gp_Pnt(*point)).Vertex()
        d=BRepExtrema_DistShapeShape(vertex,shell)
        assert d.IsDone()
        worst=max(worst,d.Value())
    assert worst<=1e-6
    print("OCCT matched selected parallel edge fillets",selected,"radii",radii,
          "native",volume,area,"OCCT",v.Mass(),a.Mass(),"analytic",av,aa,
          "landmarks",len(points),"max gap mm",worst)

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
