"""Independent same-input OCCT operation, not STEP readback.

The native test emits world-space landmarks on its actual rational fillets.
OCCT builds original cylinders independently and chooses circular rims via
circle center heights. Different face subdivision and chart UVs are allowed.
"""
import math
import sys
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCylinder
from OCP.GeomAbs import GeomAbs_Circle
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_EDGE, TopAbs_SOLID, TopAbs_SHELL
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt

def compare(args, points):
    x, y, z, radius, height, phase, bottom, top, native_volume, native_area = args
    axis = gp_Ax2(gp_Pnt(x,y,z), gp_Dir(0,0,1), gp_Dir(math.cos(phase),math.sin(phase),0))
    original = BRepPrimAPI_MakeCylinder(axis,radius,height).Shape()
    fillet = BRepFilletAPI_MakeFillet(original)
    edges = TopExp_Explorer(original,TopAbs_EDGE)
    selected = []
    seen = []
    while edges.More():
        edge = TopoDS.Edge_s(edges.Current())
        if any(edge.IsSame(previous) for previous in seen):
            edges.Next()
            continue
        seen.append(edge)
        curve = BRepAdaptor_Curve(edge)
        if curve.GetType() == GeomAbs_Circle:
            circle = curve.Circle()
            loc = circle.Location()
            assert abs(circle.Radius()-radius)<1e-10
            if abs(loc.Z()-(z+height))<1e-10:
                fillet.Add(top,edge)
                selected.append("top")
            elif bottom and abs(loc.Z()-z)<1e-10:
                fillet.Add(bottom,edge)
                selected.append("bottom")
        edges.Next()
    assert sorted(selected)==(["bottom","top"] if bottom else ["top"])
    fillet.Build()
    assert fillet.IsDone()
    shape=fillet.Shape()
    solids=TopExp_Explorer(shape,TopAbs_SOLID)
    assert solids.More()
    solid=solids.Current()
    solids.Next()
    assert not solids.More() and BRepCheck_Analyzer(solid).IsValid()
    v,a=GProp_GProps(),GProp_GProps()
    BRepGProp.VolumeProperties_s(solid,v,1e-10)
    BRepGProp.SurfaceProperties_s(solid,a,1e-10)
    def end_volume(r):
        if not r: return 0
        q=radius-r
        return q*q*r+q*math.pi*r*r/2+2*r**3/3
    def end_area(r):
        q=radius-r
        return q*q+2*r*(q*math.pi/2+r)
    av=math.pi*(radius**2*(height-bottom-top)+end_volume(bottom)+end_volume(top))
    aa=math.pi*(2*radius*(height-bottom-top)+end_area(bottom)+end_area(top))
    assert v.Mass()>0
    for val in (native_volume,v.Mass()):
        assert abs(val-av)<=1e-5
    for val in (native_area,a.Mass()):
        assert abs(val-aa)<=1e-4
    boundary=TopExp_Explorer(solid,TopAbs_SHELL)
    assert boundary.More()
    shell=boundary.Current()
    boundary.Next()
    assert not boundary.More()
    worst=0
    for p in points:
        vertex=BRepBuilderAPI_MakeVertex(gp_Pnt(*p)).Vertex()
        dist=BRepExtrema_DistShapeShape(vertex,shell)
        assert dist.IsDone()
        worst=max(worst,dist.Value())
    # OCCT kernel default tolerances may differ from ideal analytic math.
    assert worst<=1e-6
    print("OCCT matched rim operator",selected,"native",native_volume,native_area,
          "OCCT",v.Mass(),a.Mass(),"analytic",av,aa,"landmarks",len(points),"max gap mm",worst)

args=None
points=[]
cases=0
for line in open(sys.argv[1],encoding="utf-8"):
    tag,*numbers=line.split()
    if tag=="CASE":
        if args is not None:
            compare(args,points)
            cases+=1
        args=list(map(float,numbers))
        points=[]
    elif tag=="P":
        points.append(list(map(float,numbers)))
    else:
        raise ValueError(tag)
if args is not None:
    compare(args,points)
    cases+=1
assert cases==3
