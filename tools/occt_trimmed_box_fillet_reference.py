"""Independent OCCT Boolean-first blind-pocket edge operation.

No STEP readback or native kernel dependency. Optional native test log
contains sampled points from the two new actual rational blend surfaces.
"""
import math
import sys
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder
from OCP.GeomAbs import GeomAbs_Line, GeomAbs_Circle
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_EDGE, TopAbs_SOLID, TopAbs_SHELL
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt

body = BRepPrimAPI_MakeBox(40., 30., 20.).Shape()
hole = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(20.,15.,10.),gp_Dir(0.,0.,1.)),5.,15.).Shape()
cut = BRepAlgoAPI_Cut(body,hole)
assert cut.IsDone() and BRepCheck_Analyzer(cut.Shape()).IsValid()
source = cut.Shape()
def run(mouth, source_shape=source):
    operation = BRepFilletAPI_MakeFillet(source_shape)
    chosen = []
    seen = []
    it = TopExp_Explorer(source_shape,TopAbs_EDGE)
    while it.More():
        edge = TopoDS.Edge_s(it.Current())
        it.Next()
        if any(edge.IsSame(e) for e in seen):
            continue
        seen.append(edge)
        c = BRepAdaptor_Curve(edge)
        if c.GetType()==GeomAbs_Line and not mouth:
            a,b=c.Value(c.FirstParameter()),c.Value(c.LastParameter())
            if abs(a.Z()-20.)+abs(b.Z()-20.)<1e-10:
                if abs(a.Y())+abs(b.Y())<1e-10:
                    chosen.append("south")
                    operation.Add(2.,edge)
                elif abs(a.X()-40.)+abs(b.X()-40.)<1e-10:
                    chosen.append("east")
                    operation.Add(2.,edge)
        elif c.GetType()==GeomAbs_Circle and mouth and abs(c.Circle().Location().Z()-20.)<1e-10:
            assert abs(c.Circle().Radius()-5.)<1e-10
            chosen.append("mouth")
            operation.Add(2.,edge)
    assert sorted(chosen)==(["mouth"] if mouth else ["east","south"])
    operation.Build()
    assert operation.IsDone()
    it = TopExp_Explorer(operation.Shape(),TopAbs_SOLID)
    assert it.More()
    result=it.Current()
    it.Next()
    assert not it.More() and BRepCheck_Analyzer(result).IsValid()
    vol,area=GProp_GProps(),GProp_GProps()
    BRepGProp.VolumeProperties_s(result,vol,1e-10)
    BRepGProp.SurfaceProperties_s(result,area,1e-10)
    print("OCCT",chosen,"volume",vol.Mass(),"area",area.Mass())
    return result,vol.Mass(),area.Mass()
result,volume,area=run(False)
base=24000.-250.*math.pi
ix=4.*(1.-math.pi/4.)
expected=base-70.*ix+8.*(5./3.-math.pi/2.)
expected_area=1200.+38.*28.+70.*18.+math.pi*70.-8.*(math.pi/2.-1.)+70.*20.-2.*ix+100.*math.pi
assert abs(volume-expected)<1e-5 and abs(area-expected_area)<1e-5
mouth_result,mouth_volume,mouth_area=run(True)
combined_result,combined_volume,combined_area=run(True,result)
assert abs(combined_volume-(volume+mouth_volume-base))<1e-5
assert abs(combined_area-(area+mouth_area-(5200.+100.*math.pi)))<1e-4
print("OCCT sequential outer then mouth",combined_volume,combined_area)
def compare_native(lines, volume_tag, point_tag, result, volume, area, count):
    native=[line.split()[1:] for line in lines if line.startswith(volume_tag+" ")]
    assert len(native)==1
    nv,na=map(float,native[0])
    assert abs(nv-volume)<1e-5 and abs(na-area)<1e-4
    points=[tuple(map(float,line.split()[1:])) for line in lines if line.startswith(point_tag+" ")]
    assert len(points)==count
    it=TopExp_Explorer(result,TopAbs_SHELL)
    assert it.More()
    shell=it.Current()
    it.Next()
    assert not it.More()
    worst=0.
    for p in points:
        vertex=BRepBuilderAPI_MakeVertex(gp_Pnt(*p)).Vertex()
        distance=BRepExtrema_DistShapeShape(vertex,shell)
        assert distance.IsDone()
        worst=max(worst,distance.Value())
    assert worst<=1e-6
    print("Same-input native comparison",volume_tag,nv,na,"landmarks",len(points),"max gap mm",worst)

if len(sys.argv)>1:
    lines=open(sys.argv[1],encoding="utf-8").read().splitlines()
    checked=0
    if any(l.startswith("NATIVE_AREA_VOLUME ") for l in lines):
        compare_native(lines,"NATIVE_AREA_VOLUME","BLEND_P",result,volume,area,42)
        checked+=1
    if any(l.startswith("NATIVE_MOUTH_AREA_VOLUME ") for l in lines):
        compare_native(lines,"NATIVE_MOUTH_AREA_VOLUME","MOUTH_P",mouth_result,mouth_volume,mouth_area,324)
        checked+=1
    if any(l.startswith("NATIVE_COMBINED_AREA_VOLUME ") for l in lines):
        compare_native(lines,"NATIVE_COMBINED_AREA_VOLUME","COMBINED_P",combined_result,combined_volume,combined_area,378)
        checked+=1
    assert checked>0
