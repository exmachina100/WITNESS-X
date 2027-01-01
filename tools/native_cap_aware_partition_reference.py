#!/usr/bin/env python3
"""Independent physical reference for the invented affine stock controls.

OCCT uses its own unsegmented analytic box and tools; the native fixture's
perimeter segmentation and artificial seam deliberately differ topologically.
Neither result is constructed from the other's output geometry.
"""
import json, math
import OCP
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt


def count_solid(shape):
    e=TopExp_Explorer(shape,TopAbs_SOLID); n=0
    while e.More():
        n+=1
        e.Next()
    return n


def measure(shape):
    vp,ap=GProp_GProps(),GProp_GProps()
    BRepGProp.VolumeProperties_s(shape,vp)
    BRepGProp.SurfaceProperties_s(shape,ap)
    return vp.Mass(),ap.Mass()


def run():
    stock=BRepPrimAPI_MakeBox(640.,640.,64.).Shape()
    tools=[
        ("round",BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(320.,320.,32.),gp_Dir(0.,0.,1.)),32.,64.).Shape(),
         math.pi*32**2,2*math.pi*32),
        ("orthogonal",BRepPrimAPI_MakeBox(gp_Pnt(288.,288.,32.),64.,64.,64.).Shape(),64**2,4*64),
    ]
    v0=640**2*64; a0=2*(640**2+2*640*64)
    rows=[]
    for name,tool,section,perimeter in tools:
        common=section*32; extra=perimeter*32
        for op,ctor,ev,ea in [
            ("Union",BRepAlgoAPI_Fuse,v0+common,a0+extra),
            ("Difference",BRepAlgoAPI_Cut,v0-common,a0+extra),
            ("Intersection",BRepAlgoAPI_Common,common,2*section+extra),
        ]:
            algo=ctor(stock,tool); assert algo.IsDone(),(name,op)
            result=algo.Shape()
            assert BRepCheck_Analyzer(result,True).IsValid(),(name,op)
            assert count_solid(result)==1,(name,op)
            v,a=measure(result); dv,da=abs(v-ev),abs(a-ea)
            assert math.isfinite(v) and math.isfinite(a)
            assert dv<=1e-4 and da<=1e-5,(name,op,dv,da)
            rows.append({"fixture":name,"operation":op,"valid_one_solid":True,"volume_mm3":v,"area_mm2":a,
                         "analytic_volume_mm3":ev,"analytic_area_mm2":ea,"volume_gap_mm3":dv,"area_gap_mm2":da})
    work=BRepPrimAPI_MakeBox(gp_Pnt(1024.,-512.,128.),640.,640.,64.).Shape()
    tool=BRepPrimAPI_MakeBox(gp_Pnt(1312.,-224.,160.),64.,64.,64.).Shape()
    translated=BRepAlgoAPI_Fuse(work,tool)
    assert translated.IsDone()
    result=translated.Shape()
    assert BRepCheck_Analyzer(result,True).IsValid() and count_solid(result)==1
    ev=v0+64**2*32; ea=a0+4*64*32
    v,a=measure(result); dv,da=abs(v-ev),abs(a-ea)
    assert math.isfinite(v) and math.isfinite(a) and dv<=1e-4 and da<=1e-5
    rows.append({"fixture":"translated orthogonal","operation":"Union","valid_one_solid":True,
                 "volume_mm3":v,"area_mm2":a,"analytic_volume_mm3":ev,"analytic_area_mm2":ea,
                 "volume_gap_mm3":dv,"area_gap_mm2":da})
    print(json.dumps({"scope":"same physical operands; independent stock kernel, no common source mesh or native output, topology segmentation differs",
                      "provider_version":OCP.__version__,"cases":rows},indent=2))


if __name__=="__main__":
    run()
