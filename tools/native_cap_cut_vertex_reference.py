#!/usr/bin/env python3
"""Physical reference for independent many-panel contact fixture only."""
import json,math
import OCP
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut,BRepAlgoAPI_Common,BRepAlgoAPI_Fuse
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakePolygon,BRepBuilderAPI_MakeFace
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox,BRepPrimAPI_MakePrism
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.gp import gp_Pnt,gp_Vec

def run():
    a=BRepPrimAPI_MakeBox(640.,640.,64.).Shape()
    b=BRepPrimAPI_MakeBox(gp_Pnt(-63.,320.,32.),768.,480.,64.).Shape()
    va,vb=640*640*64,768*480*64; i=640*320*32
    aa,ab=2*(640*640+2*640*64),2*(768*480+768*64+480*64)
    ai,bi=245760,225280
    cases=[]
    for op,fn,ev,ea in [('Union',BRepAlgoAPI_Fuse,va+vb-i,aa+ab-ai-bi),
                         ('Difference',BRepAlgoAPI_Cut,va-i,aa-ai+bi),
                         ('Intersection',BRepAlgoAPI_Common,i,ai+bi)]:
        x=fn(a,b);assert x.IsDone()
        sh=x.Shape();assert BRepCheck_Analyzer(sh,True).IsValid()
        exp=TopExp_Explorer(sh,TopAbs_SOLID);count=0
        while exp.More():
            count+=1;exp.Next()
        assert count==1
        vp,ap=GProp_GProps(),GProp_GProps()
        BRepGProp.VolumeProperties_s(sh,vp);BRepGProp.SurfaceProperties_s(sh,ap)
        v,s=vp.Mass(),ap.Mass()
        assert math.isfinite(v) and math.isfinite(s)
        dv,da=abs(v-ev),abs(s-ea)
        assert dv<=1e-4 and da<=1e-5
        cases.append({'fixture':'many_panel','operation':op,'valid_one_solid':True,'volume_mm3':v,'area_mm2':s,'analytic_volume_mm3':ev,'analytic_area_mm2':ea,'volume_gap_mm3':dv,'area_gap_mm2':da})
    stock=BRepPrimAPI_MakeBox(320.,320.,32.).Shape()
    polygon=BRepBuilderAPI_MakePolygon()
    for p in [(156.,148.,16.),(172.,156.,16.),(164.,172.,16.),(148.,164.,16.)]:
        polygon.Add(gp_Pnt(*p))
    polygon.Close();assert polygon.IsDone()
    base=BRepBuilderAPI_MakeFace(polygon.Wire());assert base.IsDone()
    tool=BRepPrimAPI_MakePrism(base.Face(),gp_Vec(4.,2.,32.)).Shape()
    assert BRepCheck_Analyzer(tool,True).IsValid()
    v0=320*320*32;a0=2*(320*320+2*320*32)
    overlap=320*16;extra=math.hypot(256.,512.)+math.hypot(512.,256.,80.)
    for op,fn,ev,ea in [('Union',BRepAlgoAPI_Fuse,v0+overlap,a0+extra),
                         ('Difference',BRepAlgoAPI_Cut,v0-overlap,a0+extra),
                         ('Intersection',BRepAlgoAPI_Common,overlap,2*320+extra)]:
        x=fn(stock,tool);assert x.IsDone()
        sh=x.Shape();assert BRepCheck_Analyzer(sh,True).IsValid()
        exp=TopExp_Explorer(sh,TopAbs_SOLID);count=0
        while exp.More():count+=1;exp.Next()
        assert count==1
        vp,ap=GProp_GProps(),GProp_GProps();BRepGProp.VolumeProperties_s(sh,vp);BRepGProp.SurfaceProperties_s(sh,ap)
        v,a=vp.Mass(),ap.Mass();dv,da=abs(v-ev),abs(a-ea)
        assert math.isfinite(v) and math.isfinite(a) and dv<=1e-4 and da<=1e-5
        cases.append({'fixture':'strict_skew','operation':op,'valid_one_solid':True,'volume_mm3':v,'area_mm2':a,'analytic_volume_mm3':ev,'analytic_area_mm2':ea,'volume_gap_mm3':dv,'area_gap_mm2':da})
    print(json.dumps({'provider_version':OCP.__version__,'scope':'same physical rectangular stock, independent unsegmented OCCT analytic box/paneled-tool or skew prism; no native output reused, topology segmentation differs','cases':cases},indent=2))

if __name__=='__main__':run()
