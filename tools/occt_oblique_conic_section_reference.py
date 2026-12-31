"""Actual independent same-input OCCT comparison for the public full-through synthetic.
The source cylinder has both caps outside the slab; the separate partial-cap
negative is deliberately not counted as a successful matching operation.
"""
import json
import math
import re
import sys
from OCP.BRepAlgoAPI import BRepAlgoAPI_Fuse,BRepAlgoAPI_Cut,BRepAlgoAPI_Common
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox,BRepPrimAPI_MakeCylinder
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.gp import gp_Ax2,gp_Pnt,gp_Dir
if len(sys.argv)!=2: raise SystemExit("usage: script NATIVE_LOG")
native=re.findall(r'RAW_CONIC (Union|Difference|Intersection) volume=([-+0-9.eE]+) area=([-+0-9.eE]+) target=([-+0-9.eE]+) F/E/V=(\d+)/(\d+)/(\d+) genus=(\d+) max_gap=([-+0-9.eE]+)',open(sys.argv[1]).read())
assert len(native)==3
box=BRepPrimAPI_MakeBox(450,300,200).Shape()
tool=BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(55,150,-100),gp_Dir(3,0,4)),80,500).Shape()
ops={"Union":BRepAlgoAPI_Fuse,"Difference":BRepAlgoAPI_Cut,"Intersection":BRepAlgoAPI_Common}
rows=[]
for name,v,a,target,f,e,n,g,gap in native:
    op=ops[name](box,tool);assert op.IsDone()
    s=op.Shape();assert BRepCheck_Analyzer(s).IsValid()
    x=TopExp_Explorer(s,TopAbs_SOLID);assert x.More();x.Next();assert not x.More()
    vp=GProp_GProps();ap=GProp_GProps()
    BRepGProp.VolumeProperties_s(s,vp,1e-10,True,False)
    BRepGProp.SurfaceProperties_s(s,ap,1e-10)
    v,a,target=map(float,(v,a,target));rv,ra=vp.Mass(),ap.Mass()
    assert abs(rv-target)<1e-4 and abs(v-rv)<1e-4
    assert abs(a-ra)<1e-4
    assert float(gap)<=1e-6
    rows.append(dict(operation=name,actual_occt_valid_one_solid=True,native_faces=int(f),native_edges=int(e),native_vertices=int(n),native_genus=int(g),native_volume_mm3=v,occt_volume_mm3=rv,analytic_volume_mm3=target,native_area_mm2=a,occt_area_mm2=ra,volume_gap_mm3=abs(v-rv),area_gap_mm2=abs(a-ra),native_whole_seam_mm=float(gap)))
print(json.dumps(dict(scope="independent public true-scale whole-section only",cases=rows),indent=2))
