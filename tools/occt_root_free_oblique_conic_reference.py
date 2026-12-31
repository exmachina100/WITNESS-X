"""Independent actual OCCT comparison on two public root-free fixture scales."""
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
native=re.findall(r'RAW_ROOT_FREE factor=([14]) (Union|Difference|Intersection) volume=([-+0-9.eE]+) area=([-+0-9.eE]+) F/E/V=(\d+)/(\d+)/(\d+) genus=(\d+) max_gap=([-+0-9.eE]+) peak=(\d+)',open(sys.argv[1]).read())
assert len(native)==6 and {(int(r[0]),r[1]) for r in native}=={(f,o) for f in [1,4] for o in ["Union","Difference","Intersection"]}
ops={"Union":BRepAlgoAPI_Fuse,"Difference":BRepAlgoAPI_Cut,"Intersection":BRepAlgoAPI_Common}
rows=[]
for scale,name,v,a,faces,edges,vertices,genus,gap,peak in native:
    f=int(scale)
    box=BRepPrimAPI_MakeBox(174*f,250*f,60*f).Shape()
    tool=BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(70*f,50*f,-90*f),gp_Dir(2,3,6)),50*f,250*f).Shape()
    op=ops[name](box,tool);assert op.IsDone()
    s=op.Shape();assert BRepCheck_Analyzer(s).IsValid()
    x=TopExp_Explorer(s,TopAbs_SOLID);assert x.More();x.Next();assert not x.More()
    vp=GProp_GProps();ap=GProp_GProps()
    BRepGProp.VolumeProperties_s(s,vp,1e-10,True,False)
    BRepGProp.SurfaceProperties_s(s,ap,1e-10)
    va=174*250*60*f**3;vb=math.pi*50**2*250*f**3;shared=math.pi*50**2*70*f**3
    target={"Union":va+vb-shared,"Difference":va-shared,"Intersection":shared}[name]
    v,a=map(float,(v,a));rv,ra=vp.Mass(),ap.Mass()
    assert abs(rv-target)<1e-4 and abs(v-rv)<1e-4 and abs(a-ra)<1e-4
    assert float(gap)<=1e-6 and int(peak)<32
    rows.append(dict(factor=f,operation=name,actual_occt_valid_one_solid=True,native_faces=int(faces),native_edges=int(edges),native_vertices=int(vertices),native_genus=int(genus),native_volume_mm3=v,occt_volume_mm3=rv,analytic_volume_mm3=target,native_area_mm2=a,occt_area_mm2=ra,volume_gap_mm3=abs(v-rv),area_gap_mm2=abs(a-ra),native_whole_seam_mm=float(gap),native_peak_arcs=int(peak)))
print(json.dumps(dict(scope="independent public root-free near-wall true-scale fixtures",cases=rows),indent=2))
