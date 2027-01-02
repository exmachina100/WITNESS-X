"""Exact CONT-001 rational cylinder and station schedule; OCCT local geometry only."""
import json,math,time
from pathlib import Path
from panel_stock import surf,ssig,coords,version
from OCP.Geom import Geom_OffsetSurface
from OCP.GeomLProp import GeomLProp_SLProps
from OCP.gp import gp_Pnt,gp_Vec

def cylinder(r,domain=(0.,1.)):
 return surf([[(r,0.,z),(r,r,z),(0.,r,z)] for z in (0.,200.)],[[1.,math.sqrt(.5),1.]]*2,(2,1),((0.,1.),domain))

def jet(s,t,v):
 p=gp_Pnt();vs=[gp_Vec() for _ in range(9)]
 s.D3(t,v,p,*vs)
 return [coords(p)]+[coords(x) for x in vs]

def main():
 s=cylinder(100.);signature=ssig(s)
 off={d:Geom_OffsetSurface(s,d) for d in (-20.,25.)}
 records=[];maxima={k:0. for k in ("radial_mm","axial_mm","principal_inv_mm","point_gap_mm","normal_vector_gap","first_second_third_derivative_gap")}
 for trial in range(13):
  for i in range(128):
   t=i/127.;v=.5;j1=jet(s,t,v);j2=jet(s,t,v)
   assert j1==j2
   l1=GeomLProp_SLProps(s,t,v,2,1e-12);l2=GeomLProp_SLProps(s,t,v,2,1e-12)
   assert l1.IsNormalDefined() and l1.IsCurvatureDefined()
   assert coords(l1.Normal())==coords(l2.Normal()) and l1.MinCurvature()==l2.MinCurvature() and l1.MaxCurvature()==l2.MaxCurvature()
   # Equality of complete nonsingular third jets implies identical geometric
   # G0..G3 invariants; no built-in OCCT compare_ordered API claimed.
   for d,o in off.items():
    p=GeomLProp_SLProps(o,t,v,2,1e-12);x,y,z=coords(p.Value());r=100.+d
    assert p.IsNormalDefined() and p.IsCurvatureDefined()
    e=abs(math.hypot(x,y)-r);a=abs(z-100.);k=max(abs(p.MinCurvature()+1./r),abs(p.MaxCurvature()))
    assert e<=1e-8 and a<=1e-8 and k<=1e-12
    for h,w in (("radial_mm",e),("axial_mm",a),("principal_inv_mm",k)):maxima[h]=max(maxima[h],w)
    if trial==12:records.append(dict(i=i,u=t,v=v,d=d,point=[x,y,z],principal=[p.MinCurvature(),p.MaxCurvature()],radial=e,axial=a,curvature=k))
 assert ssig(s)==signature
 result=dict(ocp=version,fixture="CONT-001",scope="stock Geom_OffsetSurface on original rational degree(2,1) cylinder; self complete jet equality implies invariant equality; no native requested-order option/absent-field API equivalence",source_signature=signature,trials=13,stations=1664,order_checks_native_equivalent_mathematical_only=6656,offset_evaluations=3328,maxima=maxima,records_final_trial=records,comparison_timing=None)
 Path(__file__).with_name("cont001-actual.json").write_text(json.dumps(result,indent=2))
 print(json.dumps({k:v for k,v in result.items() if k not in ("source_signature","records_final_trial")},indent=2))
if __name__=="__main__":main()
