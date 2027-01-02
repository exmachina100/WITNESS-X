"""Frozen EXCHANGE-002 data exact source transcription. Low-level stock STEP geometry translation."""
import io,json,math
from OCP.STEPControl import STEPControl_Reader
from OCP.IFSelect import IFSelect_RetDone
from OCP.StepToGeom import StepToGeom
from OCP.StepData import StepData_Factors
from OCP.GeomLProp import GeomLProp_SLProps
from OCP.gp import gp_Pnt,gp_Vec
from panel_stock import coords,version
from exchange001 import real

def fixture(r):
 return f"""ISO-10303-21;HEADER;FILE_DESCRIPTION(('analytic edge fixture'),'2;1');FILE_NAME('fixture.stp','',(''),(''),'WX','WX','');FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;DATA;
#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
#2=GLOBAL_UNIT_ASSIGNED_CONTEXT((#1));
#3=CARTESIAN_POINT('',(0.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#3,$,$);
#5=CYLINDRICAL_SURFACE('',#4,{real(r)});
#6=CARTESIAN_POINT('',(6.,0.,0.));
#7=CARTESIAN_POINT('',(0.,8.,0.));
#8=VERTEX_POINT('',#3);
#9=VERTEX_POINT('',#6);
#10=VERTEX_POINT('',#7);
#11=DIRECTION('',(1.,0.,0.));
#12=VECTOR('',#11,2.);
#13=LINE('',#3,#12);
#14=DIRECTION('',(-6.,8.,0.));
#15=VECTOR('',#14,10.);
#16=LINE('',#6,#15);
#17=DIRECTION('',(0.,1.,0.));
#18=VECTOR('',#17,8.);
#19=LINE('',#3,#18);
#20=EDGE_CURVE('',#8,#9,#13,.T.);
#21=EDGE_CURVE('',#9,#10,#16,.T.);
#22=EDGE_CURVE('',#8,#10,#19,.T.);
#23=ORIENTED_EDGE('',*,*,#20,.T.);
#24=ORIENTED_EDGE('',*,*,#21,.T.);
#25=ORIENTED_EDGE('',*,*,#22,.F.);
#26=EDGE_LOOP('',(#23,#24,#25));
ENDSEC;END-ISO-10303-21;""".encode()

def main():
 factors=StepData_Factors();rows=[]
 for i in range(32):
  r=100.+i;rd=STEPControl_Reader();assert rd.ReadStream('fixture.stp',io.BytesIO(fixture(r)))==IFSelect_RetDone
  m=rd.StepModel();assert m.NbEntities()==26
  s=StepToGeom.MakeSurface_s(m.Value(5),factors);loop=m.Value(26);assert loop.NbEdgeList()==3
  peri=0.;gap=0.;es=[]
  for k,(a,b,orient) in enumerate(((8,9,True),(9,10,True),(10,8,False)),1):
   e=loop.EdgeListValue(k);assert e.Orientation()==orient and e.EdgeStart()==m.Value(a) and e.EdgeEnd()==m.Value(b)
   src=e.EdgeElement();assert src.SameSense()
   c=StepToGeom.MakeCurve_s(src.EdgeGeometry(),factors)
   p=[StepToGeom.MakeCartesianPoint_s(m.Value(j).VertexGeometry(),factors).Pnt() for j in (a,b)]
   loc=c.Position().Location();d=c.Position().Direction()
   ts=[gp_Vec(loc,q).Dot(gp_Vec(d)) for q in p]
   for t,q in zip(ts,p):gap=max(gap,c.Value(t).Distance(q))
   q=gp_Pnt();j1=gp_Vec();j2=gp_Vec();j3=gp_Vec();c.D3(sum(ts)/2,q,j1,j2,j3)
   dt=ts[1]-ts[0];v=j1.Multiplied(dt);acc=j2.Multiplied(dt*dt);assert coords(acc)==(0.,0.,0.)
   peri+=v.Magnitude();es.append(dict(vertices=[a,b],orientation=orient,midpoint=coords(q),normalized_derivative=coords(v),second=coords(acc)))
  err=abs(peri-24.);rad=curv=axial=0.
  for k in range(33):
   u=math.tau*k/32.;p=GeomLProp_SLProps(s,u,15.,2,1e-12);x,y,z=coords(p.Value())
   rad=max(rad,abs(math.hypot(x,y)-r));curv=max(curv,abs(p.MinCurvature()+1/r),abs(p.MaxCurvature()));axial=max(axial,abs(z-15.))
  assert err<=1e-8 and gap<=1e-8 and rad<=1e-8 and curv<=1e-12 and axial==0.
  rows.append(dict(radius=r,roots=rd.NbRootsForTransfer(),edges=es,perimeter=peri,endpoint_error=gap,radial=rad,curvature=curv,axial=axial))
 print(json.dumps(dict(ocp=version,scope='32 exact original synthetic Part21 file transcriptions; stock reader and low-level StepToGeom cylinder/line conversion; preserve parsed shared IDs and orientation; independently normalize line intervals from actual endpoints; no high-level solid/product transfer claim',rows=rows),indent=2))
if __name__=='__main__':main()
