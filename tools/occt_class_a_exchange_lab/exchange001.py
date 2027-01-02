"""Same frozen EXCHANGE-001 data layout transcribed, not native emitted bytes.
OCCT geometry-only low-level translation, separately stock high-level roots."""
import io,json,math
from pathlib import Path
from cont001 import cylinder,jet
from panel_stock import ssig,coords,version
from OCP.STEPControl import STEPControl_Reader
from OCP.IFSelect import IFSelect_RetDone
from OCP.StepGeom import StepGeom_Surface
from OCP.StepToGeom import StepToGeom
from OCP.GeomToStep import GeomToStep_MakeSurface
from OCP.StepData import StepData_Factors
from OCP.GeomLProp import GeomLProp_SLProps

def real(x):
 a,b=format(x,'.17E').split('E'); return a+'E'+str(int(b))
def fixture(r):
 out="""ISO-10303-21;
HEADER;
FILE_DESCRIPTION(('Witness X geometry-level surface'),'2;1');
FILE_NAME('witness-x.stp','1970-01-01T00:00:00',(''),(''),'Witness X','Witness X','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));
ENDSEC;
DATA;
#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
#2=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));
#3=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());
#4=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3)) REPRESENTATION_CONTEXT('',''));
"""
 for i,p in enumerate([p for z in (0.,200.) for p in ((r,0.,z),(r,r,z),(0.,r,z))],5):
  out+=f"#{i}=CARTESIAN_POINT('',({','.join(map(real,p))}));\n"
 w=','.join('('+real(x)+','+real(x)+')' for x in (1.,math.sqrt(.5),1.))
 uk='('+','.join(map(real,(0.,1.)))+')';vk='('+','.join(map(real,(-3.,5.)))+')'
 out+=f"#11=(BOUNDED_SURFACE() B_SPLINE_SURFACE(2,1,((#5,#8),(#6,#9),(#7,#10)),.UNSPECIFIED.,.U.,.U.,.U.) B_SPLINE_SURFACE_WITH_KNOTS((3,3),(2,2),{uk},{vk},.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(({w})) REPRESENTATION_ITEM('') SURFACE());\n#12=GEOMETRIC_SET('',(#11));\n#13=GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION('',(#12),#4);\nENDSEC;\nEND-ISO-10303-21;\n"
 return out.encode()

def check(s,original,r):
 assert ssig(s)==ssig(original)
 mx=[0.]*4
 for k in range(33):
  u=k/32.;v=1.;p=GeomLProp_SLProps(s,u,v,2,1e-12);x,y,z=coords(p.Value())
  e=[abs(math.hypot(x,y)-r),abs(z-100.),max(abs(p.MinCurvature()+1/r),abs(p.MaxCurvature())),max(abs(a-b) for aa,bb in zip(jet(s,u,v),jet(original,u,v)) for a,b in zip(aa,bb))]
  assert e[0]<=1e-8 and e[1]<=1e-8 and e[2]<=1e-12 and e[3]==0.
  mx=list(map(max,zip(mx,e)))
 return mx

def main():
 rows=[];f=StepData_Factors();total=0
 for i in range(32):
  r=100.+i;data=fixture(r);total+=len(data);orig=cylinder(r,(-3.,5.));rd=STEPControl_Reader()
  status=rd.ReadStream('fixture.stp',io.BytesIO(data)); assert status==IFSelect_RetDone
  m=rd.StepModel(); surfaces=[m.Value(k) for k in range(1,m.NbEntities()+1) if isinstance(m.Value(k),StepGeom_Surface)]
  assert len(surfaces)==1
  s=StepToGeom.MakeSurface_s(surfaces[0],f);a=check(s,orig,r)
  e=GeomToStep_MakeSurface(s,f).Value();back=StepToGeom.MakeSurface_s(e,f);b=check(back,orig,r)
  rows.append(dict(radius=r,bytes=len(data),roots=rd.NbRootsForTransfer(),low_level_read=a,low_level_write_entity_read=b,entity_count=m.NbEntities()))
 print(json.dumps(dict(ocp=version,scope='32 same exact original geometry fixture transcriptions; stock Part21 read + low-level StepToGeom/GeomToStep entity roundtrip; no serialized export or native byte deterministic claim',total_transcribed_bytes=total,rows=rows),indent=2))
if __name__=='__main__':main()
