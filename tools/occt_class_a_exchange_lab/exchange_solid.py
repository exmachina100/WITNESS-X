"""Fixed WXK100 EXCHANGE-003/004: stock OCCT solid STEP write/read same material.
One full traversal; no native byte/timing parity or actual native file ingestion.
"""
import json,hashlib,math
from pathlib import Path
from OCP import __version__ as version
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
from OCP.BRepAlgoAPI import BRepAlgoAPI_Fuse,BRepAlgoAPI_Cut
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Surface,BRepAdaptor_Curve
from OCP.GeomAbs import GeomAbs_Plane,GeomAbs_Line
from itertools import product
from OCP.GProp import GProp_GProps
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.TopAbs import TopAbs_FACE,TopAbs_EDGE,TopAbs_VERTEX,TopAbs_WIRE,TopAbs_SOLID,TopAbs_SHELL,TopAbs_FORWARD,TopAbs_REVERSED,TopAbs_IN,TopAbs_OUT
from OCP.TopExp import TopExp,TopExp_Explorer
from OCP.TopTools import TopTools_IndexedMapOfShape
from OCP.TopoDS import TopoDS
from OCP.STEPControl import STEPControl_Writer,STEPControl_Reader,STEPControl_AsIs,STEPControl_Controller
from OCP.Interface import Interface_Static
from OCP.IFSelect import IFSelect_RetDone
from OCP.gp import gp_Pnt
P=Path(__file__).resolve().parent

def indexed(s,k):
 m=TopTools_IndexedMapOfShape();TopExp.MapShapes_s(s,k,m);return m

def children(s,k):
 m=indexed(s,k);return [m.FindKey(i) for i in range(1,m.Extent()+1)]

def mass(s):
 a=GProp_GProps();v=GProp_GProps();BRepGProp.SurfaceProperties_s(s,a);BRepGProp.VolumeProperties_s(s,v)
 return a.Mass(),v.Mass()

def box(lo,hi):return BRepPrimAPI_MakeBox(gp_Pnt(*lo),gp_Pnt(*hi)).Shape()
def combine(op,a,b):
 c=op(a,b);c.Build();assert c.IsDone();return c.Shape()

def top(s):
 assert BRepCheck_Analyzer(s,True,False,True).IsValid()
 solids=children(s,TopAbs_SOLID);assert len(solids)==1
 solid=solids[0];ss=children(solid,TopAbs_SHELL);rows=[]
 for sh in ss:
  faces=children(sh,TopAbs_FACE);es=indexed(sh,TopAbs_EDGE);vs=indexed(sh,TopAbs_VERTEX)
  incidence={i:[] for i in range(1,es.Extent()+1)}
  f_euler=0
  for face in faces:
   w=len(children(face,TopAbs_WIRE));assert w>=1;f_euler+=2-w
   exp=TopExp_Explorer(face,TopAbs_EDGE)
   while exp.More():
    e=exp.Current();idx=es.FindIndex(e);assert idx>0;incidence[idx].append(e.Orientation());exp.Next()
  assert all(len(x)==2 and set(x)=={TopAbs_FORWARD,TopAbs_REVERSED} for x in incidence.values())
  chi=vs.Extent()-es.Extent()+f_euler;assert (2-chi)%2==0 and chi<=2
  sa,sv=mass(sh);assert abs(sv)>0.
  rows.append(dict(faces=len(faces),edges=es.Extent(),vertices=vs.Extent(),effective_face_euler=f_euler,chi=chi,genus=(2-chi)//2,signed_volume=sv,area=sa,all_edges_opposite_two_incidence=True))
 return solid,rows

def exact_grid(solid,grid,material):
 # The actual closed B-rep uses only axis-aligned planar faces and straight
 # axis edges; all vertices on declared fixture coordinate planes.
 # Therefore no boundary can enter an open grid cell. Compare every cell's
 # material occupancy, not merely selected probes or equal gross mass.
 for v in children(solid,TopAbs_VERTEX):
  p=BRep_Tool.Pnt_s(TopoDS.Vertex_s(v))
  assert all(any(abs(c-g)<=1e-10 for g in axis) for c,axis in zip((p.X(),p.Y(),p.Z()),grid))
 for face in children(solid,TopAbs_FACE):
  a=BRepAdaptor_Surface(TopoDS.Face_s(face));assert a.GetType()==GeomAbs_Plane
  d=a.Plane().Axis().Direction()
  assert sum(abs(x)>1e-10 for x in (d.X(),d.Y(),d.Z()))==1
 for edge in children(solid,TopAbs_EDGE):
  a=BRepAdaptor_Curve(TopoDS.Edge_s(edge));assert a.GetType()==GeomAbs_Line
  d=a.Line().Direction()
  assert sum(abs(x)>1e-10 for x in (d.X(),d.Y(),d.Z()))==1
 cells=[]
 for p in product(*[[(a+b)/2 for a,b in zip(g,g[1:])] for g in grid]):
  e=material(*p);c=BRepClass3d_SolidClassifier(solid,gp_Pnt(*p),1e-9)
  assert c.State()==(TopAbs_IN if e else TopAbs_OUT)
  cells.append(dict(point=p,inside=e))
 return cells

def validate(s,area,vol,shells,genus,probes,box_only,grid,material):
 solid,rows=top(s);a,v=mass(solid);ae=abs(a-area);ve=abs(v-vol)
 assert ae<=1e-8 and ve<=1e-8 and len(rows)==shells and sum(x['genus'] for x in rows)==genus
 assert sum(x['signed_volume']>0 for x in rows)==1
 assert sum(x['signed_volume']<0 for x in rows)==shells-1
 assert abs(sum(x['signed_volume'] for x in rows)-vol)<=1e-8
 if box_only:assert (rows[0]['faces'],rows[0]['edges'],rows[0]['vertices'])==(6,12,8)
 pr=[]
 for pt,inside in probes:
  c=BRepClass3d_SolidClassifier(solid,gp_Pnt(*pt),1e-9)
  assert c.State()==(TopAbs_IN if inside else TopAbs_OUT)
  pr.append(dict(point=pt,inside=inside))
 return dict(area=a,volume=v,area_error=ae,volume_error=ve,shells=rows,probes=pr,valid=True,grid_cells=exact_grid(solid,grid,material))

def run_case(id,s,area,vol,shells,genus,probes,grid,material,box_only=False):
 pre=validate(s,area,vol,shells,genus,probes,box_only,grid,material)
 STEPControl_Controller.Init_s();assert Interface_Static.SetCVal_s("write.step.schema","AP242DIS")
 assert Interface_Static.SetCVal_s("write.step.unit","MM")
 w=STEPControl_Writer();assert w.Transfer(s,STEPControl_AsIs)==IFSelect_RetDone
 path=P/'step'/f'{id}.step';assert w.Write(str(path))==IFSelect_RetDone
 raw=path.read_bytes();assert b'AP242' in raw and b'.MILLI.,.METRE.' in raw
 rd=STEPControl_Reader();assert rd.ReadFile(str(path))==IFSelect_RetDone
 roots=rd.NbRootsForTransfer();assert roots==1 and rd.TransferRoots()==1
 back=rd.OneShape();post=validate(back,area,vol,shells,genus,probes,box_only,grid,material)
 return dict(case=id,roots=roots,bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),pre=pre,post=post)

def main():
 rows=[]
 for i in range(32):
  x=4.*i;rows.append(run_case(f'EX003-{i:02d}',box((x,-1.,2.),(x+2.,2.,6.)),52.,24.,1,0,[((x+1.,0.,3.),True),((x-.5,0.,3.),False)],((x-1,x,x+2,x+3),(-2,-1,2,3),(1,2,6,7)),lambda a,b,c:x<a<x+2 and -1<b<2 and 2<c<6,True))
 for i in range(8):
  x=10.*i;outer=lambda:box((x,0.,0.),(x+4.,4.,4.))
  l=combine(BRepAlgoAPI_Fuse,box((x,0.,0.),(x+4.,2.,2.)),box((x,2.,0.),(x+2.,4.,2.)))
  hole=combine(BRepAlgoAPI_Cut,outer(),box((x+1.,1.,-1.),(x+3.,3.,5.)))
  cavity=combine(BRepAlgoAPI_Cut,outer(),box((x+1.,1.,1.),(x+3.,3.,3.)))
  common=[((x+.5,.5,.5),True),((x-.5,.5,.5),False)]
  for k,s,a,v,sh,g,extra in (('L',l,56.,24.,1,0,[((x+3.,3.,1.),False)]),('hole',hole,120.,48.,1,1,[((x+2.,2.,2.),False)]),('cavity',cavity,120.,56.,2,0,[((x+2.,2.,2.),False)])):
   grid=(tuple(x+t for t in (-1,0,1,2,3,4,5)),(-1,0,1,2,3,4,5),(-1,0,1,2,3,4,5))
   def material(q,y,z):
    q-=x
    if k=='L':return 0<z<2 and ((0<q<4 and 0<y<2) or (0<q<2 and 2<y<4))
    outer=0<q<4 and 0<y<4 and 0<z<4
    void=1<q<3 and 1<y<3 and (k=='hole' or 1<z<3)
    return outer and not void
   rows.append(run_case(f'EX004-{i:02d}-{k}',s,a,v,sh,g,common+extra,grid,material))
 result=dict(ocp=version,scope='stock AP242DIS high-level STEP write/read; native geometry separately verified on a70; one run of all 56 original cases, no native file or byte or timing parity',rows=rows)
 (P/'exchange-solid-actual.json').write_text(json.dumps(result,indent=2))
 for fixture in ('EX003','EX004'):
  subset=[x for x in rows if x['case'].startswith(fixture)]
  print(fixture,len(subset),sum(x['bytes'] for x in subset),'max area',max(x['post']['area_error'] for x in subset),'max vol',max(x['post']['volume_error'] for x in subset))
if __name__=='__main__':main()
