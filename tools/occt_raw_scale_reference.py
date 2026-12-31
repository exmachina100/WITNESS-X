import json,math,OCP
from pathlib import Path
from OCP.gp import gp_Pnt,gp_Dir,gp_Ax2
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox,BRepPrimAPI_MakeCone,BRepPrimAPI_MakeCylinder
from OCP.BRepAlgoAPI import BRepAlgoAPI_Fuse,BRepAlgoAPI_Cut,BRepAlgoAPI_Common
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.TopExp import TopExp
from OCP.TopTools import TopTools_IndexedMapOfShape
from OCP.TopAbs import TopAbs_SOLID, TopAbs_SHELL,TopAbs_FACE,TopAbs_EDGE,TopAbs_VERTEX,TopAbs_WIRE

def metric(s):
 v,a=GProp_GProps(),GProp_GProps()
 BRepGProp.VolumeProperties_s(s,v,1e-10); BRepGProp.SurfaceProperties_s(s,a,1e-10)
 c=v.CentreOfMass();counts=[]
 for k in [TopAbs_SOLID,TopAbs_SHELL,TopAbs_FACE,TopAbs_EDGE,TopAbs_VERTEX]:
  m=TopTools_IndexedMapOfShape();TopExp.MapShapes_s(s,k,m);counts.append(m.Extent())
 fm=TopTools_IndexedMapOfShape();TopExp.MapShapes_s(s,TopAbs_FACE,fm)
 wire_counts=[]
 for i in range(1,fm.Extent()+1):
  wm=TopTools_IndexedMapOfShape();TopExp.MapShapes_s(fm.FindKey(i),TopAbs_WIRE,wm);wire_counts.append(wm.Extent())
 euler=sum(2-w for w in wire_counts)-counts[3]+counts[4]
 return dict(valid=BRepCheck_Analyzer(s).IsValid(),volume_mm3=v.Mass(),area_mm2=a.Mass(),centroid_mm=[c.X(),c.Y(),c.Z()],topology=counts,face_wire_counts=wire_counts,euler=euler,genus=counts[1]-euler//2)
def measure(box,foot,direction,radii,height,scale=1.):
 a=BRepPrimAPI_MakeBox(*(x*scale for x in box)).Shape()
 ax=gp_Ax2(gp_Pnt(*(x*scale for x in foot)),gp_Dir(*direction))
 rr=[x*scale for x in radii]
 b=(BRepPrimAPI_MakeCylinder(ax,rr[0],height*scale) if rr[0]==rr[1] else BRepPrimAPI_MakeCone(ax,*rr,height*scale)).Shape()
 result={'operands':[metric(a),metric(b)]}
 for n,op in [('Union',BRepAlgoAPI_Fuse),('Difference',BRepAlgoAPI_Cut),('Intersection',BRepAlgoAPI_Common)]:
  x=op(a,b);x.Build();assert x.IsDone(),n
  result[n]=metric(x.Shape())
  assert result[n]['valid']
 return result
def seeded_first_two(size):
 seed=0x9e3779b97f4a7c15
 mask=(1<<64)-1
 def rnd(a,b):
  nonlocal seed
  seed^=(seed<<13)&mask;seed^=seed>>7;seed^=(seed<<17)&mask;seed&=mask
  return a+(b-a)*(seed>>11)/(1<<53)
 for i in range(2):
  box=[size*rnd(20,300) for _ in range(3)]
  radius=size*rnd(2,60)
  foot=[rnd(0,x) for x in box]
  direction=[rnd(-1,1) for _ in range(3)]
  height=size*rnd(10,400)
  top=radius*rnd(.3,1.) if i%3==0 else radius
  yield (box,foot,direction,[radius,top],height)
def reference():
 # Standalone oblique frustum/box fixture.
 case=([237.84123778073993,79.00705297735499,154.29011799555127],[83.29164119493467,59.192601013833006,27.189312940032725],[-0.31902814782969835,-0.6037271872263001,-0.8151573497437281],[34.222957061221884,27.880957642674993],29.474751996463826)
 seeded=[]
 for size in [.1,1.,5.]:
  # First two standalone deterministic seeded synthetic fixtures.
  for index,geometry in enumerate(seeded_first_two(size)):
   seeded.append(dict(size=size,index=index,geometry=geometry,result=measure(*geometry)))
 return {'occt':OCP.__version__,'case':case,'size1':measure(*case,1.),'seeded':seeded}
def indexed(ref):
 rows={}
 for op,value in ref['size1'].items():
  if op!='operands':rows['any_way',1.,op]=value
 for row in ref['seeded']:
  for op,value in row['result'].items():
   if op!='operands':rows['seed'+str(row['index']),row['size'],op]=value
 assert len(rows)==21
 return rows
def check_reference(fresh,stored):
 a,b=indexed(fresh),indexed(stored)
 assert fresh['occt']==stored['occt'] and a.keys()==b.keys()
 for key,actual in a.items():
  expect=b[key]
  assert actual['valid'] and actual['topology']==expect['topology'],key
  assert actual['euler']==expect['euler'] and actual['genus']==expect['genus'],key
  for field in ('volume_mm3','area_mm2'):
   assert abs(actual[field]-expect[field])<=2e-8*max(abs(expect[field]),1.),(key,field)
  assert math.dist(actual['centroid_mm'],expect['centroid_mm'])<=1e-5,key
def compare_native(fresh,log):
 refs=indexed(fresh);actual={}
 for line in log.splitlines():
  if line.startswith('RAW_SCALE '):
   x=json.loads(line[len('RAW_SCALE '):]);key=x['case'],x['size'],x['operation'];assert key not in actual;actual[key]=x
 assert set(actual)==set(refs),(set(actual),set(refs))
 rows=[]
 for key,ref in refs.items():
  a=actual[key]
  assert a['shells']==ref['topology'][1] and a['euler']==ref['euler'] and a['genus']==ref['genus'],key
  v=abs(a['volume_mm3']-ref['volume_mm3']);area=abs(a['area_mm2']-ref['area_mm2']);c=math.dist(a['centroid_mm'],ref['centroid_mm'])
  assert v<=5e-8*max(abs(ref['volume_mm3']),1.),(key,v)
  assert area<=5e-8*max(abs(ref['area_mm2']),1.),(key,area)
  assert c<=1e-6 and a['max_edge_bound_mm']<=1e-6,(key,c,a['max_edge_bound_mm'])
  rows.append(dict(case=key[0],size=key[1],operation=key[2],native=a,occt=ref,volume_gap_mm3=v,area_gap_mm2=area,centroid_gap_mm=c))
 return dict(occt=fresh['occt'],raw_true_scale_cases=7,raw_operations=len(rows),results=rows)
if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser()
 p.add_argument('--check',type=Path)
 p.add_argument('--native-log',type=Path)
 args=p.parse_args();fresh=reference()
 if args.check:check_reference(fresh,json.loads(args.check.read_text()))
 print(json.dumps(compare_native(fresh,args.native_log.read_text()) if args.native_log else fresh,indent=2))
