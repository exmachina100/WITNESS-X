#!/usr/bin/env python3
"""Actual independent OCCT two/three-hole caps and exact Fraction native spans.

Only checked-in invented public fixtures and actual native control records.
"""
import json,math,pathlib,re,sys
from fractions import Fraction as F
import OCP
from OCP.BRepAdaptor import BRepAdaptor_Surface,BRepAdaptor_Curve
from OCP.BRepClass import BRepClass_FaceClassifier
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.GeomAbs import GeomAbs_Plane,GeomAbs_Circle,GeomAbs_Line
from OCP.STEPControl import STEPControl_Reader,STEPControl_Writer,STEPControl_AsIs
from OCP.IFSelect import IFSelect_RetDone
from OCP.Interface import Interface_Static
from OCP.TopAbs import TopAbs_FACE,TopAbs_EDGE,TopAbs_REVERSED,TopAbs_IN,TopAbs_OUT,TopAbs_ON,TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt,gp_Circ,gp_Ax2,gp_Dir,gp_Vec
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge,BRepBuilderAPI_MakeWire,BRepBuilderAPI_MakeFace
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox,BRepPrimAPI_MakePrism
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
holes=[(18,18,6),(45,37,8),(72,19,5)]
def generate(path,n):
 shape=BRepPrimAPI_MakeBox(90,63,13).Shape()
 for x,y,r in holes[:n]:
  c=gp_Circ(gp_Ax2(gp_Pnt(x,y,-4),gp_Dir(0,0,1)),r);a=BRepBuilderAPI_MakeEdge(c,0,math.pi).Edge();b=BRepBuilderAPI_MakeEdge(c,math.pi,2*math.pi).Edge();w=BRepBuilderAPI_MakeWire(a,b);assert w.IsDone();f=BRepBuilderAPI_MakeFace(w.Wire());assert f.IsDone();tool=BRepPrimAPI_MakePrism(f.Face(),gp_Vec(0,0,22)).Shape();cut=BRepAlgoAPI_Cut(shape,tool);assert cut.IsDone();shape=cut.Shape();assert BRepCheck_Analyzer(shape,True).IsValid()
 writer=STEPControl_Writer();assert Interface_Static.SetIVal_s('write.surfacecurve.mode',0);assert writer.Transfer(shape,STEPControl_AsIs)==IFSelect_RetDone;assert writer.Write(str(path))==IFSelect_RetDone
if len(sys.argv)>1 and sys.argv[1]=='--generate':generate(pathlib.Path(sys.argv[2]),int(sys.argv[3]));sys.exit(0)
fixtures={2:pathlib.Path(sys.argv[1]),3:pathlib.Path(sys.argv[2])};log=pathlib.Path(sys.argv[3]).read_text()
rows=[json.loads(x.split('MULTI_CIRCULAR_ARC ',1)[1]) for x in log.splitlines() if 'MULTI_CIRCULAR_ARC ' in x];classes=[json.loads(x.split('MULTI_CIRCULAR_CLASS ',1)[1]) for x in log.splitlines() if 'MULTI_CIRCULAR_CLASS ' in x]
assert len(rows)==56 and len(classes)==396,(len(rows),len(classes))
actual={TopAbs_IN:1,TopAbs_ON:0,TopAbs_OUT:-1};faces={};solid_reports=[];pair_proofs=0;worst=F(0);conics=0;line_spans=0

def f(x):return F.from_float(float(x))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
for n,fixture in fixtures.items():
 reader=STEPControl_Reader();assert reader.ReadFile(str(fixture))==IFSelect_RetDone;reader.TransferRoots();shape=reader.OneShape();assert BRepCheck_Analyzer(shape,True).IsValid();exp=TopExp_Explorer(shape,TopAbs_SOLID);cnt=0
 while exp.More():cnt+=1;exp.Next()
 assert cnt==1;v,s=GProp_GProps(),GProp_GProps();BRepGProp.VolumeProperties_s(shape,v);BRepGProp.SurfaceProperties_s(shape,s)
 ev=90*63*13-math.pi*sum(r*r for x,y,r in holes[:n])*13;ea=2*(90*63+90*13+63*13)-2*math.pi*sum(r*r for x,y,r in holes[:n])+2*math.pi*sum(r*13 for x,y,r in holes[:n]);assert abs(v.Mass()-ev)<1e-6 and abs(s.Mass()-ea)<1e-6;solid_reports.append({'n':n,'solids':cnt,'volume_mm3':v.Mass(),'area_mm2':s.Mass(),'analytic_volume_mm3':ev,'analytic_area_mm2':ea})
 e=TopExp_Explorer(shape,TopAbs_FACE);bottom=176 if n==2 else 196
 while e.More():
  face=TopoDS.Face_s(e.Current());e.Next();surface=BRepAdaptor_Surface(face)
  if surface.GetType()!=GeomAbs_Plane:continue
  plane=surface.Plane();axis=plane.Axis().Direction();z=plane.Location().Z()
  if abs(axis.Z())!=1 or z not in (0.,13.):continue
  fid=88 if z==13. else bottom;assert (n,fid) not in faces
  orient=-1 if face.Orientation()==TopAbs_REVERSED else 1;assert axis.Z()*orient==(1 if fid==88 else -1)
  prop=GProp_GProps();BRepGProp.SurfaceProperties_s(face,prop);area=prop.Mass();assert abs(area-(90*63-math.pi*sum(r*r for x,y,r in holes[:n])))<=1e-8
  arcs=[];lines=0;ee=TopExp_Explorer(face,TopAbs_EDGE)
  while ee.More():
   edge=TopoDS.Edge_s(ee.Current());ee.Next();curve=BRepAdaptor_Curve(edge)
   if curve.GetType()==GeomAbs_Circle:
    c=curve.Circle();p=c.Location();assert abs(curve.LastParameter()-curve.FirstParameter()-math.pi)<=1e-8;assert abs(p.Z()-z)<=1e-8;arcs.append((p.X(),p.Y(),c.Radius()))
   elif curve.GetType()==GeomAbs_Line:lines+=1
   else:raise AssertionError('unexpected actual OCCT cap boundary')
  assert lines==4 and sorted(arcs)==sorted(holes[:n]*2);faces[n,fid]=(face,z,area,axis.Z()*orient)
 assert (n,88) in faces and (n,bottom) in faces
 entities={int(i):v for i,v in re.findall(r'#(\d+)\s*=\s*([^;]+);',fixture.read_text(),re.S)}
 def refs(i):return [int(x) for x in re.findall(r'#(\d+)',entities[i])]
 def coords(v):return tuple(map(float,re.search(r"\(\s*([-+\d.Ee]+),\s*([-+\d.Ee]+),\s*([-+\d.Ee]+)\)",entities[v]).groups()))
 def point(v):return coords(refs(v)[0])
 for fid in (88,bottom):
  for ring in range(n+1):
   aa=sorted((x for x in rows if (x['n'],x['face'],x['ring'])==(n,fid,ring)),key=lambda x:x['arc']);assert len(aa)==4
   assert aa[0]['poles'][0]==aa[-1]['poles'][-1]
   for a,b in zip(aa,aa[1:]):assert a['poles'][-1]==b['poles'][0]
   for a in aa:
    assert refs(a['oriented'])[0]==a['source'];loop=refs(a['bound'])[0];assert a['oriented'] in refs(loop)
    raw=entities[a['oriented']].endswith('.T.)');bound_forward=entities[a['bound']].endswith('.T.)');assert a['face_forward']==(raw==bound_forward)
    span=a['span'];assert (span[1]>span[0])==(raw==bound_forward if fid==88 else raw!=bound_forward)
    p=[list(map(f,q)) for q in a['poles']];w=list(map(f,a['weights']));assert min(w)>0
    if ring==0:
     assert len(p)==2 and w==[1,1];v0,v1,*_=refs(a['source']);want=[point(v0)[:2],point(v1)[:2]]
     if span[0]>span[1]:want.reverse()
     assert [tuple(map(float,v)) for v in p]==want;line_spans+=1
    else:
     cid=refs(a['source'])[2];assert entities[cid].startswith('CIRCLE(');placement=refs(cid)[0];cx,cy,z=coords(refs(placement)[0]);r=float(re.search(r',\s*([-+\d.Ee]+)\)$',entities[cid]).group(1));assert (cx,cy,r) in holes[:n] and z==faces[n,fid][1];cx,cy,r=map(f,(cx,cy,r));assert len(p)==3;h=[[w[i]*(p[i][0]-cx),w[i]*(p[i][1]-cy)] for i in range(3)];coef=[]
     for m in range(5):coef.append(sum(F(math.comb(2,i)*math.comb(2,m-i),math.comb(4,m))*(dot(h[i],h[m-i])-r*r*w[i]*w[m-i]) for i in range(3) if 0<=m-i<3))
     bound=max(map(abs,coef))/(min(w)**2*r);assert bound<=F(1,100000000);worst=max(worst,bound)
     for i,j in [(0,1),(0,2),(1,2)]:assert h[i][0]*h[j][1]-h[i][1]*h[j][0]<0
     conics+=1
   if ring>0:
    for a,b in zip(aa[::2],aa[1::2]):
     assert a['source']==b['source'] and a['span'][1]==b['span'][0] and {a['span'][0],b['span'][1]}=={0.,1.}
     v0,v1,*_=refs(a['source']);want=[point(v0),point(v1)]
     if a['span'][0]>b['span'][1]:want.reverse()
     assert [tuple(a['poles'][0]),tuple(b['poles'][-1])]==[v[:2] for v in want]
  for i,(ax,ay,ar) in enumerate(holes[:n]):
   for bx,by,br in holes[:i]:assert (ax-bx)**2+(ay-by)**2>(F(ar+br)+F(2,100000000))**2;pair_proofs+=1
for c in classes:
 face,z,*_=faces[c['n'],c['face']];uv=c['uv'];occt=BRepClass_FaceClassifier(face,gp_Pnt(*uv,z),1e-8).State();assert actual[occt]==c['class'],c
assert conics==40 and line_spans==16 and pair_proofs==8
# Independent exact margins of the native negative and positive pair controls.
margin_cases=[]
for label,x,y,accept in [('nested',18.,18.,False),('intersecting',31.5,18.,False),('tangent',32.,18.,False),('sub_margin',32.+2.**-27,18.,False),('above_margin',32.+2.**-24,18.,True),('diagonal_control_boxes_overlap',29.,29.,True)]:
 margin=(f(x)-18)**2+(f(y)-18)**2-(F(14)+F(2,100000000))**2
 assert (margin>0)==accept; margin_cases.append({'label':label,'exact_squared_margin_mm2':str(margin),'strict_geometric_separation':accept})
print(json.dumps({'exact_pair_adversaries':margin_cases,'provider_version' :OCP.__version__,'actual_solids':solid_reports,'actual_caps':[{'n':n,'face':fid,'z_mm':a[1],'area_mm2':a[2],'outward_normal_z':a[3]} for (n,fid),a in sorted(faces.items())],'native_arc_records':len(rows),'exact_line_spans':line_spans,'exact_fraction_circle_spans':conics,'exact_pair_separation_proofs':pair_proofs,'actual_occt_membership_comparisons':len(classes),'max_exact_radial_locus_bound_mm':float(worst)}))
