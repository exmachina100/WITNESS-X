#!/usr/bin/env python3
"""Independent actual OCCT cap topology, membership and native stored conic proof.

Input is the checked-in public independently generated two-semicircle block
and actual native round-trip binary64 control records, never a private input.
"""
import json, math, pathlib, re, sys
from fractions import Fraction as F
import OCP
from OCP.BRepAdaptor import BRepAdaptor_Surface, BRepAdaptor_Curve
from OCP.BRepClass import BRepClass_FaceClassifier
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.GeomAbs import GeomAbs_Plane, GeomAbs_Circle, GeomAbs_Line
from OCP.STEPControl import STEPControl_Reader
from OCP.IFSelect import IFSelect_RetDone
from OCP.TopAbs import TopAbs_FACE, TopAbs_EDGE, TopAbs_REVERSED, TopAbs_IN, TopAbs_OUT, TopAbs_ON
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt
fixture=pathlib.Path(sys.argv[1]);log=pathlib.Path(sys.argv[2]).read_text()
reader=STEPControl_Reader();assert reader.ReadFile(str(fixture))==IFSelect_RetDone;reader.TransferRoots();shape=reader.OneShape();assert BRepCheck_Analyzer(shape,True).IsValid()
faces={};e=TopExp_Explorer(shape,TopAbs_FACE)
while e.More():
 face=TopoDS.Face_s(e.Current());e.Next();surface=BRepAdaptor_Surface(face)
 if surface.GetType()!=GeomAbs_Plane:continue
 plane=surface.Plane();axis=plane.Axis().Direction();z=plane.Location().Z()
 if abs(axis.Z())!=1 or z not in (0.,13.):continue
 fid=88 if z==13. else 156; assert fid not in faces
 orient=-1 if face.Orientation()==TopAbs_REVERSED else 1
 assert axis.Z()*orient==(1 if fid==88 else -1)
 prop=GProp_GProps();BRepGProp.SurfaceProperties_s(face,prop);area=prop.Mass();assert abs(area-(2193-49*math.pi))<=1e-8
 arcs=0;lines=0;ee=TopExp_Explorer(face,TopAbs_EDGE)
 while ee.More():
  edge=TopoDS.Edge_s(ee.Current());ee.Next();curve=BRepAdaptor_Curve(edge)
  if curve.GetType()==GeomAbs_Circle:
   c=curve.Circle();p=c.Location();assert abs(c.Radius()-7)<=1e-8 and abs(curve.LastParameter()-curve.FirstParameter()-math.pi)<=1e-8;assert abs(p.X()-23)<=1e-8 and abs(p.Y()-19)<=1e-8 and abs(p.Z()-z)<=1e-8;arcs+=1
  elif curve.GetType()==GeomAbs_Line:lines+=1
  else:raise AssertionError('unexpected actual OCCT cap boundary')
 assert (arcs,lines)==(2,4);faces[fid]=(face,z,area,orient*axis.Z())
assert len(faces)==2
rows=[json.loads(x.split('CIRCULAR_PLANAR_ARC ',1)[1]) for x in log.splitlines() if 'CIRCULAR_PLANAR_ARC ' in x]
classes=[json.loads(x.split('CIRCULAR_PLANAR_CLASS ',1)[1]) for x in log.splitlines() if 'CIRCULAR_PLANAR_CLASS ' in x]
assert len(rows)==16 and len(classes)==200,(len(rows),len(classes))
actual={TopAbs_IN:1,TopAbs_ON:0,TopAbs_OUT:-1}
for c in classes:
 face,z,*_=faces[c['face']];uv=c['uv'];occt=BRepClass_FaceClassifier(face,gp_Pnt(*uv,z),1e-8).State();assert actual[occt]==c['class'],c
# Exact actual STEP ID traversal, independently parsed from the public text.
entities={int(i):v for i,v in re.findall(r'#(\d+)\s*=\s*([^;]+);',fixture.read_text(),re.S)}
def refs(i):return [int(x) for x in re.findall(r'#(\d+)',entities[i])]
def point(v):return tuple(map(float,re.search(r"\(\s*([-+\d.Ee]+),\s*([-+\d.Ee]+),\s*([-+\d.Ee]+)\)",entities[refs(v)[0]]).groups()))
def f(x):return F.from_float(float(x))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
worst=F(0);conics=0;line_spans=0
for fid in (88,156):
 face,z,*_=faces[fid]
 for ring in (0,1):
  aa=sorted((x for x in rows if x['face']==fid and x['ring']==ring),key=lambda x:x['arc']);assert len(aa)==4
  assert aa[0]['poles'][0]==aa[-1]['poles'][-1]
  for a,b in zip(aa,aa[1:]):assert a['poles'][-1]==b['poles'][0]
  for a in aa:
   assert refs(a['oriented'])[0]==a['source'];loop=refs(a['bound'])[0];assert a['oriented'] in refs(loop)
   raw=entities[a['oriented']].endswith('.T.)');bound_forward=entities[a['bound']].endswith('.T.)')
   assert a['face_forward']==(raw==bound_forward)
   span=a['span'];assert (span[1]>span[0])==(raw==bound_forward if fid==88 else raw!=bound_forward)
   p=[list(map(f,q)) for q in a['poles']];w=list(map(f,a['weights']));assert min(w)>0
   if ring==0:
    assert len(p)==2 and w==[1,1];v0,v1,*_=refs(a['source']);want=[point(v0),point(v1)];want=[x[:2] for x in want]
    if span[0]>span[1]:want.reverse()
    assert [tuple(map(float,v)) for v in p]==want;line_spans+=1
   else:
    assert len(p)==3;h=[[w[i]*(p[i][0]-23),w[i]*(p[i][1]-19)] for i in range(3)];q=[]
    for m in range(5):q.append(sum(F(math.comb(2,i)*math.comb(2,m-i),math.comb(4,m))*(dot(h[i],h[m-i])-49*w[i]*w[m-i]) for i in range(3) if 0<=m-i<3))
    bound=max(map(abs,q))/(min(w)**2*7);assert bound<=F(1,100000000);worst=max(worst,bound)
    for i,j in [(0,1),(0,2),(1,2)]:assert h[i][0]*h[j][1]-h[i][1]*h[j][0]<0
    conics+=1
  if ring==1:
   for a,b in zip(aa[::2],aa[1::2]):
    assert a['source']==b['source'] and a['span'][1]==b['span'][0] and {a['span'][0],b['span'][1]}=={0.,1.}
    v0,v1,*_=refs(a['source']);want=[point(v0),point(v1)]
    if a['span'][0]>b['span'][1]:want.reverse()
    assert [tuple(a['poles'][0]),tuple(b['poles'][-1])]==[v[:2] for v in want]
assert conics==8 and line_spans==8
print(json.dumps({'provider_version':OCP.__version__,'actual_caps':[{'face':fid,'z_mm':v[1],'area_mm2':v[2],'outward_normal_z':v[3]} for fid,v in sorted(faces.items())],'native_arc_records':len(rows),'exact_line_spans':line_spans,'exact_fraction_circle_spans':conics,'actual_occt_membership_comparisons':len(classes),'max_exact_radial_locus_bound_mm':float(worst),'analytic_area_mm2':2193-49*math.pi}))
