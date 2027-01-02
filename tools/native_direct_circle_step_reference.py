import math,pathlib,sys,json
from OCP.gp import gp_Pnt,gp_Ax2,gp_Dir,gp_Circ,gp_Vec
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge,BRepBuilderAPI_MakeWire,BRepBuilderAPI_MakeFace
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox,BRepPrimAPI_MakePrism
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.STEPControl import STEPControl_Writer,STEPControl_AsIs,STEPControl_Reader
from OCP.Interface import Interface_Static
from OCP.IFSelect import IFSelect_RetDone
from OCP.TopAbs import TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
p=pathlib.Path(sys.argv[1]); c=gp_Circ(gp_Ax2(gp_Pnt(23,19,-4),gp_Dir(0,0,1)),7)
a=BRepBuilderAPI_MakeEdge(c,0,math.pi).Edge(); b=BRepBuilderAPI_MakeEdge(c,math.pi,2*math.pi).Edge()
w=BRepBuilderAPI_MakeWire(a,b); assert w.IsDone(); f=BRepBuilderAPI_MakeFace(w.Wire()); assert f.IsDone(); tool=BRepPrimAPI_MakePrism(f.Face(),gp_Vec(0,0,22)).Shape()
stock=BRepPrimAPI_MakeBox(51,43,13).Shape(); cut=BRepAlgoAPI_Cut(stock,tool); assert cut.IsDone(); shape=cut.Shape(); assert BRepCheck_Analyzer(shape,True).IsValid()
if not p.exists():
 writer=STEPControl_Writer(); assert Interface_Static.SetIVal_s('write.surfacecurve.mode',0); assert writer.Transfer(shape,STEPControl_AsIs)==IFSelect_RetDone; assert writer.Write(str(p))==IFSelect_RetDone
reader=STEPControl_Reader(); assert reader.ReadFile(str(p))==IFSelect_RetDone; reader.TransferRoots(); sh=reader.OneShape(); assert BRepCheck_Analyzer(sh,True).IsValid(); e=TopExp_Explorer(sh,TopAbs_SOLID); n=0
while e.More():n+=1;e.Next()
assert n==1; v,s=GProp_GProps(),GProp_GProps(); BRepGProp.VolumeProperties_s(sh,v); BRepGProp.SurfaceProperties_s(sh,s)
expected_v=51*43*13-math.pi*7**2*13;expected_a=2*(51*43+51*13+43*13)-2*math.pi*7**2+2*math.pi*7*13
assert abs(v.Mass()-expected_v)<1e-6 and abs(s.Mass()-expected_a)<1e-6
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.GeomAbs import GeomAbs_Circle
from OCP.TopAbs import TopAbs_EDGE
from OCP.TopTools import TopTools_IndexedMapOfShape
from OCP.TopExp import TopExp
from OCP.TopoDS import TopoDS
edges=TopTools_IndexedMapOfShape();TopExp.MapShapes_s(sh,TopAbs_EDGE,edges)
semicircles=[]
for k in range(1,edges.Extent()+1):
 edge=TopoDS.Edge_s(edges.FindKey(k)); a=BRepAdaptor_Curve(edge)
 if a.GetType()!=GeomAbs_Circle: continue
 circle=a.Circle(); span=a.LastParameter()-a.FirstParameter(); center=circle.Location()
 assert abs(circle.Radius()-7)<1e-8 and abs(span-math.pi)<1e-8
 assert abs(center.X()-23)<1e-8 and abs(center.Y()-19)<1e-8 and (abs(center.Z())<1e-8 or abs(center.Z()-13)<1e-8)
 semicircles.append({'radius_mm':circle.Radius(),'span_rad':span,'center':[center.X(),center.Y(),center.Z()]})
assert len(semicircles)==4
print(json.dumps({'semicircles':semicircles,'solid_count':n,'valid':True,'volume_mm3':v.Mass(),'area_mm2':s.Mass(),'analytic_volume_mm3':expected_v,'analytic_area_mm2':expected_a}))

# Independent exact Fraction arithmetic over actual native stored control
# bits (not Rust's interval implementation), and ordinary Cartesian
# Bernstein evaluation conditioning adversary on a mathematically exact
# translated quarter circle.
if len(sys.argv)>2:
 from fractions import Fraction as F
 import re
 def f(x): return F.from_float(float(x))
 def dot(a,b): return sum(x*y for x,y in zip(a,b))
 def cross(a,b): return [a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3)]
 rows=[json.loads(line.split('DIRECT_CIRCLE_PROOF ',1)[1]) for line in pathlib.Path(sys.argv[2]).read_text().splitlines() if 'DIRECT_CIRCLE_PROOF ' in line]
 assert len(rows)==11, len(rows)
 worst=F(0); nspan=0
 for row in rows:
  co=list(map(f,row['center'])); z=list(map(f,row['normal'])); r=f(row['radius']); w=list(map(f,row['weights'])); p=[list(map(f,q)) for q in row['poles']]; assert len(p)==len(w) and len(p)%2==1
  for k in range(0,len(w)-2,2):
   q=w[k:k+3]; h=[[q[i]*(x-y) for x,y in zip(p[k+i],co)] for i in range(3)]; mn=min(q); assert mn>0
   coef=[sum(F(math.comb(2,i)*math.comb(2,m-i),math.comb(4,m))*(dot(h[i],h[m-i])-r*r*q[i]*q[m-i]) for i in range(3) if 0<=m-i<3) for m in range(5)]
   radial=max(map(abs,coef))/(mn*mn*r); plane=max(abs(dot(v,z)) for v in h)/(mn*max(map(abs,z)))
   bound=radial+2*plane; assert bound<=F(1,100000000); worst=max(worst,bound)
   for i,j in [(0,1),(0,2),(1,2)]:assert dot(cross(h[i],h[j]),z)*(1 if row['positive'] else -1)>0
   nspan+=1
 def ordinary(c):
  w=math.sqrt(.5); gap=0.
  for k in range(1025):
   t=k/1024; b=[(1-t)**2,2*t*(1-t),t*t]; d=b[0]+b[1]*w+b[2]
   x=(b[0]*(c+5)+b[1]*w*(c+5)+b[2]*c)/d; y=(b[1]*w*5+b[2]*5)/d
   gap=max(gap,abs(math.hypot(x-c,y)-5))
  return gap
 gaps={str(c):ordinary(c) for c in [700000.,710000.,1e8,1e9]}
 assert gaps['700000.0']<1e-8 and gaps['1000000000.0']>1e-8
 print(json.dumps({'actual_native_control_rows':len(rows),'exact_fraction_span_proofs':nspan,'worst_stored_locus_bound_mm':float(worst),'ordinary_bernstein_cartesian_radius_gap_mm':gaps,'conditioning_scope_limit_mm':1e-8/(64*2**-52)}))
