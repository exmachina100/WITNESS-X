"""Fresh recovered OCCT stock WXPANEL P001/P003/N001 on unchanged original inputs.
Source definitions transcribed from frozen a70; no previous raw log reconstruction claim.
"""
import json,math,struct
from fractions import Fraction as F
from pathlib import Path
from OCP import __version__ as version
from OCP.Geom import Geom_BSplineCurve,Geom_BSplineSurface
from OCP.Geom2d import Geom2d_BSplineCurve
from OCP.GeomFill import GeomFill_BSplineCurves,GeomFill_FillingStyle
from OCP.Geom2dAPI import Geom2dAPI_InterCurveCurve
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge,BRepBuilderAPI_MakeWire,BRepBuilderAPI_MakeFace
from OCP.BRepClass import BRepClass_FaceClassifier
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepLib import BRepLib
from OCP.BRepAdaptor import BRepAdaptor_Curve2d,BRepAdaptor_Surface
from OCP.TColgp import TColgp_Array1OfPnt,TColgp_Array1OfPnt2d,TColgp_Array2OfPnt
from OCP.TColStd import TColStd_Array1OfReal,TColStd_Array1OfInteger,TColStd_Array2OfReal
from OCP.TopAbs import TopAbs_FACE,TopAbs_EDGE,TopAbs_WIRE,TopAbs_VERTEX,TopAbs_IN,TopAbs_OUT
from OCP.TopExp import TopExp
from OCP.TopTools import TopTools_IndexedMapOfShape
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt,gp_Pnt2d
GAP=1e-7;UV=1e-10
def array(v,cls):
 a=cls(1,len(v))
 for i,x in enumerate(v,1):a.SetValue(i,x)
 return a
def bit(x):return struct.pack(">d",x).hex()
def coords(p):return (p.X(),p.Y()) if not hasattr(p,"Z") else (p.X(),p.Y(),p.Z())
def sig(c):
 return dict(degree=c.Degree(),poles=[tuple(map(bit,coords(c.Pole(i)))) for i in range(1,c.NbPoles()+1)],weights=[bit(c.Weight(i)) for i in range(1,c.NbPoles()+1)],knots=[bit(c.Knot(i)) for i in range(1,c.NbKnots()+1)],mult=[c.Multiplicity(i) for i in range(1,c.NbKnots()+1)])
def ssig(s):
 return dict(degrees=[s.UDegree(),s.VDegree()],poles=[[tuple(map(bit,coords(s.Pole(i,j)))) for i in range(1,s.NbUPoles()+1)] for j in range(1,s.NbVPoles()+1)],weights=[[bit(s.Weight(i,j)) for i in range(1,s.NbUPoles()+1)] for j in range(1,s.NbVPoles()+1)],knots=[[bit(s.UKnot(i)) for i in range(1,s.NbUKnots()+1)],[bit(s.VKnot(i)) for i in range(1,s.NbVKnots()+1)]],mult=[[s.UMultiplicity(i) for i in range(1,s.NbUKnots()+1)],[s.VMultiplicity(i) for i in range(1,s.NbVKnots()+1)]])
def c3(p,w,domain,d):
 return Geom_BSplineCurve(array([gp_Pnt(*x) for x in p],TColgp_Array1OfPnt),array(w,TColStd_Array1OfReal),array(domain,TColStd_Array1OfReal),array([d+1]*2,TColStd_Array1OfInteger),d,False)
def c2(p,w,domain,d):
 return Geom2d_BSplineCurve(array([gp_Pnt2d(*x) for x in p],TColgp_Array1OfPnt2d),array(w,TColStd_Array1OfReal),array(domain,TColStd_Array1OfReal),array([d+1]*2,TColStd_Array1OfInteger),d,False)
def surf(p,w,d,dom):
 nv,nu=len(p),len(p[0]);pp=TColgp_Array2OfPnt(1,nu,1,nv);ww=TColStd_Array2OfReal(1,nu,1,nv)
 for j,row in enumerate(p,1):
  for i,q in enumerate(row,1):pp.SetValue(i,j,gp_Pnt(*map(float,q)));ww.SetValue(i,j,float(w[j-1][i-1]))
 return Geom_BSplineSurface(pp,ww,array(dom[0],TColStd_Array1OfReal),array(dom[1],TColStd_Array1OfReal),array([d[0]+1]*2,TColStd_Array1OfInteger),array([d[1]+1]*2,TColStd_Array1OfInteger),*d,False,False)
def valid(f,exact=True):return bool(BRepCheck_Analyzer(f,True,False,exact).IsValid())
def elements(f,k):
 m=TopTools_IndexedMapOfShape();TopExp.MapShapes_s(f,k,m);return [m.FindKey(i) for i in range(1,m.Extent()+1)]
def wire(s,curves,domain):
 w=BRepBuilderAPI_MakeWire()
 for c in curves:
  e=BRepBuilderAPI_MakeEdge(c,s,*domain);assert e.IsDone();w.Add(e.Edge())
 assert w.IsDone();return w.Wire()
def make_face(s,outer,hole=None):
 m=BRepBuilderAPI_MakeFace(s,outer,True);assert m.IsDone()
 if hole is not None:m.Add(TopoDS.Wire_s(hole.Reversed()))
 done=m.IsDone();assert done
 f=m.Face();raw=dict(constructed=not f.IsNull(),immediate_valid=valid(f,False))
 raw["BuildCurves3d"]=bool(BRepLib.BuildCurves3d_s(f,GAP));BRepLib.SameParameter_s(f,GAP,False)
 raw["validated_BRepCheck"]=valid(f,False);raw["validated_BRepCheck_exact"]=valid(f,True)
 return f,raw
def hood():
 def edge(uf,vf):
  p=[]
  for i in range(3):
   u=i/2 if uf is None else uf;v=i/2 if vf is None else vf
   cu=120*u*(1-u) if uf is not None else 60. if i==1 else 0.
   cv=90*v*(1-v) if vf is not None else 45. if i==1 else 0.
   p.append((1500*u,1050*v,cu+cv+18*u*v))
  return c3(p,[1.]*3,(3.,7.) if uf is not None else (-2.,4.),2)
 e=[edge(None,0.),edge(None,1.),edge(0.,None),edge(1.,None)]
 original=[sig(c) for c in e];result=[]
 for style in ("GeomFill_StretchStyle","GeomFill_CoonsStyle"):
  r=dict(style=style,original_curves=original,scope="stock four-curve fill")
  try:s=GeomFill_BSplineCurves(e[0],e[3],e[1],e[2],getattr(GeomFill_FillingStyle,style)).Surface()
  except Exception as exc:
   r.update(observed="refuse",error=type(exc).__name__+": "+str(exc));result.append(r);continue
  assert s.Bounds()==(-2.,4.,3.,7.)
  rows=[]
  for j in range(17):
   for i in range(17):
    u,v=i/16,j/16;expected=(1500*u,1050*v,120*u*(1-u)+90*v*(1-v)+18*u*v);p=coords(s.Value(-2+6*u,3+4*v))
    rows.append(dict(uv=(u,v),actual=p,expected=expected,gap=math.dist(p,expected),edge=i in(0,16) or j in(0,16)))
  assert s.UDegree()==s.VDegree()==2 and all(s.Weight(i+1,j+1)==1 and coords(s.Pole(i+1,j+1))[:2]==(750*i,525*j) for i in range(3) for j in range(3))
  f=BRepBuilderAPI_MakeFace(s,GAP);assert f.IsDone() and valid(f.Face())
  m=[max(x["gap"] for x in rows),max(x["gap"] for x in rows if x["edge"]),abs(s.Value(1.,5.).Z()-57)]
  r.update(observed="accept" if max(m)<=GAP else "failed",metrics=m,stations=rows,projected_normal_lower=65625.,surface=ssig(s),exact_BRepCheck=True);result.append(r)
 assert [sig(c) for c in e]==original
 return result
def curves(center,r):
 pts=[(center[0]+r[0]*x,center[1]+r[1]*y) for x,y in [(1.,0.),(0.,1.),(-1.,0.),(0.,-1.)]]
 return [c2([a,(a[0]+b[0]-center[0],a[1]+b[1]-center[1]),b],[1.,math.sqrt(.5),1.],(2.,5.),2) for a,b in zip(pts,pts[1:]+pts[:1])]
def ellipse(p,c,r):return abs(((p[0]-c[0])/r[0])**2+((p[1]-c[1])/r[1])**2-1.)
def aperture(bad):
 p=[[(1200*i/2,700*j/2,(60 if i==2 else 0)+(40 if j==2 else 0)+30*(i/2)*(j/2)) for i in range(3)] for j in range(3)]
 s=surf(p,[[1.]*3 for _ in range(3)],(2,2),((0.,1.),(0.,1.)))
 orig=ssig(s);center=(.8,.5) if bad else (.5,.42);r=(.19,.25)
 a=curves((.5,.5),(.46,.45));b=curves(center,r);ins=[sig(c) for c in a+b]
 f,raw=make_face(s,wire(s,a,(2.,5.)),wire(s,b,(2.,5.)))
 info=dict(fixture="N001" if bad else "P003",raw=raw,original_surface=orig,original_pcurves=ins,
   inventory={n:len(elements(f,k)) for n,k in [("faces",TopAbs_FACE),("wires",TopAbs_WIRE),("edges",TopAbs_EDGE),("vertices",TopAbs_VERTEX)]})
 assert ssig(s)==orig and [sig(c) for c in a+b]==ins
 if bad:
  hits=[]
  for c in a:
   for d in b:
    inter=Geom2dAPI_InterCurveCurve(c,d,UV);assert not inter.NbSegments()
    for i in range(1,inter.NbPoints()+1):
     q=coords(inter.Point(i));assert max(ellipse(q,(.5,.5),(.46,.45)),ellipse(q,center,r))<=UV;hits.append(q)
  # exact original right and left UV endpoints inside/outside outer conic
  def rv(q):
   x,y=map(F.from_float,q);cx,cy=map(F.from_float,(.5,.5));rx,ry=map(F.from_float,(.46,.45));return ((x-cx)/rx)**2+((y-cy)/ry)**2
  assert rv(coords(b[0].Pole(1)))>1 and rv(coords(b[2].Pole(1)))<1
  assert len(hits)==2 and not raw["validated_BRepCheck"] and not raw["validated_BRepCheck_exact"]
  info.update(validated="refuse",crossings=hits,invalid_geometry_accepted=0)
  return info
 assert ssig(BRepAdaptor_Surface(f,False).BSpline())==orig
 assert raw["validated_BRepCheck"] and raw["validated_BRepCheck_exact"] and raw["BuildCurves3d"]
 labels={str(sig(c)):i for i,c in enumerate(a+b)};found=set();rows=[]
 for e in elements(f,TopAbs_EDGE):
  c=BRepAdaptor_Curve2d(TopoDS.Edge_s(e),f);i=labels[str(sig(c.BSpline()))];assert i not in found;found.add(i)
  assert (c.FirstParameter(),c.LastParameter())==(2.,5.)
  if i<4:continue
  for k in range(25):
   t=2+3*k/24;u,v=coords(c.Value(t));expected=(1200*u,700*v,60*u*u+40*v*v+30*u*v);actual=coords(BRepAdaptor_Surface(f,False).Value(u,v))
   rows.append(dict(arc=i-4,t=t,uv=(u,v),actual=actual,expected=expected,gap=math.dist(actual,expected),ellipse_error=ellipse((u,v),center,r)))
 assert found==set(range(8)) and len(rows)==100
 checks=[]
 for uv,expect in [((.5,.42),TopAbs_OUT),((.75,.5),TopAbs_IN),((.99,.99),TopAbs_OUT)]:
  got=BRepClass_FaceClassifier(f,gp_Pnt2d(*uv),UV).State();assert got==expect;checks.append((uv,got.name))
 assert max(x["gap"] for x in rows)<=GAP and max(x["ellipse_error"] for x in rows)<=UV
 info.update(validated="accept",stations=rows,classifications=checks,max_lift=max(x["gap"] for x in rows),max_ellipse=max(x["ellipse_error"] for x in rows),all_original_pcurves_retained=True)
 return info
if __name__=="__main__":
 r=dict(ocp_version=version,scope="fresh recovered independent actual stock operations; earlier native raw logs lost",P001=hood(),P003=aperture(False),N001=aperture(True))
 Path(__file__).with_name("panel-stock-actual.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
 print("P001",[{"style":x["style"],"observed":x["observed"],"metrics":x.get("metrics"),"error":x.get("error")} for x in r["P001"]])
 print("P003",r["P003"]["max_lift"],r["P003"]["max_ellipse"],r["P003"]["inventory"])
 print("N001",r["N001"]["raw"],r["N001"]["crossings"])
