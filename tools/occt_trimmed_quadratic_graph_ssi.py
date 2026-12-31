"""Independent actual OCCT section of the same original graph and rectangle trims."""
import json,math,sys
import OCP
from OCP.BRepAlgoAPI import BRepAlgoAPI_Section
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace,BRepBuilderAPI_MakeWire,BRepBuilderAPI_MakeEdge
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepLib import BRepLib
from OCP.Geom import Geom_BSplineSurface
from OCP.Geom2d import Geom2d_BezierCurve
from OCP.GeomAbs import GeomAbs_C2
from OCP.TColgp import TColgp_Array2OfPnt,TColgp_Array1OfPnt2d
from OCP.TColStd import TColStd_Array1OfReal,TColStd_Array1OfInteger
from OCP.TopAbs import TopAbs_EDGE,TopAbs_VERTEX
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt,gp_Pnt2d

def axis(bounds):
 k=TColStd_Array1OfReal(1,2);m=TColStd_Array1OfInteger(1,2)
 for i,x in enumerate(bounds,1):k.SetValue(i,x);m.SetValue(i,3)
 return k,m
def face(radius,bside,outer,holes=(),rational=False):
 domain=([10.,14.],[-5.,-1.]) if bside else (([-2.,1.] if rational else [-2.,2.]),[4.,8.])
 q=[.25,-.25,.25];p=TColgp_Array2OfPnt(1,3,1,3)
 for j in range(3):
  for i in range(3):
   xyz=[1-j/2,i/2,0] if bside else [i/2,j/2,q[i]+q[j]-radius**2]
   p.SetValue(i+1,j+1,gp_Pnt(*xyz))
 ku,mu=axis(domain[0]);kv,mv=axis(domain[1])
 surf=Geom_BSplineSurface(p,ku,kv,mu,mv,2,2)
 def native(b):
  return [[domain[k][0]+(domain[k][1]-domain[k][0])*x for x in b[k]] for k in range(2)]
 box=[[-1.,.625],[4.5,7.5]] if rational and not bside else native(outer)
 mk=BRepBuilderAPI_MakeFace(surf,*box[0],*box[1],1e-9)
 for hole in holes:
  h=native(hole)
  points=[[h[0][0],h[1][0]],[h[0][0],h[1][1]],[h[0][1],h[1][1]],[h[0][1],h[1][0]]]
  w=BRepBuilderAPI_MakeWire()
  for i,u in enumerate(points):
   pts=TColgp_Array1OfPnt2d(1,2);pts.SetValue(1,gp_Pnt2d(*u));pts.SetValue(2,gp_Pnt2d(*points[(i+1)%4]))
   w.Add(BRepBuilderAPI_MakeEdge(Geom2d_BezierCurve(pts),surf).Edge())
  mk.Add(w.Wire())
 f=mk.Face();BRepLib.BuildCurves3d_s(f,1e-9,GeomAbs_C2,14,200)
 assert BRepCheck_Analyzer(f).IsValid()
 return f

def xyz(p):return [p.X(),p.Y(),p.Z()]
def count(shape,kind):
 e=TopExp_Explorer(shape,kind);n=0
 while e.More():n+=1;e.Next()
 return n
def section(a,b,radius):
 s=BRepAlgoAPI_Section(a,b,False);s.Approximation(True);s.Build();assert s.IsDone()
 e=TopExp_Explorer(s.Shape(),TopAbs_EDGE);edges=[];res=0;stations=0
 while e.More():
  c=BRepAdaptor_Curve(TopoDS.Edge_s(e.Current()));lo,hi=c.FirstParameter(),c.LastParameter()
  edges.append([xyz(c.Value(lo)),xyz(c.Value(hi))])
  for i in range(101):
   p=c.Value(lo+(hi-lo)*i/100);res=max(res,abs((p.X()-.5)**2+(p.Y()-.5)**2-radius**2),abs(p.Z()));stations+=1
  e.Next()
 return edges,count(s.Shape(),TopAbs_VERTEX),res,stations
def pairs_gap(actual,expected):
 assert len(actual)==len(expected),(actual,expected)
 remaining=actual.copy();worst=0
 for p,q in expected:
  scores=[min(max(math.dist(a,p),math.dist(b,q)),max(math.dist(a,q),math.dist(b,p))) for a,b in remaining]
  j=min(range(len(scores)),key=scores.__getitem__);worst=max(worst,scores[j]);remaining.pop(j)
 return worst
def main():
 assert OCP.__version__=="7.8.1.1"
 full=[[0.,1.],[0.,1.]]
 right=[[.5,.875],[.125,.875]]
 band=[[.125,.875],[.375,.625]]
 x=math.sqrt(.25**2-.125**2);y=math.sqrt(.25**2-.0625**2);r=math.sqrt(5)/12
 cases=[
  ("half",.25,right,full,[],False,[([.5,.25,0],[.5,.75,0])]),
  ("quarter",.25,right,right,[],False,[([.75,.5,0],[.5,.75,0])]),
  ("band",.25,band,full,[],False,[([.5-x,.375,0],[.5-x,.625,0]),([.5+x,.375,0],[.5+x,.625,0])]),
  ("hole",.25,full,full,[[[.125,.875],[.4375,.5625]]],False,[([.4375,.5-y,0],[.4375,.5+y,0]),([.5625,.5-y,0],[.5625,.5+y,0])]),
  ("rational-trim",.25,full,full,[],True,[([1/3,.5-r,0],[1/3,.5+r,0])]),
  ("closed",.25,full,full,[],False,None),
  ("disjoint",.25,[[0,.125],[0,.125]],full,[],False,[]),
  ("tiny-half",2**-20,right,full,[],False,None),
  ("tangent-boundary",.25,[[.75,.875],[.125,.875]],full,[],False,None),
  ("multiple-holes",.25,full,full,[],False,[([.5-y,.5625,0],[.5+y,.5625,0]),([.5-y,.4375,0],[.5+y,.4375,0])]),
  ("overlap-holes",.25,full,full,[[[.125,.875],[.375,.5625]]],False,[([.375,.5-x,0],[.375,.5+x,0]),([.625,.5-x,0],[.625,.5+x,0])]),
  ("hole-encloses-loop",.25,full,full,[],False,[]),
  ("hole-inside-loop",.25,full,full,[],False,None),
  ("duplicate-half",.25,right,[[.125,.875],[.125,.5]],[],False,[([.5,.25,0],[.5,.75,0])]),
 ]
 rows=[]
 for name,radius,ra,rb,holes,rat,expected in cases:
  ah={
   "multiple-holes":[[[.125,.375],[.4375,.5625]],[[.625,.875],[.4375,.5625]]],
   "overlap-holes":[[[.375,.5625],[.125,.875]]],
   "hole-encloses-loop":[[[.125,.875],[.125,.875]]],
   "hole-inside-loop":[[[.4375,.5625],[.4375,.5625]]],
  }.get(name,[])
  a=face(radius,False,ra,ah,rational=rat);b=face(radius,True,rb,holes)
  edges,v,res,stations=section(a,b,radius)
  row=dict(case=name,edges=len(edges),vertices=v,max_analytic_residual=res,stations=stations,world_endpoints_mm=edges)
  if expected is not None:
   gap=pairs_gap(edges,expected);assert gap<=1e-6 and res<=1e-6,row
   if not expected:assert v==0,row
   row["expected_arc_count"]=len(expected);row["max_endpoint_gap_mm"]=gap
  elif name in ("closed","hole-inside-loop"):
   assert len(edges)==1 and math.dist(*edges[0])<=1e-7
  print(row);rows.append(row)
 with open(sys.argv[1],"w") as f:json.dump(dict(occt_version=OCP.__version__,rows=rows,formal_score=None),f,indent=2)
if __name__=="__main__":main()
