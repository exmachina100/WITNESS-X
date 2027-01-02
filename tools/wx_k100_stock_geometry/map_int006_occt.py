# Fail closed before importing/executing stock OCP with assertions disabled.
if not __debug__:
    raise RuntimeError("stock comparator requires enabled Python assertions")
from importlib.metadata import version as _package_version
if _package_version("cadquery-ocp") != "7.8.1.1.post1":
    raise RuntimeError("stock comparator requires cadquery-ocp 7.8.1.1.post1")

import math,time,statistics,json,OCP,resource,platform
from OCP.Geom import Geom_BSplineSurface,Geom_Plane
from OCP.TColgp import TColgp_Array2OfPnt
from OCP.TColStd import TColStd_Array2OfReal,TColStd_Array1OfReal,TColStd_Array1OfInteger
from OCP.gp import gp_Pnt,gp_Vec,gp_Dir,gp_Pln
from OCP.GeomAPI import GeomAPI_ProjectPointOnSurf,GeomAPI_IntSS,GeomAPI_IntCS
assert OCP.__version__=='7.8.1.1'
LIMIT=1e-8
def arr(x,cls):
 a=cls(1,len(x))
 for i,k in enumerate(x,1):a.SetValue(i,k)
 return a
def graph(z,rat):
 p=TColgp_Array2OfPnt(1,2,1,2);w=TColStd_Array2OfReal(1,2,1,2)
 for i in range(2):
  for j in range(2):p.SetValue(i+1,j+1,gp_Pnt(10*i,10*j,z(10*i,10*j)));w.SetValue(i+1,j+1,.5 if rat and i==0 else 1.)
 s=Geom_BSplineSurface(p,w,arr([0.,1.],TColStd_Array1OfReal),arr([0.,1.],TColStd_Array1OfReal),arr([2,2],TColStd_Array1OfInteger),arr([2,2],TColStd_Array1OfInteger),1,1)
 assert s.Bounds()==(0.,1.,0.,1.) and s.UDegree()==s.VDegree()==1
 for i in range(2):
  for j in range(2):
   assert s.Pole(i+1,j+1).Coord()==(10*i,10*j,z(10*i,10*j)) and s.Weight(i+1,j+1)==(.5 if rat and i==0 else 1.)
 return s
keys=[(0,0),(1,0),(0,1),(2,0),(0,2),(1,1),(3,0),(0,3),(2,1),(1,2)]
def jet(s,u,v):
 p=gp_Pnt();vs=[gp_Vec() for _ in range(9)];s.D3(u,v,p,*vs)
 j=dict(zip(keys,[p.Coord()]+[x.Coord() for x in vs]))
 assert all(math.isfinite(x) for row in j.values() for x in row)
 return j
def proj(s,point):
 q=GeomAPI_ProjectPointOnSurf(gp_Pnt(*point),s,1e-12)
 assert q.IsDone() and q.NbPoints()>=1
 u,v=q.LowerDistanceParameters();assert math.isfinite(u) and math.isfinite(v) and 0<=u<=1 and 0<=v<=1
 return u,v,q.LowerDistance()
def inv_deriv(target,source):
 # inverse chain along one scalar axis from actual source and target derivatives.
 t1,t2,t3=target;f1,f2,f3=source;assert abs(t1)>1e-12
 j1=f1/t1;j2=(f2-t2*j1*j1)/t1;j3=(f3-t3*j1**3-3*t2*j1*j2)/t1
 return j1,j2,j3
def separable(j):
 # Exact stored rectangular tensor coordinates with weights independent of V
 # make X solely U and Y solely V. Verify actual returned D3 for those zeros.
 return max(abs(j[k][0]) for k in keys if k[1]>0),max(abs(j[k][1]) for k in keys if k[0]>0)
def add(*terms):return tuple(sum(c*v[i] for c,v in terms) for i in range(3))
def compose2(j,f,g):
 f1,f2,f3=f;g1,g2,g3=g
 return {(0,0):j[0,0],(1,0):add((f1,j[1,0])),(0,1):add((g1,j[0,1])),
 (2,0):add((f1*f1,j[2,0]),(f2,j[1,0])),(0,2):add((g1*g1,j[0,2]),(g2,j[0,1])),
 (1,1):add((f1*g1,j[1,1])),(3,0):add((f1**3,j[3,0]),(3*f1*f2,j[2,0]),(f3,j[1,0])),
 (0,3):add((g1**3,j[0,3]),(3*g1*g2,j[0,2]),(g3,j[0,1])),
 (2,1):add((f1*f1*g1,j[2,1]),(f2*g1,j[1,1])),(1,2):add((f1*g1*g1,j[1,2]),(f1*g2,j[1,1]))}
def compose1(j,f,g):
 u1,u2,u3=f;v1,v2,v3=g
 return [j[0,0],add((u1,j[1,0]),(v1,j[0,1])),
 add((u1*u1,j[2,0]),(2*u1*v1,j[1,1]),(v1*v1,j[0,2]),(u2,j[1,0]),(v2,j[0,1])),
 add((u1**3,j[3,0]),(3*u1*u1*v1,j[2,1]),(3*u1*v1*v1,j[1,2]),(v1**3,j[0,3]),(3*u1*u2,j[2,0]),(3*(u2*v1+u1*v2),j[1,1]),(3*v1*v2,j[0,2]),(u3,j[1,0]),(v3,j[0,1]))]
def axis_der(j,axis,component):
 return tuple(j[(i,0) if axis==0 else (0,i)][component] for i in (1,2,3))
# MAP-001: stock point projection returns UV, not full map derivatives.
# Adapter uses only OCCT evaluated source/target jets and separable exact
# original fixture structure; analytic map is an independent check.
a=graph(lambda x,y:x+2*y,False);b=graph(lambda x,y:x+2*y,True)
maperr=0.;jeterr=0.;projection=0.;sep=0.;count=0;times=[]
for trial in range(13):
 start=time.perf_counter()
 for i in range(64):
  u=(i+.5)/64;v=((37*i%64)+.5)/64
  jA=jet(a,u,v);bu,bv,dist=proj(b,jA[0,0]);jB=jet(b,bu,bv)
  sep=max(sep,*separable(jA),*separable(jB));assert sep<=LIMIT
  f=inv_deriv(axis_der(jB,0,0),axis_der(jA,0,0));g=inv_deriv(axis_der(jB,1,1),axis_der(jA,1,1))
  comp=compose2(jB,f,g);d=2-u
  expected=(u/d,2/d**2,4/d**3,12/d**4);maperr=max(maperr,*[abs(e-x) for e,x in zip(expected,(bu,*f))],abs(bv-v),abs(g[0]-1),abs(g[1]),abs(g[2]))
  jeterr=max(jeterr,max(abs(x-y) for k in keys for x,y in zip(jA[k],comp[k])))
  projection=max(projection,dist,math.dist(jA[0,0][:2],jB[0,0][:2]))
  assert max(maperr,jeterr,projection)<=LIMIT;count+=1
 if trial>=3:times.append((time.perf_counter()-start)*1000)
assert count==832
m={'fixture':'MAP-001','status':'bespoke_adapter_pass_not_stock_map_api','actual_stock_projection_samples':count,'max_analytic_map_error':maperr,'max_xyz_jet_error':jeterr,'max_projection_residual_mm':projection,'max_separable_derivative_residual':sep,'limit':LIMIT,'scope':'actual stock GeomAPI_ProjectPointOnSurf UV; separate fixture-specific inverse derivative and composition adapter using only actual OCCT source/target D3. No stock API returning equivalent full nonlinear correspondence map+jets established, so not a standalone stock MAP001 match. Analytic u/(2-u) used only for validation','median_ms':statistics.median(times),'p95_ms':max(times)}
print(json.dumps(m),flush=True)
# INT006: actual stock full intersection curve with input rational B.
a=graph(lambda x,y:x+.1*y+.05*x*y,False);b=graph(lambda x,y:4+.2*y,True)
ax=graph(lambda x,y:0.,False);bx=graph(lambda x,y:0.,True)
op=GeomAPI_IntSS(a,b,1e-12);assert op.IsDone() and op.NbLines()==1
c=op.Line(1);lo=c.FirstParameter();hi=c.LastParameter();ys=[c.Value(lo).Y(),c.Value(hi).Y()]
assert abs(min(ys))<=LIMIT and abs(max(ys)-10)<=LIMIT
def cy_jet(y):
 if y in (0.,10.):t=lo if abs(ys[0]-y)<abs(ys[1]-y) else hi
 else:
  p=Geom_Plane(gp_Pln(gp_Pnt(0,y,0),gp_Dir(0,1,0)));q=GeomAPI_IntCS(c,p)
  assert q.IsDone() and q.NbSegments()==0 and q.NbPoints()==1;t=q.Parameters(1)[2]
 assert lo<=t<=hi
 p=gp_Pnt();d1,d2,d3=[gp_Vec() for _ in range(3)];c.D3(t,p,d1,d2,d3)
 j=[x.Coord() for x in (p,d1,d2,d3)];t1,t2,t3=inv_deriv(tuple(x[1] for x in j[1:]),(1.,0.,0.))
 return [j[0],add((t1,j[1])),add((t1*t1,j[2]),(t2,j[1])),add((t1**3,j[3]),(3*t1*t2,j[2]),(t3,j[1]))]
def lift(s,ps,j,y):
 # Invert actual stock XY projection surface with original source weights;
 # derivative inverse from actual D3, then original surface composition.
 u,v,dist=proj(ps,(j[0][0],y,0.));d=jet(ps,u,v);assert max(separable(d))<=LIMIT
 f=inv_deriv(axis_der(d,0,0),tuple(q[0] for q in j[1:]));g=inv_deriv(axis_der(d,1,1),(1.,0.,0.))
 return compose1(jet(s,u,v),f,g),dist
count=0;times=[];analytic=0.;pairgap=0.;curve_lift_gap=0.;projection=0.;mismatches=0;worst=None
for trial in range(13):
 start=time.perf_counter()
 for i in range(17):
  y=10*i/16;d=1+.05*y
  expected=[((4+.1*y)/d,y,4+.2*y),(-.1/d**2,1.,.2),(.01/d**3,0.,0.),(-.0015/d**4,0.,0.)]
  j=cy_jet(y);ja,da=lift(a,ax,j,y);jb,db=lift(b,bx,j,y)
  projerr=max(da,db);projection=max(projection,projerr)
  an=max(abs(x-z) for p,q in zip(j,expected) for x,z in zip(p,q))
  an=max(an,max(abs(x-z) for p,q in zip(ja,expected) for x,z in zip(p,q)))
  pg=max(math.dist(p,q) for p,q in zip(ja,jb));cg=max(math.dist(p,q) for p,q in zip(j,ja));cg=max(cg,max(math.dist(p,q) for p,q in zip(j,jb)))
  analytic=max(analytic,an);pairgap=max(pairgap,pg);curve_lift_gap=max(curve_lift_gap,cg)
  if max(an,pg)>LIMIT:
   mismatches+=1
   if worst is None or max(an,pg)>worst['error']:worst={'trial':trial,'i':i,'y':y,'error':max(an,pg),'actual_curve_jet':j,'analytic_jet':expected,'pair_gap':pg}
  count+=1
 if trial>=3:times.append((time.perf_counter()-start)*1000)
assert count==221
r={'fixture':'INT-006','status':'pass' if mismatches==0 else 'measured_nonmatch','actual_stock_intersection_lines':1,'stock_curve_type':type(c).__name__,'stock_endpoint_y':ys,'samples':count,'max_analytic_jet_error':analytic,'max_pair_jet_gap':pairgap,'max_stock_curve_vs_lift_gap':curve_lift_gap,'max_xy_inverse_position_residual_mm':projection,'mismatched_samples':mismatches,'worst':worst,'limit':LIMIT,'scope':'Actual stock GeomAPI_IntSS curve in original world inputs; world-y reparameterized by stock curve-plane intersection and inverse chain; original support lift via actual stock XY inverse and actual D3; no analytic substitute or stock certificate','median_ms':statistics.median(times),'p95_ms':max(times)}
print(json.dumps({'provider':'OCCT/OCP7.8.1.1','trials':13,'warmups':3,'measured_trials':10,'reports':[m,r],'process_peak_RSS_KiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'platform':platform.platform(),'timing_comparable':False,'formal_score':None,'formal_rank':None},indent=2))
