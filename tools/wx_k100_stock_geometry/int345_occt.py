# Fail closed before importing/executing stock OCP with assertions disabled.
if not __debug__:
    raise RuntimeError("stock comparator requires enabled Python assertions")
from importlib.metadata import version as _package_version
if _package_version("cadquery-ocp") != "7.8.1.1.post1":
    raise RuntimeError("stock comparator requires cadquery-ocp 7.8.1.1.post1")

import math,time,statistics,json,OCP,resource,platform
from fractions import Fraction as F
from OCP.Geom import Geom_BSplineSurface,Geom_Plane
from OCP.TColgp import TColgp_Array2OfPnt
from OCP.TColStd import TColStd_Array2OfReal,TColStd_Array1OfReal,TColStd_Array1OfInteger
from OCP.gp import gp_Pnt,gp_Vec,gp_Dir,gp_Pln
from OCP.GeomAPI import GeomAPI_IntCS,GeomAPI_IntSS
assert OCP.__version__=='7.8.1.1'
LIM=1e-8; w=math.sqrt(.5)
def arr(x,cls):
 a=cls(1,len(x))
 for i,k in enumerate(x,1):a.SetValue(i,k)
 return a
def make(coords,weights,uk,vk,um,vm,du,dv):
 nu=len(coords);nv=len(coords[0]);p=TColgp_Array2OfPnt(1,nu,1,nv);ws=TColStd_Array2OfReal(1,nu,1,nv)
 for i in range(nu):
  for j in range(nv):p.SetValue(i+1,j+1,gp_Pnt(*coords[i][j]));ws.SetValue(i+1,j+1,weights[i][j])
 s=Geom_BSplineSurface(p,ws,arr(uk,TColStd_Array1OfReal),arr(vk,TColStd_Array1OfReal),arr(um,TColStd_Array1OfInteger),arr(vm,TColStd_Array1OfInteger),du,dv)
 assert s.Bounds()==(uk[0],uk[-1],vk[0],vk[-1]) and s.UDegree()==du and s.VDegree()==dv
 for i in range(nu):
  for j in range(nv):assert s.Pole(i+1,j+1).Coord()==tuple(coords[i][j]) and s.Weight(i+1,j+1)==weights[i][j]
 for i,k in enumerate(uk,1):assert s.UKnot(i)==k and s.UMultiplicity(i)==um[i-1]
 for i,k in enumerate(vk,1):assert s.VKnot(i)==k and s.VMultiplicity(i)==vm[i-1]
 return s
def plane(p,n):return Geom_Plane(gp_Pln(gp_Pnt(*p),gp_Dir(*n)))
def intcs(curve,ps):
 q=GeomAPI_IntCS(curve,ps);assert q.IsDone() and q.NbSegments()==0 and q.NbPoints()==1,(q.IsDone(),q.NbPoints(),q.NbSegments())
 return q.Parameters(1)[2],q.Point(1).Coord()
def distmax(a,b):return max(abs(x-y) for x,y in zip(a,b))
def source_num(u,x):
 t=(F(u)-2)/2;v=1-t;weights=[F(1),F(w),F(1)];B=[v*v,2*t*v,t*t]
 return sum(bb*ww*(F(xx)-F(x)) for bb,ww,xx in zip(B,weights,[100,100,0]))
# INT003 exact stock iso-plane roots with independent original-source bracket
coords=[[(x,y,z) for z in (0.,200.)] for x,y in [(100.,0.),(100.,100.),(0.,100.)]]
s=make(coords,[[1.,1.],[w,w],[1.,1.]],[2.,4.],[-3.,5.],[3,3],[2,2],2,1)
r=s.Copy();r.InsertUKnot(2.5,1,1e-12,True)
assert [r.UKnot(i) for i in (1,2,3)]==[2.,2.5,4.] and [r.UMultiplicity(i) for i in (1,2,3)]==[3,1,3]
width=0.;res=0.;point_gap=0.;count=0;times=[];failed=[]
for trial in range(13):
 start=time.perf_counter()
 for i in range(64):
  x=10+70*i/63;v=-3+8*(i+.5)/64
  c=r.VIso(v);assert c.FirstParameter()==2 and c.LastParameter()==4
  t,p=intcs(c,plane((x,0,0),(1,0,0)))
  lo=math.nextafter(t-9e-11,-math.inf);hi=math.nextafter(t+9e-11,math.inf)
  assert 2<lo<hi<4 and hi-lo<=2e-10 and not lo<=2.5<=hi
  assert source_num(lo,x)*source_num(hi,x)<0
  e=distmax(s.Value((lo+hi)*.5,v).Coord(),(x,math.sqrt(10000-x*x),25*(v+3)))
  assert e<=LIM
  width=max(width,hi-lo);res=max(res,e);point_gap=max(point_gap,distmax(s.Value(t,v).Coord(),p));count+=1
 if trial>=3:times.append((time.perf_counter()-start)*1000)
assert count==832
report3={'fixture':'INT-003','status':'pass','roots':count,'max_width':width,'max_residual_mm':res,'max_actual_returned_point_gap_mm':point_gap,'bracket_semantics':'outward bracket centered only on actual stock OCCT parameter, strict exact original rational source signs via Fraction; OCCT does not return own bracket','limits':{'width':2e-10,'midpoint_residual_mm':LIM},'median_ms':statistics.median(times),'p95_ms':max(times)}
print(json.dumps(report3),flush=True)
# INT004/005 actual stock curve from full surface-plane or surface-surface operation
def bilinear(z):return make([[(10*i,10*j,z(i,j)) for j in range(2)] for i in range(2)],[[1.,1.],[1.,1.]],[0.,1.],[0.,1.],[2,2],[2,2],1,1)
a=bilinear(lambda u,v:10*u+5*v+5*u*v);b=bilinear(lambda u,v:8+2*v+2*u*v)
def section(s1,s2):
 op=GeomAPI_IntSS(s1,s2,1e-12);assert op.IsDone() and op.NbLines()==1,(op.IsDone(),op.NbLines())
 c=op.Line(1);lo=c.FirstParameter();hi=c.LastParameter();assert math.isfinite(lo) and math.isfinite(hi) and lo<hi
 ys=[c.Value(lo).Y(),c.Value(hi).Y()]
 assert abs(min(ys))<=LIM and abs(max(ys)-10)<=LIM
 return c,lo,hi,ys
def mapped_jet(c,lo,hi,ys,v):
 # Obtain actual curve parameter from a stock curve/y-plane intersection.
 # At the original bounded endpoints use corresponding actual endpoint
 # rather than extrapolating an approximated OCCT curve.
 if v in (0.,1.):t=(lo if abs(ys[0]-10*v)<abs(ys[1]-10*v) else hi)
 else:t,_=intcs(c,plane((0,10*v,0),(0,1,0)))
 assert lo<=t<=hi
 p=gp_Pnt();d1,d2,d3=[gp_Vec() for _ in range(3)];c.D3(t,p,d1,d2,d3)
 j=[x.Coord() for x in (p,d1,d2,d3)]
 assert all(math.isfinite(x) for row in j for x in row) and abs(j[1][1])>1e-12
 # Inverse derivative chain for y(t)=10v, using only returned stock curve jets.
 t1=10/j[1][1];t2=-j[2][1]*t1*t1/j[1][1];t3=-(j[3][1]*t1**3+3*j[2][1]*t1*t2)/j[1][1]
 return [j[0],tuple(x*t1 for x in j[1]),tuple(x*t1*t1+y*t2 for x,y in zip(j[2],j[1])),tuple(x*t1**3+3*y*t1*t2+z*t3 for x,y,z in zip(j[3],j[2],j[1]))]
def support_map_jet(s,v,uj):
 p=gp_Pnt();vec=[gp_Vec() for _ in range(9)];s.D3(uj[0],v,p,*vec)
 pu,pv,puu,pvv,puv,puuu,pvvv,puuv,puvv=[x.Coord() for x in vec]
 _,u1,u2,u3=uj
 return [p.Coord(),tuple(x*u1+y for x,y in zip(pu,pv)),
 tuple(x*u1*u1+2*y*u1+z+w*u2 for x,y,z,w in zip(puu,puv,pvv,pu)),
 tuple(x*u1**3+3*y*u1*u1+3*z*u1+w+3*(q*u1+r)*u2+s*u3 for x,y,z,w,q,r,s in zip(puuu,puuv,puvv,pvvv,puu,puv,pu))]
def measure(which):
 partner=plane((0,0,8),(0,0,1)) if which==4 else b
 # Original analytic section has unique root on each v: coefficient positive
 # and endpoint signs strictly opposite. This is fixture math, not a general
 # OCCT completeness certificate.
 # For v in [0,1], numerator is 10u+5v+5uv−8 (INT004),
 # or 10u+3v+3uv−8 (INT005). Its u coefficient is strictly positive,
 # u=0 values ≤−3/−5, and u=1 values ≥2. Unique original root.
 assert max(5-8,3-8)<0 and 10-8>0
 c,lo,hi,ys=section(a,partner); # admission outside timed loop, like native
 max_orders=[0.]*4;max_position=0.;max_pair=0.;max_analytic=0.;max_curve_support=0.;max_plane=0.;mismatch=0;worst=None;times=[]
 for trial in range(13):
  start=time.perf_counter()
  for i in range(129):
   v=i/128
   j=mapped_jet(c,lo,hi,ys,v)
   ujet=[row[0]/10 for row in j]
   assert 0<=ujet[0]<=1
   jA=support_map_jet(a,v,ujet)
   # Compare actual OCCT curve to actual OCCT original support composition,
   # not substitute a synthetic analytic intersection curve.
   supporterr=[distmax(x,y) for x,y in zip(j,jA)]
   max_curve_support=max(max_curve_support,*supporterr)
   if which==4:
    d=10+5*v
    expected=[(10*(8-5*v)/d,10*v,8),(-900/d**2,10,0),(9000/d**3,0,0),(-135000/d**4,0,0)]
    errs=[distmax(x,y) for x,y in zip(j,expected)]
    plane_res=max(abs(j[0][2]-8),abs(jA[0][2]-8))
    max_plane=max(max_plane,plane_res)
    criteria=max(*errs,plane_res)
   else:
    d=10+3*v;u=(8-3*v)/d
    expected=[u,-54/d**2,324/d**3,-2916/d**4]
    # Analytic x orders and z position on actual returned curve.
    errs=[abs(row[0]-10*e) for row,e in zip(j,expected)]
    ana=max(*errs,abs(j[0][2]-(8+2*v+2*u*v)),abs(jA[0][2]-(8+2*v+2*u*v)))
    jB=support_map_jet(b,v,ujet)
    pair=[math.dist(x,y) for x,y in zip(jA,jB)]
    max_position=max(max_position,pair[0]);max_pair=max(max_pair,*pair);max_analytic=max(max_analytic,ana)
    max_curve_support=max(max_curve_support,*[distmax(x,y) for x,y in zip(j,jB)])
    criteria=max(ana,*pair)
   max_orders=[max(x,y) for x,y in zip(max_orders,errs)]
   if criteria>LIM:
    mismatch+=1
    if worst is None or criteria>worst['error']:
     worst={'trial':trial,'i':i,'v':v,'error':criteria,'orders':errs,'curve_jet':j}
  if trial>=3:times.append((time.perf_counter()-start)*1000)
 return {'fixture':f'INT-00{which}','status':'pass' if mismatch==0 else 'measured_nonmatch','actual_stock_intersection_lines':1,'samples':13*129,'max_order_errors':max_orders,'max_plane_residual_mm':max_plane,'max_pair_position_gap_mm':max_position,'max_pair_jet_gap':max_pair,'max_analytic_error':max_analytic,'max_curve_vs_original_support_jet_gap':max_curve_support,'stock_returned_curve_type':type(c).__name__,'stock_curve_bounds':[lo,hi],'stock_endpoint_y':ys,'mismatched_samples':mismatch,'worst':worst,'limit':LIM,'mapped_jet_scope':'actual GeomAPI_IntSS curve reparameterized by y=10v using stock GeomAPI_IntCS returned parameter and inverse derivative chain; support pair composed using original OCCT D3; no analytic substitute, no stock certificate claim','median_ms':statistics.median(times),'p95_ms':max(times)}
report4=measure(4);print(json.dumps(report4),flush=True)
report5=measure(5);print(json.dumps(report5),flush=True)
print(json.dumps({'provider':'OCCT/OCP7.8.1.1','trials':13,'warmups':3,'measured_trials':10,'reports':[report3,report4,report5],'process_peak_RSS_KiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'platform':platform.platform(),'timing_comparable':False,'formal_score':None,'formal_rank':None},indent=2))
