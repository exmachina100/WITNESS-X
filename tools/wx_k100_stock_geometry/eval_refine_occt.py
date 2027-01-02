# Fail closed before importing/executing stock OCP with assertions disabled.
if not __debug__:
    raise RuntimeError("stock comparator requires enabled Python assertions")
from importlib.metadata import version as _package_version
if _package_version("cadquery-ocp") != "7.8.1.1.post1":
    raise RuntimeError("stock comparator requires cadquery-ocp 7.8.1.1.post1")

import math,time,statistics,json,OCP,resource,platform,itertools
from fractions import Fraction as F
from OCP.Geom import Geom_BSplineSurface
from OCP.TColgp import TColgp_Array2OfPnt
from OCP.TColStd import TColStd_Array2OfReal,TColStd_Array1OfReal,TColStd_Array1OfInteger
from OCP.gp import gp_Pnt,gp_Vec
assert OCP.__version__=='7.8.1.1'
LIMIT=1e-8
def array(vals):
 a=TColStd_Array1OfReal(1,len(vals))
 for i,x in enumerate(vals,1):a.SetValue(i,x)
 return a
def mult(vals):
 a=TColStd_Array1OfInteger(1,len(vals))
 for i,x in enumerate(vals,1):a.SetValue(i,x)
 return a
def make(n,uk,vk,m):
 p=TColgp_Array2OfPnt(1,n,1,n);w=TColStd_Array2OfReal(1,n,1,n)
 for i in range(n):
  for j in range(n):
   p.SetValue(i+1,j+1,gp_Pnt(10*i,5*j,i*j));w.SetValue(i+1,j+1,1+.125*(i+j))
 s=Geom_BSplineSurface(p,w,array(uk),array(vk),mult(m),mult(m),2,2)
 assert s.NbUPoles()==s.NbVPoles()==n and s.UDegree()==s.VDegree()==2
 for i in range(n):
  for j in range(n):
   assert s.Pole(i+1,j+1).Coord()==(10*i,5*j,i*j) and s.Weight(i+1,j+1)==1+.125*(i+j)
 assert axes(s)==((tuple(uk),tuple(m)),(tuple(vk),tuple(m)))
 return s
def axes(s):
 return ((tuple(s.UKnot(i) for i in range(1,s.NbUKnots()+1)),tuple(s.UMultiplicity(i) for i in range(1,s.NbUKnots()+1))),(tuple(s.VKnot(i) for i in range(1,s.NbVKnots()+1)),tuple(s.VMultiplicity(i) for i in range(1,s.NbVKnots()+1))))
keys=[(0,0),(1,0),(0,1),(2,0),(0,2),(1,1),(3,0),(0,3),(2,1),(1,2)]
def jet(s,u,v,order=3):
 p=gp_Pnt();vs=[gp_Vec() for _ in range([0,2,5,9][order])]
 getattr(s,'D'+str(order))(u,v,p,*vs)
 result=dict(zip(keys,[p.Coord()]+[v.Coord() for v in vs]))
 assert all(math.isfinite(x) for a in result.values() for x in a)
 return result
def gap(a,b):
 return max(abs(x-y) for k in a for x,y in zip(a[k],b[k]))
def segment(s,bounds):
 p=s.Copy();p.Segment(*bounds)
 assert p.Bounds()==bounds
 return p
def isojet(c,u):
 p=gp_Pnt();v=[gp_Vec() for _ in range(3)];c.D3(u,p,*v)
 return { (i,0):x.Coord() for i,x in enumerate([p,*v]) }
# EVAL-001
s=make(4,[2.,3.,4.],[-3.,1.,5.],[3,1,3])
eval_times=[];max_geom=0.;max_order=0.;order_mismatches=0;order_counts={str(i):0 for i in range(4)};total=0;worst=None
for trial in range(13):
 start=time.perf_counter()
 cells=[segment(s,(a,b,c,d)) for c,d in [(-3.,1.),(1.,5.)] for a,b in [(2.,3.),(3.,4.)]]
 assert len(cells)==4 and all(p.NbUKnots()==p.NbVKnots()==2 and p.NbUPoles()==p.NbVPoles()==3 for p in cells)
 left=segment(s,(2.,2.75,-3.,5.));right=segment(s,(2.75,4.,-3.,5.));restricted=segment(s,(2.25,3.75,-1.,3.));iso=s.VIso(.5)
 assert iso.FirstParameter()==2. and iso.LastParameter()==4.
 for i in range(128):
  u=2.25+1.5*(i+.5)/128;v=-1+4*((i*37%128)+.5)/128
  j=jet(s,u,v)
  for order in range(4):
   q=jet(s,u,v,order)
   assert set(q)=={k for k in keys if sum(k)<=order}
   # Native criterion is exact requested-entry equality, not 1e-8. Record
   # actual OCCT bitwise/f64 equality failures rather than loosening it.
   e=gap(q,j)
   if e>max_order:max_order=e;worst={'trial':trial,'index':i,'u':u,'v':v,'order':order,'requested':q[(0,0)],'D3_position':j[(0,0)],'max_component_error':e}
   if e!=0:order_mismatches+=1;order_counts[str(order)]+=1
  cell=cells[int(u>=3)+2*int(v>=1)]
  for piece in (cell,restricted,left if u<2.75 else right):
   e=gap(jet(piece,u,v),j);assert e<=LIMIT;max_geom=max(max_geom,e)
  e=gap(isojet(iso,u),jet(s,u,.5));assert e<=LIMIT;max_geom=max(max_geom,e)
  total+=1
 if trial>=3:eval_times.append((time.perf_counter()-start)*1000)
assert total==1664
eval_report={'fixture':'EVAL-001','status':'partial_nonmatch' if order_mismatches else 'geometry_pass_order_api_incomparable','geometry_extraction_pass':True,'samples':total,'requested_order_checks':total*4,'exact_requested_order_mismatches':order_mismatches,'mismatches_by_order':order_counts,'max_requested_order_difference':max_order,'example_max_order_difference':worst,'max_extracted_jet_component_error':max_geom,'extraction_limit':LIMIT,'unrequested_entries':'not returned by stock D0/D1/D2/D3; no fake zero padding claim','median_ms':statistics.median(eval_times),'p95_ms':max(eval_times)}
print(json.dumps(eval_report),flush=True)
# REFINE-001 exact independent positive-weight bound in common basis.
def coefficients(s):
 rows=[]
 for i in range(1,s.NbUPoles()+1):
  for j in range(1,s.NbVPoles()+1):
   p=tuple(F(x) for x in s.Pole(i,j).Coord());w=F(s.Weight(i,j));assert w>0;rows.append((p,w))
 # Exact positive common scale does not change represented surface.
 maxw=max(w for _,w in rows);return [(p,w/maxw) for p,w in rows]
def norm1(p):return sum(map(abs,p))
def bound(a,b):
 assert axes(a)==axes(b) and (a.NbUPoles(),a.NbVPoles())==(b.NbUPoles(),b.NbVPoles())
 A=coefficients(a);B=coefficients(b);o=A[0][0]
 hgap=F(0);wgap=F(0);ra=F(0);rb=F(0);pgap=F(0)
 for (p,w),(q,z) in zip(A,B):
  x=tuple(v-r for v,r in zip(p,o));y=tuple(v-r for v,r in zip(q,o))
  hgap=max(hgap,norm1(tuple(w*u-z*v for u,v in zip(x,y))));wgap=max(wgap,abs(w-z));ra=max(ra,norm1(x));rb=max(rb,norm1(y));pgap=max(pgap,norm1(tuple(u-v for u,v in zip(p,q))))
 if all(w==z for (_,w),(_,z) in zip(A,B)):return pgap
 return min((hgap+wgap*rb)/min(w for _,w in A),(hgap+wgap*ra)/min(w for _,w in B))
def insert(s,axis,k):getattr(s,'Insert'+axis+'Knot')(k,1,1e-12,True)
def remove_one(s,axis,k):
 getk=getattr(s,axis+'Knot');getm=getattr(s,axis+'Multiplicity');n=getattr(s,'Nb'+axis+'Knots')()
 idx=next(i for i in range(1,n+1) if getk(i)==k);m=getm(idx)
 result=s.Copy();assert getattr(result,'Remove'+axis+'Knot')(idx,m-1,LIMIT)
 returned=result.Copy();insert(returned,axis,k)
 error=bound(s,returned);assert error<=F(LIMIT)
 return result,error
s=make(3,[2.,4.],[-3.,5.],[3,3]);steps=[('U',3.),('U',3.),('V',1.)]
A=coefficients(s)
assert [(min(p[k] for p,w in A),max(p[k] for p,w in A)) for k in range(3)]==[(0,20),(0,10),(0,4)]
assert (min(p[2] for p,w in A),max(p[2] for p,w in A))==(0,4)
max_cumulative=F(0);max_final=F(0);max_err=0.;times=[];maps=0;points=0
source_domains=[(2.,4.),(-3.,5.)];target_domains=[(10.,14.),(20.,24.)]
for trial in range(13):
 start=time.perf_counter();refined=s.Copy()
 for ax,k in steps:insert(refined,ax,k)
 assert axes(refined)==(((2.,3.,4.),(3,2,3)),((-3.,1.,5.),(3,1,3)))
 cumulative=F(0);simplified=refined
 for ax,k in reversed(steps):
  simplified,b=remove_one(simplified,ax,k);cumulative+=b
 final=bound(s,simplified)
 assert cumulative<=F(LIMIT) and final<=F(LIMIT)
 max_cumulative=max(max_cumulative,cumulative);max_final=max(max_final,final)
 for swap in [False,True]:
  for reverse in [(False,False),(True,False),(False,True),(True,True)]:
   mapped=simplified.Copy()
   if swap:mapped.ExchangeUV()
   if reverse[0]:mapped.UReverse()
   if reverse[1]:mapped.VReverse()
   mapped.SetUKnots(array(target_domains[0]));mapped.SetVKnots(array(target_domains[1]))
   assert mapped.Bounds()==(10.,14.,20.,24.)
   srcorder=(1,0) if swap else (0,1);scales=[(d-c)/(source_domains[j][1]-source_domains[j][0])*(-1 if reverse[k] else 1) for k,(j,(c,d)) in enumerate(zip(srcorder,target_domains))]
   for i in range(16):
    uv=(2+2*(i+.5)/16,-3+8*((i*7%16)+.5)/16)
    q=[]
    for k,j in enumerate(srcorder):
     a,b=source_domains[j];c,d=target_domains[k];f=(uv[j]-a)/(b-a);q.append(d-(d-c)*f if reverse[k] else c+(d-c)*f)
    result=jet(mapped,*q);pull={}
    for aa,bb in keys:
     ii,jj=(bb,aa) if swap else (aa,bb)
     factor=scales[0]**ii*scales[1]**jj
     pull[aa,bb]=tuple(x*factor for x in result[ii,jj])
    e=gap(pull,jet(s,*uv));assert e<=LIMIT
    max_err=max(max_err,e);points+=1
   maps+=1
 if trial>=3:times.append((time.perf_counter()-start)*1000)
assert maps==104 and points==1664
# convert exact positive bound outward by next representable float if needed.
def outward(f):
 x=float(f);return math.nextafter(x,math.inf) if F(x)<f else x
refine_report={'fixture':'REFINE-001','status':'pass','maps':maps,'samples':points,'removed_knots_per_trial':3,'max_cumulative_reinserted_world_bound_mm':outward(max_cumulative),'max_final_compatible_world_bound_mm':outward(max_final),'max_native_jet_component_error':max_err,'limit':LIMIT,'independent_world_bound_method':'exact Fraction homogeneous coefficient bound using conservative L1 norms, positive normalized weights; exact returned source-compatible knot axes, every removal reinserted','control_hull_and_directional_range_exact':True,'median_ms':statistics.median(times),'p95_ms':max(times)}
print(json.dumps({'provider':'OCCT/OCP7.8.1.1','trials':13,'warmups':3,'measured_trials':10,'eval':eval_report,'refine':refine_report,'process_peak_RSS_KiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'platform':platform.platform(),'same_hardware_timing_comparable':False,'formal_score':None,'formal_rank':None},indent=2))
