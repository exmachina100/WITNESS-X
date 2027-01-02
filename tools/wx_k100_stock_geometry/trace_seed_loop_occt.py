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
from OCP.gp import gp_Pnt,gp_Dir,gp_Pln,gp_Vec
from OCP.GeomAPI import GeomAPI_IntSS,GeomAPI_IntCS,GeomAPI_ProjectPointOnSurf
assert OCP.__version__=='7.8.1.1'; LIM=1e-8
def ar(x,cls):
 a=cls(1,len(x))
 for i,k in enumerate(x,1):a.SetValue(i,k)
 return a
def surf(p,w,uk,vk,du,dv):
 a=TColgp_Array2OfPnt(1,len(p),1,len(p[0]));b=TColStd_Array2OfReal(1,len(p),1,len(p[0]))
 for i,row in enumerate(p,1):
  for j,x in enumerate(row,1):a.SetValue(i,j,gp_Pnt(*x));b.SetValue(i,j,w[i-1][j-1])
 s=Geom_BSplineSurface(a,b,ar(uk,TColStd_Array1OfReal),ar(vk,TColStd_Array1OfReal),ar([du+1]*2,TColStd_Array1OfInteger),ar([dv+1]*2,TColStd_Array1OfInteger),du,dv)
 assert s.Bounds()==(uk[0],uk[-1],vk[0],vk[-1]) and s.UDegree()==du and s.VDegree()==dv
 for i,row in enumerate(p,1):
  for j,x in enumerate(row,1):assert s.Pole(i,j).Coord()==tuple(x) and s.Weight(i,j)==w[i-1][j-1]
 return s
def rot(p,i):
 return tuple(p) if i%3==0 else (p[2],p[0],p[1]) if i%3==1 else (p[1],p[2],p[0])
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def scale(a,x):return tuple(x*y for y in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def norm(a):return math.sqrt(dot(a,a))
def unit(a):n=norm(a);assert n>0 and math.isfinite(n);return scale(a,1/n)
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def d1(s,uv):
 p=gp_Pnt();u=gp_Vec();v=gp_Vec();s.D1(*uv,p,u,v);return p.Coord(),u.Coord(),v.Coord()
def project(s,p):
 q=GeomAPI_ProjectPointOnSurf(p,s,1e-12)
 assert q.IsDone() and q.NbPoints()>=1
 uv=q.LowerDistanceParameters()
 bounds=s.Bounds()
 assert bounds[0]<=uv[0]<=bounds[1] and bounds[2]<=uv[1]<=bounds[3],(bounds,uv)
 return uv,*d1(s,uv),q.LowerDistance()
def section(a,b):
 q=GeomAPI_IntSS(a,b,1e-12);assert q.IsDone() and q.NbLines()==1,('line_count',q.IsDone(),q.NbLines())
 c=q.Line(1);assert math.isfinite(c.FirstParameter()) and math.isfinite(c.LastParameter()) and c.FirstParameter()<c.LastParameter()
 return c
def trace_surfaces(i):
 l=8+i*.2;y=2+(i%7)*.4;h=1+i*.06;w=.7+(i%4)*.08;offset=(i*.3,-i*.2,0.)
 def tf(p):return add(rot(p,i),offset)
 a=surf([[tf((x,yy,z)) for yy in (0.,10.)] for x,z in ((0.,0.),(l*.5,h),(l,0.))],[[1.,1.],[w,w],[1.,1.]],[0.,1.],[0.,1.],2,1)
 b0=[[tf((x,y,z)) for z in (-2.,5.)] for x in (0.,l)]
 swapped=i%2==1;rev=(i%4>=2,i%5==0)
 # Same native map uses exact original reordered control net, no approximation.
 b=[]
 for tu in (0,1):
  row=[]
  for tv in (0,1):
   f=[1-tu if rev[0] else tu,1-tv if rev[1] else tv];su,sv=(f[1],f[0]) if swapped else f
   row.append(b0[su][sv])
  b.append(row)
 b=surf(b,[[1.,1.],[1.,1.]],[2.,7.],[-4.,3.],1,1)
 return a,b,y/10,tf,rot((1.,0.,0.),i)
def gauge_parameter_curve(c,p,n):
 q=GeomAPI_IntCS(c,Geom_Plane(gp_Pln(gp_Pnt(*p),gp_Dir(*n))))
 assert q.IsDone() and q.NbSegments()==0 and q.NbPoints()==1,('gauge_hits',q.IsDone(),q.NbPoints(),q.NbSegments())
 return q.Point(1)
trace_times=[];trace_count=0;trace_gap=0.;trace_trans=0.;trace_gauge_error=0.;trace_curve_gap=0.;trace_det=1.;trace_bad=[];trace_fail=[];trace_bad_count=0
for trial in range(13):
 start=time.perf_counter()
 for i in range(40):
  try:
   a,b,trans,tf,n=trace_surfaces(i);c=section(a,b)
   u=.1;station=0
   while True:
    # Stock result has no known seed; sample its curve with source fixed AU.
    # Gauge plane is derived from actual original support evaluation, not an
    # analytic replacement of its intersection.
    p=gauge_parameter_curve(c,a.Value(u,0.).Coord(),n)
    au,pa,au1,av1,da=project(a,p);bu,pb,bu1,bv1,db=project(b,p)
    g=math.dist(pa,pb);tr=abs(au[1]-trans);ge=abs(au[0]-u);det=abs(dot(unit(av1),cross(unit(bu1),unit(bv1))))
    trace_gap=max(trace_gap,g);trace_trans=max(trace_trans,tr);trace_gauge_error=max(trace_gauge_error,ge);trace_det=min(trace_det,det);trace_curve_gap=max(trace_curve_gap,da,db);trace_count+=1;station+=1
    if max(g,tr,ge)>LIM or det<=1e-10:
     trace_bad_count+=1
     if len(trace_bad)<10:trace_bad.append({'trial':trial,'fixture':i,'u':u,'source_pair_gap_mm':g,'transverse_error':tr,'gauge_error':ge,'det':det})
    if u==.9:break
    u=min(.9,u+.05)
   assert station==17
  except Exception as e:
   trace_fail.append({'trial':trial,'fixture':i,'reason':str(e)})
 if trial>=3:trace_times.append((time.perf_counter()-start)*1000)
tr={'fixture':'INT-TRACE001','status':'geometric_station_comparison_pass_not_seeded_trace' if not trace_fail and not trace_bad_count and trace_count==8840 else 'measured_nonmatch_or_incomplete','actual_stock_surface_pairs_attempted':520,'actual_paired_stations':trace_count,'max_gap_mm':trace_gap,'max_transverse_parameter_error':trace_trans,'max_au_gauge_error':trace_gauge_error,'max_stock_curve_to_support_projection_gap_mm':trace_curve_gap,'min_normalized_gauge_determinant':trace_det,'mismatched_stations':trace_bad_count,'first_bad_stations':trace_bad,'failed_fixtures':trace_fail,'original_limits':'source pair distance <=1e-8mm, analytic transverse parameter <1e-8, regular gauge; 17 fixed AU progression stations per fixture','scope':'stock unseeded GeomAPI_IntSS surface intersection; actual curve sampled by original gauge planes, stock UV projection. Not equivalent native known-seed trace/corrector, no matched performance','median_ms':statistics.median(trace_times),'p95_ms':max(trace_times)}
print(json.dumps(tr),flush=True)
# Original exact bowl+plane fixtures: stock complete intersection; no user seed.
def bowl_plane(r,i):
 q=(1.,-1.,1.);offset=(i*.01,-i*.02,.3)
 tf=lambda p:add(rot(p,i),offset)
 a=surf([[tf((k-1.,j-1.,q[k]+q[j])) for j in range(3)] for k in range(3)],[[1.]*3 for _ in range(3)],[-2.,3.],[1.,5.],2,2)
 b=surf([[tf((x,y,r*r)) for y in (-1.,1.)] for x in (-1.,1.)],[[1.]*2 for _ in range(2)],[0.,2.],[-1.,3.],1,1)
 return a,b
def polar(uv):return ((uv[0]+2.)/5.*2.-1.,(uv[1]-1.)/4.*2.-1.)
def angle(u,v,s,t):
 a=unit(cross(u,v));b=unit(cross(s,t));return math.degrees(math.acos(min(1.,abs(dot(a,b)))))
# One actual stock unseeded intersection result per original geometry;
# 14 evenly distributed stock points (native reports aggregate14/fixture)
# as a seed-surrogate check, and 76 curve stations incl endpoints for closure.
seed_times=[];seed_count=0;seed_gap=0.;seed_circle=0.;seed_angle=90.;seed_bad=0;seed_fail=[];seed_bad_details=[]
loop_times=[];loop_count=0;loop_stations=0;loop_gap=0.;loop_circle=0.;loop_uv=0.;loop_world=0.;loop_align=1.;loop_winding=0.;loop_bad=0;loop_fail=[];loop_bad_details=[]
for trial in range(13):
 seed_t=0.;loop_t=0.
 for i in range(40):
  radius=.35+(i%20)*.025
  try:
   start=time.perf_counter();a,b=bowl_plane(radius,i);c=section(a,b);clo,chi=c.FirstParameter(),c.LastParameter();admission=time.perf_counter()-start
  except Exception as e:
   seed_fail.append({'trial':trial,'fixture':i,'reason':str(e)});loop_fail.append(seed_fail[-1]);continue
  try:
   start=time.perf_counter();signs=set();casebad=False
   for j in range(14):
    t=clo+(chi-clo)*(j+.5)/14;p=c.Value(t)
    au,pa,au1,av1,da=project(a,p);bu,pb,bu1,bv1,db=project(b,p);x,y=polar(au);signs.add((x>=0,y>=0))
    g=math.dist(pa,pb);eq=abs(x*x+y*y-radius*radius);ang=angle(au1,av1,bu1,bv1)
    seed_gap=max(seed_gap,g);seed_circle=max(seed_circle,eq);seed_angle=min(seed_angle,ang);seed_count+=1
    if g>LIM or eq>=LIM or ang<=0:
     casebad=True;seed_bad+=1
     if len(seed_bad_details)<10:seed_bad_details.append({'trial':trial,'fixture':i,'sample':j,'pair_gap':g,'circle_eq':eq,'angle':ang})
   if len(signs)!=4:seed_fail.append({'trial':trial,'fixture':i,'reason':'missing-quadrant','signs':str(signs)})
   seed_t+=admission+time.perf_counter()-start
  except Exception as e:seed_fail.append({'trial':trial,'fixture':i,'reason':str(e)})
  try:
   start=time.perf_counter();samples=[];casebad=False
   for j in range(76):
    t=clo+(chi-clo)*j/75
    if j==75:t=chi
    p=gp_Pnt();tan=gp_Vec();c.D1(t,p,tan)
    au,pa,au1,av1,da=project(a,p);bu,pb,bu1,bv1,db=project(b,p);x,y=polar(au)
    g=math.dist(pa,pb);eq=abs(x*x+y*y-radius*radius)
    loop_gap=max(loop_gap,g);loop_circle=max(loop_circle,eq);loop_stations+=1
    # actual projected original-surface normals determine oriented crossing tangent
    normal_cross=unit(cross(cross(au1,av1),cross(bu1,bv1)))
    # Align actual source intersection tangent with the actual returned curve direction.
    actual_tan=unit(tan.Coord());normal_cross=scale(normal_cross,1 if dot(normal_cross,actual_tan)>=0 else -1)
    samples.append((au,bu,pa,pb,(x,y),normal_cross,actual_tan))
    if g>LIM or eq>=LIM:
     casebad=True;loop_bad+=1
     if len(loop_bad_details)<10:loop_bad_details.append({'trial':trial,'fixture':i,'sample':j,'pair_gap':g,'circle_eq':eq})
   x,z=samples[0],samples[-1]
   uv0=(x[0][0]/5,x[0][1]/4,x[1][0]/2,x[1][1]/4);uv1=(z[0][0]/5,z[0][1]/4,z[1][0]/2,z[1][1]/4)
   uv=math.dist(uv0,uv1);wc=max(math.dist(x[2],z[2]),math.dist(x[3],z[3]))
   align=min(dot(x[5],z[5]),dot(x[6],z[6]))
   winding=sum(math.atan2(p[4][0]*q[4][1]-p[4][1]*q[4][0],dot(p[4],q[4])) for p,q in zip(samples,samples[1:]))
   winderr=abs(abs(winding)-2*math.pi);loop_uv=max(loop_uv,uv);loop_world=max(loop_world,wc);loop_align=min(loop_align,align);loop_winding=max(loop_winding,winderr)
   if uv>1e-7 or wc>LIM or winderr>=.01 or align<=0:loop_fail.append({'trial':trial,'fixture':i,'reason':'closure/winding/orientation','uv':uv,'world':wc,'alignment':align,'winding':winding})
   loop_count+=1;loop_t+=admission+time.perf_counter()-start
  except Exception as e:loop_fail.append({'trial':trial,'fixture':i,'reason':str(e)})
 if trial>=3:seed_times.append(seed_t*1000);loop_times.append(loop_t*1000)
 print(json.dumps({'bowl_trial':trial,'seed_samples':seed_count,'loop_stations':loop_stations,'seed_failures':len(seed_fail),'loop_failures':len(loop_fail)}),flush=True)
se={'fixture':'INT-SEED001','status':'unseeded_curve_seed_surrogate_geometric_pass_not_native_seed_discovery' if not seed_bad and not seed_fail and seed_count==7280 else 'measured_nonmatch_or_incomplete','actual_stock_surface_pairs_attempted':520,'sampled_stock_curve_points':seed_count,'max_pair_gap_mm':seed_gap,'max_circle_equation_error':seed_circle,'min_acute_crossing_angle_deg':seed_angle,'mismatched_samples':seed_bad,'first_bad_samples':seed_bad_details,'failed_fixtures':seed_fail,'scope':'stock complete unseeded GeomAPI_IntSS followed by 14 evenly spaced actual returned curve samples and stock native-UV projection, all four quadrants per fixture; not stock seed-discovery output or subdivision/correction counts','median_ms':statistics.median(seed_times),'p95_ms':max(seed_times)}
lo={'fixture':'INT-LOOP001','status':'closed_curve_station_geometry_pass_not_native_continuation' if not loop_bad and not loop_fail and loop_count==520 and loop_stations==39520 else 'measured_nonmatch_or_incomplete','actual_stock_closed_curves_evaluated':loop_count,'actual_paired_uv_stations':loop_stations,'max_pair_gap_mm':loop_gap,'max_circle_equation_error':loop_circle,'max_normalized_uv_closure':loop_uv,'max_world_closure_mm':loop_world,'min_tangent_alignment':loop_align,'max_abs_winding_error_rad':loop_winding,'mismatched_samples':loop_bad,'first_bad_samples':loop_bad_details,'failed_fixtures':loop_fail,'scope':'actual stock unseeded complete curve, 76 uniformly curve-parameter sampled stations, native UV projection, both supports independent re-evaluation/closure/winding; not same pseudo-arclength continuation algorithm or stock certification','median_ms':statistics.median(loop_times),'p95_ms':max(loop_times)}
print(json.dumps({'provider':'OCCT/OCP7.8.1.1','trials':13,'warmups':3,'measured_trials':10,'reports':[tr,se,lo],'process_peak_RSS_KiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'platform':platform.platform(),'timing_comparable':False,'formal_score':None,'formal_rank':None},indent=2),flush=True)
