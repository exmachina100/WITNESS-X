# Fail closed before importing/executing stock OCP with assertions disabled.
if not __debug__:
    raise RuntimeError("stock comparator requires enabled Python assertions")
from importlib.metadata import version as _package_version
if _package_version("cadquery-ocp") != "7.8.1.1.post1":
    raise RuntimeError("stock comparator requires cadquery-ocp 7.8.1.1.post1")

import math,time,statistics,json,OCP,resource,platform
from fractions import Fraction as F
from OCP.Geom2dInt import Geom2dInt_GInter
from OCP.Geom2dAdaptor import Geom2dAdaptor_Curve
from OCP.Geom2d import Geom2d_BezierCurve,Geom2d_Line,Geom2d_TrimmedCurve
from OCP.TColgp import TColgp_Array1OfPnt2d
from OCP.TColStd import TColStd_Array1OfReal
from OCP.gp import gp_Pnt2d,gp_Dir2d
assert OCP.__version__=='7.8.1.1'
TOL=1e-12 # OCCT internal intersection request, not a replacement benchmark threshold
def curve(y):
 p=TColgp_Array1OfPnt2d(1,3);w=TColStd_Array1OfReal(1,3)
 for i,(x,yy) in enumerate(zip((0.,.5,1.),y),1):
  p.SetValue(i,gp_Pnt2d(x,yy));w.SetValue(i,.5 if i==2 else 1.)
 c=Geom2d_BezierCurve(p,w)
 # Exact installed coefficients and unit native domain.
 assert c.Degree()==2 and c.FirstParameter()==0 and c.LastParameter()==1
 for i,(x,yy) in enumerate(zip((0.,.5,1.),y),1):assert c.Pole(i).Coord()==(x,yy) and c.Weight(i)==(.5 if i==2 else 1.)
 return c
def intersections(a,b):
 ad,bd=Geom2dAdaptor_Curve(a),Geom2dAdaptor_Curve(b)
 op=Geom2dInt_GInter(ad,bd,TOL,TOL)
 assert op.IsDone() and op.NbSegments()==0
 rows=[]
 for i in range(1,op.NbPoints()+1):
  q=op.Point(i);t=q.ParamOnFirst();s=q.ParamOnSecond()
  assert math.isfinite(t) and math.isfinite(s)
  rows.append((t,s,q.Value().Coord(), math.dist(a.Value(t).Coord(),b.Value(s).Coord())))
 return sorted(rows)
def bracket(t,halfwidth):
 # Purely center on actual OCCT parameter; never shift toward the analytic oracle.
 return (math.nextafter(t-halfwidth,-math.inf),math.nextafter(t+halfwidth,math.inf))
def ordinate_numerator(y,t):
 w=(F(1),F(1,2),F(1));b=((1-t)**2,2*t*(1-t),t*t)
 return sum(F(v)*ww*bb for v,ww,bb in zip(y,w,b))
ARC=(.59375,.1875,.59375)
A=(.71875,.4375,.96875)
def line_numerator(t,h):
 return ordinate_numerator(ARC,t)-F(h)*(1-t+t*t)
def pair_numerator(t,b):
 return ordinate_numerator(A,t)-ordinate_numerator(b,t)
def analytic_roots(h):
 d=math.sqrt(1-4*(.59375-h)/(1-h));return ((1-d)*.5,(1+d)*.5)
def check_bracket(t,root,fn):
 l,r=bracket(t,4e-11)
 assert 0<=l<r<=1 and r-l<=1e-10 and l<=root<=r,(t,root,l,r)
 # Strict opposite endpoint signs from original exact stored rational coefficients.
 assert fn(F(l))*fn(F(r))<0,(t,root)
 return r-l,abs(t-root)
arc=curve(ARC);a=curve(A)
metrics={k:0. for k in ('line_width','line_param_error','line_position_residual','graph_width','graph_param_error','graph_second_param_error','graph_position_residual','edge_curve_width','edge_curve_param_error','segment_width','segment_param_error','edge_position_residual')}
times={k:[] for k in ('line','graph','edge')};counts={'line_roots':0,'graph_roots':0,'segment_hits':0}
def mx(k,v):metrics[k]=max(metrics[k],v)
for trial in range(13):
 start=time.perf_counter()
 for i in range(64):
  h=.475+.09*i/63
  line=Geom2d_Line(gp_Pnt2d(0,h),gp_Dir2d(1,0))
  hits=intersections(arc,line);assert len(hits)==2,(i,h,hits)
  for (t,s,xyz,res),root in zip(hits,analytic_roots(h)):
   width,error=check_bracket(t,root,lambda x:line_numerator(x,h))
   mx('line_width',width);mx('line_param_error',error);mx('line_position_residual',res);counts['line_roots']+=1
 if trial>=3:times['line'].append((time.perf_counter()-start)*1000)
 start=time.perf_counter()
 for i in range(64):
  h=.46875+i/1024
  B=(.125+h,.25+h,.375+h)
  b=curve(B);hits=intersections(a,b);assert len(hits)==2,(i,h,hits)
  for (t,s,xyz,res),root in zip(hits,analytic_roots(h)):
   width,error=check_bracket(t,root,lambda x:pair_numerator(x,B))
   width2,error2=check_bracket(s,root,lambda x:pair_numerator(x,B))
   mx('graph_width',max(width,width2));mx('graph_param_error',error);mx('graph_second_param_error',error2);mx('graph_position_residual',res);counts['graph_roots']+=1
 if trial>=3:times['graph'].append((time.perf_counter()-start)*1000)
 start=time.perf_counter()
 for i in range(64):
  shift=i/4096;lo=.0625+shift;hi=.375+shift;length=hi-lo
  line=Geom2d_Line(gp_Pnt2d(lo,.5),gp_Dir2d(1,0))
  seg=Geom2d_TrimmedCurve(line,0.,length)
  assert seg.FirstParameter()==0 and seg.LastParameter()==length
  hits=intersections(arc,seg);assert len(hits)==1,(i,hits)
  t,s,xyz,res=hits[0]
  width,error=check_bracket(t,.25,lambda x:line_numerator(x,.5))
  # Geom2d_Line is distance-parametrised; normalize actual returned parameter
  # to the original segment's [0,1] coordinate before enclosing.
  sp=s/length;sl,sr=bracket(sp,4e-9)
  root=(F(5,26)-F(lo))/F(length)
  assert 0<=sl<F(root)<sr<=1 and sr-sl<=1e-8,(sp,sl,sr,root)
  assert (F(lo)+F(length)*F(sl)-F(5,26))*(F(lo)+F(length)*F(sr)-F(5,26))<0
  mx('edge_curve_width',width);mx('edge_curve_param_error',error);mx('segment_width',sr-sl);mx('segment_param_error',abs(sp-float(root)));mx('edge_position_residual',res);counts['segment_hits']+=1
 if trial>=3:times['edge'].append((time.perf_counter()-start)*1000)
 print(json.dumps({'trial':trial,'counts':counts}),flush=True)
assert counts=={'line_roots':1664,'graph_roots':1664,'segment_hits':832}
print(json.dumps({'fixtures':['INT-001','INT-002'],'provider':'OCCT/OCP7.8.1.1','status':'pass','trials':13,'warmups':3,'measured_trials':10,'counts':counts,'metrics':metrics,'limits':{'line_and_graph_bracket_width':1e-10,'segment_width':1e-8},'semantic_scope':'actual OCCT Geom2dInt_GInter returned simple intersection parameters; independent fixed-width outward brackets centered only on returned points, verified analytic containment and exact original stored rational endpoint signs; OCCT does not itself return these brackets; no certified general interval solver or non-simple result claim','timing':{k:{'median_ms':statistics.median(v),'p95_ms':max(v)} for k,v in times.items()},'RSS_KiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'platform':platform.platform(),'timing_comparable':False,'formal_score':None,'formal_rank':None},indent=2))
