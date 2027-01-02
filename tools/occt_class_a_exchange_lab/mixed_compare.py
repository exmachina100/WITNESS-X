import json,math
from pathlib import Path
from panel_stock import surf,ssig,coords,valid,elements,version
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.BRepAdaptor import BRepAdaptor_Curve2d
from OCP.BRepOffsetAPI import BRepOffsetAPI_MakeFilling
from OCP.TopAbs import TopAbs_EDGE,TopAbs_FACE
from OCP.TopoDS import TopoDS
from OCP.GeomAbs import GeomAbs_C0,GeomAbs_G1,GeomAbs_G2
from OCP.BRep import BRep_Tool
from OCP.GeomLProp import GeomLProp_SLProps
from OCP.GeomAPI import GeomAPI_ProjectPointOnSurf
from OCP.gp import gp_Pnt,gp_Dir,gp_Vec
P=Path(__file__).resolve().parent

def panel(x0,dx,y0,du,dv,bump):
 p=[]
 for j in range(dv+1):
  row=[]
  for i in range(du+1):
   x=x0+dx*i/du;y=y0+j/dv
   y2=y0*y0+2*y0*j/dv+j*max(j-1,0)/(dv*(dv-1))
   x2=x0*x0+2*x0*dx*i/du+dx*dx*i*max(i-1,0)/(du*(du-1))
   z=.1*y+.03*y2+.01*x2+(.3 if bump and 0<i<du and j in (1,2) else 0.)
   row.append((x,y,z))
  p.append(row)
 return surf(p,[[1.]*(du+1)]*(dv+1),(du,dv),((0.,1.),(0.,1.)))
def face(s):return BRepBuilderAPI_MakeFace(s,0.,1.,0.,1.,1e-8).Face()
def pick(f,uv):
 for e in elements(f,TopAbs_EDGE):
  e=TopoDS.Edge_s(e);c=BRepAdaptor_Curve2d(e,f)
  p=coords(c.Value((c.FirstParameter()+c.LastParameter())/2))
  if math.dist(p,uv)<1e-12:return e
 raise RuntimeError('missing edge')
def props(s,u,v):
 p=GeomLProp_SLProps(s,u,v,2,1e-12);assert p.IsNormalDefined() and p.IsCurvatureDefined()
 n=coords(p.Normal());sign=1 if n[2]>0 else -1;n=tuple(sign*x for x in n)
 ma,mi=gp_Dir(),gp_Dir();p.CurvatureDirections(ma,mi)
 a,b=coords(ma),coords(mi)
 mat=[sign*(p.MaxCurvature()*a[i]*a[j]+p.MinCurvature()*b[i]*b[j]) for i in range(3) for j in range(3)]
 return n,mat
def angle(a,b):
 c=(a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
 return math.degrees(math.atan2(math.hypot(*c),sum(x*y for x,y in zip(a,b))))
def run(i):
 x=2.+.05*i
 seed=panel(x,4.,0.,3,5,True);neighbors=[panel(x,4.,-1.,2,2,False),panel(x,4.,1.,2,2,False),panel(x-4.,4.,0.,2,2,False),panel(x+4.,4.,0.,2,2,False)]
 ss=[ssig(s) for s in [seed]+neighbors];sf=face(seed);nf=[face(s) for s in neighbors]
 orders=[(2,1,0,1)[(j+i)%4] for j in range(4)]
 es=[pick(f,uv) for f,uv in zip(nf,((.5,1.),(.5,0.),(1.,.5),(0.,.5)))]
 dots=[]
 for u,v in ((.25,.25),(.5,.5),(.75,.75),(.25,.75),(.75,.25)):
  p=gp_Pnt();a=gp_Vec();b=gp_Vec();seed.D1(u,v,p,a,b)
  dots.append(dict(u=u,v=v,normalized_dot=a.Dot(b)/(a.Magnitude()*b.Magnitude())))
 assert max(abs(q['normalized_dot']) for q in dots)>1e-8
 row=dict(i=i,orders=orders,source=ss,seed_nonorthogonal=True,seed_orthogonality_stations=dots)
 try:
  m=BRepOffsetAPI_MakeFilling(3,33,2,False,1e-5,1e-8,math.radians(.1),1e-7,8,9)
  m.LoadInitSurface(sf)
  indices=[m.Add(e,f,(GeomAbs_C0,GeomAbs_G1,GeomAbs_G2)[o],True) for e,f,o in zip(es,nf,orders)]
  m.Build()
  row['done']=m.IsDone()
  if not m.IsDone():return row
  out=m.Shape();row['valid']=valid(out,False);row['valid_exact']=valid(out,True)
  fs=elements(out,TopAbs_FACE);assert len(fs)==1;of=TopoDS.Face_s(fs[0]);os=BRep_Tool.Surface_s(of)
  def report(method,j):
   try:return method(j)
   except Exception as exc:return {'error':type(exc).__name__+': '+str(exc)}
  row['stock_report']=[dict(g0=report(m.G0Error,j),g1=report(m.G1Error,j) if o>=1 else None,g2=report(m.G2Error,j) if o>=2 else None) for j,o in zip(indices,orders)]
  row['generated']=[len(list(m.Generated(e))) for e in es]
  row['edges']=[]
  for j,(neighbor,e,f,o) in enumerate(zip(neighbors,es,nf,orders)):
   # Actual source original normalized seam parameter; evaluate output support
   # at closest projection (nearest returned projection, not a certified global lower bound); separately
   # inspect output boundary edge pcurves when matched by generated edge.
   c=BRepAdaptor_Curve2d(e,f)
   gen=[TopoDS.Edge_s(k) for k in m.Generated(e) if k.ShapeType()==TopAbs_EDGE]
   records=[];mx=[0.,0.,0.];fail=0;edge_max=[0.,0.,0.];edge_fail=0
   outc=None;rev=False
   if len(gen)==1:
    try:
     outc=BRepAdaptor_Curve2d(gen[0],of)
     aa,bb=outc.FirstParameter(),outc.LastParameter()
     start=neighbor.Value(*((0.,1.),(0.,0.),(1.,0.),(0.,0.))[j])
     pa=os.Value(*coords(outc.Value(aa)));pb=os.Value(*coords(outc.Value(bb)))
     rev=pb.Distance(start)<pa.Distance(start)
    except Exception:outc=None
   for k in range(33):
    t=k/32.;u,v=((t,1.),(t,0.),(1.,t),(0.,t))[j];p=neighbor.Value(u,v);pr=GeomAPI_ProjectPointOnSurf(p,os,1e-10)
    if pr.NbPoints()==0:fail+=1;continue
    a,b=pr.LowerDistanceParameters();dist=pr.LowerDistance()
    # Compare world-space curvature tensor with normal aligned to +Z,
    # only requested orders, actual nearest projected source point.
    n,sm=props(neighbor,u,v);n2,sm2=props(os,a,b)
    ang=angle(n,n2) if o>=1 else None;shape=math.dist(sm,sm2) if o>=2 else None
    mx=[max(mx[0],dist),max(mx[1],ang or 0.),max(mx[2],shape or 0.)]
    rp=None
    if outc is not None:
     try:
      tt=1-t if rev else t;u2,v2=coords(outc.Value(aa+tt*(bb-aa)))
      pp=os.Value(u2,v2);n3,sm3=props(os,u2,v2);dd=pp.Distance(p);an3=angle(n,n3) if o>=1 else None;sh3=math.dist(sm,sm3) if o>=2 else None
      edge_max=[max(edge_max[0],dd),max(edge_max[1],an3 or 0.),max(edge_max[2],sh3 or 0.)]
      rp=dict(uv=[u2,v2],position=dd,angle=an3,shape=sh3)
     except Exception:edge_fail+=1
    records.append(dict(t=t,source=coords(p),result_uv=[a,b],nearest_returned_projection_distance_mm=dist,angle=ang,shape=shape,generated_edge=rp))
   row['edges'].append(dict(order=o,projection_failures=fail,maxima=mx,records=records,generated_edges=len(gen),generated_edge_maxima=edge_max if outc is not None else None,generated_edge_failures=edge_fail))
 except Exception as exc:row['error']=type(exc).__name__+': '+str(exc)
 assert ss==[ssig(s) for s in [seed]+neighbors]
 return row
def main():
 import sys
 n=int(sys.argv[1]) if len(sys.argv)>1 else 40
 rows=[]
 for i in range(n):
  r=run(i);rows.append(r);print({k:v for k,v in r.items() if k not in ('source','edges')},[e['maxima'] for e in r.get('edges',[])],flush=True)
  (P/'mixed-actual.json').write_text(json.dumps(dict(ocp=version,scope='stock MakeFilling seeded deformation, source nearest-returned projection diagnostics; orthogonal-seed precondition not satisfied, not an equivalent solver',rows=rows),indent=2))
if __name__=='__main__':main()
