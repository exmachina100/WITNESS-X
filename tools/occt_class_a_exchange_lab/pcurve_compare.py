"""Actual stock OCCT STEP entity import + independent exact rational identity and chain jets.
Not stock composition certification or high-level shell transfer."""
import json,math
from fractions import Fraction as F
from pathlib import Path
from OCP import __version__ as version
from OCP.STEPControl import STEPControl_Reader
from OCP.IFSelect import IFSelect_RetDone
from OCP.StepToGeom import StepToGeom
from OCP.StepData import StepData_Factors
from OCP.gp import gp_Pnt,gp_Vec,gp_Pnt2d,gp_Vec2d
P=Path(__file__).resolve().parent;fac=StepData_Factors()
def xyz(p):return (p.X(),p.Y(),p.Z()) if hasattr(p,'Z') else (p.X(),p.Y())
def fv(p):return tuple(F(x) for x in xyz(p))
def add(*a):return tuple(sum(z) for z in zip(*a))
def mul(a,b):return tuple(x*b for x in a)
def norm(a):return math.hypot(*a)
def gap(a,b):return norm(add(a,mul(b,-1)))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def angle(a,b):return math.degrees(math.atan2(norm(cross(a,b)),dot(a,b)))
def read(n):
 r=STEPControl_Reader();assert r.ReadFile(str(P/f'ex00{n}.stp'))==IFSelect_RetDone
 return r,r.StepModel()
def curve(m,id,two=False):
 return (StepToGeom.MakeCurve2d_s if two else StepToGeom.MakeCurve_s)(m.Value(id),fac)
def surf(m,id):return StepToGeom.MakeSurface_s(m.Value(id),fac)
def curve_knots(c):
 return [F(c.Knot(i)) for i in range(1,c.NbKnots()+1) for _ in range(c.Multiplicity(i))]
def greville(k,p,n):return [sum(k[i+1:i+p+1])/p for i in range(n)]
def support_proof(s,twist):
 # Positive polynomial weights; tensor Greville control identity gives exact
 # bilinear graph in each original span by linear reproduction.
 u=[F(s.UKnot(i)) for i in range(1,s.NbUKnots()+1) for _ in range(s.UMultiplicity(i))]
 v=[F(s.VKnot(i)) for i in range(1,s.NbVKnots()+1) for _ in range(s.VMultiplicity(i))]
 gu=greville(u,s.UDegree(),s.NbUPoles());gv=greville(v,s.VDegree(),s.NbVPoles())
 for i,a in enumerate(gu,1):
  for j,b in enumerate(gv,1):
   assert F(s.Weight(i,j))==1 and fv(s.Pole(i,j))==(10*a,10*b,4*a*b+twist*(a-b))
 return [str(x) for x in sorted(set(u))],[str(x) for x in sorted(set(v))]
def homogeneous(c,t):
 # Exact rational de Boor of stored imported binary64 values.
 k=curve_knots(c);p=c.Degree();n=c.NbPoles()
 x=k[0]+t*(k[-1]-k[0]);i=n-1 if x==k[-1] else next(i for i in range(p,n) if k[i]<=x<k[i+1])
 d=[]
 for j in range(i-p,i+1):
  w=F(c.Weight(j+1));assert w>0; d.append(tuple(w*a for a in fv(c.Pole(j+1)))+(w,))
 for r in range(1,p+1):
  for j in range(p,r-1,-1):
   q=i-p+j; a=(x-k[q])/(k[q+p-r+1]-k[q]);d[j]=add(mul(d[j-1],1-a),mul(d[j],a))
 return d[p]
def identity(c,cuts,kind):
 # Cross-product numerators are piecewise polynomial of degree <= p+2.
 # Prove zero by p+3 distinct exact interior stations in each complete
 # span (unisolvent polynomial identity, NOT geometric sample bound).
 # Positive weights ensure nonzero denominator. Thus whole bound exactly0.
 p=c.Degree();maxdegree=p+2
 checks=0
 for a,b in zip(cuts,cuts[1:]):
  for i in range(1,maxdegree+2):
   t=a+(b-a)*F(i,maxdegree+2);h=homogeneous(c,t);w=h[-1]
   if kind=='uv-rational':nums=(2*t,2*t);den=1+t
   elif kind=='xyz-rational':nums=(20*t*(1+t),20*t*(1+t),16*t*t);den=(1+t)**2
   elif kind=='uv-linear':nums=(t,t);den=1
   elif kind=='xyz-linear':nums=(10*t,10*t,4*t*t);den=1
   elif kind=='uv-horizontal':nums=(t,F(0));den=1
   else:raise ValueError(kind)
   assert all(x*den==y*w for x,y in zip(h[:-1],nums))
   checks+=1
 return checks
def curvejet(c,t,two,domain=None):
 if domain is None:domain=(c.FirstParameter(),c.LastParameter())
 a,b=domain;d=b-a;x=a+t*d
 p=gp_Pnt2d() if two else gp_Pnt();vec=gp_Vec2d if two else gp_Vec
 vv=[vec() for _ in range(3)]
 if hasattr(c,'NbKnots'):
  i=c.NbKnots()-1 if x==c.LastParameter() else next(i for i in range(1,c.NbKnots()) if c.Knot(i)<=x<c.Knot(i+1))
  c.LocalD3(x,i,i+1,p,*vv)
 else:c.D3(x,p,*vv)
 return [xyz(p)]+[mul(xyz(v),d**(i+1)) for i,v in enumerate(vv)]
def surfacejet(s,u,v):
 p=gp_Pnt();vs=[gp_Vec() for _ in range(9)]
 if hasattr(s,'NbUKnots'):
  def idx(x,n,k):return n-1 if x==k(n) else next(i for i in range(1,n) if k(i)<=x<k(i+1))
  i,j=idx(u,s.NbUKnots(),s.UKnot),idx(v,s.NbVKnots(),s.VKnot)
  s.LocalD3(u,v,i,i+1,j,j+1,p,*vs)
 else:s.D3(u,v,p,*vs)
 return [xyz(p)]+[xyz(x) for x in vs]
def lift(s,c,t,domain=None):
 (u,v),(a,b),(c2,d),(e,f)=curvejet(c,t,True,domain)
 p,su,sv,suu,svv,suv,suuu,svvv,suuv,suvv=surfacejet(s,u,v)
 j1=add(mul(su,a),mul(sv,b))
 j2=add(mul(su,c2),mul(sv,d),mul(suu,a*a),mul(suv,2*a*b),mul(svv,b*b))
 j3=add(mul(su,e),mul(sv,f),mul(suu,3*a*c2),mul(suv,3*(a*d+b*c2)),mul(svv,3*b*d),mul(suuu,a**3),mul(suuv,3*a*a*b),mul(suvv,3*a*b*b),mul(svvv,b**3))
 return [p,j1,j2,j3],cross(su,sv)
def rational_ref(t):
 d=1+t;r=2*t/d;dr=2/d**2;d2=-4/d**3;d3=12/d**4
 return [(10*r,10*r,4*r*r),(10*dr,10*dr,8*r*dr),(10*d2,10*d2,8*(dr*dr+r*d2)),(10*d3,10*d3,8*(3*dr*d2+r*d3))]
def linear_ref(t):return [(10*t,10*t,4*t*t),(10,10,8*t),(0,0,8),(0,0,0)]
def maxerr(a,b):return max(abs(x-y) for aa,bb in zip(a,b) for x,y in zip(aa,bb))
def refs(m,sid,uid,wid,pid,eid):
 # Actual entity handles, not source text ID inference.
 p=m.Value(pid);e=m.Value(eid);sc=e.EdgeGeometry()
 assert p.BasisSurface()==m.Value(sid) and sc.Curve3d()==m.Value(wid)
 assert p.ReferenceToCurve().ItemsValue(1)==m.Value(uid)
 assert any(sc.AssociatedGeometryValue(i).Pcurve()==p for i in range(1,sc.NbAssociatedGeometry()+1))
def ex56(n):
 r,m=read(n);sid,uid,wid,pid,eid=(7,11,15,13,19) if n==5 else (20,24,31,26,35)
 refs(m,sid,uid,wid,pid,eid)
 s,c,w=surf(m,sid),curve(m,uid,True),curve(m,wid)
 sk=support_proof(s,0);cuts=[F(0),F(1)] if n==5 else list(map(F,[0,.25,.5,.75,1]))
 proof=identity(c,cuts,'uv-rational' if n==5 else 'uv-linear')+identity(w,cuts,'xyz-rational' if n==5 else 'xyz-linear')
 # Actual normalized knot inventory plus graph crossing of u=v=.5.
 def kc(c):
  k=curve_knots(c);return {(x-k[0])/(k[-1]-k[0]) for x in k}
 inventory=sorted(kc(c)|kc(w)|({F(1,2)} if n==6 else set()))
 assert inventory==cuts
 maxa=maxb=maxc=0.;records=[]
 for i in range(33):
  t=i/32.;j,_=lift(s,c,t);k=curvejet(w,t,False);ref=(rational_ref if n==5 else linear_ref)(t)
  ea=maxerr(j,ref);eb=maxerr(k,ref);ec=maxerr(j,k);assert max(ea,eb,ec)<=1e-8
  maxa=max(maxa,ea);maxb=max(maxb,eb);maxc=max(maxc,ec);records.append(dict(t=t,lift=j,edge=k,reference=ref))
 return dict(fixture=f'EXCHANGE-00{n}',roots=r.NbRootsForTransfer(),ids=[sid,uid,wid,pid,eid],surface_knots=sk,composition_degree_bound=(s.UDegree()+s.VDegree())*c.Degree(),partitions=list(map(str,cuts)),exact_homogeneous_identities=proof,whole_position_bound_exact_mm=0.,max_lift_error=maxa,max_edge_error=maxb,max_lift_edge_error=maxc,records=records)
def ex7():
 r,m=read(7);sh=m.Value(122)
 assert sh.NbCfsFaces()==3
 # Traverse actual parsed STEP handles; prove source shared topology and
 # directed exterior cycle, without claiming transfer to a TopoDS shell.
 edges={};verts=set();faces=[]
 def id(q):return next(i for i in range(1,m.NbEntities()+1) if q==m.Value(i))
 for i in range(1,4):
  face=sh.CfsFacesValue(i);faces.append(id(face));assert face.NbBounds()==1
  b=face.BoundsValue(1);assert b.Orientation() and face.SameSense()
  el=b.Bound();path=[]
  for j in range(1,el.NbEdgeList()+1):
   e=el.EdgeListValue(j);a,z=id(e.EdgeStart()),id(e.EdgeEnd());eid=id(e.EdgeElement());verts|={a,z};edges.setdefault(eid,[]).append((a,z))
   path.append((a,z))
  assert all(a[1]==b[0] for a,b in zip(path,path[1:]+path[:1]))
 assert len(edges)==8 and len(verts)==6 and set(faces)=={108,114,121}
 assert sorted(k for k,v in edges.items() if len(v)==2)==[38,65]
 assert all(len(v)==1 or (len(v)==2 and v[0]==v[1][::-1]) for v in edges.values())
 bd=[v[0] for v in edges.values() if len(v)==1];assert len(bd)==6
 cycle=[bd.pop()];start=cycle[0][0]
 while bd:
  q=next(q for q in bd if q[0]==cycle[-1][1]);bd.remove(q);cycle.append(q)
 assert cycle[-1][1]==start
 s1,s2,plane=surf(m,18),surf(m,19),surf(m,21)
 support_proof(s1,0);support_proof(s2,2)
 assert fv(plane.Location())==(0,0,0)
 assert fv(plane.Position().XDirection())==(1,0,0) and fv(plane.Position().YDirection())==(0,1,0)
 uv1,uvp,uv2,uv3=(curve(m,id,True) for id in (28,34,56,61))
 w1,w2=curve(m,25),curve(m,53)
 for ids in ((18,28,25,30,38),(21,34,25,36,38),(18,56,53,58,65),(19,61,53,63,65)):refs(m,*ids)
 cuts=[F(0),F(1)]
 proof=sum(identity(c,cuts,k) for c,k in ((uv1,'uv-horizontal'),(uv2,'uv-rational'),(uv3,'uv-rational'),(w2,'xyz-rational')))
 # Stock LINE translator represents unit-speed UV/XYZ lines; actual
 # original entity magnitude 10 and endpoints give exact parameter 10*t.
 assert fv(uvp.Location())==(0,0) and fv(uvp.Direction())==(1,0)
 assert fv(w1.Position().Location())==(0,0,0) and fv(w1.Position().Direction())==(1,0,0)
 assert F(m.Value(32).Magnitude())==10 and F(m.Value(23).Magnitude())==10
 records=[];ma=mp=mj=me=0.
 for eid,left,right,edge in ((38,(s1,uv1,None),(plane,uvp,(0.,10.)),w1),(65,(s1,uv2,None),(s2,uv3,None),w2)):
  for i in range(33):
   t=i/32.
   a,na=lift(left[0],left[1],t,left[2]);b,nb=lift(right[0],right[1],t,right[2])
   w=curvejet(edge,t,False,(0.,10.) if eid==38 else None)
   pa=gap(a[0],b[0]);ja=max(gap(x,y) for x,y in zip(a,b));ea=max(maxerr(a,w),maxerr(b,w))
   rr=2*t/(1+t);ref=math.degrees(math.atan(.4*t)) if eid==38 else math.degrees(math.acos(max(-1.,min(1.,dot((-4*rr,-4*rr,10),(-4*rr-2,-4*rr+2,10))/(norm((-4*rr,-4*rr,10))*norm((-4*rr-2,-4*rr+2,10)))))))
   ang=angle(na,nb);ae=abs(ang-ref)
   assert pa<=2e-8 and ja<=2e-8 and ea<=1e-8 and ae<=1e-8
   ma=max(ma,ae);mp=max(mp,pa);mj=max(mj,ja);me=max(me,ea)
   records.append(dict(edge=eid,t=t,left=a,right=b,world=w,normal_angle=ang,analytic_angle=ref))
 return dict(fixture='EXCHANGE-007',roots=r.NbRootsForTransfer(),faces=faces,edges=len(edges),vertices=len(verts),boundary_cycle=cycle,euler=3-8+6,genus=0,enclosure_verified=False,exact_homogeneous_identities=proof,whole_both_shared_edge_position_bound_exact_mm=0.,max_seam_position_gap=mp,max_seam_jet_gap=mj,max_individual_jet_component_gap=me,max_angle_error_degrees=ma,records=records)
def main():
 out=[ex56(5),ex56(6),ex7()]
 (P/'pcurve-actual.json').write_text(json.dumps(dict(ocp=version,scope='stock actual STEP low-level entities + independent exact polynomial identities and chain-rule jets; not stock composition operator or whole-shell transfer',rows=out),indent=2))
 for r in out:print({k:v for k,v in r.items() if k!='records'})
if __name__=='__main__':main()
