"""Recovered independent original-input same mathematical laws, not stock
OCCT solvers. Actual fresh OCCT surfaces; no native target input, timing,
stock parity, formal score or old raw evidence claim.
"""
import math,json
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from panel_stock import c2,c3,surf,wire,make_face,valid,ssig,sig,coords,elements,GAP,UV,version
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.BRepClass import BRepClass_FaceClassifier
from OCP.TopAbs import TopAbs_IN,TopAbs_ON,TopAbs_EDGE
from OCP.BRepAdaptor import BRepAdaptor_Curve2d,BRepAdaptor_Surface
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt,gp_Pnt2d,gp_Vec,gp_Vec2d
def add(a,b):return [x+y for x,y in zip(a,b)]
def scale(a,d):return [x*d for x in a]
def mul(a,b):
 m,n=len(a)-1,len(b)-1
 return [sum(a[i]*b[k-i]*F(math.comb(m,i)*math.comb(n,k-i),math.comb(m+n,k)) for i in range(max(0,k-n),min(m,k)+1)) for k in range(m+n+1)]
def power(a,n):
 out=[F(1)]
 for _ in range(n):out=mul(out,a)
 return out
def split(a,t):
 row=list(a);l=[row[0]];r=[row[-1]]
 while len(row)>1:
  row=[(1-t)*x+t*y for x,y in zip(row,row[1:])];l.append(row[0]);r.append(row[-1])
 return l,list(reversed(r))
def restrict(a):
 l,_=split(a,F(11,12));_,r=split(l,F(1,11));return r
def jets(s,u,v):
 p=gp_Pnt();a,b,aa,bb,ab=(gp_Vec() for _ in range(5));s.D2(u,v,p,a,b,aa,bb,ab)
 return tuple(np.array(coords(x)) for x in (p,a,b,aa,bb,ab))
def norm(v):return float(np.linalg.norm(v))
def angle(a,b):return math.degrees(math.atan2(norm(np.cross(a,b)),float(np.dot(a,b))))
def validate_face(s):
 f=BRepBuilderAPI_MakeFace(s,GAP);assert f.IsDone() and valid(f.Face())
def ribbon():
 # Frozen original side support and actual original pcurves at native domains.
 p=[[(1500*(i/2),650*(j/2),(50 if i==2 else 0)+(20 if j==2 else 0)+15*(i/2)*(j/2)) for i in range(3)] for j in range(3)]
 s=surf(p,[[1.]*3 for _ in range(3)],(2,2),((2.,8.),(10.,20.)))
 outer=[(3.,13.),(7.,13.),(7.,18.),(3.,18.)]
 c=[c2([(3.,13.),(5.,12.),(7.,13.)],[1.,.7,1.],(-2.,4.),2)]+[c2([outer[i],outer[(i+1)%4]],[1.,1.],(-2.,4.),1) for i in range(1,4)]
 orig=ssig(s);cs=[sig(x) for x in c];face,raw=make_face(s,wire(s,c,(-2.,4.)))
 assert raw["validated_BRepCheck_exact"]
 assert ssig(BRepAdaptor_Surface(face,False).BSpline())==orig
 actual=[sig(BRepAdaptor_Curve2d(TopoDS.Edge_s(e),face).BSpline()) for e in elements(face,TopAbs_EDGE)]
 assert sorted(map(str,actual))==sorted(map(str,cs))
 w=[F.from_float(c[0].Weight(i)) for i in range(1,4)]
 uv=[tuple(map(F.from_float,coords(c[0].Pole(i)))) for i in range(1,4)]
 U=restrict([p[0]*q for p,q in zip(uv,w)]);V=restrict([p[1]*q for p,q in zip(uv,w)]);w=restrict(w)
 A=scale(add(U,scale(w,-2)),F(1,6));B0=scale(add(V,scale(w,-10)),F(1,10));B1=add(B0,scale(w,F(1,20)))
 W=mul(w,w);X=scale(mul(A,w),1500);Y0=scale(mul(B0,w),650);Y1=scale(mul(B1,w),650)
 Y=[Y0,scale(add(Y0,Y1),F(1,2)),Y1]
 AA=scale(mul(A,A),50);AB0=scale(mul(A,B0),15);AB1=scale(mul(A,B1),15)
 Z=[add(add(AA,a),scale(b,20)) for a,b in zip([AB0,scale(add(AB0,AB1),F(1,2)),AB1],[mul(B0,B0),mul(B0,B1),mul(B1,B1)])]
 H=[[(X[i],Y[j][i],Z[j][i],W[i]) for i in range(5)] for j in range(3)]
 Q=[[tuple(x[k]/x[3] for k in range(3)) for x in row] for row in H];WW=[W]*3
 out=surf(Q,WW,(4,2),((-1.5,3.5),(0.,1.)));validate_face(out)
 assert out.Bounds()==(-1.5,3.5,0.,1.)
 flat=[x for row in H for x in row];actual=[]
 for j in range(3):
  for i in range(5):
   v=coords(out.Pole(i+1,j+1));w0=F.from_float(out.Weight(i+1,j+1))
   assert v==tuple(map(float,Q[j][i])) and w0==F.from_float(float(W[i]))
   actual.append(tuple(F.from_float(x)*w0 for x in v)+(w0,))
 lo=min(x[3] for x in flat);la=min(x[3] for x in actual);dw=max(abs(x[3]-y[3]) for x,y in zip(flat,actual))
 bound=sum(max(abs(x[k]-y[k]) for x,y in zip(flat,actual))/la+max(abs(x[k]) for x in flat)*dw/(lo*la) for k in range(3))
 rec=[]
 for i in range(17):
  t=-1.5+5*i/16;g=gp_Pnt2d();d=gp_Vec2d();c[0].D1(t,g,d)
  for j in range(9):
   h=j/8;u,v=g.X(),g.Y()+.5*h;a,b=(u-2)/6,(v-10)/10
   state=BRepClass_FaceClassifier(face,gp_Pnt2d(u,v),UV).State();assert state in(TopAbs_IN,TopAbs_ON)
   x,du,dv,_,dvv,_=jets(out,t,h);world=np.array((1500*a,650*b,50*a*a+20*b*b+15*a*b))
   A0=np.array((250.,0.,(100*a+15*b)/6));B=np.array((0.,65.,(40*b+15*a)/10))
   rec.append(dict(t=t,s=h,uv=(u,v),gap=norm(x-world),first=max(norm(du-A0*d.X()-B*d.Y()),norm(dv-.5*B)),second=norm(dvv-np.array((0.,0.,.1)))))
 assert ssig(s)==orig and [sig(x) for x in c]==cs
 metrics=[max(x[k] for x in rec) for k in ("gap","first","second")]
 assert all(x<=GAP for x in metrics) and bound<=F.from_float(GAP)
 return dict(scope="independent exact homogeneous rational pullback, actual OCCT face, not stock",original_surface=orig,original_curves=cs,actual_output=ssig(out),actual_valid=True,stations=rec,metrics=metrics,whole_rounding_bound_mm=float(bound))
def guide_source(patch):
 x=[100.,1100.] if patch==0 else [1100.,2100.];y=[250.,450.] if patch==0 else [450.,650.]
 a=[v/2200 for v in x];b=[v/900 for v in y]
 p=[a[0]*(1-a[0]),(a[0]*(1-a[1])+a[1]*(1-a[0]))/2,a[1]*(1-a[1])]
 q=[b[0]*(1-b[0]),(b[0]*(1-b[1])+b[1]*(1-b[0]))/2,b[1]*(1-b[1])]
 z=[0.]*5;C2=[1.,2.,1.];C4=[1.,4.,6.,4.,1.]
 for i in range(3):
  for j in range(3):z[i+j]+=480.*p[i]*q[j]*C2[i]*C2[j]/C4[i+j]
 pts=[(x[0]+(x[1]-x[0])*(i/4),y[0]+(y[1]-y[0])*(i/4),z[i]) for i in range(5)]
 # Actual prior native emitted weights observed in previous execution;
 # original raw input file lost, so freshly source-transcribed inputs.
 w=[1.]*5 if patch==0 else [1.,.8,.6400000000000001,.5120000000000001,.4096000000000002]
 return c3(pts,w,(2.,7.),4),[tuple(map(F.from_float,p)) for p in pts],list(map(F.from_float,w))
def basis(A,W,i):
 return scale(mul(power(A,i),power(add(W,scale(A,-1)),3-i)),math.comb(3,i))
def equations(patch):
 c,p,w=guide_source(patch);N=[[x[k]*q for x,q in zip(p,w)] for k in range(3)]
 u=scale(add(N[0],scale(w,-1100*patch)),F(1,1100));v=scale(N[1],F(1,900)) if patch==0 else add(w,scale(N[1],F(-1,900)))
 D=power(w,6);assert min(D)>0
 B=[[mul(basis(u,w,i),basis(v,w,j)) for i in range(4)] for j in range(4)];T=[mul(n,power(w,5)) for n in N]
 C=[]
 for k in range(6):
  j=1+k//3;i=1+k%3
  if patch==0:a=B[j][i]
  else:
   r=3-j
   if i==1:a=B[r][2]
   elif i==2:a=add(scale(B[r][1],-1),scale(B[r][2],-4))
   else:a=add(add(B[r][0],scale(B[r][1],2)),scale(B[r][2],4))
  C.append(a)
 return c,B,T,D,[[a[t]/D[t] for a in C] for t in range(25)],[T[2][t]/D[t] for t in range(25)]
def rref(rows,n):
 a=[list(x) for x in rows];piv=[];k=0
 for i in range(n):
  j=next((j for j in range(k,len(a)) if a[j][i]),None)
  if j is None:continue
  a[j],a[k]=a[k],a[j];d=a[k][i];a[k]=[x/d for x in a[k]]
  for j in range(len(a)):
   if j!=k and a[j][i]:
    d=a[j][i];a[j]=[x-d*y for x,y in zip(a[j],a[k])]
  piv.append(i);k+=1
 return a,piv
def solve(rows,rhs):
 a,piv=rref(rows,6);assert len(piv)==5
 free=next(i for i in range(6) if i not in piv);null=[F(0)]*6;null[free]=1
 for j,i in enumerate(piv):null[i]=-a[j][free]
 assert all(sum(x*y for x,y in zip(row,null))==0 for row in rows)
 P=[[F(int(i==j)) for i in range(6)] for j in range(6)]
 for offset in(0,3):
  for v in((0,0,1),(0,-1,2),(1,-4,4)):P.append([F(v[i-offset]) if offset<=i<offset+3 else F(0) for i in range(6)])
 G=[[sum(p[i]*p[j] for p in P) for j in range(6)] for i in range(6)]
 normal=[[sum(r[i]*r[j] for r in rows) for j in range(6)] for i in range(6)]
 rhs2=[sum(r[i]*v for r,v in zip(rows,rhs)) for i in range(6)]
 orth=[sum(null[i]*G[i][j] for i in range(6)) for j in range(6)]
 a,piv=rref([r+[v] for r,v in zip(normal,rhs2)]+[orth+[F(0)]],6)
 assert len(piv)==6 and all(not r[-1] for r in a[6:])
 x=[r[-1] for r in a[:6]];assert sum(u*v for u,v in zip(orth,x))==0
 return x,null,max(abs(sum(a*b for a,b in zip(row,x))-v) for row,v in zip(rows,rhs))
def shape(j,s):
 _,a,b,aa,bb,ab=j;n=np.cross(a,b);n*=s/norm(n);J=np.column_stack((a,b));I=J.T@J
 II=np.array(((n@aa,n@ab),(n@ab,n@bb)));inv=np.linalg.inv(I)
 return n,J@inv@II@inv@J.T
def network():
 eq=[equations(i) for i in range(2)];x,null,res=solve(eq[0][4]+eq[1][4],eq[0][5]+eq[1][5])
 grids=[];surfaces=[];refs=[];lower=[]
 for p in range(2):
  seed=[[(1100.*p+1100.*i/3.,900.*j/3. if p==0 else 900.-900.*j/3.,0.) for i in range(4)] for j in range(4)]
  z=[[F(0)]*4 for _ in range(4)]
  for j in (1,2):
   a,b,c=x[3*(j-1):3*j]
   if p==0:z[j][1:]=[a,b,c]
   else:z[3-j][:3]=[c,2*c-b,4*c-4*b+a]
  dom=((-2.,2.),(10.,30.)) if p==0 else ((4.,8.),(-3.,3.))
  s=surf([[seed[j][i][:2]+(float(z[j][i]),) for i in range(4)] for j in range(4)],[[1.]*4 for _ in range(4)],(3,3),dom);validate_face(s)
  ref=surf(seed,[[1.]*4 for _ in range(4)],(3,3),dom)
  g=[[tuple(map(F.from_float,coords(s.Pole(i+1,j+1)))) for i in range(4)] for j in range(4)]
  assert all(g[j][i][:2]==tuple(map(F.from_float,seed[j][i][:2])) for j in range(4) for i in range(4))
  dx=[g[0][i+1][0]-g[0][i][0] for i in range(3)];dy=[(g[j+1][0][1]-g[j][0][1])*(1 if p==0 else -1) for j in range(3)]
  l=9*min(dx)*min(dy)/F.from_float((dom[0][1]-dom[0][0])*(dom[1][1]-dom[1][0]));assert l>0
  grids.append(g);surfaces.append(s);refs.append(ref);lower.append(float(l))
 guides=[];bounds=[];gap=tangent=0.
 for p,(c,B,T,D,_,_) in enumerate(eq):
  g=grids[p]
  errors=[max(abs(sum(g[j][i][k]*B[j][i][t] for j in range(4) for i in range(4))-T[k][t])/D[t] for t in range(25)) for k in range(3)]
  bounds.append(math.nextafter(float(sum(errors)),math.inf))
  for j in range(33):
   t=2+5*j/32;q=gp_Pnt();d=gp_Vec();c.D1(t,q,d);px,py,pz=coords(q);dx,dy,dz=coords(d)
   u,v=(-2+4*px/1100,10+20*py/900) if p==0 else (4+4*(px-1100)/1100,3-6*py/900)
   ut,vt=4*dx/1100,(20 if p==0 else -6)*dy/900
   a=jets(surfaces[p],u,v);eg=norm(a[0]-np.array(coords(q)));et=angle(a[1]*ut+a[2]*vt,np.array(coords(d)))
   gap=max(gap,eg);tangent=max(tangent,et);guides.append(dict(patch=p,t=t,uv=(u,v),gap=eg,tangent=et))
 seam=[];sg=sn=ss=0.
 for i in range(17):
  t=i/16;a=jets(surfaces[0],2.,10+20*t);b=jets(surfaces[1],4.,3-6*t);n1,s1=shape(a,1);n2,s2=shape(b,-1)
  v=(norm(a[0]-b[0]),angle(n1,n2),norm(s1-s2));sg=max(sg,v[0]);sn=max(sn,v[1]);ss=max(ss,v[2]);seam.append(v)
 outer=drift=0.
 for p,s in enumerate(surfaces):
  ref=refs[p];u0,u1,v0,v1=s.Bounds()
  for j in range(4):
   for i in range(4):
    a=coords(s.Pole(i+1,j+1));b=coords(ref.Pole(i+1,j+1));drift=max(drift,math.dist(a[:2],b[:2]))
    if j in(0,3) or i==(0 if p==0 else 3):assert a==b
  for k in range(17):
   t=k/16;u=u0+(u1-u0)*t;v=v0+(v1-v0)*t
   for q in((u,v0),(u,v1),((u0 if p==0 else u1),v)):outer=max(outer,math.dist(coords(s.Value(*q)),coords(ref.Value(*q))))
 ridge=surfaces[0].Value(2.,20.).Z();metrics=[gap,max(bounds),tangent,sg,sn,ss,outer,drift]
 assert ridge>25 and all(v<=GAP for v in metrics)
 return dict(scope="independent original rational coefficient solve, rank5/nullspace minimum displacement, actual OCCT patches; no stock joint solver",input_source="transcribed original frozen source + prior observed exact guide weights; original native raw input emitter lost",original_guides=[sig(a[0]) for a in eq],original_seeds=[ssig(a) for a in refs],actual_outputs=[ssig(a) for a in surfaces],actual_valid=[True,True],rank=5,null=[str(a) for a in null],residual=float(res),ridge=ridge,positive_projected_lowers=lower,metrics=metrics,guide_stations=guides,seam_stations=seam)
if __name__=="__main__":
 p=Path(__file__).with_name("panel-same-law-actual.json");r=dict(ocp_version=version,P004=ribbon(),P002=network())
 p.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
 print("P004",r["P004"]["metrics"],"rounding",r["P004"]["whole_rounding_bound_mm"],"stations",len(r["P004"]["stations"]))
 print("P002",r["P002"]["metrics"],"rank",r["P002"]["rank"],"ridge",r["P002"]["ridge"],"stations",len(r["P002"]["guide_stations"]))
