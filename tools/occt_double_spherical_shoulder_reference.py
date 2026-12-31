import math
import re
import sys
from OCP.gp import gp_Pnt,gp_Ax1,gp_Dir
from OCP.GC import GC_MakeArcOfCircle
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge,BRepBuilderAPI_MakeWire,BRepBuilderAPI_MakeFace,BRepBuilderAPI_MakeVertex
from OCP.BRepPrimAPI import BRepPrimAPI_MakeRevol
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.GProp import GProp_GProps
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_EDGE,TopAbs_SOLID,TopAbs_SHELL
from OCP.TopoDS import TopoDS

def parts(shape,typ,cast):
    it=TopExp_Explorer(shape,typ); a=[]
    while it.More():
        p=cast(it.Current())
        if not any(p.IsSame(q) for q in a):a.append(p)
        it.Next()
    return a

def p(r,z):return gp_Pnt(r,0,z)
# Two genuinely curved original sphere meridians meeting at r4,z3.
a=p(3.2,.6);j=p(4,3);b=p(3,4)
lower=GC_MakeArcOfCircle(a,p(4*math.sqrt(.9),3-4*math.sqrt(.1)),j).Value()
upper=GC_MakeArcOfCircle(j,p(5/math.sqrt(2),5/math.sqrt(2)),b).Value()
wire=BRepBuilderAPI_MakeWire()
for edge in [BRepBuilderAPI_MakeEdge(p(0,.6),a).Edge(),BRepBuilderAPI_MakeEdge(lower).Edge(),BRepBuilderAPI_MakeEdge(upper).Edge(),BRepBuilderAPI_MakeEdge(b,p(0,4)).Edge(),BRepBuilderAPI_MakeEdge(p(0,4),p(0,.6)).Edge()]:wire.Add(edge)
assert wire.IsDone()
original=BRepPrimAPI_MakeRevol(BRepBuilderAPI_MakeFace(wire.Wire()).Face(),gp_Ax1(p(0,0),gp_Dir(0,0,1)),2*math.pi,True).Shape()
assert BRepCheck_Analyzer(original).IsValid()
select=[]
for edge in parts(original,TopAbs_EDGE,TopoDS.Edge_s):
    c=BRepAdaptor_Curve(edge)
    if 'Circle' in str(c.GetType()):
        cir=c.Circle()
        if abs(cir.Axis().Direction().Z())>1-1e-8 and abs(cir.Location().Z()-3)<1e-8 and abs(cir.Radius()-4)<1e-8:select.append(edge)
assert len(select)==1
rho=.25
r0,r1=4.,5.
z=( (r1-rho)**2-(r0-rho)**2+9.)/6.
r=math.sqrt((r1-rho)**2-z*z)
L=(r*r0/(r0-rho),3+(z-3)*r0/(r0-rho))
H=(r*r1/(r1-rho),z*r1/(r1-rho))
th0=math.atan2(z-3,r); th1=math.atan2(z,r)
assert .6<L[1]<3<H[1]<4
pi=math.pi
sv=lambda R,c,z0,z1:pi*(R*R*(z1-z0)-((z1-c)**3-(z0-c)**3)/3.)
sa=lambda R,z0,z1:2*pi*R*(z1-z0)
F=lambda t:pi*rho*(r*r*math.sin(t)+r*rho*(t+math.sin(t)*math.cos(t))+rho*rho*(math.sin(t)-math.sin(t)**3/3.))
V=sv(4,3,.6,L[1])+sv(5,0,H[1],4)+F(th1)-F(th0)
A=sa(4,.6,L[1])+sa(5,H[1],4)+2*pi*rho*(r*(th1-th0)+rho*(math.sin(th1)-math.sin(th0)))+pi*(3.2**2+3**2)
print('analytic',r,z,L,H,V,A)
args=[arg for arg in sys.argv[1:] if arg!="--tight"]
assert len(args)<=1
path=args[0] if args else None
explicit_tight="--tight" in sys.argv[1:]
points={}
native_result=None
if path:
    marker=re.compile(r"DOUBLE_SPHERE_(?:P|RESULT)")
    prefix=re.compile(r"test [A-Za-z0-9_:]+ \.\.\. (?:ok)?")
    for line in open(path):
        m=list(marker.finditer(line))
        if not m:continue
        assert len(m)==1 and (not line[:m[0].start()] or prefix.fullmatch(line[:m[0].start()]))
        t=line[m[0].start():].split()
        if t[0]=="DOUBLE_SPHERE_RESULT":
            assert native_result is None and len(t)==3
            native_result=tuple(map(float,t[1:]))
            assert all(map(math.isfinite,native_result))
        else:
            assert t[0]=="DOUBLE_SPHERE_P" and len(t)==7
            key=tuple(map(int,t[1:4]))
            assert key not in points
            points[key]=tuple(map(float,t[4:]))
            assert all(map(math.isfinite,points[key]))
    assert native_result is not None
    assert set(points)=={(i,a,b) for i in range(4) for a in (0,4,8,12) for b in (0,4,8,12)}
    assert abs(native_result[0]-V)<=1e-5 and abs(native_result[1]-A)<=1e-4
for tight in ((False,True) if explicit_tight or path is None else (False,)):
    f=BRepFilletAPI_MakeFillet(original)
    if tight:f.SetParams(1e-8,1e-8,1e-8,1e-8,1e-8,1e-6)
    f.Add(rho,select[0]);f.Build();assert f.IsDone()
    s=f.Shape();assert BRepCheck_Analyzer(s).IsValid()
    sol=parts(s,TopAbs_SOLID,TopoDS.Solid_s);assert len(sol)==1
    sh=parts(sol[0],TopAbs_SHELL,TopoDS.Shell_s);assert len(sh)==1
    v,a=GProp_GProps(),GProp_GProps()
    BRepGProp.VolumeProperties_s(sol[0],v,1e-10);BRepGProp.SurfaceProperties_s(sol[0],a,1e-10)
    maxgap=0
    for k in range(16):
        phi=2*pi*k/16
        for j in range(5):
            t=th0+(th1-th0)*j/4
            q=gp_Pnt((r+rho*math.cos(t))*math.cos(phi),(r+rho*math.cos(t))*math.sin(phi),z+rho*math.sin(t))
            dist=BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(q).Vertex(),sh[0]);dist.Perform();assert dist.IsDone();maxgap=max(maxgap,dist.Value())
    native_gap=0.
    for q in points.values():
        dist=BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(gp_Pnt(*q)).Vertex(),sh[0])
        dist.Perform();assert dist.IsDone()
        native_gap=max(native_gap,dist.Value())
    ref_v,ref_a=native_result if native_result else (V,A)
    dv=abs(v.Mass()-ref_v);da=abs(a.Mass()-ref_a)
    passed=dv<=1e-5 and da<=1e-4 and max(maxgap,native_gap)<=1e-6
    print(f"method={'tight' if tight else 'default'} actual_valid_solid=True "
          f"mode={'native' if path else 'analytic-fixture-only'} V={v.Mass():.17g} A={a.Mass():.17g} "
          f"dV={dv:.12g} dA={da:.12g} analytic_landmarks=80 analytic_gap={maxgap:.12g} "
          f"native_landmarks={len(points)} native_gap={native_gap:.12g} result={'PASS' if passed else 'RED'}")
    if tight or (path and not explicit_tight): assert passed
