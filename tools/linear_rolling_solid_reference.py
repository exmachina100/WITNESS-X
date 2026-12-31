"""Independent physical conic integrals and genuine OCCT linear-law fillet.

For the same original box and linear radius at the sharp edge stations,
compare physical mass and actual native landmarks. If OCCT uses a
different contour convention/geometry, report the discrepancy rather
than claiming parity or altering native geometry.
"""
import math
import sys
from scipy.integrate import quad
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_EDGE, TopAbs_SOLID, TopAbs_SHELL
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt
from OCP.Law import Law_Linear

a=3./40.
m=math.sqrt((1.+a*a)/2.)
def section(v):
    d=(1.-v)**2+2.*m*v*(1.-v)+v*v
    dd=2.*(m-1.)*(1.-2.*v)
    y,z=v*v/d,(1.-v)**2/d
    dy,dz=(2.*v*d-v*v*dd)/d**2,(-2.*(1.-v)*d-(1.-v)**2*dd)/d**2
    return z*dy,math.sqrt(dy*dy+dz*dz+a*a*(z*dy-y*dz)**2)
k=quad(lambda v:section(v)[0],0.,1.,epsabs=1e-12)[0]
l=quad(lambda v:section(v)[1],0.,1.,epsabs=1e-12)[0]
volume=24000.-k*40.*(1.+4.+16.)/3.
area=5200.-40.*5.-k*17.+20.*5.*l
print("Independent true linear envelope",volume,area)

shape=BRepPrimAPI_MakeBox(40.,30.,20.).Shape()
operation=BRepFilletAPI_MakeFillet(shape)
it=TopExp_Explorer(shape,TopAbs_EDGE)
seen=[]
picked=0
while it.More():
    edge=TopoDS.Edge_s(it.Current())
    it.Next()
    if any(edge.IsSame(e) for e in seen):
        continue
    seen.append(edge)
    c=BRepAdaptor_Curve(edge)
    p,q=c.Value(c.FirstParameter()),c.Value(c.LastParameter())
    if abs(p.Y())+abs(q.Y())+abs(p.Z()-20.)+abs(q.Z()-20.)<1e-10:
        law=Law_Linear()
        first,last=(1.,4.) if p.X()<q.X() else (4.,1.)
        law.Set(0.,first,40.,last)
        operation.Add(law,edge)
        picked+=1
        print("OCCT contour length",operation.Length(1),"explicit law bounds",law.Bounds(),"stations",[(x,law.Value(x)) for x in (0.,10.,20.,30.,40.)])
assert picked==1
operation.Build()
assert operation.IsDone()
it=TopExp_Explorer(operation.Shape(),TopAbs_SOLID)
assert it.More()
solid=it.Current()
it.Next()
assert not it.More() and BRepCheck_Analyzer(solid).IsValid()
v,s=GProp_GProps(),GProp_GProps()
BRepGProp.VolumeProperties_s(solid,v,1e-10)
BRepGProp.SurfaceProperties_s(solid,s,1e-10)
print("OCCT linear-radius rolling law result",v.Mass(),s.Mass(),
      "independent integral differences",abs(v.Mass()-volume),abs(s.Mass()-area))
# Observe actual OCCT top and south contact curves in physical world X.
# This checks the output contour law, separately from the requested law.
it=TopExp_Explorer(solid,TopAbs_EDGE)
seen=[]
contacts=[]
while it.More():
    edge=TopoDS.Edge_s(it.Current())
    it.Next()
    if any(edge.IsSame(e) for e in seen):
        continue
    seen.append(edge)
    c=BRepAdaptor_Curve(edge)
    points=[c.Value(c.FirstParameter()+(c.LastParameter()-c.FirstParameter())*i/10.) for i in range(11)]
    if max(p.X() for p in points)-min(p.X() for p in points)<30.:
        continue
    if all(abs(p.Z()-20.)<1e-6 and 0.5<p.Y()<5. for p in points):
        contacts.append(("top",max(abs(p.Y()-(1.+a*p.X())) for p in points)))
    elif all(abs(p.Y())<1e-6 and 15.<p.Z()<19.5 for p in points):
        contacts.append(("south",max(abs((20.-p.Z())-(1.+a*p.X())) for p in points)))
print("OCCT observed world-X contact radius residuals",contacts)
if len(sys.argv)>1:
    lines=open(sys.argv[1],encoding="utf-8").read().splitlines()
    rows=[l.split()[1:] for l in lines if l.startswith("NATIVE_LINEAR_ROLLING ")]
    assert len(rows)==1
    nv,na=map(float,rows[0])
    assert abs(nv-volume)<1e-6 and abs(na-area)<1e-5
    points=[tuple(map(float,l.split()[1:])) for l in lines if l.startswith("ROLLING_P ")]
    assert len(points)==357
    it=TopExp_Explorer(solid,TopAbs_SHELL)
    assert it.More()
    shell=it.Current()
    it.Next()
    assert not it.More()
    worst=0.
    for p in points:
        d=BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(gp_Pnt(*p)).Vertex(),shell)
        assert d.IsDone()
        worst=max(worst,d.Value())
    print("Native physical integral residuals",abs(nv-volume),abs(na-area),
          "native landmarks",len(points),"max OCCT gap mm",worst)
    # A different contour parameter/radius convention may yield a valid
    # but geometrically distinct OCCT result. Never claim parity then.
    equivalent=abs(v.Mass()-nv)<1e-5 and abs(s.Mass()-na)<1e-4 and worst<=1e-6
    print("Equivalent observed linear-law geometry" if equivalent else "OCCT result differs; no equivalent-geometry parity assertion")
