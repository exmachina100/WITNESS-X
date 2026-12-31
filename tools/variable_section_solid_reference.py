"""Independent physical circular-section integrals and OCCT law diagnostic.

OCCT's variable-radius rolling operator is intentionally NOT assumed to
use the same perpendicular-section law as the native exact construction.
The matching reference for native geometry is the independent integral.
"""
import math
import sys
from scipy.integrate import quad
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_EDGE, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.TColgp import TColgp_Array1OfPnt2d
from OCP.gp import gp_Pnt2d

r=lambda x: 1.+11.*(x/40.)-10.*(x/40.)**2
dr=lambda x: (11.-20.*x/40.)/40.
vol=24000.-(1.-math.pi/4.)*quad(lambda x:r(x)**2,0.,40.,epsabs=1e-10)[0]
band=quad(lambda x:quad(lambda theta:r(x)*math.sqrt(1.+dr(x)**2*(math.sin(theta)+math.cos(theta)-1.)**2),0.,math.pi/2.,epsabs=1e-10)[0],0.,40.,epsabs=1e-10)[0]
area=5200.-2.*quad(r,0.,40.,epsabs=1e-10)[0]-(1.-math.pi/4.)*(1.+4.)+band
print("Independent circular-section integral",vol,area)
if len(sys.argv)>1:
    lines=open(sys.argv[1],encoding="utf-8").read().splitlines()
    row=[l.split()[1:] for l in lines if l.startswith("NATIVE_VARIABLE_SOLID ")]
    assert len(row)==1
    nv,na=map(float,row[0])
    assert abs(nv-vol)<1e-6 and abs(na-area)<1e-5
    print("Native vs independent integral",nv,na,"absolute differences",abs(nv-vol),abs(na-area))

# Distinct OCCT variable rolling law using the same three station values.
box=BRepPrimAPI_MakeBox(40.,30.,20.).Shape()
fillet=BRepFilletAPI_MakeFillet(box)
it=TopExp_Explorer(box,TopAbs_EDGE)
seen=[]
count=0
while it.More():
    e=TopoDS.Edge_s(it.Current())
    it.Next()
    if any(e.IsSame(o) for o in seen):
        continue
    seen.append(e)
    c=BRepAdaptor_Curve(e)
    a,b=c.Value(c.FirstParameter()),c.Value(c.LastParameter())
    if abs(a.Y())+abs(b.Y())+abs(a.Z()-20.)+abs(b.Z()-20.)<1e-10:
        values=TColgp_Array1OfPnt2d(1,3)
        radii=(1.,4.,2.) if a.X()<b.X() else (2.,4.,1.)
        for i,(t,q) in enumerate(zip((0.,0.5,1.),radii),1):
            values.SetValue(i,gp_Pnt2d(t,q))
        fillet.Add(values,e)
        count+=1
assert count==1
fillet.Build()
if fillet.IsDone():
    it=TopExp_Explorer(fillet.Shape(),TopAbs_SOLID)
    assert it.More()
    solid=it.Current()
    it.Next()
    assert not it.More() and BRepCheck_Analyzer(solid).IsValid()
    v,a=GProp_GProps(),GProp_GProps()
    BRepGProp.VolumeProperties_s(solid,v,1e-10)
    BRepGProp.SurfaceProperties_s(solid,a,1e-10)
    print("OCCT distinct variable rolling law diagnostic",v.Mass(),a.Mass(),"not a same-geometry parity assertion")
else:
    print("OCCT variable rolling law not completed; no parity assertion")
