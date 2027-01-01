#!/usr/bin/env python3
"""Independent actual binary64/Fraction and OCCT rational trim audit."""
import collections
import csv
import math
import struct
import sys
from fractions import Fraction as F

from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeWire
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass import BRepClass_FaceClassifier
from OCP.BRepGProp import BRepGProp
from OCP.BRepLib import BRepLib
from OCP.Geom import Geom_BSplineSurface
from OCP.Geom2d import Geom2d_BSplineCurve
from OCP.GProp import GProp_GProps
from OCP.TColgp import TColgp_Array1OfPnt2d, TColgp_Array2OfPnt
from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal, TColStd_Array2OfReal
from OCP.TopAbs import TopAbs_IN, TopAbs_ON, TopAbs_OUT, TopAbs_WIRE
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt, gp_Pnt2d, gp_Vec, gp_Vec2d

def number(s):
    return struct.unpack(">d", bytes.fromhex(s))[0]

def nums(row):
    return tuple(map(number, row))

def coord(p):
    return (p.X(), p.Y(), p.Z())

def maxgap(a, b):
    return max(abs(x-y) for x,y in zip(a,b))

def axis_data(axis):
    degree, knots = axis
    count = collections.Counter(knots)
    k = TColStd_Array1OfReal(1, len(count))
    m = TColStd_Array1OfInteger(1, len(count))
    for i,(value,mult) in enumerate(count.items(),1):
        k.SetValue(i,value)
        m.SetValue(i,mult)
    return degree,k,m

def make_surface(record):
    u, v=record["axes"]["u"],record["axes"]["v"]
    nu,nv=len(u[1])-u[0]-1,len(v[1])-v[0]-1
    p=TColgp_Array2OfPnt(1,nu,1,nv)
    w=TColStd_Array2OfReal(1,nu,1,nv)
    for i,point in record["poles"].items():
        x,y,z,weight=point
        p.SetValue(i%nu+1,i//nu+1,gp_Pnt(x,y,z))
        w.SetValue(i%nu+1,i//nu+1,weight)
    du,uk,um=axis_data(u)
    dv,vk,vm=axis_data(v)
    return Geom_BSplineSurface(p,w,uk,vk,um,vm,du,dv,False,False)

def make_curve(record):
    poles=record["poles"]
    p=TColgp_Array1OfPnt2d(1,len(poles))
    w=TColStd_Array1OfReal(1,len(poles))
    for i,(x,y,weight) in poles.items():
        p.SetValue(i+1,gp_Pnt2d(x,y))
        w.SetValue(i+1,weight)
    d,k,m=axis_data(record["axis"])
    return Geom2d_BSplineCurve(p,w,k,m,d,False)

def bezier_basis(t, knots):
    # All actual source spans in this bounded fixture are single quadratic
    # rational Beziers, including restricted original pcurves.
    a,b=map(F,(knots[0],knots[-1]))
    assert knots==((float(a),)*3+(float(b),)*3)
    s=(F(t)-a)/(b-a)
    return ((1-s)**2,2*s*(1-s),s*s),(-2*(1-s)/(b-a),2*(1-2*s)/(b-a),2*s/(b-a))

def quotient_jet(poles, basis, deriv):
    n=len(poles[0])-1
    q=[tuple(map(F,p)) for p in poles]
    den=sum(b*p[-1] for b,p in zip(basis,q))
    den1=sum(b*p[-1] for b,p in zip(deriv,q))
    assert den>0
    val=[sum(b*p[-1]*p[d] for b,p in zip(basis,q))/den for d in range(n)]
    d1=[(sum(b*p[-1]*p[d] for b,p in zip(deriv,q))-val[d]*den1)/den for d in range(n)]
    return val,d1

def exact_station(record, arc, t):
    b,d=bezier_basis(t,arc["axis"][1])
    uv,uv_d=quotient_jet(list(arc["poles"].values()),b,d)
    u,du=bezier_basis(uv[0],record["axes"]["u"][1])
    v,dv=bezier_basis(uv[1],record["axes"]["v"][1])
    b=[x*y for y in v for x in u]
    d=[dx*y*uv_d[0]+x*dy*uv_d[1] for y,dy in zip(v,dv) for x,dx in zip(u,du)]
    xyz,xyz_d=quotient_jet(list(record["poles"].values()),b,d)
    return tuple(map(float,uv+uv_d)),tuple(map(float,xyz+xyz_d))

def signed_ring(curves):
    pp=[]
    for c in curves:
        a,b=c.FirstParameter(),c.LastParameter()
        for k in range(32):
            p=c.Value(a+(b-a)*k/32)
            pp.append((p.X(),p.Y()))
    return sum(x0*y1-x1*y0 for (x0,y0),(x1,y1) in zip(pp,pp[1:]+pp[:1]))

def face(record,surface,curves):
    ring_ids=sorted({i for i,j in curves})
    wires=[]
    for i in ring_ids:
        cs=[curves[i,j] for j in sorted(j for k,j in curves if k==i)]
        mk=BRepBuilderAPI_MakeWire()
        for c in cs:
            edge=BRepBuilderAPI_MakeEdge(c,surface)
            assert edge.IsDone(),"actual OCCT pcurve edge construction"
            mk.Add(edge.Edge())
        assert mk.IsDone(),"actual OCCT wire construction"
        w=mk.Wire()
        assert BRepLib.BuildCurves3d_s(w,1e-8), "actual OCCT 3D edge construction"
        # Native storage gives outer and hole meaning by ring index rather
        # than orientation. Use OCCT material sense, preserving curve data.
        if (signed_ring(cs)>0)!=(i==0):
            w=TopoDS.Wire_s(w.Reversed())
        wires.append(w)
    mk=BRepBuilderAPI_MakeFace(surface,wires[0],True)
    for w in wires[1:]:
        mk.Add(w)
    assert mk.IsDone(),"OCCT trimmed face construction"
    f=mk.Face()
    assert BRepCheck_Analyzer(f).IsValid(),"actual OCCT trimmed face validity"
    e=TopExp_Explorer(f,TopAbs_WIRE)
    n=0
    while e.More():
        n+=1
        e.Next()
    assert n==len(wires)
    return f

def record():
    return {"axes":{},"poles":{},"arcs":{},"stations":[],"members":[]}

def main(path):
    records=collections.defaultdict(record)
    targets={}
    with open(path, newline="") as source:
        for row in csv.reader(source):
            typ,case=row[:2]
            if typ=="target":
                targets[case]=nums(row[2:])
                continue
            phase,region=row[2:4]
            r=records[case,phase,region]
            q=row[4:]
            if typ=="axis":
                r["axes"][q[0]]=(int(q[1]),nums(q[2:]))
            elif typ=="pole":
                r["poles"][int(q[0])]=nums(q[1:])
            elif typ=="arcaxis":
                r["arcs"][int(q[0]),int(q[1])]={"axis":(int(q[2]),nums(q[3:])),"poles":{}}
            elif typ=="arcpole":
                r["arcs"][int(q[0]),int(q[1])]["poles"][int(q[2])]=nums(q[3:])
            elif typ=="station":
                r["stations"].append((int(q[0]),int(q[1]),number(q[2]),nums(q[3:7]),nums(q[7:])))
            elif typ=="member":
                r["members"].append((nums(q[:2]),q[2]))
            else:
                raise AssertionError(typ)
    assert len(records)==12 and set(targets)=={"open","closed"}
    for case in targets:
        orig=records[case,"original","whole"]
        changed=records[case,"edited","whole"]
        assert orig["axes"]==changed["axes"]
        for i,p in orig["poles"].items():
            q=changed["poles"][i]
            assert tuple(map(F,q))==tuple(map(F,((*targets[case],p[3]) if i==4 else p))), (case,i,p,q)
        for region in ("whole","first","second"):
            a,b=records[case,"original",region],records[case,"edited",region]
            assert a["arcs"]==b["arcs"],"original rational trim maps changed"
            assert a["poles"]==orig["poles"] and b["poles"]==changed["poles"]
            assert a["axes"]==b["axes"]==orig["axes"]
        # Shared interface uses the same exact rational control polygon in
        # opposite traversal, with the same native span and weights. Together
        # with identical support data this proves equality over the entire
        # cutter, not merely at the diagnostic stations.
        for phase in ("original","edited"):
            first=records[case,phase,"first"]["arcs"]
            second=records[case,phase,"second"]["arcs"]
            shared=0
            for a in first.values():
                for b in second.values():
                    if a["axis"]==b["axis"] and list(a["poles"].values())==list(reversed(list(b["poles"].values()))):
                        shared+=1
            assert shared==(4 if case=="closed" else 2), (case,phase,shared)
            print(f"{case} {phase}: {shared} exact reversed rational seam control polygons over full native spans")
    max_uv=max_xyz=max_jet=max_fraction=0.
    stations=members=0
    areas={}
    for key,r in records.items():
        surface=make_surface(r)
        curves={a:make_curve(q) for a,q in r["arcs"].items()}
        f=face(r,surface,curves)
        for i,j,t,uv_uvd,xyz_xyzd in r["stations"]:
            c=curves[i,j]
            uv=gp_Pnt2d()
            dv=gp_Vec2d()
            c.D1(t,uv,dv)
            xyz=gp_Pnt()
            xu=gp_Vec()
            xv=gp_Vec()
            surface.D1(uv.X(),uv.Y(),xyz,xu,xv)
            jet=tuple(a*dv.X()+b*dv.Y() for a,b in zip(coord(xu),coord(xv)))
            max_uv=max(max_uv,maxgap((uv.X(),uv.Y(),dv.X(),dv.Y()),uv_uvd))
            max_xyz=max(max_xyz,maxgap(coord(xyz),xyz_xyzd[:3]))
            max_jet=max(max_jet,maxgap(jet,xyz_xyzd[3:]))
            euv,exyz=exact_station(r,r["arcs"][i,j],t)
            max_fraction=max(max_fraction,maxgap(euv,uv_uvd),maxgap(exyz,xyz_xyzd))
            assert maxgap(euv,uv_uvd)<=1e-7
            assert maxgap(exyz[:3],xyz_xyzd[:3])<=1e-8
            assert maxgap(exyz[3:],xyz_xyzd[3:])<=1e-7
            stations+=1
        for uv,expected in r["members"]:
            state=BRepClass_FaceClassifier(f,gp_Pnt2d(*uv),1e-8).State()
            assert state=={"inside":TopAbs_IN,"outside":TopAbs_OUT,"boundary":TopAbs_ON}[expected],(key,uv,expected,str(state))
            members+=1
        props=GProp_GProps()
        err=BRepGProp.SurfaceProperties_s(f,props,1e-12,False)
        areas[key]=(props.Mass(),err)
    assert max_xyz<=1e-8 and max_jet<=1e-7 and max_uv<=1e-7
    for case in targets:
        for phase in ("original","edited"):
            a,b,c=[areas[case,phase,x] for x in ("whole","first","second")]
            residual=abs(a[0]-b[0]-c[0])
            print(f"{case} {phase}: actual OCCT areas {a[0]:.12f} = {b[0]:.12f} + {c[0]:.12f}; residual {residual:.12e} mm^2; external integration estimates {a[1]:.3e}, {b[1]:.3e}, {c[1]:.3e}")
            assert residual<=1e-8, (case,phase,residual)
    print(f"12 actual valid OCCT rational trimmed faces; {stations} actual curve/surface stations, {members} memberships; maximum UV jet {max_uv:.12e}, XYZ {max_xyz:.12e} mm, derivative {max_jet:.12e}, Fraction {max_fraction:.12e}")
    print("Exact stored support controls/weights/knots and all original per-region UV maps verified, no source fit or altered criterion.")

if __name__=="__main__":
    main(sys.argv[1])
