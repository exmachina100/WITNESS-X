"""Actual OCCT selected circular shoulder on the same two-span meridian.

The provider revolves the original closed polygon and selects its original
intermediate circle, then applies a true radius fillet. Native landmarks
are compared to the actual resulting shell, not an idealized model.
"""
import math
import sys
import re
from collections import defaultdict
from OCP.gp import gp_Pnt, gp_Ax1, gp_Dir
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakePolygon, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeVertex
from OCP.BRepPrimAPI import BRepPrimAPI_MakeRevol
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.GProp import GProp_GProps
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_EDGE, TopAbs_SOLID, TopAbs_SHELL
from OCP.TopoDS import TopoDS


def parts(shape, kind, cast):
    it=TopExp_Explorer(shape,kind)
    found=[]
    while it.More():
        v=cast(it.Current())
        if not any(v.IsSame(x) for x in found):
            found.append(v)
        it.Next()
    return found


def world(ax,center,r,z):
    p=list(center)
    p[ax[0]]+=r
    p[ax[2]]+=z
    return gp_Pnt(*p)


def actual_shoulder(ax,center,p,radius,tight=False):
    poly=BRepBuilderAPI_MakePolygon()
    for r,z in [(0,p[0][1]),*p,(0,p[-1][1])]:
        poly.Add(world(ax,center,r,z))
    poly.Close()
    assert poly.IsDone()
    face=BRepBuilderAPI_MakeFace(poly.Wire()).Face()
    direction=[0,0,0]
    direction[ax[2]]=1
    revol=BRepPrimAPI_MakeRevol(face,gp_Ax1(gp_Pnt(*center),gp_Dir(*direction)),2*math.pi,True)
    assert revol.IsDone()
    original=revol.Shape()
    assert BRepCheck_Analyzer(original).IsValid()
    assert len(parts(original,TopAbs_SOLID,TopoDS.Solid_s))==1
    selected=[]
    for edge in parts(original,TopAbs_EDGE,TopoDS.Edge_s):
        c=BRepAdaptor_Curve(edge)
        if "Circle" in str(c.GetType()):
            cir=c.Circle()
            ctr=cir.Location()
            q=[ctr.X(),ctr.Y(),ctr.Z()]
            if abs(q[ax[2]]-center[ax[2]]-p[1][1])<1e-8 and abs(cir.Radius()-p[1][0])<1e-8:
                selected.append(edge)
    assert len(selected)==1
    f=BRepFilletAPI_MakeFillet(original)
    if tight:
        # Explicit tighter provider approximation only. Native tolerances and
        # the prospective raw comparison are unchanged. Signature:
        # Tang, Tesp, T2d, TApp3d, TolApp2d, Fleche.
        f.SetParams(1e-8,1e-8,1e-8,1e-8,1e-8,1e-6)
    f.Add(radius,selected[0])
    f.Build()
    assert f.IsDone()
    output=f.Shape()
    assert BRepCheck_Analyzer(output).IsValid()
    solids=parts(output,TopAbs_SOLID,TopoDS.Solid_s)
    assert len(solids)==1
    shells=parts(solids[0],TopAbs_SHELL,TopoDS.Shell_s)
    assert len(shells)==1
    return solids[0],shells[0]


def main(path, tight=False):
    results={}
    landmarks=defaultdict(dict)
    marker=re.compile(r"ROT_SHOULDER_(?:RESULT|P(?!ROOF))")
    prefix=re.compile(r"test [A-Za-z0-9_:]+ \.\.\. (?:ok)?")
    cases={"cylcone","mirror","conecone"}
    stations={(i,a,b) for i in range(4) for a in (0,4,8,12) for b in (0,4,8,12)}
    with open(path) as log:
        for line in log:
            m=list(marker.finditer(line))
            if not m:
                continue
            assert len(m)==1
            before=line[:m[0].start()]
            assert not before or prefix.fullmatch(before)
            t=line[m[0].start():].split()
            assert t[1] in cases
            if t[0]=="ROT_SHOULDER_RESULT":
                assert len(t)==22 and t[1] not in results
                assert all(math.isfinite(float(x)) for x in t[2:])
                results[t[1]]=t[2:]
            else:
                assert t[0]=="ROT_SHOULDER_P" and len(t)==8
                key=tuple(int(x) for x in t[2:5])
                point=[float(x) for x in t[5:]]
                assert key in stations and key not in landmarks[t[1]]
                assert all(math.isfinite(x) for x in point)
                landmarks[t[1]][key]=point
    assert set(results)==set(landmarks)==cases
    assert all(set(p)==stations for p in landmarks.values())
    method_results=defaultdict(list)
    for method in (("default","tight") if tight else ("default",)):
        for name,values in results.items():
            ax=[int(x) for x in values[:3]]
            a=[float(x) for x in values[3:]]
            center=a[:3]
            p=[a[3:5],a[5:7],a[7:9]]
            radius,volume,area=a[9:12]
            radius_error,envelope,normal,contact,whole=a[12:17]
            assert max(radius_error,envelope,normal,contact)<1e-9 and whole<=1e-7
            solid,shell=actual_shoulder(ax,center,p,radius,method=="tight")
            v,ar=GProp_GProps(),GProp_GProps()
            BRepGProp.VolumeProperties_s(solid,v,1e-12)
            BRepGProp.SurfaceProperties_s(solid,ar,1e-12)
            vg,ag=abs(v.Mass()-volume),abs(ar.Mass()-area)
            assert len(landmarks[name])==64
            worst=0.
            for xyz in landmarks[name].values():
                d=BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(gp_Pnt(*xyz)).Vertex(),shell)
                assert d.IsDone()
                worst=max(worst,d.Value())
            passed=vg<1e-5 and ag<1e-4 and worst<1e-6
            status="GREEN" if passed else "RED"
            print(name,method,"actual OCCT valid native shoulder independent",v.Mass(),ar.Mass(),vg,ag,len(landmarks[name]),worst,status)
            method_results[method].append(passed)

    print("raw default prospective 1e-6 boundary comparator", "GREEN" if all(method_results["default"]) else "RED")
    if tight:
        print("explicit tight approximation parameters (Tang,Tesp,T2d,TApp3d,TolApp2d,Fleche)=(1e-8,1e-8,1e-8,1e-8,1e-8,1e-6)")
        assert all(method_results["tight"])
    else:
        assert all(method_results["default"])


if __name__=="__main__":
    main(sys.argv[1],len(sys.argv)>2 and sys.argv[2]=="--tight")
