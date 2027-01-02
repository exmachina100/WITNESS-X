"""Original-input independent OCCT and exact Fraction oracle for bounded G20 concave prism."""
import csv
import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path

import OCP
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakePolygon, BRepBuilderAPI_MakeFace
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakePrism
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_IN, TopAbs_ON, TopAbs_OUT
from OCP.gp import gp_Pnt, gp_Vec

from occt_prism_cylinder_difference_reference import inspect, actual_gap, actual_cap_boundary_volume

GAP=1e-8
REL=1e-9

def need(ok, context):
    if not ok:
        raise ValueError(context)

def read(root,name):
    with (root/name).open() as f:
        return list(csv.DictReader(f))

def point(row):
    x=tuple(float(row[k]) for k in "xyz")
    need(all(map(math.isfinite,x)),"nonfinite point")
    return x

def exact(text):
    return F.from_float(float(text))

def run(root):
    need(OCP.__version__=="7.8.1.1","pinned independent provider version")
    cases=read(root,"cases.csv")
    profile=read(root,"profile.csv")
    points=read(root,"points.csv")
    membership=read(root,"membership.csv")
    need([c["id"] for c in cases]==["positive","signed-permutation"],"case inventory")
    report=[]
    for c in cases:
        name=c["id"]
        ps=sorted((r for r in profile if r["id"]==name),key=lambda r:int(r["arc"]))
        need([int(r["arc"]) for r in ps]==list(range(8)),"source arc inventory")
        uv=[(exact(r["u"]),exact(r["v"])) for r in ps]
        edges=list(zip(uv,uv[1:]+uv[:1]))
        cp=[a[0]*b[1]-a[1]*b[0] for a,b in edges]
        area=sum(cp)/2
        perimeter=sum(abs(a[0]-b[0])+abs(a[1]-b[1]) for a,b in edges)
        cu=sum((a[0]+b[0])*q for (a,b),q in zip(edges,cp))/(6*area)
        cv=sum((a[1]+b[1])*q for (a,b),q in zip(edges,cp))/(6*area)
        need((area,perimeter,cu,cv)==(40,44,F(0),F(-3,5)),"actual input changed")
        d=tuple(exact(c[k]) for k in ("dx","dy","dz"))
        need(sum(x!=0 for x in d)==1,"axial product")
        h=sum(abs(x) for x in d)
        v=area*h
        a=2*area+perimeter*h
        need(exact(c["area_lo"])<=area<=exact(c["area_hi"]),"native area enclosure")
        need(exact(c["volume_lo"])<=v<=exact(c["volume_hi"]),"native volume enclosure")
        need((exact(c["volume_hi"])-exact(c["volume_lo"]))/exact(c["volume_lo"])<=F(1,1000),"native volume interval")
        poly=BRepBuilderAPI_MakePolygon()
        for r in ps:
            poly.Add(gp_Pnt(*point(r)))
        poly.Close()
        need(poly.IsDone(),"original polygon construction")
        face=BRepBuilderAPI_MakeFace(poly.Wire())
        need(face.IsDone(),"original planar face")
        prism=BRepPrimAPI_MakePrism(face.Face(),gp_Vec(*map(float,d)))
        need(prism.IsDone(),"independent prism")
        shape=prism.Shape()
        solid,shell,edge_comp,top=inspect(shape,0)
        need((top["faces"],top["edges"],top["vertices"])==(10,24,16),"independent topology")
        need(tuple(int(c[k]) for k in ("faces","edges","vertices"))==(10,24,16),"native topology")
        vol=top["adaptive_volume_mm3"]
        modeled=actual_cap_boundary_volume(shape,tuple(map(float,d)))
        need(abs(vol-float(v))/float(v)<=REL,"actual OCCT volume")
        need(abs(modeled["volume_mm3"]-float(v))/float(v)<=REL,"actual cap volume")
        mass=GProp_GProps()
        BRepGProp.SurfaceProperties_s(shape,mass)
        need(abs(mass.Mass()-float(a))/float(a)<=REL,"actual OCCT area")
        vp=GProp_GProps()
        BRepGProp.VolumeProperties_s(shape,vp)
        # Solve the exact signed affine UV→world map from original first two
        # orthogonal edge vectors and reconstruct the independent centroid.
        p0,p1,p2=[tuple(exact(r[k]) for k in "xyz") for r in ps[:3]]
        uvec=tuple((b-a)/(uv[1][0]-uv[0][0]) for a,b in zip(p0,p1))
        vvec=tuple((b-a)/(uv[2][1]-uv[1][1]) for a,b in zip(p1,p2))
        center=tuple(p0[i]+uvec[i]*(cu-uv[0][0])+vvec[i]*(cv-uv[0][1])+d[i]/2 for i in range(3))
        cm=vp.CentreOfMass()
        center_gap=math.dist((cm.X(),cm.Y(),cm.Z()),tuple(map(float,center)))
        need(center_gap<=GAP,"actual OCCT centroid")
        surf=[p for p in points if p["id"]==name and p["kind"]=="surface"]
        ed=[p for p in points if p["id"]==name and p["kind"]=="edge"]
        need(len({p["owner"] for p in surf})==10 and len({p["owner"] for p in ed})==24,"actual native source stations")
        need(len(ed)==24*2*17,"both native uses")
        gs=max(actual_gap(shell,point(p)) for p in surf)
        ge=max(actual_gap(edge_comp,point(p)) for p in ed)
        need(gs<=GAP and ge<=GAP,"actual source geometry")
        member=[r for r in membership if r["id"]==name]
        need(len(member)==8,"actual membership inventory")
        for row in member:
            state=BRepClass3d_SolidClassifier(solid,gp_Pnt(*point(row)),1e-7).State()
            need(state=={"inside":TopAbs_IN,"outside":TopAbs_OUT,"boundary":TopAbs_ON}[row["expected"]],"actual native independent membership")
        report.append(dict(id=name,topology=top,exact_area=str(area),exact_perimeter=str(perimeter),exact_volume=str(v),exact_surface_area=str(a),exact_uv_centroid=[str(cu),str(cv)],occt_surface_area=mass.Mass(),centroid_gap_mm=center_gap,actual_cap_volume=modeled,source_stations=len(surf),paired_edge_stations=len(ed),membership_comparisons=len(member),max_source_gap_mm=gs,max_edge_gap_mm=ge))
    return dict(accepted=True,provider_version=OCP.__version__,scope="bounded original nonstar orthogonal polygon perpendicular extrusion",cases=report,formal_score=None)

if __name__=="__main__":
    if len(sys.argv)!=3:
        raise SystemExit("usage: native_concave_prism_reference.py DUMP OUTPUT")
    out=run(Path(sys.argv[1]))
    Path(sys.argv[2]).write_text(json.dumps(out,indent=2)+"\n")
