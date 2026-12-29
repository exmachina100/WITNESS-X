"""Actual pinned OCCT IGES geometry readback, not a sampled mesh proxy."""
import csv
import hashlib
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import OCP
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepTools import BRepTools
from OCP.IGESControl import IGESControl_Reader
from OCP.IFSelect import IFSelect_RetDone
from OCP.TopAbs import TopAbs_EDGE,TopAbs_FACE,TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt,gp_Vec

TOL=1e-8
DOMAINS={"section":(-3.,7.),"rail":(4.,9.),"sweep":(-3.,7.,4.,9.),"loft":(-3.,7.,-2.,13.)}
COUNTS={"section":23,"rail":23,"sweep":399,"loft":420}
def xyz(p):return p.X(),p.Y(),p.Z()
def nums(r,keys):
    v=tuple(float(r[k]) for k in keys)
    if not all(map(math.isfinite,v)):raise ValueError("nonfinite native sample")
    return v
def curve_d1(c,t):
    p,d=gp_Pnt(),gp_Vec()
    c.D1(t,p,d)
    return xyz(p),xyz(d)
def surface_d1(s,u,v):
    p,a,b=gp_Pnt(),gp_Vec(),gp_Vec()
    s.D1(u,v,p,a,b)
    return xyz(p),xyz(a),xyz(b)
def matches(id,objects,rows):
    domain=DOMAINS[id]
    if len(domain)==2:
        curve=objects
        if (curve.FirstParameter(),curve.LastParameter())!=domain:return None
        pos=jet=0.
        for r in rows:
            p,d=curve_d1(curve,float(r["t"]))
            pos=max(pos,math.dist(p,nums(r,"xyz")))
            jet=max(jet,math.dist(d,nums(r,("dx","dy","dz"))))
        return pos,jet
    face,s=objects
    if tuple(BRepTools.UVBounds_s(face))!=domain:return None
    pos=jet=0.
    for r in rows:
        p,a,b=surface_d1(s,float(r["u"]),float(r["v"]))
        pos=max(pos,math.dist(p,nums(r,"xyz")))
        jet=max(jet,math.dist(a,nums(r,("ux","uy","uz"))),math.dist(b,nums(r,("vx","vy","vz"))))
    return pos,jet
def main():
    root=Path(sys.argv[1])
    if OCP.__version__!="7.8.1.1":raise ValueError("unfrozen OCP")
    g=defaultdict(list)
    for name in ("curves.csv","surfaces.csv"):
        with (root/name).open() as f:
            for r in csv.DictReader(f):g[r["id"]].append(r)
    if set(g)!=set(DOMAINS) or any(len(rows)!=COUNTS[id] for id,rows in g.items()):
        raise ValueError("wrong frozen original station inventory")
    reader=IGESControl_Reader()
    if reader.ReadFile(str(root/"native-curved.igs"))!=IFSelect_RetDone:raise ValueError("external IGES reader failed")
    if reader.NbRootsForTransfer()!=4:raise ValueError(f"expected four actual IGES roots, got {reader.NbRootsForTransfer()}")
    model=reader.IGESModel()
    if model.NbEntities()!=4:raise ValueError("wrong actual IGES entity inventory")
    types=sorted(model.Entity(i).TypeNumber() for i in range(1,5))
    if types!=[126,126,128,128]:raise ValueError("wrong actual IGES geometry types")
    results=[]
    seen=set()
    for i in range(1,5):
        reader.ClearShapes()
        if not reader.TransferOneRoot(i) or reader.NbShapes()!=1:raise ValueError("actual independent root transfer failed")
        shape=reader.Shape()
        if not BRepCheck_Analyzer(shape).IsValid():raise ValueError("invalid independent IGES shape")
        if TopExp_Explorer(shape,TopAbs_SOLID).More():raise ValueError("unexpected solid from geometry-only IGES")
        e=TopExp_Explorer(shape,TopAbs_FACE)
        if e.More():
            face=TopoDS.Face_s(e.Current())
            e.Next()
            if e.More():raise ValueError("one imported B-spline face expected")
            obj=(face,BRep_Tool.Surface_s(face))
            ids=("sweep","loft")
        else:
            e=TopExp_Explorer(shape,TopAbs_EDGE)
            if not e.More():raise ValueError("one imported curve edge expected")
            obj=BRepAdaptor_Curve(TopoDS.Edge_s(e.Current()))
            e.Next()
            if e.More():raise ValueError("ambiguous imported edge")
            ids=("section","rail")
        candidates=[]
        for id in ids:
            m=matches(id,obj,g[id])
            if m is not None and max(m)<=TOL:candidates.append((id,*m))
        if len(candidates)!=1 or candidates[0][0] in seen:raise ValueError("source entity/geometry mismatch")
        id,pos,jet=candidates[0]
        seen.add(id)
        results.append(dict(id=id,root=i,entity_type=126 if id in ("section","rail") else 128,
                            native_stations=len(g[id]),position_gap_mm=pos,first_jet_gap_mm_per_native_parameter=jet))
    report=dict(schema="WX-G40-IGES-126-128-readback-v1",occt_version=OCP.__version__,
                roots=4,results=results,native_sha256={name:hashlib.sha256((root/name).read_bytes()).hexdigest()
                       for name in ("native-curved.igs","curves.csv","surfaces.csv")},
                scope="actual independent geometry-level IGES open curves/surfaces; no B-rep or proprietary format parity")
    (root/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps(report,indent=2,allow_nan=False))
if __name__=="__main__":main()
