"""Actual independent IGES 144 C16 two-hole region transfers, not bare surfaces."""
import csv
import hashlib
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import OCP
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve,BRepAdaptor_Curve2d
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass import BRepClass_FaceClassifier
from OCP.BRepTools import BRepTools
from OCP.IGESControl import IGESControl_Reader
from OCP.IFSelect import IFSelect_RetDone
from OCP.TopAbs import TopAbs_EDGE,TopAbs_FACE,TopAbs_WIRE,TopAbs_IN,TopAbs_OUT
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt2d

TOL=1e-8
DOMAINS={"A":(-16.,16.,-16.,16.),"B":(20.,36.,-8.,0.)}

def nums(r,keys):
    p=tuple(float(r[k]) for k in keys)
    if not all(map(math.isfinite,p)):raise ValueError("nonfinite source evidence")
    return p
def xy(p):return p.X(),p.Y()
def xyz(p):return p.X(),p.Y(),p.Z()
def edges(wire,face):
    result=[]
    ex=TopExp_Explorer(wire,TopAbs_EDGE)
    while ex.More():
        e=TopoDS.Edge_s(ex.Current())
        result.append((BRepAdaptor_Curve2d(e,face),BRepAdaptor_Curve(e)))
        ex.Next()
    return result
def closer(a,b,tol=TOL):return math.dist(a,b)<=tol
def endpoints(c,value):
    a,b=c.FirstParameter(),c.LastParameter()
    return value(c.Value(a)),value(c.Value(b))
def orientation(c,value,start,end):
    a,b=endpoints(c,value)
    if closer(a,start) and closer(b,end):return False
    if closer(a,end) and closer(b,start):return True
    return None
def station(c,frac,rev,value):
    a,b=c.FirstParameter(),c.LastParameter()
    t=1.-frac if rev else frac
    p=a if t==0. else b if t==1. else a+(b-a)*t
    return value(c.Value(p))
def match_wire(w,face,s,arcs):
    es=edges(w,face)
    if len(es)!=len(arcs):return None
    matches=[]
    used=set()
    for arc,rows in sorted(arcs.items()):
        rows=sorted(rows,key=lambda r:float(r["t"]))
        if len(rows)!=17:return None
        u0,u1=nums(rows[0],("u","v")),nums(rows[-1],("u","v"))
        p0,p1=nums(rows[0],"xyz"),nums(rows[-1],"xyz")
        choices=[]
        for i,(uv,model) in enumerate(es):
            urev=orientation(uv,xy,u0,u1)
            mrev=orientation(model,xyz,p0,p1)
            if urev is not None and mrev is not None:
                choices.append((i,urev,mrev))
        if len(choices)!=1 or choices[0][0] in used:return None
        i,urev,mrev=choices[0]
        used.add(i)
        matches.append((rows,es[i],urev,mrev))
    uv_gap=xyz_gap=paired=0.
    for rows,(uv,model),urev,mrev in matches:
        ts=[float(r["t"]) for r in rows]
        lo,hi=min(ts),max(ts)
        for t,row in zip(ts,rows):
            frac=(t-lo)/(hi-lo)
            a=station(uv,frac,urev,xy)
            b=station(model,frac,mrev,xyz)
            uv_gap=max(uv_gap,math.dist(a,nums(row,("u","v"))))
            xyz_gap=max(xyz_gap,math.dist(b,nums(row,"xyz")))
            paired=max(paired,math.dist(b,xyz(s.Value(*a))))
    return uv_gap,xyz_gap,paired
def compare_face(face,rows,boundary):
    if tuple(BRepTools.UVBounds_s(face)) not in DOMAINS.values():raise ValueError("actual source native UV domain changed")
    s=BRep_Tool.Surface_s(face)
    max_gap=0.
    classes=defaultdict(int)
    for r in rows:
        u,v=nums(r,("u","v"))
        state=BRepClass_FaceClassifier(face,gp_Pnt2d(u,v),TOL).State()
        expected=TopAbs_IN if r["class"]=="inside" else TopAbs_OUT
        if state!=expected:raise ValueError(f"actual trimmed domain mismatch at {(u,v)}: {state} vs {expected}")
        classes[r["class"]]+=1
        max_gap=max(max_gap,math.dist(xyz(s.Value(u,v)),nums(r,"xyz")))
    if max_gap>TOL or set(classes)!={"inside","outside"}:raise ValueError("actual original source sample inventory/gap")
    wires=[]
    e=TopExp_Explorer(face,TopAbs_WIRE)
    while e.More():wires.append(TopoDS.Wire_s(e.Current()));e.Next()
    if len(wires)!=3:raise ValueError(f"expected three actual wires including two inner rings; found {len(wires)}")
    outer=BRepTools.OuterWire_s(face)
    used=set()
    results=[]
    for ring,arcs in sorted(boundary.items()):
        candidates=[]
        for i,w in enumerate(wires):
            if (ring==0)!=w.IsSame(outer):continue
            m=match_wire(w,face,s,arcs)
            if m is not None:candidates.append((i,m))
        if len(candidates)!=1 or candidates[0][0] in used:
            raise ValueError(f"actual original native ring/arc correspondence failed for ring {ring}, candidates={candidates}")
        i,(ug,xg,pg)=candidates[0]
        used.add(i)
        if max(ug,xg,pg)>TOL:raise ValueError(f"actual paired ring residual at ring {ring}: {ug}, {xg}, {pg}")
        results.append(dict(ring=ring,actual_arcs=len(arcs),stations=17*len(arcs),native_uv_gap=ug,model_gap_mm=xg,actual_paired_lift_gap_mm=pg))
    if len(used)!=3:raise ValueError("actual distinct original wire identity")
    return dict(original_surface_stations=len(rows),domain_classifications=dict(classes),max_source_gap_mm=max_gap,
                real_outer_wires=1,real_inner_wires=2,ring_results=results)
def main():
    root=Path(sys.argv[1])
    if OCP.__version__!="7.8.1.1":raise ValueError("unfrozen OCP version")
    groups=defaultdict(list)
    boundary=defaultdict(lambda:defaultdict(lambda:defaultdict(list)))
    with (root/"native-stations.csv").open() as f:
        for r in csv.DictReader(f):groups[r["id"]].append(r)
    with (root/"native-boundary.csv").open() as f:
        for r in csv.DictReader(f):boundary[r["id"]][int(r["ring"])][int(r["arc"])].append(r)
    if set(groups)!=set(DOMAINS) or set(boundary)!=set(DOMAINS) or any(len(g)!=327 for g in groups.values()):
        raise ValueError("original source station inventory")
    if any([len(g[k]) for k in range(3)]!=[4,8,8] for g in boundary.values()):raise ValueError("original ring inventory")
    reader=IGESControl_Reader()
    if reader.ReadFile(str(root/"two-hole-native.igs"))!=IFSelect_RetDone:raise ValueError("actual IGES read failed")
    model=reader.IGESModel()
    actual_types=defaultdict(int)
    for i in range(1,model.NbEntities()+1):
        actual_types[model.Entity(i).TypeNumber()]+=1
    if dict(actual_types)!={128:2,126:64,102:8,142:4,144:2}:
        raise ValueError(f"actual IGES entity graph inventory mismatch {dict(actual_types)}")
    if reader.NbRootsForTransfer()!=2:raise ValueError(f"actual two trimmed roots expected, got {reader.NbRootsForTransfer()}")
    results=[]
    matched=set()
    failures=[]
    for i in range(1,3):
        try:
            reader.ClearShapes()
            if not reader.TransferOneRoot(i) or reader.NbShapes()!=1:raise ValueError("actual root transfer refused")
            shape=reader.Shape()
            if not BRepCheck_Analyzer(shape).IsValid():raise ValueError("actual invalid transferred trim")
            ex=TopExp_Explorer(shape,TopAbs_FACE)
            if not ex.More():raise ValueError("actual trimmed face absent")
            face=TopoDS.Face_s(ex.Current());ex.Next()
            if ex.More():raise ValueError("one actual trimmed face per root required")
            domain=tuple(BRepTools.UVBounds_s(face))
            ids=[id for id,d in DOMAINS.items() if d==domain]
            if len(ids)!=1 or ids[0] in matched:raise ValueError("original source chart identity")
            id=ids[0]
            result=compare_face(face,groups[id],boundary[id])
            matched.add(id)
            results.append(dict(id=id,root=i,**result))
        except Exception as exc:
            failures.append(dict(root=i,error=type(exc).__name__+": "+str(exc)))
    report=dict(schema="WX-G40-IGES144-two-hole-native-v1",occt_version=OCP.__version__,
                actual_entity_counts=dict(actual_types),actual_roots=reader.NbRootsForTransfer(),
                results=results,failures=failures,passed=len(results)==2 and not failures,
                native_sha256={name:hashlib.sha256((root/name).read_bytes()).hexdigest()
                       for name in ("two-hole-native.igs","native-stations.csv","native-boundary.csv")},
                scope="actual independent two-hole IGES144 faces; not arbitrary IGES trim/B-rep parity")
    (root/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps(report,indent=2,allow_nan=False))
    if not report["passed"]:raise SystemExit(1)

if __name__=="__main__":main()
