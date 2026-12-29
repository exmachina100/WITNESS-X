"""Pinned independent native curved STEP open-sheet product readback."""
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
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_FACE,TopAbs_EDGE,TopAbs_VERTEX,TopAbs_SOLID
from OCP.TopExp import TopExp,TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.TopTools import TopTools_IndexedMapOfShape
from OCP.gp import gp_Pnt,gp_Vec

TOL_MM=1e-8
DOMAIN=(-3.,7.,4.,9.)
IDS={"WX-SWEEP-POLY","WX-SWEEP-RATIONAL"}
FILES={"sweep-ap242.stp","sweep-ap214.stp"}

def xyz(x):return x.X(),x.Y(),x.Z()
def point(r):return tuple(float(r[k]) for k in "xyz")
def diffs(r):return tuple(float(r[k]) for k in ("ux","uy","uz")),tuple(float(r[k]) for k in ("vx","vy","vz"))
def topo(sh,kind):
    m=TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(sh,kind,m)
    return m.Extent()
def d1(s,u,v):
    p,a,b=gp_Pnt(),gp_Vec(),gp_Vec()
    s.D1(u,v,p,a,b)
    return xyz(p),xyz(a),xyz(b)
def edge_check(f,rs):
    edges=[]
    exp=TopExp_Explorer(f,TopAbs_EDGE)
    while exp.More():
        edges.append(BRepAdaptor_Curve(TopoDS.Edge_s(exp.Current())))
        exp.Next()
    if len(edges)!=4:raise ValueError("actual open face edge count")
    used=set()
    max_gap=0.
    n=0
    for fixed,value,vary in [("v",4.,"u"),("u",7.,"v"),("v",9.,"u"),("u",-3.,"v")]:
        rows=sorted((r for r in rs if float(r[fixed])==value),key=lambda r:float(r[vary]))
        lo,hi=float(rows[0][vary]),float(rows[-1][vary])
        matches=[]
        for i,edge in enumerate(edges):
            if (edge.FirstParameter(),edge.LastParameter())!=(lo,hi):continue
            ep0,ep1=xyz(edge.Value(lo)),xyz(edge.Value(hi))
            if max(math.dist(ep0,point(rows[0])),math.dist(ep1,point(rows[-1])))<=TOL_MM:
                matches.append((i,False))
            elif max(math.dist(ep1,point(rows[0])),math.dist(ep0,point(rows[-1])))<=TOL_MM:
                matches.append((i,True))
        if len(matches)!=1 or matches[0][0] in used:raise ValueError("actual independent edge identity")
        i,rev=matches[0]
        used.add(i)
        for row in rows:
            t=float(row[vary])
            gap=math.dist(xyz(edges[i].Value(lo+hi-t if rev else t)),point(row))
            max_gap=max(max_gap,gap)
            n+=1
    if max_gap>TOL_MM or len(used)!=4:raise ValueError("actual independent edge gap")
    return max_gap,n
def run(root,name,groups):
    reader=STEPControl_Reader()
    if reader.ReadFile(str(root/name))!=IFSelect_RetDone:raise ValueError("OCCT STEP read failed")
    if reader.NbRootsForTransfer()!=2 or reader.TransferRoots()!=2:
        raise ValueError("expected actual two product transfer roots")
    shape=reader.OneShape()
    if not BRepCheck_Analyzer(shape).IsValid():raise ValueError("invalid OCCT transferred shape")
    counts=[topo(shape,k) for k in (TopAbs_FACE,TopAbs_EDGE,TopAbs_VERTEX,TopAbs_SOLID)]
    if counts!=[2,8,8,0]:raise ValueError(f"readback topology mismatch {counts}")
    fs=[]
    exp=TopExp_Explorer(shape,TopAbs_FACE)
    while exp.More():
        f=TopoDS.Face_s(exp.Current())
        if tuple(BRepTools.UVBounds_s(f))!=DOMAIN:raise ValueError("native UV domain altered on transferred surface")
        fs.append((f,BRep_Tool.Surface_s(f)))
        exp.Next()
    used=set()
    reports=[]
    for id,rows in groups.items():
        # Identify actual product geometry by multiple original station probes.
        candidates=[]
        for i,(f,s) in enumerate(fs):
            g=max(math.dist(d1(s,float(row["u"]),float(row["v"]))[0],point(row)) for row in rows[::47])
            if g<=TOL_MM:candidates.append((i,f,s))
        if len(candidates)!=1 or candidates[0][0] in used:raise ValueError("distinct original product identity")
        i,f,s=candidates[0]
        used.add(i)
        gap=jet_gap=0.
        for row in rows:
            p,a,b=d1(s,float(row["u"]),float(row["v"]))
            exa,exb=diffs(row)
            gap=max(gap,math.dist(p,point(row)))
            jet_gap=max(jet_gap,math.dist(a,exa),math.dist(b,exb))
        eg,es=edge_check(f,rows)
        if max(gap,jet_gap,eg)>TOL_MM:raise ValueError("actual independent original surface/jet readback mismatch")
        reports.append(dict(id=id,source_stations=len(rows),boundary_stations=es,max_position_gap_mm=gap,
                            max_first_jet_gap=jet_gap,max_actual_edge_gap_mm=eg))
    return dict(file=name,occt_transfer_roots=2,topology=counts,products=reports)
def main():
    root=Path(sys.argv[1])
    if OCP.__version__!="7.8.1.1":raise ValueError("unfrozen OCCT version")
    with (root/"manifest.csv").open() as f:manifest=list(csv.DictReader(f))
    if len(manifest)!=2 or {r["file"] for r in manifest}!=FILES or any(r["products"]!="2" for r in manifest):raise ValueError("wrong evidence inventory")
    groups=defaultdict(list)
    with (root/"native-source.csv").open() as f:
        for r in csv.DictReader(f):groups[r["id"]].append(r)
    if set(groups)!=IDS or any(len(g)!=323 or len({(r["u"],r["v"]) for r in g})!=323 for g in groups.values()):
        raise ValueError("wrong original native evaluation inventory")
    reports=[run(root,name,groups) for name in sorted(FILES)]
    result=dict(schema="WX-G39-rational-sweep-sheet-step-readback-v1",occt_version=OCP.__version__,
                results=reports,source_sha256={name:hashlib.sha256((root/name).read_bytes()).hexdigest()
                for name in sorted(FILES|{"manifest.csv","native-source.csv"})},
                scope="actual distinct AP214/AP242 original open curved sheets, not solid/assembly parity")
    (root/"report.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(json.dumps(result,indent=2,allow_nan=False))
if __name__=="__main__":main()
