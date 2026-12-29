"""Independent pinned OCCT closed native rational torus STEP product readback."""
import csv
import hashlib
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import OCP
import numpy as np
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepTools import BRepTools
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_FACE,TopAbs_EDGE,TopAbs_VERTEX,TopAbs_SOLID,TopAbs_FORWARD,TopAbs_REVERSED
from OCP.TopExp import TopExp,TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.TopTools import TopTools_IndexedMapOfShape
from OCP.gp import gp_Pnt,gp_Vec

TOL=1e-8
FILES={"torus-forward.stp":(5.,1.5),"torus-permuted-reversed.stp":(7.,2.)}
def xyz(p):return p.X(),p.Y(),p.Z()
def nums(row,keys):
    a=tuple(float(row[k]) for k in keys)
    if not all(map(math.isfinite,a)):raise ValueError("nonfinite native evidence")
    return a
def topo(shape,kind):
    m=TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(shape,kind,m)
    return m.Extent()
def derivatives(s,u,v):
    p,a,b=gp_Pnt(),gp_Vec(),gp_Vec()
    s.D1(u,v,p,a,b)
    return xyz(p),xyz(a),xyz(b)
def boundary(face,rows,domain):
    u0,u1,v0,v1=domain
    e=TopExp_Explorer(face,TopAbs_EDGE)
    edges=[]
    while e.More():
        edges.append(BRepAdaptor_Curve(TopoDS.Edge_s(e.Current())))
        e.Next()
    if len(edges)!=4:raise ValueError("torus actual face requires four edges")
    used=set()
    gap=0.
    count=0
    for fixed,value,vary in [("v",v0,"u"),("u",u1,"v"),("v",v1,"u"),("u",u0,"v")]:
        rs=sorted((r for r in rows if float(r[fixed])==value),key=lambda r:float(r[vary]))
        lo,hi=float(rs[0][vary]),float(rs[-1][vary])
        matches=[]
        for i,edge in enumerate(edges):
            a,b=edge.FirstParameter(),edge.LastParameter()
            p,q=xyz(edge.Value(a)),xyz(edge.Value(b))
            # A STEP edge is shared by both local parameter charts; the
            # opposite chart may have a distinct native range. Establish
            # orientation and exact normalized span correspondence
            # independently using both endpoints.
            p0,p1=nums(rs[0],"xyz"),nums(rs[-1],"xyz")
            if max(math.dist(p,p0),math.dist(q,p1))<=TOL:matches.append((i,False))
            elif max(math.dist(p,p1),math.dist(q,p0))<=TOL:matches.append((i,True))
        if len(matches)!=1 or matches[0][0] in used:raise ValueError("independent native seam identity")
        i,rev=matches[0]
        used.add(i)
        edge=edges[i]
        a,b=edge.FirstParameter(),edge.LastParameter()
        for row in rs:
            t=(float(row[vary])-lo)/(hi-lo)
            s=1.-t if rev else t
            gap=max(gap,math.dist(nums(row,"xyz"),xyz(edge.Value(a+s*(b-a)))))
            count+=1
    if len(used)!=4 or gap>TOL:raise ValueError(f"actual paired edge gap {gap}")
    return gap,count
def surface_volume(faces,order):
    # Divergence-theorem integration of the actual transferred rational
    # surfaces (not native samples or the analytic reference formula).
    # Each imported face was explicitly verified to have its full
    # original rectangular parameter chart and actual paired boundaries.
    nodes,weights=np.polynomial.legendre.leggauss(order)
    terms=[]
    for domain,(face,s) in faces.items():
        u0,u1,v0,v1=domain
        orientation=face.Orientation()
        if orientation not in (TopAbs_FORWARD,TopAbs_REVERSED):
            raise ValueError("nonoriented actual solid face")
        sign=1. if orientation==TopAbs_FORWARD else -1.
        for i,x in enumerate(nodes):
            u=u0+(u1-u0)*(float(x)+1.)/2.
            for j,y in enumerate(nodes):
                v=v0+(v1-v0)*(float(y)+1.)/2.
                p,a,b=derivatives(s,u,v)
                normal=(a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
                terms.append(sign*sum(x*y for x,y in zip(p,normal))*(u1-u0)*(v1-v0)*float(weights[i]*weights[j])/12.)
    return math.fsum(terms)

def run(root,case,groups):
    name=case["file"]
    major,minor=map(float,(case["major"],case["minor"]))
    expected=2.*math.pi**2*major*minor**2
    if (major,minor)!=FILES[name] or abs(float(case["volume_mm3"])-expected)>1e-10:
        raise ValueError("original analytic volume manifest mismatch")
    reader=STEPControl_Reader()
    if reader.ReadFile(str(root/name))!=IFSelect_RetDone or reader.NbRootsForTransfer()!=1 or reader.TransferRoots()!=1:
        raise ValueError("actual OCCT torus product transfer failed")
    shape=reader.OneShape()
    if not BRepCheck_Analyzer(shape).IsValid():raise ValueError("invalid actual independent torus solid")
    counts=[topo(shape,k) for k in (TopAbs_FACE,TopAbs_EDGE,TopAbs_VERTEX,TopAbs_SOLID)]
    if counts!=[16,32,16,1]:raise ValueError(f"actual torus topology mismatch {counts}")
    e=TopExp_Explorer(shape,TopAbs_FACE)
    faces={}
    occurrences=[]
    while e.More():
        face=TopoDS.Face_s(e.Current());e.Next()
        dom=tuple(BRepTools.UVBounds_s(face))
        if dom in faces:raise ValueError("duplicate original native torus span")
        faces[dom]=(face,BRep_Tool.Surface_s(face))
        exp=TopExp_Explorer(face,TopAbs_EDGE)
        while exp.More():
            edge=TopoDS.Edge_s(exp.Current());exp.Next()
            matches=[g for g in occurrences if g[0].IsSame(edge)]
            if matches:matches[0][1].append(edge.Orientation())
            else:occurrences.append([edge,[edge.Orientation()]])
    if len(occurrences)!=32 or any(len(g[1])!=2 or g[1][0]==g[1][1] for g in occurrences):
        raise ValueError("actual torus directed two-use shared seam topology")
    p=GProp_GProps()
    err=BRepGProp.VolumeProperties_s(shape,p,1e-10,True,False)
    volume=p.Mass()
    verr=abs(volume-expected)
    if not all(map(math.isfinite,(err,volume))) or volume<=0:
        raise ValueError(f"invalid OCCT built-in volume {volume}, {err}")
    builtin_pass=verr/expected<=1e-8
    if not builtin_pass:
        print(f"MEASURED OCCT BRepGProp volume miss: {name}: {volume=}, {expected=}, {err=}",flush=True)
    pgap=jgap=bgap=0.
    bcount=0
    used=set()
    for id,rows in groups.items():
        if len(rows)!=143 or len({(r["u"],r["v"]) for r in rows})!=143:
            raise ValueError("original full native station inventory")
        us=[float(r["u"]) for r in rows];vs=[float(r["v"]) for r in rows]
        dom=min(us),max(us),min(vs),max(vs)
        if dom in used or dom not in faces:raise ValueError("original native chart missing on independent torus")
        used.add(dom)
        face,s=faces[dom]
        for row in rows:
            p,a,b=derivatives(s,float(row["u"]),float(row["v"]))
            pgap=max(pgap,math.dist(p,nums(row,"xyz")))
            jgap=max(jgap,math.dist(a,nums(row,("ux","uy","uz"))),math.dist(b,nums(row,("vx","vy","vz"))))
        g,n=boundary(face,rows,dom);bgap=max(bgap,g);bcount+=n
    if len(used)!=16 or max(pgap,jgap,bgap)>TOL:raise ValueError(f"actual original torus gap {pgap},{jgap},{bgap}")
    direct24=surface_volume(faces,24)
    direct48=surface_volume(faces,48)
    direct_error=abs(direct48-expected)
    convergence=abs(direct48-direct24)/expected
    if not all(map(math.isfinite,(direct24,direct48))) or direct48<=0 or direct_error/expected>1e-8 or convergence>1e-10:
        raise ValueError(f"actual transferred rational surface integral mismatch {direct24}, {direct48}, {expected}")
    return dict(file=name,topology=counts,directed_shared_edges=32,genus=1,analytic_volume_mm3=expected,
                occt_builtin_volume_mm3=volume,occt_builtin_volume_error_mm3=verr,
                occt_builtin_within_original_target=builtin_pass,occt_builtin_relative_estimate=err,
                actual_surface_volume_mm3=direct48,actual_surface_volume_error_mm3=direct_error,
                actual_surface_volume_order24_mm3=direct24,actual_surface_volume_convergence_relative=convergence,
                source_stations=sum(map(len,groups.values())),
                source_edge_stations=bcount,max_position_gap_mm=pgap,max_first_jet_gap=jgap,max_actual_shared_edge_gap_mm=bgap)
def main():
    root=Path(sys.argv[1])
    if OCP.__version__!="7.8.1.1":raise ValueError("unfrozen OCP")
    with (root/"manifest.csv").open() as f:cases=list(csv.DictReader(f))
    groups=defaultdict(lambda:defaultdict(list))
    with (root/"native-stations.csv").open() as f:
        for r in csv.DictReader(f):groups[r["file"]][r["face"]].append(r)
    if len(cases)!=2 or {r["file"] for r in cases}!=set(FILES) or set(groups)!=set(FILES) or any(len(g)!=16 for g in groups.values()):
        raise ValueError("wrong actual torus source inventory")
    result=dict(schema="WX-G39-torus-closed-step-v1",occt_version=OCP.__version__,
                results=[run(root,r,groups[r["file"]]) for r in cases],
                source_sha256={f:hashlib.sha256((root/f).read_bytes()).hexdigest() for f in sorted(set(FILES)|{"manifest.csv","native-stations.csv"})},
                scope="bounded exact ring torus only; not arbitrary multi-face rational solid or assembly")
    (root/"report.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(json.dumps(result,indent=2,allow_nan=False))
if __name__=="__main__":main()
