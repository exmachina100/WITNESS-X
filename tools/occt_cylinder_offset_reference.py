"""Independent OCCT true-normal offset for identical native rational source coefficients.
No matched CAD score, performance claim, or substitution with ideal cylinders.
"""
import csv
import hashlib
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import OCP
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.Geom import Geom_BSplineSurface, Geom_OffsetSurface
from OCP.TColgp import TColgp_Array2OfPnt
from OCP.TColStd import TColStd_Array2OfReal, TColStd_Array1OfReal, TColStd_Array1OfInteger
from OCP.gp import gp_Pnt, gp_Vec

POS_TOL_MM = 1e-8
ANGLE_TOL_DEG = 1e-7
AREA_MIN = 1e-10
DOMAIN = (-3., 7., 4., 9.)
EXPECTED = {
    "quarter_outward": ("accept", 3., 0.75),
    "short_inward_reverse_u": ("accept",25.,-12.5),
    "quarter_inward_reverse_uv": ("accept",3.,-1.25),
    "quarter_collapse": ("refuse",3.,-3.),
}

def add(a,b): return tuple(x+y for x,y in zip(a,b))
def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def mul(a,n): return tuple(x*n for x in a)
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def norm(a): return math.hypot(*a)
def cross(a,b): return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def unit(a):
    n=norm(a)
    if not math.isfinite(n) or n < AREA_MIN:
        raise ValueError("singular/nonfinite differential")
    return mul(a,1/n)
def angle(a,b): return math.degrees(math.atan2(norm(cross(a,b)),dot(a,b)))
def xyz(p): return (p.X(),p.Y(),p.Z())
def values(row, keys):
    a=tuple(float(row[k]) for k in keys)
    if not all(map(math.isfinite,a)): raise ValueError("non-finite manifest")
    return a
def d1(s,u,v):
    p,du,dv=gp_Pnt(),gp_Vec(),gp_Vec()
    s.D1(u,v,p,du,dv)
    a=tuple(map(xyz,(p,du,dv)))
    if not all(math.isfinite(x) for q in a for x in q):
        raise ValueError("non-finite OCCT differential")
    return a
def arr(cls,a,b):
    q=cls(1,2); q.SetValue(1,a); q.SetValue(2,b); return q

def surface(rows):
    if len(rows)!=6 or {(int(r["u_index"]),int(r["v_index"])) for r in rows}!={(i,j) for i in range(3) for j in range(2)}:
        raise ValueError("incomplete source poles")
    p=TColgp_Array2OfPnt(1,3,1,2)
    w=TColStd_Array2OfReal(1,3,1,2)
    for r in rows:
        i,j=int(r["u_index"])+1,int(r["v_index"])+1
        p.SetValue(i,j,gp_Pnt(*values(r,"xyz")))
        w.SetValue(i,j,float(r["weight"]))
    s=Geom_BSplineSurface(p,w,arr(TColStd_Array1OfReal,-3.,7.),arr(TColStd_Array1OfReal,4.,9.),
        arr(TColStd_Array1OfInteger,3,3),arr(TColStd_Array1OfInteger,2,2),2,1,False,False)
    for r in rows:
        i,j=int(r["u_index"])+1,int(r["v_index"])+1
        if xyz(s.Pole(i,j))!=values(r,"xyz") or s.Weight(i,j)!=float(r["weight"]):
            raise ValueError("OCCT altered source coefficients")
    if tuple(s.Bounds())!=DOMAIN: raise ValueError("source domain changed")
    return s

def compare(row,poles,samples):
    id=row["id"]
    expected,radius,d=EXPECTED[id]
    if (row["expected"],float(row["radius"]),float(row["distance"]))!=(expected,radius,d):
        raise ValueError("case manifest mismatch")
    if len(samples)!=171 or len({values(r,("u","v")) for r in samples})!=171:
        raise ValueError("station inventory mismatch")
    axes=tuple(int(row[f"axis{i}"]) for i in range(3))
    center=values(row,("center0","center1"))
    umin,umax,vmin,vmax=DOMAIN
    s=surface(poles)
    # OCCT offset sign is relative to parameter cross(DU,DV), not world radial.
    p,du,dv=d1(s,(umin+umax)/2,(vmin+vmax)/2)
    n=unit(cross(du,dv))
    radial=[0.,0.,0.]
    for i in range(2): radial[axes[i]]=p[axes[i]]-center[i]
    orientation=1 if dot(n,radial)>0 else -1
    if abs(abs(dot(n,unit(radial)))-1)>1e-12:
        raise ValueError("original is not radial-normal")
    # Source position/jet equality is a gate even for singular offset refusal.
    audited=[]
    source_pos=source_jet=0.
    for r in samples:
        u,v=values(r,("u","v"))
        if not (umin<=u<=umax and vmin<=v<=vmax): raise ValueError("off-native domain")
        p,du,dv=d1(s,u,v)
        wp,wu,wv=(values(r,keys) for keys in (("sx","sy","sz"),("sux","suy","suz"),("svx","svy","svz")))
        source_pos=max(source_pos,norm(sub(p,wp)))
        source_jet=max(source_jet,norm(sub(du,wu)),norm(sub(dv,wv)))
        audited.append((u,v,p,unit(mul(cross(du,dv),orientation)),r))
    if max(source_pos,source_jet)>POS_TOL_MM:
        raise ValueError("independent source mismatch")
    common=dict(id=id,native_expected=expected,orientation=orientation,occt_offset=orientation*d,
                source_position_gap_mm=source_pos,source_first_jet_gap_mm_per_native_parameter=source_jet,
                source_stations=len(audited))
    try:
        o=Geom_OffsetSurface(s,orientation*d,False)
    except Exception as ex:
        if expected!="refuse": raise
        return dict(common,occt_disposition="operator_refusal",reason=type(ex).__name__+": "+str(ex),valid_offset=False)
    result=dict(common,occt_disposition="accepted",valid_offset=True)
    if tuple(o.Bounds())!=DOMAIN: raise ValueError("offset domain changed")
    min_area=math.inf; max_area=0.
    pos=normal=step=signed=0.
    for u,v,p,n,r in audited:
        q,qu,qv=d1(o,u,v)
        area=norm(cross(qu,qv))
        min_area=min(min_area,area); max_area=max(max_area,area)
        step=max(step,norm(sub(q,add(p,mul(n,d)))))
        signed=max(signed,abs(dot(sub(q,p),n)-d))
        if expected=="accept":
            wp,wu,wv=(values(r,keys) for keys in (("tx","ty","tz"),("tux","tuy","tuz"),("tvx","tvy","tvz")))
            pos=max(pos,norm(sub(q,wp)))
            normal=max(normal,angle(unit(cross(qu,qv)),unit(cross(wu,wv))))
    # A collapsed geometric support is not a regular surface, irrespective of
    # whether OCCT permits constructing the offset-surface object.
    if expected=="refuse":
        if row["reason"]!="RadiusCollapse" or max_area>=AREA_MIN or step>POS_TOL_MM:
            raise ValueError("collapse was not independently demonstrated")
        return dict(common,occt_disposition="operator_constructed_but_singular",valid_offset=False,
                    max_jacobian_area_mm2_per_native_uv=max_area,max_normal_step_gap_mm=step,
                    offset_stations=len(audited),native_refusal=row["reason"])
    face=BRepBuilderAPI_MakeFace(o,umin,umax,vmin,vmax,POS_TOL_MM)
    if not face.IsDone() or not BRepCheck_Analyzer(face.Face()).IsValid():
        raise ValueError("OCCT offset does not form a valid bounded face")
    if max(pos,step,signed)>POS_TOL_MM or normal>ANGLE_TOL_DEG or min_area<AREA_MIN:
        raise ValueError(f"offset mismatch: {pos=}, {step=}, {signed=}, {normal=}, {min_area=}")
    return dict(result,offset_stations=len(audited),position_gap_mm=pos,normal_angle_deg=normal,
                max_normal_step_gap_mm=step,signed_distance_error_mm=signed,
                min_jacobian_area_mm2_per_native_uv=min_area,valid_bounded_face=True)

def main():
    root=Path(sys.argv[1])
    files=["cases.csv","poles.csv","stations.csv"]
    data=[list(csv.DictReader((root/f).open())) for f in files]
    cases,ps,ss=data
    if len(cases)!=len(EXPECTED) or {r["id"] for r in cases}!=set(EXPECTED):
        raise ValueError("wrong case inventory")
    groups=[defaultdict(list),defaultdict(list)]
    for rows,g in zip((ps,ss),groups):
        for r in rows: g[r["id"]].append(r)
        if set(g)!=set(EXPECTED): raise ValueError("unknown/missing case")
    results=[]; failures=[]
    for r in cases:
        try: results.append(compare(r,groups[0][r["id"]],groups[1][r["id"]]))
        except Exception as ex: failures.append(dict(id=r["id"],error=type(ex).__name__+": "+str(ex)))
    report=dict(schema="WX-C37-native-occt-circular-offset-v1",occt_version=OCP.__version__,
        method="Geom_BSplineSurface exact native coefficients -> Geom_OffsetSurface with radial orientation sign",
        input_sha256={f:hashlib.sha256((root/f).read_bytes()).hexdigest() for f in files},
        position_tolerance_mm=POS_TOL_MM,normal_angle_tolerance_deg=ANGLE_TOL_DEG,
        results=results,failures=failures)
    print(json.dumps(report,indent=2,allow_nan=False))
    (root/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    if failures: raise SystemExit(1)
if __name__=="__main__": main()
