#!/usr/bin/env python3
"""Additive independent C27 same-law construction. Original input only.

OCCT's generic loft is NOT invoked or claimed equivalent. Independently
derive the explicit Hermite law from original section control data using
Fraction; construct actual OCCT B-spline surface and bounded face. Native
outputs are used solely as validation targets after independent construction.
"""
import argparse
import collections
import csv
import hashlib
import json
import math
import struct
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass import BRepClass_FaceClassifier
from OCP.BRepTools import BRepTools
from OCP.Geom import Geom_BSplineSurface, Geom_BSplineCurve
from OCP.TColgp import TColgp_Array1OfPnt, TColgp_Array2OfPnt
from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal, TColStd_Array2OfReal
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_VERTEX, TopAbs_IN, TopAbs_ON, TopAbs_OUT
from OCP.TopExp import TopExp
from OCP.TopTools import TopTools_IndexedMapOfShape
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt, gp_Pnt2d, gp_Vec


def q(s):
    return F.from_float(struct.unpack(">d", bytes.fromhex(s))[0])


def qs(xs):
    return tuple(map(q,xs))


def exact_float(x):
    v=float(x)
    assert math.isfinite(v) and F.from_float(v)==x, ("nonrepresentable independent coefficient",x)
    return v


def xyz(p):
    return p.X(),p.Y(),p.Z()


def fcoord(p):
    return tuple(map(F.from_float,xyz(p)))


def power_to_bernstein(a,degree):
    # Independent algebra: t^j = sum_{i=j}^n C(i,j)/C(n,j) B_i^n(t).
    return tuple(sum(a[j]*F(math.comb(i,j),math.comb(degree,j))
                     for j in range(i+1)) for i in range(degree+1))


def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])


def angle_deg(a,b):
    n,m=cross(a[1],a[2]),cross(b[1],b[2])
    return math.degrees(math.atan2(math.hypot(*cross(n,m)),sum(x*y for x,y in zip(n,m))))


def original_profile(case):
    """Validate the bounded native profile on the original input, not native results."""
    parts=[case["sections"][i] for i in sorted(case["sections"])]
    ref=parts[0]
    axis=case["axes"]["source-0"]
    d,k=axis
    p=ref["poles"]
    gauge,sign,proj=case["spec"][:3]
    stations=[s["station"] for s in parts]
    assert 3<=len(parts)<=16 and sign in (-1,1)
    assert 1<=d<=6 and len(p)==d+1 and k==(k[0],)*(d+1)+(k[-1],)*(d+1)
    assert all(stations[i]<stations[i+1] for i in range(len(stations)-1))
    assert proj[gauge]==0 and any(proj)
    assert all(w>0 for *_,w in p) and max(x[3] for x in p)==1
    origin_gauge=p[0][gauge]
    minimum=None
    nontranslate=False
    for i,s in enumerate(parts):
        c=s["poles"]
        if case["axes"][f"source-{i}"]!=axis:
            return "incompatible-basis"
        if [p[3] for p in c]!=[p[3] for p in ref["poles"]]:
            return "incompatible-weights"
        z=c[0][gauge]
        if any(p[gauge]!=z for p in c):
            return "nonplanar-source"
        if origin_gauge+sign*(s["station"]-stations[0])!=z:
            return "gauge-mismatch"
        values=[sum(F(proj[k])*p[k] for k in range(3)) for p in c]
        diffs=[b-a for a,b in zip(values,values[1:])]
        if min(diffs)<=0:
            return "folded-section"
        minimum=min(diffs) if minimum is None else min(minimum,*diffs)
        deltas=[tuple(x[k]-y[k] for k in range(3)) for x,y in zip(c,ref["poles"])]
        nontranslate=nontranslate or any(v!=deltas[0] for v in deltas)
    if not nontranslate:
        return "translation-only"
    for a,b in zip(stations,stations[1:]):
        step=(b-a)/5
        if F.from_float(float(step))!=step:
            return "inexact-station-fifth"
    case["minimum_projection"]=minimum
    return "admissible"


def derive_from_original(case):
    """Independent Hermite-to-Bernstein construction, before reading native arrays."""
    assert original_profile(case)=="admissible"
    sections=[case["sections"][i] for i in sorted(case["sections"])]
    stations=[s["station"] for s in sections]
    gauge,sign,proj=case["spec"][:3]
    udegree,uknots=case["axes"]["source-0"]
    weights=[p[3] for p in sections[0]["poles"]]
    rows=[]
    cells=[]
    for cell,(left,right) in enumerate(zip(sections,sections[1:])):
        a,b=stations[cell:cell+2]
        controls=[]
        for p,r in zip(left["poles"],right["poles"]):
            xyz_controls=[]
            for k in range(3):
                delta=r[k]-p[k]
                # Physical gauge is affine; transverse positions obey the
                # six exact Hermite endpoint value/first/second constraints.
                power=(p[k],delta,F(0),F(0),F(0),F(0)) if k==gauge else (
                    p[k],F(0),F(0),10*delta,-15*delta,6*delta)
                xyz_controls.append(power_to_bernstein(power,5))
            controls.append(tuple(tuple(c[j] for c in xyz_controls)+(p[3],) for j in range(6)))
        cell_rows=[tuple(controls[u][j] for u in range(len(weights))) for j in range(6)]
        cells.append(cell_rows)
        if cell:
            assert rows[-1]==cell_rows[0]
        rows.extend(cell_rows if not cell else cell_rows[1:])
    # Prove whole C2 interface identities for every U control row in
    # original native V units; same exact fixed U denominator means this
    # establishes all V, U and mixed derivatives through order two.
    for cell in range(len(cells)-1):
        left,right=cells[cell],cells[cell+1]
        dl=stations[cell+1]-stations[cell]
        dr=stations[cell+2]-stations[cell+1]
        for i in range(len(weights)):
            for k in range(3):
                assert left[5][i][k]==right[0][i][k]
                l1=5*(left[5][i][k]-left[4][i][k])/dl
                r1=5*(right[1][i][k]-right[0][i][k])/dr
                l2=20*(left[5][i][k]-2*left[4][i][k]+left[3][i][k])/dl**2
                r2=20*(right[2][i][k]-2*right[1][i][k]+right[0][i][k])/dr**2
                assert l1==r1==(sign if k==gauge else 0) and l2==r2==0
    vknots=(stations[0],)*6+tuple(s for t in stations[1:-1] for s in (t,)*5)+(stations[-1],)*6
    cap_count=len(sections)
    assert len(rows)==5*(cap_count-1)+1
    for i,s in enumerate(sections):
        assert rows[5*i]==tuple(s["poles"])
    return (udegree,uknots),(5,vknots),rows,stations


def knot_arrays(axis):
    degree,knots=axis
    counts=collections.Counter(knots)
    k=TColStd_Array1OfReal(1,len(counts))
    m=TColStd_Array1OfInteger(1,len(counts))
    for i,(v,n) in enumerate(counts.items(),1):
        k.SetValue(i,exact_float(v))
        m.SetValue(i,n)
    return degree,k,m


def actual_occt_surface(ua,va,rows):
    nu,nv=len(rows[0]),len(rows)
    poles=TColgp_Array2OfPnt(1,nu,1,nv)
    weights=TColStd_Array2OfReal(1,nu,1,nv)
    for j,row in enumerate(rows,1):
        for i,(x,y,z,w) in enumerate(row,1):
            poles.SetValue(i,j,gp_Pnt(*map(exact_float,(x,y,z))))
            weights.SetValue(i,j,exact_float(w))
    du,ku,mu=knot_arrays(ua)
    dv,kv,mv=knot_arrays(va)
    s=Geom_BSplineSurface(poles,weights,ku,kv,mu,mv,du,dv,False,False)
    # Check OCCT actually stores this independently derived representation.
    assert s.NbUPoles()==nu and s.NbVPoles()==nv and s.UDegree()==du and s.VDegree()==dv
    for axis,get_k,get_mult,count in [
        (ua,s.UKnot,s.UMultiplicity,s.NbUKnots()),
        (va,s.VKnot,s.VMultiplicity,s.NbVKnots()),
    ]:
        actual=tuple(F.from_float(get_k(i)) for i in range(1,count+1) for _ in range(get_mult(i)))
        assert actual==axis[1]
    for j,row in enumerate(rows,1):
        for i,p in enumerate(row,1):
            assert (*fcoord(s.Pole(i,j)),F.from_float(s.Weight(i,j)))==p
    return s


def actual_source_curve(axis,original):
    poles=TColgp_Array1OfPnt(1,len(original))
    weights=TColStd_Array1OfReal(1,len(original))
    for i,p in enumerate(original,1):
        poles.SetValue(i,gp_Pnt(*map(exact_float,p[:3])))
        weights.SetValue(i,exact_float(p[3]))
    degree,k,m=knot_arrays(axis)
    return Geom_BSplineCurve(poles,weights,k,m,degree,False)


def actual_local_d2(s,u,v,cell):
    # Original loft interior V knot multiplicity 5 is nominal C0. Ask
    # actual OCCT for this specific knot cell's one-sided derivative;
    # do not silently invoke an invalid global D2 claim.
    p=gp_Pnt()
    vec=[gp_Vec() for _ in range(5)]
    s.LocalD2(float(u),float(v),1,2,cell+1,cell+2,p,*vec)
    return [xyz(p)]+[xyz(x) for x in vec]


def actual_curve_d2(c,u):
    p=gp_Pnt();a=gp_Vec();b=gp_Vec()
    c.D2(float(u),p,a,b)
    return xyz(p),xyz(a),xyz(b)


def actual_face(s,ua,stations,tol):
    lo,hi=ua[1][0],ua[1][-1]
    vlo,vhi=stations[0],stations[-1]
    build=BRepBuilderAPI_MakeFace(s,exact_float(lo),exact_float(hi),exact_float(vlo),exact_float(vhi),tol)
    assert build.IsDone()
    f=build.Face()
    assert BRepCheck_Analyzer(f).IsValid()
    assert tuple(map(F.from_float,BRepTools.UVBounds_s(f)))==(lo,hi,vlo,vhi)
    maps=[]
    for kind,expected in [(TopAbs_FACE,1),(TopAbs_EDGE,4),(TopAbs_VERTEX,4)]:
        m=TopTools_IndexedMapOfShape()
        TopExp.MapShapes_s(f,kind,m)
        assert m.Extent()==expected
        maps.append(m)
    edges=[BRepAdaptor_Curve(TopoDS.Edge_s(maps[1].FindKey(i))) for i in range(1,5)]
    return f,edges


def case_dict():
    return {"sections":{},"axes":{},"native_poles":{},"boundary_poles":collections.defaultdict(dict),
            "source_samples":[],"surface_samples":[],"boundary_samples":collections.defaultdict(list),
            "members":[]}


def parse(path):
    r=collections.defaultdict(case_dict)
    with path.open(newline="") as f:
        for row in csv.reader(f):
            kind,id,*p=row
            c=r[id]
            if kind=="case":
                c["spec"]=(int(p[0]),int(p[1]),tuple(map(int,p[2:5])),qs(p[5:]))
            elif kind=="section":
                c["sections"][int(p[0])]={"station":q(p[1]),"poles":[]}
            elif kind=="axis":
                c["axes"][p[0]]=(int(p[1]),qs(p[2:]))
            elif kind=="source_pole":
                a=c["sections"][int(p[0])]["poles"]
                assert len(a)==int(p[1]);a.append(qs(p[2:]))
            elif kind=="native_pole":
                c["native_poles"][int(p[0])]=qs(p[1:])
            elif kind=="boundary_pole":
                c["boundary_poles"][p[0]][int(p[1])]=qs(p[2:])
            elif kind=="certificate":
                c["certificate"]=(*map(int,p[:4]),*qs(p[4:]))
            elif kind=="source_sample":
                c["source_samples"].append((int(p[0]),q(p[1]),qs(p[2:])))
            elif kind=="surface_sample":
                c["surface_samples"].append((int(p[0]),q(p[1]),q(p[2]),qs(p[3:])))
            elif kind=="boundary_sample":
                c["boundary_samples"][p[0]].append((q(p[1]),qs(p[2:])))
            elif kind=="member":
                c["members"].append((q(p[0]),q(p[1]),p[2]))
            elif kind=="negative":
                c["negative"]=True
            else:
                raise AssertionError(kind)
    return r


def unpack_jets(flat):
    assert len(flat)%3==0
    return [tuple(map(float,flat[i:i+3])) for i in range(0,len(flat),3)]


def verify_boundaries(case,s,ua,va,rows,edges,tol):
    # Native boundary controls are validation only, expected curves from
    # independent original-derived section rows or first/last columns.
    expected={
        "initial":(ua,rows[0]),"terminal":(ua,rows[-1]),
        "rail-u0":(va,tuple((*row[0][:3],F(1)) for row in rows)),
        "rail-u1":(va,tuple((*row[-1][:3],F(1)) for row in rows)),
    }
    unused=set(range(len(edges)))
    maximum=0.
    count=0
    for label,(axis,controls) in expected.items():
        assert case["axes"][label]==axis
        assert tuple(case["boundary_poles"][label][i] for i in range(len(controls)))==tuple(controls)
        ref=actual_source_curve(axis,controls)
        lo,hi=axis[1][0],axis[1][-1]
        a,b=xyz(ref.Value(float(lo))),xyz(ref.Value(float(hi)))
        found=[]
        for i in unused:
            edge=edges[i]
            elo,ehi=F.from_float(edge.FirstParameter()),F.from_float(edge.LastParameter())
            if (elo,ehi)!=(lo,hi):
                continue
            x,y=xyz(edge.Value(float(elo))),xyz(edge.Value(float(ehi)))
            if math.dist(a,x)<=tol and math.dist(b,y)<=tol:
                found.append((i,False))
            if math.dist(a,y)<=tol and math.dist(b,x)<=tol:
                found.append((i,True))
        assert len(found)==1,(label,found)
        i,reverse=found[0]
        unused.remove(i)
        edge=edges[i]
        for t,expected_p in case["boundary_samples"][label]:
            x=float(lo+hi-t) if reverse else float(t)
            p=xyz(edge.Value(x))
            gap=math.dist(p,tuple(map(float,expected_p)))
            max_ref=math.dist(p,xyz(ref.Value(float(t))))
            assert gap<=tol and max_ref<=tol,(label,t,gap,max_ref)
            maximum=max(maximum,gap,max_ref)
            count+=1
    assert not unused
    return count,maximum


def positive_case(id,case):
    # DO NOT read native controls here to build independent geometry.
    ua,va,rows,stations=derive_from_original(case)
    s=actual_occt_surface(ua,va,rows)
    # Only now compare actual native output representation to independent OCCT.
    assert case["axes"]["native-u"]==ua and case["axes"]["native-v"]==va
    flat=tuple(p for row in rows for p in row)
    assert len(case["native_poles"])==len(flat)
    assert tuple(case["native_poles"][i] for i in range(len(flat)))==flat
    tol0,tol1,tol2=map(float,case["spec"][3])
    assert tuple(case["spec"][3])==(F.from_float(1e-8),)*3
    section_count,cells,joins,station_rows,lower,area_lower=case["certificate"]
    assert (section_count,cells,joins,station_rows)==(len(stations),len(stations)-1,len(stations)-2,len(stations))
    minw=min(p[3] for p in rows[0])
    # Independent exact lower from original section projection control gaps.
    bound=case["minimum_projection"]*minw**2/(2**(2*ua[0]-2)*(ua[1][-1]-ua[1][0]))
    assert 0<lower<=bound and 0<area_lower<=bound/2
    originals=[actual_source_curve(case["axes"][f"source-{i}"],case["sections"][i]["poles"]) for i in range(len(stations))]
    maxp=maxd1=maxd2=maxa=0.
    for i,u,expected in case["source_samples"]:
        actual=actual_curve_d2(originals[i],u)
        native=unpack_jets(expected)
        gaps=[math.dist(a,b) for a,b in zip(actual,native)]
        assert gaps[0]<=tol0 and gaps[1]<=tol1 and gaps[2]<=tol2
        maxp=max(maxp,gaps[0]);maxd1=max(maxd1,gaps[1]);maxd2=max(maxd2,gaps[2])
    samples_by_cell={}
    minarea=math.inf
    for cell,u,v,expected in case["surface_samples"]:
        assert stations[cell]<=v<=stations[cell+1]
        actual=actual_local_d2(s,u,v,cell)
        native=unpack_jets(expected)
        gaps=[math.dist(a,b) for a,b in zip(actual,native)]
        assert gaps[0]<=tol0 and max(gaps[1:3])<=tol1 and max(gaps[3:])<=tol2,(id,cell,u,v,gaps)
        angle=angle_deg(actual,native)
        assert angle<=0.1
        maxp=max(maxp,gaps[0]);maxd1=max(maxd1,*gaps[1:3]);maxd2=max(maxd2,*gaps[3:]);maxa=max(maxa,angle)
        actual_area=math.hypot(*cross(actual[1],actual[2]))
        assert actual_area>=float(area_lower)
        minarea=min(minarea,actual_area)
        samples_by_cell[cell,u,v]=actual
    # For every actually sampled U at each original interior V station,
    # compare the two distinct OCCT one-sided cell evaluations.
    joins_checked=0
    for cell in range(1,len(stations)-1):
        v=stations[cell]
        left={u:a for (c,u,t),a in samples_by_cell.items() if c==cell-1 and t==v}
        right={u:a for (c,u,t),a in samples_by_cell.items() if c==cell and t==v}
        assert left.keys()==right.keys() and len(left)==23
        for u in left:
            gaps=[math.dist(a,b) for a,b in zip(left[u],right[u])]
            assert gaps[0]<=tol0 and max(gaps[1:3])<=tol1 and max(gaps[3:])<=tol2
            joins_checked+=1
    f,edges=actual_face(s,ua,stations,tol0)
    nboundary,edgegap=verify_boundaries(case,s,ua,va,rows,edges,tol0)
    for u,v,state in case["members"]:
        actual=BRepClass_FaceClassifier(f,gp_Pnt2d(float(u),float(v)),tol0).State()
        assert actual=={"inside":TopAbs_IN,"outside":TopAbs_OUT,"boundary":TopAbs_ON}[state],(id,u,v,state,str(actual))
    return dict(id=id,native_source_sections=section_count,actual_occt_valid_face=True,
                native_v_cells=cells,exact_whole_c2_joins=joins,
                actual_source_station_jets=len(case["source_samples"]),
                actual_occt_surface_jets=len(case["surface_samples"]),
                actual_occt_one_sided_join_comparisons=joins_checked,
                actual_occt_topological_boundary_samples=nboundary,membership=len(case["members"]),
                max_position_mm=maxp,max_first_jet=maxd1,max_second_mixed_jet=maxd2,
                max_normal_angle_deg=maxa,max_actual_edge_gap_mm=edgegap,
                min_observed_occt_jacobian_area=minarea,native_original_area_lower=float(area_lower))


def main():
    p=argparse.ArgumentParser()
    p.add_argument("native_csv",type=Path)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    cases=parse(a.native_csv)
    positive={"three-forward","three-reversed","four-forward"}
    negative={"incompatible-weights","gauge-mismatch","nonplanar-source","folded-section","translation-only","inexact-station-fifth"}
    assert set(cases)==positive|negative
    result=[]
    refused=[]
    for id in sorted(cases):
        c=cases[id]
        if id in negative:
            assert c.get("negative") and not c["native_poles"]
            assert original_profile(c)==id
            refused.append(dict(id=id,actual_native="typed_refusal",independent_original_profile="refusal",actual_occt_operator="not_called_outside_explicit_same_law_admission"))
        else:
            assert not c.get("negative")
            result.append(positive_case(id,c))
    report=dict(schema="WK99-05-C27-same-law-additive-reference-v1",native_csv_sha256=hashlib.sha256(a.native_csv.read_bytes()).hexdigest(),
                reference="independent Fraction Hermite-to-Bernstein from original rational sections only; actual OCCT Geom_BSplineSurface face; native outputs validation only",
                positives=result,negative_profile_controls=refused,formal_score=None,
                frozen_suites_changed=False,stock_occt_loft_operator_parity=False,
                scope="admitted C27 signed-gauge single-span shared rational U sections and exact native quintic station law; not arbitrary loft, G2/G3 beyond C2, or commercial parity")
    a.output.write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    main()
