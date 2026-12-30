"""C38: same original native rational curves, actual OCCT fixed-trihedron pipe.

The comparator constructs its own output from source curves, not native surface
control points or an exchanged surface. Unsupported native profiles stay
distinct from matched passes, and OCCT validity is not a global injectivity proof.
"""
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
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeWire
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepOffsetAPI import BRepOffsetAPI_MakePipeShell
from OCP.BRepTools import BRepTools
from OCP.Geom import Geom_BSplineCurve
from OCP.TColgp import TColgp_Array1OfPnt
from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_VERTEX
from OCP.TopExp import TopExp, TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.TopTools import TopTools_IndexedMapOfShape
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt, gp_Vec

POSITION_TOL_MM = 1e-8
FIRST_JET_TOL = 1e-8
NORMAL_TOL_DEG = 0.1  # Original WX-K100 angular target, unchanged.
PIPE_TOL = 1e-10
DOMAINS = {"section": (-3., 7.), "rail": (4., 9.)}
COUNTS = {"section": 23, "rail": 21}
EXPECTED = {
    "nonplanar_polynomial": ("accepted", "", 1),
    "nonplanar_rational_reversed": ("accepted", "", -1),
    "unproved_rail_control_gauge": ("accepted", "", 1),  # Same frozen inputs, certified positive derivative.
}
C = [(3., 0., 2.), (3., 3., 2.), (0., 3., 2.)]
R = [(1., -2., -1.), (2., 0., 0.), (5., -3., 3.), (4., 2., 5.)]
W = [.5, .5, 1.]

def xyz(p):
    return p.X(), p.Y(), p.Z()

def nums(row, keys):
    out = tuple(float(row[k]) for k in keys)
    if not all(map(math.isfinite, out)):
        raise ValueError("nonfinite evidence")
    return out

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def arr(cls, values):
    out = cls(1, len(values))
    for i, x in enumerate(values, 1):
        out.SetValue(i, x)
    return out

def d1(c, t):
    p, d = gp_Pnt(), gp_Vec()
    c.D1(t, p, d)
    return xyz(p), xyz(d)

def expected_coefficients(id, kind):
    if kind == "section":
        return C, W
    if id == "nonplanar_rational_reversed":
        return R[::-1], [1., .75, .5, 1.]
    if id == "unproved_rail_control_gauge":
        return [(1., -2., -1.), (2., 0., 3.), (5., -3., 2.), (4., 2., 5.)], [1.] * 4
    return R, [1.] * 4

def original(id, kind, rows, samples):
    points, weights = expected_coefficients(id, kind)
    degree = len(points)-1
    ordered = sorted(rows, key=lambda r: int(r["i"]))
    if [int(r["i"]) for r in ordered] != list(range(len(points))):
        raise ValueError("wrong frozen original coefficient inventory")
    if [nums(r, "xyz") for r in ordered] != points or [float(r["weight"]) for r in ordered] != weights:
        raise ValueError("actual native input coefficients changed from frozen original")
    lo, hi = DOMAINS[kind]
    c = Geom_BSplineCurve(
        arr(TColgp_Array1OfPnt, [gp_Pnt(*p) for p in points]),
        arr(TColStd_Array1OfReal, weights),
        arr(TColStd_Array1OfReal, [lo, hi]),
        arr(TColStd_Array1OfInteger, [degree+1, degree+1]), degree, False,
    )
    if (c.FirstParameter(), c.LastParameter()) != (lo, hi) or c.Degree() != degree:
        raise ValueError("independent curve domain/degree mismatch")
    for i, (p, w) in enumerate(zip(points, weights), 1):
        if xyz(c.Pole(i)) != p or c.Weight(i) != w:
            raise ValueError("OCCT source changed coefficients")
    ts = [float(r["t"]) for r in samples]
    if len(ts) != COUNTS[kind] or len(set(ts)) != len(ts) or min(ts) != lo or max(ts) != hi:
        raise ValueError("source station inventory")
    pgap = jgap = 0.
    for r, t in zip(samples, ts):
        p, d = d1(c,t)
        pgap = max(pgap, math.dist(p, nums(r, "xyz")))
        jgap = max(jgap, math.dist(d, nums(r, ("dx","dy","dz"))))
    if pgap > POSITION_TOL_MM or jgap > FIRST_JET_TOL:
        raise ValueError("same-input source station verification failed")
    return c, pgap, jgap, ts

def topology(shape):
    count = []
    for kind in (TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX):
        m = TopTools_IndexedMapOfShape()
        TopExp.MapShapes_s(shape, kind, m)
        count.append(m.Extent())
    return count

def sweep(c, r):
    re = BRepBuilderAPI_MakeEdge(r).Edge()
    ce = BRepBuilderAPI_MakeEdge(c).Edge()
    pipe = BRepOffsetAPI_MakePipeShell(BRepBuilderAPI_MakeWire(re).Wire())
    # Explicit matched fixed trihedron, not Frenet or corrected frames.
    pipe.SetMode(gp_Ax2(r.Value(4.), gp_Dir(0,0,1), gp_Dir(1,0,0)))
    pipe.SetTolerance(PIPE_TOL, PIPE_TOL, PIPE_TOL)
    # Preserve original section location/rotation at the original rail start.
    pipe.Add(BRepBuilderAPI_MakeWire(ce).Wire(), TopExp.FirstVertex_s(re, True), False, False)
    pipe.Build()
    if not pipe.IsDone():
        raise RuntimeError("OCCT pipe " + str(pipe.GetStatus()))
    shape = pipe.Shape()
    err = pipe.ErrorOnSurface()
    if not math.isfinite(err):
        raise RuntimeError("nonfinite pipe error")
    return shape, err

def surface_d1(s,u,v):
    p, du, dv = gp_Pnt(), gp_Vec(), gp_Vec()
    s.D1(u,v,p,du,dv)
    return xyz(p), xyz(du), xyz(dv)

def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def angle(a,b):
    return math.degrees(math.atan2(math.hypot(*cross(a,b)),dot(a,b)))

def verify_boundaries(face, rows, us, vs, id, writer):
    groups = defaultdict(list)
    for row in rows:
        groups[row["side"]].append(row)
    expected = {"start":us,"end":us,"rail_start":vs,"rail_end":vs}
    if set(groups) != set(expected):
        raise ValueError("native boundary inventory")
    edges = []
    e = TopExp_Explorer(face,TopAbs_EDGE)
    while e.More():
        edges.append(BRepAdaptor_Curve(TopoDS.Edge_s(e.Current())))
        e.Next()
    if len(edges) != 4:
        raise ValueError("expected four actual OCCT face edges")
    max_gap = 0.
    claimed = set()
    # Match actual topological edge by both geometric endpoints and native
    # parameter domain. Sample its own 3D edge curve, not face isocurve.
    for side, ts in expected.items():
        ss = sorted(groups[side],key=lambda x:float(x["t"]))
        if [float(r["t"]) for r in ss] != sorted(ts):
            raise ValueError("source edge station inventory")
        lo,hi = min(ts),max(ts)
        p0,p1 = nums(ss[0],"xyz"),nums(ss[-1],"xyz")
        matches = []
        for i, edge in enumerate(edges):
            a,b = edge.FirstParameter(),edge.LastParameter()
            if (a,b) != (lo,hi):
                continue
            ep0,ep1 = xyz(edge.Value(a)),xyz(edge.Value(b))
            if max(math.dist(p0,ep0),math.dist(p1,ep1)) <= POSITION_TOL_MM:
                matches.append((i,False))
            elif max(math.dist(p0,ep1),math.dist(p1,ep0)) <= POSITION_TOL_MM:
                matches.append((i,True))
        if len(matches) != 1 or matches[0][0] in claimed:
            raise ValueError("edge identity mismatch")
        i,rev = matches[0]
        claimed.add(i)
        for row in ss:
            t = float(row["t"])
            q = xyz(edges[i].Value(lo+hi-t if rev else t))
            g = math.dist(q, nums(row,"xyz"))
            max_gap = max(max_gap,g)
            writer.writerow([id,side,t,*q,g])
    if len(claimed)!=4 or max_gap > POSITION_TOL_MM:
        raise ValueError("actual topological boundary mismatch")
    return max_gap,len(rows)

def compare(case, groups, source, native, boundary, station_writer, edge_writer):
    id = case["id"]
    status, reason, sign = EXPECTED[id]
    if (case["native_status"],case["reason"],int(case["rail_gauge_sign"])) != (status,reason,sign):
        raise ValueError("case manifest mismatch")
    c, cp, cj, us = original(id,"section",groups[id]["section"],source[id]["section"])
    r, rp, rj, vs = original(id,"rail",groups[id]["rail"],source[id]["rail"])
    common = dict(id=id, operation="fixed_frame_translation_sweep", native_status=status,
                  source_position_gap_mm=max(cp,rp), source_first_jet_gap=max(cj,rj),
                  source_stations=len(us)+len(vs), matched=False)
    try:
        sh, err = sweep(c,r)
    except Exception as exc:
        if status=="accepted":
            raise
        return dict(common, native_reason=reason, occt_status="operator_refusal",
                    occt_diagnostic=type(exc).__name__+": "+str(exc))
    counts = topology(sh)
    valid = BRepCheck_Analyzer(sh).IsValid()
    common.update(occt_status="operator_constructed",occt_topology=counts,
                  occt_brep_valid=valid,occt_reported_approximation_error_mm=err)
    if status=="unsupported":
        if native or boundary or int(case["faces"]) or int(case["arcs"]):
            raise ValueError("unsupported native result emitted geometry")
        return dict(common,native_reason=reason,
                    scope="OCCT output observed; topology validity is not a global native monotonicity/embedding proof")
    if not valid or counts != [1,4,4] or (int(case["faces"]),int(case["arcs"])) != (1,4):
        raise ValueError("native and OCCT open one-face topology mismatch")
    f = TopoDS.Face_s(TopExp_Explorer(sh,TopAbs_FACE).Current())
    if tuple(BRepTools.UVBounds_s(f)) != (-3.,7.,4.,9.):
        raise ValueError("OCCT output native UV correspondence altered")
    s = BRep_Tool.Surface_s(f)
    if len(native)!=len(us)*len(vs) or {(float(a["u"]),float(a["v"])) for a in native}!={(u,v) for u in us for v in vs}:
        raise ValueError("full native interior/edge station inventory mismatch")
    pgap=jgap=normal=analytic=0.
    min_area=math.inf
    r0=xyz(r.Value(4.))
    for row in native:
        u,v=nums(row,("u","v"))
        p,du,dv=surface_d1(s,u,v)
        a,au=d1(c,u)
        b,bv=d1(r,v)
        expected=tuple(x+y-z for x,y,z in zip(a,b,r0))
        analytic=max(analytic,math.dist(p,expected),math.dist(du,au),math.dist(dv,bv))
        gp=math.dist(p,nums(row,"xyz"))
        gj=max(math.dist(du,nums(row,("ux","uy","uz"))),math.dist(dv,nums(row,("vx","vy","vz"))))
        nc=cross(du,dv)
        nn=cross(nums(row,("ux","uy","uz")),nums(row,("vx","vy","vz")))
        gn=angle(nc,nn)
        min_area=min(min_area,math.hypot(*nc))
        pgap=max(pgap,gp)
        jgap=max(jgap,gj)
        normal=max(normal,gn)
        station_writer.writerow([id,u,v,*p,*du,*dv,gp,gj,gn])
    area_lower=float(case["area_lower"])
    if not (area_lower>0 and min_area>=area_lower and max(pgap,analytic)<=POSITION_TOL_MM
            and jgap<=FIRST_JET_TOL and normal<=NORMAL_TOL_DEG):
        raise ValueError(f"actual sweep mismatch {pgap=}, {analytic=}, {jgap=}, {normal=}, {min_area=}")
    bgap,bstations=verify_boundaries(f,boundary,us,vs,id,edge_writer)
    return dict(common, matched=True, occt_status="accepted_comparable",
                native_topology=[1,4,4], output_stations=len(native), boundary_stations=bstations,
                position_gap_mm=pgap, first_jet_gap_mm_per_native_parameter=jgap,
                normal_angle_gap_deg=normal, analytic_source_correspondence_gap=analytic,
                actual_edge_curve_gap_mm=bgap, min_occt_jacobian_area=min_area,
                native_whole_jacobian_lower=area_lower)

def read_group(root,name,by_curve=False):
    out=defaultdict(lambda:defaultdict(list)) if by_curve else defaultdict(list)
    with (root/name).open() as f:
        for r in csv.DictReader(f):
            if r["id"] not in EXPECTED:
                raise ValueError("foreign evidence row")
            if by_curve:
                out[r["id"]][r["curve"]].append(r)
            else:
                out[r["id"]].append(r)
    return out

def main():
    root=Path(sys.argv[1])
    if OCP.__version__!="7.8.1.1":
        raise ValueError("unfrozen OCCT version")
    with (root/"cases.csv").open() as f:
        cases=list(csv.DictReader(f))
    if len(cases)!=3 or {r["id"] for r in cases}!=set(EXPECTED):
        raise ValueError("wrong frozen matched suite inventory")
    poles=read_group(root,"source-poles.csv",True)
    source=read_group(root,"source-stations.csv",True)
    native=read_group(root,"native-stations.csv")
    bounds=read_group(root,"native-boundaries.csv")
    for data in (poles,source):
        if set(data)!=set(EXPECTED) or any(set(d)!=set(DOMAINS) for d in data.values()):
            raise ValueError("missing original curve data")
    if set(native)!=set(bounds) or set(native)!={k for k,v in EXPECTED.items() if v[0]=="accepted"}:
        raise ValueError("missing matched geometry or unsupported native emitted geometry")
    results=[]
    failures=[]
    with (root/"occt-stations.csv").open("w",newline="") as f, (root/"occt-boundaries.csv").open("w",newline="") as b:
        sw,ew=csv.writer(f),csv.writer(b)
        sw.writerow("id u v x y z ux uy uz vx vy vz position_gap first_jet_gap normal_gap_deg".split())
        ew.writerow("id side t x y z position_gap".split())
        for case in cases:
            k=case["id"]
            try:
                results.append(compare(case,poles,source,native.get(k,[]),bounds.get(k,[]),sw,ew))
            except Exception as exc:
                failures.append(dict(id=k,error=type(exc).__name__+": "+str(exc)))
    report=dict(schema="WX-C38-fixed-sweep-matched-v1",occt_version=OCP.__version__,
                method="original rational curves -> OCCT MakePipeShell fixed trihedron",
                position_tolerance_mm=POSITION_TOL_MM,first_jet_tolerance=FIRST_JET_TOL,
                normal_tolerance_deg=NORMAL_TOL_DEG,occt_pipe_tolerance=PIPE_TOL,
                matched_passed=sum(r["matched"] for r in results),results=results,failures=failures,
                unavailable=[{"provider":"Parasolid","reason":"no licensed matched provider access"},
                             {"provider":"OCCT","operation":"C27 native exact C2 station loft",
                              "reason":"no verified same quintic station interpolation law; not compared"}],
                formal_wx_k100_score=None,formal_rank=None,
                evidence_sha256={f:digest(root/f) for f in ["cases.csv","source-poles.csv","source-stations.csv",
                    "native-stations.csv","native-boundaries.csv","occt-stations.csv","occt-boundaries.csv"]})
    (root/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps(report,indent=2,allow_nan=False))
    if failures or report["matched_passed"]!=3:
        raise SystemExit(1)

if __name__=="__main__":
    main()
