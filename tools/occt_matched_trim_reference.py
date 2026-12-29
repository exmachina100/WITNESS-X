#!/usr/bin/env python3
"""Matched original trimmed multi-arc reference, OCP7.8.1.1 optional.

Same original exact closed spatial curve, actual retained support and pcurves,
same hard acceptance targets. Never label an OCCT returned face a G1/G2 pass
without independent endpoint-inclusive mapped geometry and BRep validity.
This source checkpoint has NOT yet been executed.
"""
import argparse, copy, hashlib, itertools, json, math, subprocess, time, traceback
from pathlib import Path
import numpy as np
import OCP
from OCP.BRep import BRep_Builder, BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Curve2d
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeWire, BRepBuilderAPI_Sewing
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepLib import BRepLib
from OCP.BRepOffsetAPI import BRepOffsetAPI_MakeFilling
from OCP.Geom import Geom_BSplineCurve, Geom_BSplineSurface
from OCP.Geom2d import Geom2d_BSplineCurve
from OCP.GeomAbs import GeomAbs_G1, GeomAbs_G2
from OCP.GeomAPI import GeomAPI_ProjectPointOnCurve
from OCP.gp import gp_Pnt, gp_Pnt2d, gp_Vec
from OCP.TColgp import TColgp_Array1OfPnt, TColgp_Array1OfPnt2d, TColgp_Array2OfPnt
from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal, TColStd_Array2OfReal
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SHELL
from OCP.TopExp import TopExp
from OCP.TopTools import TopTools_IndexedMapOfShape
from OCP.TopoDS import TopoDS

ROOT=Path(__file__).resolve().parents[1]
FIXTURE=ROOT/"crates/witness-x-surfacing-adapter/tests/fixtures/closed_trim_ring_requests.jsonl"
DIST=1e-8
ANGLE=0.1
SHAPE=1e-7
N=65

def require(c,m):
    if not c: raise RuntimeError(m)

def xyz(p): return np.array([p.X(),p.Y(),p.Z()],dtype=float)
def uv(p): return [p.X(),p.Y()]
def param(s,f): return s[0] if f==0 else s[1] if f==1 else s[0]+(s[1]-s[0])*f
def domain(a): return [a["knots"][a["degree"]],a["knots"][-a["degree"]-1]]
def cdom(c): return [c.FirstParameter(),c.LastParameter()]
def arr(cls,vs):
    a=cls(1,len(vs))
    for i,v in enumerate(vs,1):a.SetValue(i,v)
    return a
def knots(a):
    ks,ms=[],[]
    for k in a["knots"]:
        if ks and ks[-1]==k:ms[-1]+=1
        else:ks.append(k);ms.append(1)
    return arr(TColStd_Array1OfReal,ks),arr(TColStd_Array1OfInteger,ms)
def curve3(c):
    k,m=knots(c["axis"])
    return Geom_BSplineCurve(arr(TColgp_Array1OfPnt,[gp_Pnt(*p) for p in c["poles_mm"]]),
        arr(TColStd_Array1OfReal,c["weights"]),k,m,c["axis"]["degree"],False)
def curve2(c):
    k,m=knots(c["axis"])
    return Geom2d_BSplineCurve(arr(TColgp_Array1OfPnt2d,[gp_Pnt2d(*p) for p in c["poles_uv"]]),
        arr(TColStd_Array1OfReal,c["weights"]),k,m,c["axis"]["degree"],False)
def surf(s):
    u,v=s["u"],s["v"];nu=len(u["knots"])-u["degree"]-1;nv=len(v["knots"])-v["degree"]-1
    ps=TColgp_Array2OfPnt(1,nu,1,nv);ws=TColStd_Array2OfReal(1,nu,1,nv)
    for j in range(nv):
        for i in range(nu):
            q=j*nu+i;ps.SetValue(i+1,j+1,gp_Pnt(*s["poles_mm"][q]));ws.SetValue(i+1,j+1,s["weights"][q])
    ku,mu=knots(u);kv,mv=knots(v)
    return Geom_BSplineSurface(ps,ws,ku,kv,mu,mv,u["degree"],v["degree"],False,False)
def jet(s,u,v):
    p,du,dv,duu,dvv,duv=gp_Pnt(),gp_Vec(),gp_Vec(),gp_Vec(),gp_Vec(),gp_Vec()
    s.D2(u,v,p,du,dv,duu,dvv,duv)
    a,b=xyz(du),xyz(dv);n=np.cross(a,b);norm=np.linalg.norm(n)
    require(math.isfinite(norm) and norm>1e-12,"singular actual support")
    n/=norm;d=np.column_stack((a,b));g=np.linalg.inv(d.T@d)
    ii=np.array([[n@xyz(duu),n@xyz(duv)],[n@xyz(duv),n@xyz(dvv)]])
    k=d@g@ii@g@d.T
    require(np.all(np.isfinite(k)),"nonfinite world shape tensor")
    return xyz(p),n,k
def compare(a,b):
    p,n,k=a;q,m,l=b
    if float(n@m)<0:m,l=-m,-l
    return dict(gap_mm=float(np.linalg.norm(p-q)),normal_angle_deg=math.degrees(math.atan2(float(np.linalg.norm(np.cross(n,m))),float(n@m))),shape_operator_gap_per_mm=float(np.linalg.norm(k-l,ord="fro")))
def summary(rows):
    require(rows,"no measured stations")
    return {**{k:max(r[k] for r in rows) for k in ("gap_mm","normal_angle_deg","shape_operator_gap_per_mm")},"stations":len(rows)}
def pass_targets(m,order):
    return m["gap_mm"]<=DIST and m["normal_angle_deg"]<=ANGLE and (order=="G1" or m["shape_operator_gap_per_mm"]<=SHAPE)
def shapes(s,k,cast):
    m=TopTools_IndexedMapOfShape();TopExp.MapShapes_s(s,k,m)
    return [cast(m.FindKey(i)) for i in range(1,m.Extent()+1)]
def exact_segment(closed,source_span,trim_span,reverse):
    c=closed.Copy();c.Segment(*source_span)
    if reverse:c.Reverse()
    lo,hi=cdom(c);ks=[param(trim_span,(c.Knot(i)-lo)/(hi-lo)) for i in range(1,c.NbKnots()+1)]
    ks[0],ks[-1]=trim_span;c.SetKnots(arr(TColStd_Array1OfReal,ks))
    return c

def source_prepare(req):
    s=surf(req["neighbor_surface"]);closed=curve3(req["curve"]);pcs=[curve2(a) for a in req["neighbor_rings"][req["hole_ring"]]]
    corr={c["source_arc"]:c for c in req["correspondence"]}
    if len(corr)!=len(pcs) or set(corr)!=set(range(len(pcs))):return dict(status="refused correspondence"),None
    arc_gaps=[]
    for i,pc in enumerate(pcs):
        c=corr[i];g=0.
        for j in range(N):
            f=j/(N-1);q=pc.Value(param(cdom(pc),f))
            p=s.Value(*uv(q));x=closed.Value(param(c["closed_span"],1-f if c["reverse"] else f))
            g=max(g,float(np.linalg.norm(xyz(p)-xyz(x))))
        arc_gaps.append(g)
    gap=max(arc_gaps)
    report=dict(status="admitted" if gap<=DIST else "refused mismatched original curve/pcurve",
                max_source_curve_lift_gap_mm=gap,arc_gaps_mm=arc_gaps,stations=N*len(pcs))
    return report,(s,closed,pcs,corr) if gap<=DIST else None

def retained_face(req,prepared):
    s,closed,pcs,corr=prepared
    u,v=domain(req["neighbor_surface"]["u"]),domain(req["neighbor_surface"]["v"])
    expected=[[u[0],v[0]],[u[1],v[0]],[u[1],v[1]],[u[0],v[1]]]
    require([x["poles_uv"][0] for x in req["neighbor_rings"][0]]==expected,"fixture outer trim not full native bounds")
    builder=BRep_Builder();wire=BRepBuilderAPI_MakeWire()
    for i,pc in enumerate(pcs):
        lo,hi=cdom(pc);c=corr[i]
        seg=exact_segment(closed,c["closed_span"],[lo,hi],c["reverse"])
        e=BRepBuilderAPI_MakeEdge(pc,s,lo,hi).Edge()
        builder.UpdateEdge(e,seg,DIST);builder.Range(e,lo,hi)
        builder.SameRange(e,True);builder.SameParameter(e,True)
        wire.Add(e);require(wire.IsDone(),"original hole wire rejected")
    fb=BRepBuilderAPI_MakeFace(s,*u,*v,DIST);fb.Add(wire.Wire())
    require(fb.IsDone(),"retained face construction failed")
    face=fb.Face();require(BRepCheck_Analyzer(face).IsValid(),"retained face invalid")
    edges=shapes(face,TopAbs_EDGE,TopoDS.Edge_s);ordered=[];max_gap=0.
    for pc in pcs:
        a,b=[xyz(s.Value(*uv(pc.Value(t)))) for t in cdom(pc)]
        candidates=[]
        for e in edges:
            c=BRepAdaptor_Curve(e);p,q=[xyz(c.Value(t)) for t in (c.FirstParameter(),c.LastParameter())]
            if max(np.linalg.norm(p-a),np.linalg.norm(q-b))<=DIST:candidates.append((e,False))
            elif max(np.linalg.norm(q-a),np.linalg.norm(p-b))<=DIST:candidates.append((e,True))
        require(len(candidates)==1,"ambiguous actual retained edge")
        e,rev=candidates[0];c3=BRepAdaptor_Curve(e);c2=BRepAdaptor_Curve2d(e,face)
        span=[c3.FirstParameter(),c3.LastParameter()]
        for j in range(N):
            f=j/(N-1);t=param(span,1-f if rev else f);q=pc.Value(param(cdom(pc),f));q2=c2.Value(t)
            p=xyz(s.Value(*uv(q)));actual=xyz(c3.Value(t));lifted=xyz(s.Value(*uv(q2)))
            max_gap=max(max_gap,float(np.linalg.norm(p-actual)),float(np.linalg.norm(p-lifted)))
        ordered.append(e)
    require(max_gap<=DIST,"actual retained representation differs from original")
    return face,ordered,max_gap

def output_map(face,s,pcs):
    edges=shapes(face,TopAbs_EDGE,TopoDS.Edge_s)
    require(len(edges)==len(pcs),f"no complete output mapping: {len(edges)} edges for {len(pcs)} originals")
    src=[[xyz(s.Value(*uv(pc.Value(t)))) for t in cdom(pc)] for pc in pcs]
    dst=[]
    for e in edges:
        c=BRepAdaptor_Curve(e);dst.append([xyz(c.Value(t)) for t in (c.FirstParameter(),c.LastParameter())])
    def pair(i,j):
        a,b=src[i];p,q=dst[j];cost=[max(np.linalg.norm(a-p),np.linalg.norm(b-q)),max(np.linalg.norm(a-q),np.linalg.norm(b-p))]
        return min(cost),cost[1]<cost[0]
    ranking=sorted((max(pair(i,j)[0] for i,j in enumerate(p)),p) for p in itertools.permutations(range(len(edges))))
    cost,order=ranking[0]
    require(cost<0.1 and (len(ranking)==1 or ranking[1][0]-cost>1e-6),"ambiguous original to actual output edge assignment")
    return [(edges[j],pair(i,j)[1]) for i,j in enumerate(order)],float(cost)

def occt_measure(face,s,pcs):
    output=BRep_Tool.Surface_s(face);mapped,assignment_gap=output_map(face,s,pcs);samples=[];arcs=[]
    for i,(pc,(e,rev)) in enumerate(zip(pcs,mapped)):
        c3=BRepAdaptor_Curve(e);c2=BRepAdaptor_Curve2d(e,face);curve=BRep_Tool.Curve_s(e,0.,0.)
        require(curve is not None,"missing actual output 3D curve")
        span=[c3.FirstParameter(),c3.LastParameter()];rows=[]
        for j in range(N):
            f=j/(N-1);source=jet(s,*uv(pc.Value(param(cdom(pc),f))))
            if j in (0,N-1):t=param(span,1-f if rev else f)
            else:
                proj=GeomAPI_ProjectPointOnCurve(gp_Pnt(*source[0]),curve,*span)
                require(proj.NbPoints()>0,"cannot project onto actual output edge")
                t=proj.LowerDistanceParameter()
            point=xyz(c3.Value(t));result=jet(output,*uv(c2.Value(t)))
            row=compare(source,result)
            row["gap_mm"]=max(row["gap_mm"],float(np.linalg.norm(source[0]-point)),float(np.linalg.norm(result[0]-point)))
            rows.append(row)
        arcs.append(dict(source_arc=i,**summary(rows),endpoints=[rows[0],rows[-1]]));samples.extend(rows)
    return dict(**summary(samples),assignment_gap_mm=assignment_gap,arcs=arcs)

def run_occt(face,edges,s,pcs,order):
    start=time.monotonic();f=BRepOffsetAPI_MakeFilling()
    f.SetConstrParam(DIST,DIST,math.radians(ANGLE),SHAPE)
    try:
        for e in edges:f.Add(e,face,GeomAbs_G1 if order=="G1" else GeomAbs_G2,True)
        f.Build()
        if not f.IsDone():return dict(order=order,outcome="solver refused",is_done=False)
        shape=f.Shape();faces=shapes(shape,TopAbs_FACE,TopoDS.Face_s);valid=bool(BRepCheck_Analyzer(shape).IsValid())
        out=dict(order=order,is_done=True,brep_valid=valid,faces=len(faces),occt_self_report=dict(g0=f.G0Error(),g1=f.G1Error(),g2=f.G2Error()))
        if len(faces)!=1:out["outcome"]="no corresponding single face";return out
        out["output_edges"]=len(shapes(faces[0],TopAbs_EDGE,TopoDS.Edge_s))
        try:
            m=occt_measure(faces[0],s,pcs);out["measured"]=m
            out["outcome"]="pass" if valid and pass_targets(m,order) else "returned geometry fails matched acceptance"
        except Exception as e:out.update(outcome="output correspondence or differential measurement unresolved",measurement_error=str(e))
        out["elapsed_ms"]=(time.monotonic()-start)*1000;return out
    except Exception as e:return dict(order=order,is_done=False,outcome="solver exception",exception=str(e))

def native_face(p,s):
    if not p["trim_arcs"]:
        b=BRepBuilderAPI_MakeFace(s,*domain(p["surface"]["u"]),*domain(p["surface"]["v"]),DIST)
    else:
        wire=BRepBuilderAPI_MakeWire()
        for a in p["trim_arcs"]:
            c=curve2(a);e=BRepBuilderAPI_MakeEdge(c,s,*cdom(c)).Edge()
            require(BRepLib.BuildCurves3d_s(e,DIST),"native cap BRep lift build")
            wire.Add(e);require(wire.IsDone(),"native cap wire")
        b=BRepBuilderAPI_MakeFace(s,wire.Wire(),True)
    require(b.IsDone(),"native actual BRep face construction");return b.Face()
def native_measure(req,result,prepared):
    if result["status"]!="success":return dict(status=result["status"],error=result.get("error"))
    r=result["result"];s,closed,pcs,_=prepared;ps=[surf(p["surface"]) for p in r["patches"]]
    bd,cap,spokes=[],[],[];br,cr,sr=[],[],[]
    for e in r["boundary"]:
        rows=[]
        for j in range(N):
            f=j/(N-1);t=param(e["closed_span"],f)
            q=pcs[e["source_arc"]].Value(param(e["source_span"],1-f if e["reverse"] else f))
            a=jet(s,*uv(q));b=jet(ps[e["ring_patch"]],t,0.);row=compare(a,b)
            row["gap_mm"]=max(row["gap_mm"],float(np.linalg.norm(b[0]-xyz(closed.Value(t)))))
            rows.append(row)
        bd.extend(rows);br.append(dict(source_arc=e["source_arc"],ring_patch=e["ring_patch"],**summary(rows),endpoints=[rows[0],rows[-1]]))
    for e in r["cap_links"]:
        c=curve2(r["patches"][e["cap_patch"]]["trim_arcs"][e["cap_arc"]]);rows=[]
        for j in range(N):
            f=j/(N-1);q=c.Value(param(e["cap_span"],1-f if e["reverse"] else f))
            rows.append(compare(jet(ps[e["ring_patch"]],param(e["ring_span"],f),1.),jet(ps[e["cap_patch"]],*uv(q))))
        cap.extend(rows);cr.append(dict(ring_patch=e["ring_patch"],cap_arc=e["cap_arc"],**summary(rows),endpoints=[rows[0],rows[-1]]))
    for i in range(r["cap_patch"]):
        j=(i+1)%r["cap_patch"]
        a=domain(r["patches"][i]["surface"]["u"])[1];b=domain(r["patches"][j]["surface"]["u"])[0]
        rows=[compare(jet(ps[i],a,k/(N-1)),jet(ps[j],b,k/(N-1))) for k in range(N)]
        spokes.extend(rows);sr.append(dict(patches=[i,j],**summary(rows),endpoints=[rows[0],rows[-1]]))
    out=dict(status="success",patches=len(ps),measured=summary(bd),boundary=br,cap_summary=summary(cap),cap_links=cr,spoke_summary=summary(spokes),spokes=sr)
    try:
        faces=[native_face(p,s) for p,s in zip(r["patches"],ps)]
        validity=[bool(BRepCheck_Analyzer(f).IsValid()) for f in faces]
        sewing=BRepBuilderAPI_Sewing(DIST)
        for f in faces:sewing.Add(f)
        sewing.Perform();sewn=sewing.SewedShape()
        out.update(brep_face_validity=validity,brep_all_faces_valid=all(validity),sewn_valid=bool(BRepCheck_Analyzer(sewn).IsValid()),sewn_faces=len(shapes(sewn,TopAbs_FACE,TopoDS.Face_s)),sewn_shells=len(shapes(sewn,TopAbs_SHELL,TopoDS.Shell_s)),free_edges=sewing.NbFreeEdges())
    except Exception as exc:out.update(brep_all_faces_valid=False,brep_error=str(exc))
    for order in ("G1","G2"):
        out["passes_"+order]=out["brep_all_faces_valid"] and all(pass_targets(out[x],order) for x in ("measured","cap_summary","spoke_summary"))
    return out

def fixtures():
    original=[json.loads(x) for x in FIXTURE.read_text().splitlines() if x.strip()]
    displaced=copy.deepcopy(original[0]);displaced["source_id"]="negative-displaced-closed-curve"
    for p in displaced["curve"]["poles_mm"]:p[2]+=0.001
    wrong=copy.deepcopy(original[0]);wrong["source_id"]="negative-reversed-first-correspondence";wrong["correspondence"][0]["reverse"]=True
    return original+[displaced,wrong]

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--native-executable",type=Path);ap.add_argument("--output",type=Path,required=True);args=ap.parse_args()
    reqs=fixtures();text="".join(json.dumps(r,separators=(",",":"))+"\n" for r in reqs)
    cmd=[str(args.native_executable)] if args.native_executable else ["cargo","run","--quiet","--locked","--manifest-path",str(ROOT/"crates/witness-x-surfacing-adapter/Cargo.toml"),"--example","matched_trim_native"]
    p=subprocess.run(cmd,input=text,text=True,capture_output=True,check=True)
    native=[json.loads(l) for l in p.stdout.splitlines() if l.strip()];require(len(native)==len(reqs),"native response count")
    evidence=[]
    for req,n in zip(reqs,native):
        e=dict(source_id=req["source_id"])
        try:
            pre,prepared=source_prepare(req);e["input"]=pre
            if prepared is None:
                e["native"]=dict(status=n["status"],error=n.get("error"))
                e["occt"]=dict(outcome="input correspondence refused by independent preflight; OCCT solver not called")
            else:
                e["native"]=native_measure(req,n,prepared)
                face,edges,gap=retained_face(req,prepared);pre.update(retained_brep_valid=True,actual_retained_edge_gap_mm=gap,retained_edges=len(edges))
                e["occt"]=[run_occt(face,edges,prepared[0],prepared[2],order) for order in ("G1","G2")]
        except Exception as exc:e.update(harness_error=str(exc),traceback=traceback.format_exc())
        evidence.append(e);print(req["source_id"],"native",e.get("native",{}).get("status"),"error",e.get("harness_error"),flush=True)
    doc=dict(ocp_version=OCP.__version__,fixture_sha256=hashlib.sha256(FIXTURE.read_bytes()).hexdigest(),targets=dict(distance_mm=DIST,normal_angle_deg=ANGLE,shape_operator_gap_per_mm=SHAPE),stations_per_arc=N,occt_resolution="default MakeFilling; SetConstrParam(1e-8,1e-8,radians(.1),1e-7)",cases=evidence)
    args.output.write_text(json.dumps(doc,indent=2,allow_nan=False)+"\n")
    require(all("harness_error" not in e for e in evidence),"reference harness incomplete; inspect evidence")
    require(all(e["native"]["passes_G2"] for e in evidence[:2]),"native G2 or reconstructed BRep acceptance failed")
    require(all(e["native"]["status"]=="refused" for e in evidence[2:]),"negative source inputs not refused")
if __name__=="__main__":main()
