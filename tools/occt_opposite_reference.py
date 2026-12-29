#!/usr/bin/env python3
"""Independent OCCT MakeFilling attempt on same 8 world-space opposite edges.

No synthetic rails are supplied to OCCT, because WX permits unpicked free
rails. If MakeFilling cannot build an open-boundary pair, no equivalent
reference is established. No OCCT approximate fit is labelled G1/G2 unless
the independent sampled endpoint-inclusive residual meets the same target.
"""
import json,math,sys,time,traceback
from OCP import __version__ as ocp_version
from OCP.gp import gp_Pnt
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace,BRepBuilderAPI_MakePolygon,BRepBuilderAPI_MakeVertex
from OCP.BRepOffsetAPI import BRepOffsetAPI_MakeFilling
from OCP.GeomAbs import GeomAbs_C0,GeomAbs_G1,GeomAbs_G2
from OCP.TopAbs import TopAbs_EDGE,TopAbs_FACE
from OCP.TopExp import TopExp_Explorer,TopExp
from OCP.TopoDS import TopoDS
from OCP.BRep import BRep_Tool
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.GeomAPI import GeomAPI_ProjectPointOnSurf
from OCP.GeomLProp import GeomLProp_SLProps
from OCP.BRepExtrema import BRepExtrema_DistShapeShape

def pnt(x): return gp_Pnt(*x)
def xyz(p): return (p.X(),p.Y(),p.Z())
def gap(a,b):return math.dist(a,b)
def sub(a,b):return [x-y for x,y in zip(a,b)]
def cross(a,b):return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def angle(a,b):return math.degrees(math.atan2(math.hypot(*cross(a,b)),abs(sum(x*y for x,y in zip(a,b)))))
def traverse(shape,typ,cast):
    ex=TopExp_Explorer(shape,typ)
    while ex.More():
        yield cast(ex.Current())
        ex.Next()
def planar_face_edge(boundary):
    n=boundary["neighbor"]
    poles=n["surface"]["poles_mm"]; rows=[poles[i] for i in [0,1,3,2]]
    poly=BRepBuilderAPI_MakePolygon()
    for p in rows:poly.Add(pnt(p))
    poly.Close()
    face=BRepBuilderAPI_MakeFace(poly.Wire(),True).Face()
    assert BRepCheck_Analyzer(face).IsValid()
    a,b=boundary["curve"]["poles_mm"]
    candidates=[]
    for e in traverse(face,TopAbs_EDGE,TopoDS.Edge_s):
        x=xyz(BRep_Tool.Pnt_s(TopExp.FirstVertex_s(e)))
        y=xyz(BRep_Tool.Pnt_s(TopExp.LastVertex_s(e)))
        if max(gap(x,a),gap(y,b))<1e-9:candidates.append(e)
        elif max(gap(x,b),gap(y,a))<1e-9:candidates.append(TopoDS.Edge_s(e.Reversed()))
    if len(candidates)!=1:raise RuntimeError(f"expected exact one retained native edge; got {len(candidates)}")
    return face,candidates[0]

def measure(face,request):
    geom=BRep_Tool.Surface_s(face)
    out_edges=list(traverse(face,TopAbs_EDGE,TopoDS.Edge_s))
    reports=[]
    for b in request["boundaries"]:
        a,z=b["curve"]["poles_mm"]
        p=b["neighbor"]["surface"]["poles_mm"]
        expected=cross(sub(p[1],p[0]),sub(p[2],p[0]))
        maxgap=maxbound=maxangle=maxcurv=0.0
        endpoints=[]
        for j in range(65):
            f=j/64
            point=[x+(y-x)*f for x,y in zip(a,z)]
            gp=pnt(point)
            proj=GeomAPI_ProjectPointOnSurf(gp,geom)
            if not proj.IsDone() or proj.NbPoints()==0: raise RuntimeError("projection failed")
            u,v=proj.LowerDistanceParameters()
            residual=proj.LowerDistance()
            maxgap=max(maxgap,residual)
            props=GeomLProp_SLProps(geom,u,v,2,1e-10)
            if not props.IsNormalDefined():raise RuntimeError("singular surface normal")
            normal=xyz(props.Normal())
            errangle=angle(expected,normal)
            maxangle=max(maxangle,errangle)
            curv=None
            if b["continuity"]=="G2":
                if not props.IsCurvatureDefined():raise RuntimeError("undefined curvature")
                curv=max(abs(props.MaxCurvature()),abs(props.MinCurvature()))
                maxcurv=max(maxcurv,curv)
            # Verify the picked source points are on the boundary wire, not
            # merely coincident with the untrimmed support surface.
            vertex=BRepBuilderAPI_MakeVertex(gp).Vertex()
            bdist=math.inf
            for e in out_edges:
                op=BRepExtrema_DistShapeShape(vertex,e)
                if op.IsDone():bdist=min(bdist,op.Value())
            if not math.isfinite(bdist):raise RuntimeError("boundary wire distance not available")
            maxbound=max(maxbound,bdist)
            if j in [0,64]:endpoints.append({"gap_mm":residual,"boundary_wire_gap_mm":bdist,"normal_angle_deg":errangle,"curvature_gap_1_per_mm":curv})
        reports.append(dict(source_id=b["source_id"],requested=b["continuity"],stations=65,max_gap_mm=maxgap,max_boundary_wire_gap_mm=maxbound,max_normal_angle_deg=maxangle,max_shape_operator_gap_1_per_mm=maxcurv if b["continuity"]=="G2" else None,endpoints=endpoints))
    return reports

def attempt(request):
    result={"revision":request["base_revision"],"orders":[b["continuity"] for b in request["boundaries"]]}
    t=time.perf_counter()
    try:
        # 0.1 degrees; curvature target 1e-7 mm^-1; caller-selected two points
        # define no closed wire. Native OCCT function may refuse that.
        fill=BRepOffsetAPI_MakeFilling(3,65,3,False,1e-8,1e-8,math.radians(.1),1e-7,8,9)
        constraints=[]
        for b in request["boundaries"]:
            face,edge=planar_face_edge(b)
            order={"G0":GeomAbs_C0,"G1":GeomAbs_G1,"G2":GeomAbs_G2}[b["continuity"]]
            i=fill.Add(edge,face,order,True)
            constraints.append((face,edge,i))
        result["added_constraints"]=len(constraints)
        fill.Build()
        result["is_done"]=fill.IsDone()
        if not fill.IsDone():
            result["status"]="unmeasured_open_wire_refusal"
            return result
        shape=fill.Shape()
        if shape.IsNull():raise RuntimeError("null shape")
        faces=list(traverse(shape,TopAbs_FACE,TopoDS.Face_s))
        result["result_face_count"]=len(faces)
        result["valid_shape"]=BRepCheck_Analyzer(shape).IsValid()
        if not result["valid_shape"] or len(faces)!=1:
            result["status"]="unmeasured_invalid_or_multiple_faces"
            return result
        result["reports"]=measure(faces[0],request)
        result["status"]="measured"
        result["meets_same_sampled_targets"]=all(max(r["max_gap_mm"],r["max_boundary_wire_gap_mm"])<=1e-8 and r["max_normal_angle_deg"]<=.1 and (r["max_shape_operator_gap_1_per_mm"] is None or r["max_shape_operator_gap_1_per_mm"]<=1e-7) for r in result["reports"])
    except Exception as e:
        result["status"]="unmeasured_exception"
        result["error"]=repr(e)
    finally:
        result["elapsed_ms"]=(time.perf_counter()-t)*1000
    return result

def main():
    print(json.dumps({"ocp":ocp_version,"method":"BRepOffsetAPI_MakeFilling with exactly two native bound edges and immutable supports; no synthetic rails; independent endpoint-inclusive 65 station measurements if valid"}),flush=True)
    for line in open(sys.argv[1]):
        print(json.dumps(attempt(json.loads(line)),allow_nan=False),flush=True)
if __name__=="__main__":main()
