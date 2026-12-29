"""Independent OCCT prism and cylindrical Difference of the original G20/G18 source inputs."""
import csv
import hashlib
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import OCP
import numpy as np
from OCP.BRep import BRep_Builder
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.BRepTools import BRepTools, BRepTools_WireExplorer
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeVertex, BRepBuilderAPI_MakeWire
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism
from OCP.Geom import Geom_BSplineCurve
from OCP.GeomAbs import GeomAbs_Plane
from OCP.GProp import GProp_GProps
from OCP.TColgp import TColgp_Array1OfPnt
from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_IN, TopAbs_ON, TopAbs_OUT, TopAbs_REVERSED, TopAbs_SHELL, TopAbs_SOLID, TopAbs_VERTEX, TopAbs_WIRE
from OCP.TopExp import TopExp, TopExp_Explorer
from OCP.TopTools import TopTools_IndexedMapOfShape
from OCP.TopoDS import TopoDS, TopoDS_Compound
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt, gp_Vec

GAP=1e-8
REL_VOL=1e-9
CLASS_TOL=1e-7

def rows(root,name):
    with (root/name).open() as f:return list(csv.DictReader(f))
def vals(r,keys):
    x=tuple(float(r[k]) for k in keys)
    if not all(map(math.isfinite,x)):raise ValueError("nonfinite native evidence")
    return x
def xyz(p):return (p.X(),p.Y(),p.Z())
def shapes(shape,kind):
    m=TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(shape,kind,m)
    return [m.FindKey(i) for i in range(1,m.Extent()+1)]
def count_wires(face):
    ex=TopExp_Explorer(face,TopAbs_WIRE)
    n=0
    while ex.More():n+=1;ex.Next()
    return n
def inspect(shape,expected_genus):
    if shape.IsNull() or not BRepCheck_Analyzer(shape).IsValid():raise ValueError("actual null/invalid modeled result")
    solids=shapes(shape,TopAbs_SOLID);shells=shapes(shape,TopAbs_SHELL)
    if len(solids)!=1 or len(shells)!=1 or not shells[0].Closed():raise ValueError("actual one closed solid and shell required")
    fs=shapes(shape,TopAbs_FACE);es=shapes(shape,TopAbs_EDGE);vs=shapes(shape,TopAbs_VERTEX)
    rings=sum(count_wires(f)-1 for f in fs)
    if rings<0:raise ValueError("actual wire inventory")
    chi=len(vs)-len(es)+len(fs)-rings
    genus=(2-chi)//2
    if chi!=2-2*expected_genus or genus!=expected_genus:raise ValueError(f"actual Euler ring-adjusted topology {(len(fs),len(es),len(vs),rings,chi,genus)}")
    mass=GProp_GProps()
    err=BRepGProp.VolumeProperties_s(shape,mass,1e-11,True,False)
    volume=mass.Mass()
    if not math.isfinite(volume) or volume<=0 or not math.isfinite(err):raise ValueError("actual invalid mass")
    edges=TopoDS_Compound();builder=BRep_Builder();builder.MakeCompound(edges)
    for e in es:builder.Add(edges,e)
    return (TopoDS.Solid_s(solids[0]),shells[0],edges,dict(solids=1,shells=1,faces=len(fs),edges=len(es),vertices=len(vs),
            inner_rings=rings,euler=chi,genus=genus,adaptive_volume_mm3=volume,reported_integration_error=err))
def actual_cap_boundary_volume(shape,axis):
    # Independent non-BRepGProp integration of actual modeled result edges,
    # not of the original analytic input. Valid only for these axial products.
    normal=np.asarray(axis,dtype=float);normal/=np.linalg.norm(normal)
    caps=[]
    for f in shapes(shape,TopAbs_FACE):
        face=TopoDS.Face_s(f);s=BRepAdaptor_Surface(face)
        if s.GetType()!=GeomAbs_Plane:continue
        plane=s.Plane();n=np.array(xyz(plane.Axis().Direction()))
        if abs(abs(float(np.dot(n,normal)))-1.)>1e-12:continue
        origin=np.array(xyz(plane.Location()));rings=[]
        e=TopExp_Explorer(face,TopAbs_WIRE);outer=BRepTools.OuterWire_s(face)
        while e.More():
            wire=TopoDS.Wire_s(e.Current());e.Next()
            w=BRepTools_WireExplorer(wire,face);arcs=[]
            while w.More():
                edge=TopoDS.Edge_s(w.Current());w.Next()
                arcs.append((BRepAdaptor_Curve(edge),-1. if edge.Orientation()==TopAbs_REVERSED else 1.))
            if not arcs:raise ValueError("actual planar cap wire is empty")
            rings.append((wire.IsSame(outer),arcs))
        if sum(is_outer for is_outer,_ in rings)!=1:raise ValueError("actual planar cap outer ring identity")
        caps.append((float(np.dot(origin,normal)),origin,rings))
    if len(caps)!=2:raise ValueError("actual exactly two axial planar cap faces required")
    h=abs(caps[1][0]-caps[0][0])
    if not math.isfinite(h) or h<=0:raise ValueError("actual cap separation")
    def integral(n):
        nodes,weights=np.polynomial.legendre.leggauss(n)
        areas=[]
        for _,origin,rings in caps:
            areas_ring=[]
            for is_outer,arcs in rings:
                values=[]
                for c,orientation in arcs:
                    lo,hi=c.FirstParameter(),c.LastParameter()
                    for t,w in zip(nodes,weights):
                        u=lo+(hi-lo)*(float(t)+1.)/2.
                        p=gp_Pnt();d=gp_Vec();c.D1(u,p,d)
                        r=np.array(xyz(p))-origin;v=np.array(xyz(d))
                        if abs(float(np.dot(r,normal)))>GAP:raise ValueError("actual cap edge leaves plane")
                        values.append(orientation*float(w)*(hi-lo)/4.*float(np.dot(np.cross(r,v),normal)))
                area=abs(math.fsum(values))
                if area<=0 or not math.isfinite(area):raise ValueError("actual cap ring boundary integral")
                areas_ring.append(area if is_outer else -area)
            areas.append(math.fsum(areas_ring))
        if min(areas)<=0 or abs(areas[0]-areas[1])/min(areas)>1e-10:
            raise ValueError(f"actual equal cap-area invariant failed {areas}")
        return h*math.fsum(areas)/2.,areas
    a,areas_a=integral(24);b,areas_b=integral(48)
    convergence=abs(a-b)/b
    if not math.isfinite(convergence) or convergence>1e-11:raise ValueError("actual cap integration convergence")
    return dict(volume_mm3=b,area_mm2=areas_b,coarse_area_mm2=areas_a,cap_separation_mm=h,
                coarse_volume_mm3=a,quadrature_relative_convergence=convergence,
                method="actual modeled cap edge Green integral at 24/48 Gauss nodes times actual cap separation")
def actual_gap(shape,p):
    q=BRepBuilderAPI_MakeVertex(gp_Pnt(*p)).Vertex()
    d=BRepExtrema_DistShapeShape(shape,q)
    if not d.IsDone() or d.NbSolution()<1 or not math.isfinite(d.Value()):raise ValueError("actual shape distance refused")
    return d.Value()
def curve(rs):
    rs=sorted(rs,key=lambda r:int(r["index"]))
    n=len(rs);degree=int(rs[0]["degree"]);lo,hi=vals(rs[0],("lo","hi"))
    if n!=degree+1 or [int(r["index"]) for r in rs]!=list(range(n)):raise ValueError("frozen original clamped curve inventory")
    poles=TColgp_Array1OfPnt(1,n);weights=TColStd_Array1OfReal(1,n)
    knots=TColStd_Array1OfReal(1,2);mult=TColStd_Array1OfInteger(1,2)
    for i,r in enumerate(rs,1):
        if int(r["degree"])!=degree or vals(r,("lo","hi"))!=(lo,hi):raise ValueError("original curve metadata mismatch")
        poles.SetValue(i,gp_Pnt(*vals(r,"xyz")));weights.SetValue(i,float(r["weight"]))
    knots.SetValue(1,lo);knots.SetValue(2,hi)
    mult.SetValue(1,degree+1);mult.SetValue(2,degree+1)
    return Geom_BSplineCurve(poles,weights,knots,mult,degree,False)
def prism(r,profile,profile_stations):
    groups=defaultdict(list)
    for x in profile:groups[int(x["arc"])].append(x)
    curves={i:curve(rs) for i,rs in sorted(groups.items())}
    expected=8 if r["id"]=="G20-rounded" else 4
    if sorted(curves)!=list(range(expected)):raise ValueError("original rational profile arc count")
    builder=BRepBuilderAPI_MakeWire()
    for c in curves.values():
        edge=BRepBuilderAPI_MakeEdge(c)
        if not edge.IsDone():raise ValueError("independent original curve edge refused")
        builder.Add(edge.Edge())
    if not builder.IsDone() or not builder.Wire().Closed():raise ValueError("independent original profile closed wire refused")
    face=BRepBuilderAPI_MakeFace(builder.Wire(),True)
    if not face.IsDone():raise ValueError("independent original planar profile face refused")
    profile_gap=0.
    for s in profile_stations:
        p=xyz(curves[int(s["arc"])].Value(float(s["t"])))
        profile_gap=max(profile_gap,math.dist(p,vals(s,"xyz")))
    if r["native_status"]=="accepted" and len(profile_stations)!=expected*17:raise ValueError("actual original source curve sampling inventory")
    if profile_gap>GAP:raise ValueError(f"independent original source profile gap {profile_gap}")
    op=BRepPrimAPI_MakePrism(face.Face(),gp_Vec(*vals(r,("dx","dy","dz"))),False,True)
    if not op.IsDone():raise ValueError("actual independent prism refused")
    return op.Shape(),profile_gap
def cylinder(cx,cy,r,zlo,zhi):
    maker=BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(cx,cy,zlo),gp_Dir(0,0,1)),r,zhi-zlo)
    shape=maker.Shape()
    if not maker.IsDone():raise ValueError("actual independent cylinder operand refused")
    return shape
def difference(r):
    cx,cy,outer,inner,zlo,zhi=vals(r,("cx","cy","outer","inner","zlo","zhi"))
    a=cylinder(cx,cy,outer,zlo,zhi)
    b=cylinder(cx+(0.5 if r["id"]=="G18-offset-refused" else 0.),cy,inner,zlo,zhi)
    op=BRepAlgoAPI_Cut(a,b);op.Build()
    if not op.IsDone():raise ValueError("actual independent Difference refused")
    return op.Shape(),a,b
def compare_stage(r,stage,shape,surf,boundary):
    genus=int(r["genus"]) if stage=="result" else 0
    solid,shell,edges,top=inspect(shape,genus)
    # Native periodic circle segmentation is allowed to differ from actual
    # OCCT quotient; ring topology and true physical rims cannot differ.
    if stage=="result":
        exp=(int(r["faces"]),int(r["edges"]),int(r["vertices"]))
        if r["operation"]=="prism" and tuple(top[k] for k in ("faces","edges","vertices"))!=exp:
            raise ValueError(f"actual prism topology {top} vs original native {exp}")
        if top["inner_rings"]!=(2 if genus==1 else 0):raise ValueError("actual cap inner rings")
    if not surf or not boundary:raise ValueError("actual native result stations absent")
    face_ids={int(x["face"]) for x in surf};edge_ids={int(x["edge"]) for x in boundary}
    expected_faces=int(r["faces"]) if stage=="result" else 6
    expected_edges=int(r["edges"]) if stage=="result" else 12
    if len(face_ids)!=expected_faces or len(edge_ids)!=expected_edges or len(boundary)!=expected_edges*17:
        raise ValueError("actual native source topology/measurement inventory")
    max_surface=max(actual_gap(shell,vals(x,"xyz")) for x in surf)
    max_boundary=0.;max_edge=0.;physical=0;chart_seams=0
    zlo,zhi=vals(r,("zlo","zhi"))
    for x in boundary:
        p=vals(x,"xyz");max_boundary=max(max_boundary,actual_gap(shell,p))
        if r["operation"]=="prism" or min(abs(p[2]-zlo),abs(p[2]-zhi))<=GAP:
            max_edge=max(max_edge,actual_gap(edges,p));physical+=1
        else:chart_seams+=1
    if max(max_surface,max_boundary,max_edge)>GAP:raise ValueError(f"actual modeled geometry gap {max_surface},{max_boundary},{max_edge}")
    return solid,dict(topology=top,original_native_faces=expected_faces,original_native_edges=expected_edges,
         surface_stations=len(surf),boundary_stations=len(boundary),physical_edge_stations=physical,
         native_chart_seam_stations=chart_seams,max_source_surface_gap_mm=max_surface,
         max_source_boundary_gap_mm=max_boundary,max_physical_edge_gap_mm=max_edge)
def classify(solid,rs):
    counts=defaultdict(int)
    for r in rs:
        c=BRepClass3d_SolidClassifier(solid,gp_Pnt(*vals(r,"xyz")),CLASS_TOL).State()
        name={TopAbs_IN:"inside",TopAbs_OUT:"outside",TopAbs_ON:"boundary"}.get(c)
        if name!=r["classification"]:raise ValueError(f"actual point classification mismatch {r}, OCCT={c}")
        counts[name]+=1
    if set(counts)!={"inside","outside","boundary"}:raise ValueError("incomplete actual classification inventory")
    return dict(counts)
def main():
    root=Path(sys.argv[1])
    if OCP.__version__!="7.8.1.1":raise ValueError("unfrozen independent OCCT version")
    cs=rows(root,"cases.csv");ps=rows(root,"profile.csv");pt=rows(root,"profile-stations.csv")
    sf=rows(root,"surface.csv");bd=rows(root,"boundary.csv");cl=rows(root,"classification.csv")
    if [r["id"] for r in cs]!=["G20-ellipse","G20-rounded","G18-origin","G18-shifted","G18-offset-refused","G20-zero-refused"]:
        raise ValueError("original frozen supplemental case inventory")
    results=[];failures=[]
    for r in cs:
        id=r["id"]
        try:
            stages={};profile_gap=None
            if r["native_status"]!="accepted":
                # Actual independent operator attempted; mismatch/refusal never a pass.
                try:
                    if r["operation"]=="prism":shape,_=prism(r,[x for x in ps if x["id"]==id],[])
                    else:shape,_,_=difference(r)
                    _,_,_,info=inspect(shape,1 if r["operation"]=="difference" else 0)
                    occt="accepted"
                except Exception as exc:
                    occt="refused";info={"error":type(exc).__name__+": "+str(exc)}
                results.append(dict(id=id,operation=r["operation"],native_status=r["native_status"],occt_status=occt,matched=False,actual_independent_disposition=info))
                continue
            if r["operation"]=="prism":
                shape,profile_gap=prism(r,[x for x in ps if x["id"]==id],[x for x in pt if x["id"]==id])
            else:
                shape,a,b=difference(r)
                for name,operand in [("target",a),("tool",b)]:
                    _,stage=compare_stage(r,name,operand,[x for x in sf if x["id"]==id and x["stage"]==name],[x for x in bd if x["id"]==id and x["stage"]==name])
                    radius=float(r["outer" if name=="target" else "inner"])
                    operand_exact=math.pi*radius*radius*(float(r["zhi"])-float(r["zlo"]))
                    if abs(stage["topology"]["adaptive_volume_mm3"]-operand_exact)/operand_exact>REL_VOL:
                        raise ValueError("actual independent original cylinder operand mass")
                    stage["analytic_operand_volume_mm3"]=operand_exact
                    stages[name]=stage
            solid,stage=compare_stage(r,"result",shape,[x for x in sf if x["id"]==id and x["stage"]=="result"],[x for x in bd if x["id"]==id and x["stage"]=="result"])
            exact,lo,hi=vals(r,("analytic_volume_mm3","native_volume_min_mm3","native_volume_max_mm3"))
            built_in=stage["topology"]["adaptive_volume_mm3"]
            volume=actual_cap_boundary_volume(shape,vals(r,("dx","dy","dz")) if r["operation"]=="prism" else (0.,0.,1.))
            actual=volume["volume_mm3"]
            if not lo<=exact<=hi or abs(actual-exact)/exact>REL_VOL:
                raise ValueError(f"actual mass/native certificate mismatch {actual},{exact},{lo},{hi}")
            classes=classify(solid,[x for x in cl if x["id"]==id])
            stages["result"]=stage
            results.append(dict(id=id,operation=r["operation"],native_status="accepted",occt_status="accepted",matched=True,
                actual_native_euler=int(r["euler"]),actual_native_genus=int(r["genus"]),original_profile_gap_mm=profile_gap,
                analytic_volume_mm3=exact,native_volume_bounds_mm3=[lo,hi],actual_volume_relative_error=abs(actual-exact)/exact, independent_actual_volume=volume,
                occt_builtin_volume_relative_error=abs(built_in-exact)/exact,occt_builtin_volume_passed_fixed_limit=abs(built_in-exact)/exact<=REL_VOL,
                classifications=classes,classification_method="native product of actual annular cap trim and actual cap z range" if r["operation"]=="difference" else "native public extrusion classifier",
                stages=stages))
        except Exception as exc:
            failures.append(dict(id=id,error=type(exc).__name__+": "+str(exc)))
    report=dict(schema="WX-G46-prism-cylinder-difference-v1",occt_version=OCP.__version__,
        matched_passed=sum(x["matched"] for x in results),results=results,failures=failures,
        native_sha256={n:hashlib.sha256((root/n).read_bytes()).hexdigest() for n in ("cases.csv","profile.csv","profile-stations.csv","surface.csv","boundary.csv","classification.csv")},
        unavailable={"Parasolid":"no licensed provider/runtime","general curved Boolean/classification":"not admitted by these bounded cases"},
        formal_wx_k100_score=None,formal_rank=None)
    (root/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps(report,indent=2,allow_nan=False))
    if failures or report["matched_passed"]!=4 or len(results)!=6:raise SystemExit(1)
if __name__=="__main__":main()
