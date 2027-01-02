#!/usr/bin/env python3
"""Independent actual OCCT cut, native samples, and both actual native STEP readbacks."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import OCP
from OCP.BRep import BRep_Builder
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Curve2d, BRepAdaptor_Surface
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCylinder
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_IN, TopAbs_OUT, TopAbs_SHELL, TopAbs_SOLID, TopAbs_VERTEX, TopAbs_WIRE
from OCP.TopExp import TopExp
from OCP.TopTools import TopTools_IndexedMapOfShape
from OCP.TopoDS import TopoDS, TopoDS_Compound
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt

RIM_TOL=1e-8
CLASS_TOL=1e-7
EXPECTED={
    "G18-eccentric-origin":(0.,0.,2.,.5,0.,1.,0.,3.),
    "G18-eccentric-shifted":(3.,-2.,3.,3.5,-2.25,1.25,-1.,4.),
}
def rows(root,name):
    with (root/name).open() as f: return list(csv.DictReader(f))
def numbers(row,keys):
    v=tuple(float(row[k]) for k in keys)
    assert all(map(math.isfinite,v))
    return v
def shapes(s,kind):
    m=TopTools_IndexedMapOfShape();TopExp.MapShapes_s(s,kind,m)
    return [m.FindKey(i) for i in range(1,m.Extent()+1)]
def xyz(p):return p.X(),p.Y(),p.Z()
def inspect(s):
    assert not s.IsNull() and BRepCheck_Analyzer(s).IsValid()
    solids,shells=shapes(s,TopAbs_SOLID),shapes(s,TopAbs_SHELL)
    assert len(solids)==len(shells)==1 and shells[0].Closed()
    solid=TopoDS.Solid_s(solids[0])
    faces,edges,vertices=[shapes(solid,t) for t in (TopAbs_FACE,TopAbs_EDGE,TopAbs_VERTEX)]
    rings=sum(len(shapes(f,TopAbs_WIRE))-1 for f in faces)
    euler=len(vertices)-len(edges)+len(faces)-rings
    assert rings==2 and euler==0
    v,a=GProp_GProps(),GProp_GProps()
    ev=BRepGProp.VolumeProperties_s(solid,v,1e-11,True,False)
    ea=BRepGProp.SurfaceProperties_s(solid,a,1e-11)
    vals=(v.Mass(),a.Mass(),*xyz(v.CentreOfMass()),ev,ea)
    assert all(map(math.isfinite,vals)) and v.Mass()>0 and a.Mass()>0
    return solid,edges,dict(faces=len(faces),edges=len(edges),vertices=len(vertices),inner_rings=rings,euler=euler,genus=1,volume_mm3=v.Mass(),area_mm2=a.Mass(),centroid_mm=xyz(v.CentreOfMass()),volume_integration_error=ev,area_integration_error=ea)
def edge_curves(edges):
    ans=[]
    for e in edges:
        c=BRepAdaptor_Curve(TopoDS.Edge_s(e))
        ans.append((c.FirstParameter(),c.LastParameter(),lambda t,c=c:xyz(c.Value(t))))
    return ans
def sample(curve):
    lo,hi,fn=curve
    assert math.isfinite(lo) and math.isfinite(hi) and hi>lo
    return [fn(lo+(hi-lo)*k/16.) for k in range(17)]
def isrim(points,zrange):
    return min(max(abs(p[2]-z) for p in points) for z in zrange)<=RIM_TOL
def lifted_rims(s,zrange):
    ans=[]
    for f in shapes(s,TopAbs_FACE):
        face=TopoDS.Face_s(f);support=BRepAdaptor_Surface(face)
        for e in shapes(face,TopAbs_EDGE):
            c=BRepAdaptor_Curve2d(TopoDS.Edge_s(e),face)
            def value(t,c=c,support=support):
                uv=c.Value(t);return xyz(support.Value(uv.X(),uv.Y()))
            curve=(c.FirstParameter(),c.LastParameter(),value)
            if isrim(sample(curve),zrange):ans.append(curve)
    return ans
def counterpart_upper(point,curves):
    # Candidate parameter search; the reported distance is between two
    # actual evaluated points, hence a pointwise upper witness.
    best=math.inf; ratio=(math.sqrt(5.)-1.)/2.
    for lo,hi,value in curves:
        distance=lambda t:math.dist(point,value(t))
        ts=[lo+(hi-lo)*i/16. for i in range(17)]
        ds=[distance(t) for t in ts];idx=min(range(len(ds)),key=ds.__getitem__)
        best=min(best,ds[idx])
        if best==0.:break
        a,b=ts[max(0,idx-1)],ts[min(16,idx+1)]
        x,y=b-ratio*(b-a),a+ratio*(b-a);dx,dy=distance(x),distance(y)
        for _ in range(72):
            if dx<dy:b,y,dy=y,x,dx;x=b-ratio*(b-a);dx=distance(x)
            else:a,x,dx=x,y,dy;y=a+ratio*(b-a);dy=distance(y)
        best=min(best,dx,dy,distance(a),distance(b))
    assert math.isfinite(best)
    return best
def radial(points,circles):
    return max(min(abs(math.hypot(p[0]-x,p[1]-y)-r) for x,y,r in circles) for p in points)
def compound(edges):
    q=TopoDS_Compound();builder=BRep_Builder();builder.MakeCompound(q)
    for e in edges:builder.Add(q,e)
    return q
def extrema(p,s):
    d=BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(gp_Pnt(*p)).Vertex(),s);d.Perform()
    assert d.IsDone() and math.isfinite(d.Value())
    return d.Value()
def compare_edges(edges,other,circles,zrange,budget,count):
    own=[c for c in edge_curves(edges) if isrim(sample(c),zrange)]
    assert len(own)==count
    points=[p for c in own for p in sample(c)]
    assert radial(points,circles)<=RIM_TOL
    others=edge_curves(other)
    g=max(counterpart_upper(p,others) for p in points)
    assert g<=budget
    # Diagnostics only: generic nearest-point residual is not substituted
    # for actual evaluated-point witness.
    q=compound(other)
    return dict(rim_edges=count,rim_stations=len(points),radial_error_mm=radial(points,circles),opposite_actual_evaluated_point_distance_upper_mm=g,generic_occt_extrema_residual_diagnostic_mm=max(extrema(p,q) for p in points),required_export_budget_mm=budget,also_meets_strict_1e_8_mm=g<=RIM_TOL)
def compare_lifted(s,direct_edges,native_points,circles,zrange):
    own=lifted_rims(s,zrange);direct=[c for c in edge_curves(direct_edges) if isrim(sample(c),zrange)]
    assert len(own)==32 and len(direct)==4 and len(native_points)==336
    pts=[p for c in own for p in sample(c)];dpts=[p for c in direct for p in sample(c)]
    errors=dict(actual_lifted_to_direct_mm=max(counterpart_upper(p,direct) for p in pts),direct_to_actual_lifted_mm=max(counterpart_upper(p,own) for p in dpts),native_actual_rims_to_direct_mm=max(counterpart_upper(p,direct) for p in native_points),actual_lifted_radial_error_mm=radial(pts,circles),actual_native_radial_error_mm=radial(native_points,circles))
    assert max(errors.values())<=RIM_TOL
    return dict(errors,actual_lifted_rim_uses=len(own),actual_lifted_stations=len(pts),direct_rim_stations=len(dpts),native_actual_stations=len(native_points))
def readback(path):
    r=STEPControl_Reader();assert r.ReadFile(str(path))==IFSelect_RetDone and r.TransferRoots()>0
    return inspect(r.OneShape())
def classify(s,p):
    st=BRepClass3d_SolidClassifier(s,gp_Pnt(*p),CLASS_TOL).State()
    assert st in (TopAbs_IN,TopAbs_OUT), (p,st)
    return "inside" if st==TopAbs_IN else "outside"
def main():
    parser=argparse.ArgumentParser();parser.add_argument("artifacts",type=Path);root=parser.parse_args().artifacts
    native,classes,native_rims=[rows(root,n) for n in ("native.csv","classifications.csv","native-rims.csv")]
    assert len(native)==len(EXPECTED)
    for rs in (native,classes,native_rims):assert {r["case"] for r in rs}==set(EXPECTED)
    result=[]
    for row in native:
        name=row["case"];cx,cy,r,tx,ty,tr,zlo,zhi=numbers(row,("cx","cy","r","tx","ty","tr","zlo","zhi"))
        assert (cx,cy,r,tx,ty,tr,zlo,zhi)==EXPECTED[name]
        a=BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(cx,cy,zlo),gp_Dir(0,0,1)),r,zhi-zlo).Shape()
        b=BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(tx,ty,zlo),gp_Dir(0,0,1)),tr,zhi-zlo).Shape()
        cut=BRepAlgoAPI_Cut(a,b);cut.Build();assert cut.IsDone()
        direct,de,dm=inspect(cut.Shape())
        path,strict_path=root/(name+".stp"),root/(name+"-strict.stp")
        old,oe,om=readback(path);strict,se,sm=readback(strict_path)
        counts=tuple(int(row[k]) for k in ("faces","edges","vertices","genus"))
        assert counts==(10,24,16,1)
        for m in (om,sm):assert tuple(m[k] for k in ("faces","edges","vertices","genus"))==counts
        v,area,x,y,z,lift,rr=numbers(row,("volume","area","centroid_x","centroid_y","centroid_z","lift","radial"))
        assert 0<=lift<=RIM_TOL and 0<=rr<=RIM_TOL
        errors={}
        for key,m in (("direct",dm),("legacy_readback",om),("strict_readback",sm)):
            ev,ea,ec=abs(m["volume_mm3"]-v),abs(m["area_mm2"]-area),math.dist(m["centroid_mm"],(x,y,z))
            assert ev<=1e-9*max(v,1) and ea<=1e-8*max(area,1) and ec<=RIM_TOL,(key,ev,ea,ec)
            errors[key]=dict(volume_mm3=ev,area_mm2=ea,centroid_mm=ec)
        circles=[(cx,cy,r),(tx,ty,tr)];zs=(zlo,zhi)
        old_rims=dict(native_step_to_direct=compare_edges(oe,de,circles,zs,1e-6,16),direct_to_native_step=compare_edges(de,oe,circles,zs,1e-6,4))
        strict_rims=dict(native_step_to_direct=compare_edges(se,de,circles,zs,RIM_TOL,16),direct_to_native_step=compare_edges(de,se,circles,zs,RIM_TOL,4))
        rim_rows=[p for p in native_rims if p["case"]==name]
        assert len({(p["face"],p["ring"],p["arc"],p["station"]) for p in rim_rows})==336
        lifted=compare_lifted(old,de,[numbers(p,("x","y","z")) for p in rim_rows],circles,zs)
        expected=set()
        for i in range(-4,5):
            for j in range(-4,5):
                x0,y0=cx+r*i*.26,cy+r*j*.27
                if min(abs(math.hypot(x0-cx,y0-cy)-r),abs(math.hypot(x0-tx,y0-ty)-tr))<1e-5:continue
                for f in (-.2,.25,.75,1.2):expected.add((x0,y0,zlo+f*(zhi-zlo)))
        seen=set()
        for c in classes:
            if c["case"]!=name:continue
            p=numbers(c,("x","y","z"));match=[q for q in expected if math.dist(p,q)<=1e-12]
            assert len(match)==1 and match[0] not in seen
            seen.add(match[0])
            assert all(classify(s,p)==c["state"] for s in (direct,old,strict))
        assert seen==expected and len(seen)>100
        result.append(dict(case=name,native_topology=counts,direct_occt=dm,actual_native_step_readback=om,strict_opt_in_step_readback=sm,actual_mismatch=errors,legacy_export_bidirectional_3d_rims=old_rims,strict_opt_in_bidirectional_3d_rims=strict_rims,actual_original_support_and_native_rims=lifted,matched_native_classifications=len(seen),native_paired_lift_mm=lift,native_actual_radial_error_mm=rr,native_step_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),strict_opt_in_step_sha256=hashlib.sha256(strict_path.read_bytes()).hexdigest()))
    print(json.dumps(dict(occt_version=OCP.__version__,scope="actual direct cut, native samples and both actual STEP readbacks, unchanged criteria",input_sha256={n:hashlib.sha256((root/n).read_bytes()).hexdigest() for n in ("native.csv","classifications.csv","native-rims.csv")},reports=result),indent=2,allow_nan=False))
if __name__=="__main__":main()
