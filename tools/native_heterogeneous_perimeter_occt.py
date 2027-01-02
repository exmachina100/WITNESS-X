"""Same-input OCCT operator and actual emitted native surface landmark diagnostic."""
import json,re,sys
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_EDGE,TopAbs_SOLID,TopAbs_SHELL
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt
from native_heterogeneous_perimeter_reference import ref

def trial(lo,r,points):
    hi=[lo[k]+[40,30,20][k] for k in range(3)]
    shape=BRepPrimAPI_MakeBox(gp_Pnt(*lo),gp_Pnt(*hi)).Shape();op=BRepFilletAPI_MakeFillet(shape);ex=TopExp_Explorer(shape,TopAbs_EDGE);seen=[];selected=[]
    while ex.More():
        e=TopoDS.Edge_s(ex.Current())
        if not any(e.IsSame(old) for old in seen):
            seen.append(e);c=BRepAdaptor_Curve(e);p,q=c.Value(c.FirstParameter()),c.Value(c.LastParameter())
            if p.Z()==hi[2] and q.Z()==hi[2]:
                for k,match in enumerate([p.Y()==lo[1] and q.Y()==lo[1],p.X()==hi[0] and q.X()==hi[0],p.Y()==hi[1] and q.Y()==hi[1],p.X()==lo[0] and q.X()==lo[0]]):
                    if match and r[k]:op.Add(r[k],e);selected.append(k)
        ex.Next()
    assert sorted(selected)==[k for k in range(4) if r[k]]
    out={'origin':lo,'radii_SE_NW':r,'native_landmark_count':len(points)}
    try:op.Build()
    except Exception as exc:out.update(done=False,refusal=str(exc));return out
    out['done']=bool(op.IsDone())
    if not out['done']:out['refusal']='OCCT IsDone false';return out
    solids=TopExp_Explorer(op.Shape(),TopAbs_SOLID)
    if not solids.More():out['valid_one_solid']=False;return out
    solid=solids.Current();solids.Next();out['valid_one_solid']=not solids.More() and BRepCheck_Analyzer(solid).IsValid()
    if not out['valid_one_solid']:return out
    v,a=GProp_GProps(),GProp_GProps();BRepGProp.VolumeProperties_s(solid,v,1e-10);BRepGProp.SurfaceProperties_s(solid,a,1e-10)
    vr,ar=map(float,ref(r));gaps=[];shells=TopExp_Explorer(solid,TopAbs_SHELL);assert shells.More();shell=shells.Current();shells.Next();assert not shells.More()
    for p in points:
        vertex=BRepBuilderAPI_MakeVertex(gp_Pnt(*p)).Vertex();d=BRepExtrema_DistShapeShape(vertex,shell);assert d.IsDone();gaps.append(d.Value())
    out.update(volume_mm3=v.Mass(),area_mm2=a.Mass(),section_volume_mm3=vr,section_area_mm2=ar,volume_difference_mm3=abs(v.Mass()-vr),area_difference_mm2=abs(a.Mass()-ar),max_native_miter_distance_mm=max(gaps) if gaps else None)
    out['same_law_evidence_only']=bool(gaps and out['volume_difference_mm3']<=1e-6 and out['area_difference_mm2']<=1e-6 and max(gaps)<=1e-7)
    return out
if __name__=='__main__':
    import OCP
    points=[[],[],[]]
    for line in open(sys.argv[1]):
        m=re.search(r'PERIMETER_POINT (\d+) ([^ ]+) ([^ ]+) ([^ ]+)',line)
        if m:points[int(m[1])].append(list(map(float,m.groups()[1:])))
    assert all(points),'missing actual emitted landmarks'
    cases=[trial(lo,r,points[i]) for i,(lo,r) in enumerate([([0,0,0],[2,3,4,1]),([17.25,-11.5,5.75],[4,1,3,2]),([0,0,0],[2,3,4,0])])]
    print(json.dumps({'provider_version':getattr(OCP,'__version__','unknown'),'cases':cases},indent=2))
