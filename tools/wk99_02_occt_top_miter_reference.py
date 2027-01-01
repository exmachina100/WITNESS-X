"""Same-input OCCT heterogeneous top-edge operator; diagnostic only.
Never infer equal law, score or rank from a completed fillet.
"""
import json
import math
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_EDGE, TopAbs_SOLID, TopAbs_SHELL
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt
from wk99_02_top_miter_reference import reference


def trial(lo, rs, re):
    hi = [lo[k]+[40,30,20][k] for k in range(3)]
    shape = BRepPrimAPI_MakeBox(gp_Pnt(*lo),gp_Pnt(*hi)).Shape()
    op = BRepFilletAPI_MakeFillet(shape)
    ex = TopExp_Explorer(shape,TopAbs_EDGE)
    seen = []
    selected = []
    while ex.More():
        edge = TopoDS.Edge_s(ex.Current())
        if not any(edge.IsSame(e) for e in seen):
            seen.append(edge)
            c = BRepAdaptor_Curve(edge)
            p, q = c.Value(c.FirstParameter()),c.Value(c.LastParameter())
            if p.Z()==hi[2] and q.Z()==hi[2]:
                if p.Y()==lo[1] and q.Y()==lo[1]:
                    op.Add(rs,edge)
                    selected.append("south")
                if p.X()==hi[0] and q.X()==hi[0]:
                    op.Add(re,edge)
                    selected.append("east")
        ex.Next()
    assert sorted(selected)==["east","south"]
    out={"origin":lo,"south_radius_mm":rs,"east_radius_mm":re}
    try:
        op.Build()
    except Exception as exc:
        out.update(done=False,refusal=str(exc))
        return out
    out["done"]=bool(op.IsDone())
    if not out["done"]:
        out["refusal"]="OCCT IsDone false"
        return out
    solids=TopExp_Explorer(op.Shape(),TopAbs_SOLID)
    if not solids.More():
        out["valid_one_solid"]=False
        return out
    solid=solids.Current()
    solids.Next()
    out["valid_one_solid"]=not solids.More() and BRepCheck_Analyzer(solid).IsValid()
    if not out["valid_one_solid"]:
        return out
    v,a=GProp_GProps(),GProp_GProps()
    BRepGProp.VolumeProperties_s(solid,v,1e-10)
    BRepGProp.SurfaceProperties_s(solid,a,1e-10)
    vr, ar=map(float,reference(rs,re))
    out.update(volume_mm3=v.Mass(),area_mm2=a.Mass(),section_volume_mm3=vr,
               section_area_mm2=ar,volume_difference_mm3=abs(v.Mass()-vr),
               area_difference_mm2=abs(a.Mass()-ar))
    shells=TopExp_Explorer(solid,TopAbs_SHELL)
    assert shells.More()
    shell=shells.Current()
    shells.Next()
    assert not shells.More()
    # Independent analytic target points on the G0 miter curve. These are
    # not native-exported vertices and cannot on their own prove parity.
    gaps=[]
    for i in range(65):
        w=math.sqrt(min(rs,re))*i/64
        p=[40-re+w*math.sqrt(2*re-w*w),rs-w*math.sqrt(2*rs-w*w),20-w*w]
        vertex=BRepBuilderAPI_MakeVertex(gp_Pnt(*[p[k]+lo[k] for k in range(3)])).Vertex()
        d=BRepExtrema_DistShapeShape(vertex,shell)
        assert d.IsDone()
        gaps.append(d.Value())
    out.update(analytic_miter_stations=len(gaps),max_analytic_miter_distance_mm=max(gaps))
    out["same_law_evidence_only"]=(out["volume_difference_mm3"]<=1e-6 and
            out["area_difference_mm2"]<=1e-6 and max(gaps)<=1e-7)
    return out


if __name__=="__main__":
    import OCP
    print(json.dumps({"provider_version":getattr(OCP,"__version__","unknown"),
      "cases":[trial([0,0,0],2,3),trial([0,0,0],3,2),trial([17.25,-11.5,5.75],2,3)]},
      indent=2))
