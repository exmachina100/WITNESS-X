"""Genuine OCCT primitive Booleans for exact opposite-axis round charts.

The provider uses independent analytic cylinders, reversed placement and
box/cylinder Booleans rather than WITNESS-X result meshes or reimport.
"""
import argparse
import json
import math
from pathlib import Path
from occt_raw_scale_reference import metric, OCP
from OCP.gp import gp_Pnt, gp_Dir, gp_Ax2
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse, BRepAlgoAPI_Common

OPS = {"Union": BRepAlgoAPI_Fuse, "Difference": BRepAlgoAPI_Cut, "Intersection": BRepAlgoAPI_Common}


def cylinder(foot, radius, length, reverse=False):
    axis = gp_Ax2(gp_Pnt(*foot), gp_Dir(0,0,-1 if reverse else 1), gp_Dir(1,0,0))
    return BRepPrimAPI_MakeCylinder(axis,radius,length).Shape()


def operation(a,b,name):
    result = OPS[name](a,b)
    result.Build()
    assert result.IsDone(), name
    return result.Shape()


def regularized_metric(shape):
    m = metric(shape)
    assert m["valid"]
    # Ignore non-solid boundary-only contact in regularized volumetric
    # intersection; OCCT can return a lower-dimensional common shape.
    if m["topology"][0] == 0:
        return dict(valid=True, volume_mm3=0., area_mm2=0., centroid_mm=[0.,0.,0.],
                    topology=[0]*5,face_wire_counts=[],euler=0,genus=0)
    return m


def reference():
    a=cylinder([2.,2.,0.],1.,4.)
    b=cylinder([2.,2.,4.],1.,4.,True)
    box=BRepPrimAPI_MakeBox(4.,4.,4.).Shape()
    bored_box=operation(box,a,"Difference")
    bar=cylinder([0.,0.,0.],1.,1.)
    tool=cylinder([0.,0.,-0.5],0.4,2.)
    bored=operation(bar,tool,"Difference")
    rev_bar=cylinder([0.,0.,1.],1.,1.,True)
    pairs={
        "identity-forward":(a,b,list(OPS)),
        "identity-reverse":(b,a,list(OPS)),
        "box-plug-forward":(bored_box,b,["Union","Intersection"]),
        "box-plug-reverse":(b,bored_box,["Union","Intersection"]),
        "app-bar-flush":(rev_bar,bored,list(OPS)),
        "app-bar-regularized":(rev_bar,bored,list(OPS)),
    }
    cases={}
    for name,(left,right,ops) in pairs.items():
        cases[name]={op:regularized_metric(operation(left,right,op)) for op in ops}
    return dict(occt=OCP.__version__,cases=cases)


def compare_native(ref,log):
    expected={(k,op):v for k,ops in ref["cases"].items() for op,v in ops.items()}
    rows={}
    for line in log.splitlines():
        if line.startswith("SIGNED_CHART "):
            x=json.loads(line[len("SIGNED_CHART "):])
            key=x["case"],x["operation"]
            assert key not in rows
            rows[key]=x
    assert set(rows)==set(expected), (set(rows),set(expected))
    out=[]
    for key,e in expected.items():
        n=rows[key]
        assert e["valid"] and n["shells"]==e["topology"][1]
        assert n["euler"]==e["euler"] and n["genus"]==e["genus"]
        v=abs(n["volume_mm3"]-e["volume_mm3"])
        a=abs(n["area_mm2"]-e["area_mm2"])
        c=math.dist(n["centroid_mm"],e["centroid_mm"]) if n["shells"] else 0.
        if key[0].startswith("app-bar-"):
            # Existing native true-scale comparator; the inherited
            # analytic absolute 1e-8 probe stays separate and red.
            assert v<=5e-8*max(abs(e["volume_mm3"]),1.)
            assert a<=5e-8*max(abs(e["area_mm2"]),1.)
            assert c<=1e-6
        else:
            assert v<1e-8 and a<1e-8 and c<1e-8, (key,v,a,c)
        assert n["max_edge_bound_mm"]<=1e-6
        out.append(dict(case=key[0],operation=key[1],native=n,occt=e,volume_gap_mm3=v,area_gap_mm2=a,centroid_gap_mm=c))
    return dict(occt=ref["occt"],operations=len(out),results=out)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--native-log",type=Path)
    p.add_argument("--check",type=Path)
    args=p.parse_args()
    ref=reference()
    if args.check:
        old=json.loads(args.check.read_text())
        assert ref["occt"]==old["occt"] and ref["cases"].keys()==old["cases"].keys()
        for case,ops in ref["cases"].items():
            for op,e in ops.items():
                o=old["cases"][case][op]
                assert e["valid"] and e["topology"]==o["topology"] and e["euler"]==o["euler"] and e["genus"]==o["genus"]
                for field in ("volume_mm3","area_mm2"):
                    assert abs(e[field]-o[field])<1e-8
                assert math.dist(e["centroid_mm"],o["centroid_mm"])<1e-8
    print(json.dumps(compare_native(ref,args.native_log.read_text()) if args.native_log else ref,indent=2))
