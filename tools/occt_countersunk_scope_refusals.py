#!/usr/bin/env python3
"""Generate four true provider solids outside the countersunk-only lane.
Comparison evidence only; no capability expansion. Requires cadquery-ocp
7.8.1.1.post1, as the countersunk independent verification workflow.
"""
import json
import pathlib
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakeSphere, BRepPrimAPI_MakeTorus
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt
from occt_countersunk_prism_verify import export_xde_step, measure_occt_shape, readback_occt_step, sha256_file

def cut(a, b):
    op = BRepAlgoAPI_Cut(a,b)
    op.Build()
    if not op.IsDone():
        raise RuntimeError("provider cut failed")
    return op.Shape()

def build():
    box = BRepPrimAPI_MakeBox(80.0, 50.0, 20.0).Shape()
    axis = lambda z: gp_Ax2(gp_Pnt(40.,25.,z),gp_Dir(0.,0.,1.))
    through = cut(box,BRepPrimAPI_MakeCylinder(axis(-2.),5.,24.).Shape())
    stepped = cut(through,BRepPrimAPI_MakeCylinder(axis(15.),9.,7.).Shape())
    return [
        ("held_through_hole", through),
        ("held_counterbore", stepped),
        ("held_torus", BRepPrimAPI_MakeTorus(12.,3.).Shape()),
        ("held_sphere", BRepPrimAPI_MakeSphere(7.).Shape()),
    ]

def main():
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("--out-dir",type=pathlib.Path,required=True)
    args=p.parse_args()
    out=args.out_dir;out.mkdir(parents=True,exist_ok=True)
    data=[]
    for name, shape in build():
        path=out/f"{name}.stp"
        source=measure_occt_shape(shape)
        export_xde_step(shape,path,"AP214IS","MM")
        read=readback_occt_step(path)
        if abs(source["volume_mm3"]-read["volume_mm3"]) > 1e-4:
            raise RuntimeError(f"{name}: provider round-trip volume discrepancy")
        data.append({"name":name,"source_sha256":sha256_file(path),"expected":"typed native refusal in countersunk-only composition","source":source,"readback":read})
    (out/"manifest.json").write_text(json.dumps({"fixtures":data},indent=2)+"\n")
if __name__=="__main__":
    main()
