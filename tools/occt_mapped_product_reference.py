"""Independent actual OCCT STEP import of the two mapped graph products."""
import csv
import hashlib
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import OCP
from OCP.BRep import BRep_Tool
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_SOLID, TopAbs_SHELL, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX
from occt_graph_slab_reference import diagnostics, shapes
from occt_fused_blend_reference import match_faces

MAX_GAP_MM=0.001
MAX_REL_VOLUME=1e-9


def main():
    root=Path(sys.argv[1])
    with (root/"manifest.csv").open() as f:
        manifest=list(csv.DictReader(f))
    source=defaultdict(lambda:defaultdict(dict))
    with (root/"samples.csv").open() as f:
        for r in csv.DictReader(f):
            group=source[r["product"]][r["face"]]
            i=int(r["station"]);p=tuple(float(r[k]) for k in ("x","y","z"))
            if i in group or not all(map(math.isfinite,p)):
                raise ValueError("duplicate or nonfinite original source station")
            group[i]=p
    if len(manifest)!=2 or set(source)!={r["product"] for r in manifest}:
        raise ValueError("incomplete actual native product inventory")
    reader=STEPControl_Reader()
    if reader.ReadFile(str(root/"mapped-products.stp"))!=IFSelect_RetDone:
        raise ValueError("actual AP242 file read failed")
    load=diagnostics(reader,"PrintCheckLoad")
    roots=reader.NbRootsForTransfer()
    transferred=reader.TransferRoots()
    if not transferred:
        raise ValueError("actual AP242 product transfer failed")
    transfer=diagnostics(reader,"PrintCheckTransfer")
    solids=shapes(reader.OneShape(),TopAbs_SOLID)
    results=[]
    failure=[]
    if roots!=2 or transferred!=2 or len(solids)!=2 or load or transfer:
        failure.append(dict(error="actual independent mapped product roots/solids/diagnostics mismatch",
                            roots=roots,transferred=transferred,solids=len(solids),
                            load=load,transfer=transfer))
    available=[]
    for solid in solids:
        shell,faces,edges,vertices=[shapes(solid,k) for k in (TopAbs_SHELL,TopAbs_FACE,TopAbs_EDGE,TopAbs_VERTEX)]
        inventory=[1,*map(len,(shell,faces,edges,vertices))]
        valid=bool(BRepCheck_Analyzer(solid).IsValid())
        closed=len(shell)==1 and bool(BRep_Tool.IsClosed_s(shell[0]))
        props=GProp_GProps()
        integration_error=BRepGProp.VolumeProperties_s(solid,props,1e-10,True,False)
        volume=props.Mass()
        available.append(dict(inventory=inventory,valid=valid,closed=closed,volume=volume,
                              integration_error=integration_error,faces=faces))
    for row in manifest:
        try:
            analytic=float(row["analytic_volume_mm3"])
            if not available:
                raise ValueError("missing actual independently transferred body")
            j=min(range(len(available)),key=lambda i:abs(available[i]["volume"]-analytic))
            body=available.pop(j)
            faces=body.pop("faces")
            body["product"]=row["product"];body["analytic_volume_mm3"]=analytic
            if body["inventory"]!=[1,1,6,12,8] or not body["valid"] or not body["closed"]:
                raise ValueError(f"incorrect actual mapped closed body inventory: {body}")
            volume_error=abs(body["volume"]-analytic)
            if not math.isfinite(body["volume"]) or volume_error/analytic>MAX_REL_VOLUME:
                raise ValueError(f"actual mapped body analytic volume mismatch: {body}")
            groups=source[row["product"]]
            if len(groups)!=6 or any(set(g)!=set(range(26)) for g in groups.values()):
                raise ValueError("incomplete actual original face stations")
            gap=match_faces([[g[i] for i in range(26)] for g in groups.values()],faces)
            if gap>MAX_GAP_MM:
                raise ValueError("incorrect external actual mapped world placement")
            body.update(stations=156,world_gap_mm=gap,absolute_volume_error_mm3=volume_error,
                        relative_volume_error=volume_error/analytic)
            results.append(body)
        except Exception as e:
            failure.append(dict(product=row["product"],error=str(e)))
    summary=dict(version=OCP.__version__,actual_transfer_roots=roots,actual_transferred_roots=transferred,
                 actual_bodies=len(solids),accepted=len(results),stations=sum(r["stations"] for r in results),
                 max_world_gap_mm=max((r["world_gap_mm"] for r in results),default=None),
                 max_volume_error_mm3=max((r["absolute_volume_error_mm3"] for r in results),default=None))
    hashes={name:hashlib.sha256((root/name).read_bytes()).hexdigest()
            for name in ("mapped-products.stp","manifest.csv","samples.csv")}
    (root/"occt-mapped-product-results.json").write_text(json.dumps(dict(summary=summary,cases=results,errors=failure,input_sha256=hashes),indent=2))
    print(json.dumps(summary,indent=2))
    if failure or len(results)!=2:
        raise SystemExit(json.dumps(failure,indent=2))
    print("STEP-MAPPED-PRODUCT-OCCT001 PASS")


if __name__=="__main__":
    main()
