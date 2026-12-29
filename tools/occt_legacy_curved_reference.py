"""Independent actual legacy linked curved source STEP import with units."""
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


def check(root,row,groups):
    reader=STEPControl_Reader()
    if reader.ReadFile(str(root/row["file"]))!=IFSelect_RetDone:
        raise ValueError("actual legacy file read failed")
    load=diagnostics(reader,"PrintCheckLoad")
    roots=reader.NbRootsForTransfer()
    transferred=reader.TransferRoots()
    if not transferred:
        raise ValueError("actual legacy product transfer failed")
    transfer=diagnostics(reader,"PrintCheckTransfer")
    shape=reader.OneShape()
    solids,shells,faces,edges,vertices=[shapes(shape,k) for k in
        (TopAbs_SOLID,TopAbs_SHELL,TopAbs_FACE,TopAbs_EDGE,TopAbs_VERTEX)]
    inventory=list(map(len,(solids,shells,faces,edges,vertices)))
    valid=bool(BRepCheck_Analyzer(shape).IsValid())
    closed=len(shells)==1 and bool(BRep_Tool.IsClosed_s(shells[0]))
    result=dict(file=row["file"],profile=row["profile"],declared_scale_mm=float(row["scale_mm"]),
                roots=roots,transferred=transferred,inventory=inventory,valid=valid,closed=closed,
                load_diagnostics=load,transfer_diagnostics=transfer)
    if roots!=1 or transferred!=1 or inventory!=[1,1,6,12,8] or not valid or not closed:
        return dict(result,error="actual legacy source product closed topology mismatch")
    if len(groups)!=6 or any(len(g)!=26 for g in groups):
        return dict(result,error="incomplete original raw-unit source station groups")
    geometry_error=None
    try:
        gap=match_faces(groups,faces)
    except Exception as exc:
        gap=None
        geometry_error=str(exc)
    props=GProp_GProps()
    integration_error=BRepGProp.VolumeProperties_s(shape,props,1e-10,True,False)
    volume=props.Mass()
    lo,hi,exact=[float(row[k]) for k in ("volume_min_mm3","volume_max_mm3","analytic_volume_mm3")]
    if not 0<lo<=exact<=hi or not math.isfinite(volume) or volume<=0 or not math.isfinite(integration_error):
        return dict(result,error="invalid actual source physical volume")
    err=abs(volume-exact)
    result.update(stations=156 if geometry_error is None else 0,gap_mm=gap,
                  geometry_error=geometry_error,volume_mm3=volume,analytic_volume_mm3=exact,
                  absolute_volume_error_mm3=err,relative_volume_error=err/exact,
                  interval_exceedance_mm3=max(lo-volume,volume-hi,0.),integration_error=integration_error)
    if geometry_error is not None or gap>0.001 or err/exact>1e-9 or load or transfer:
        return dict(result,error="legacy source geometry, physical volume or diagnostics gate failed")
    return result


def main():
    root=Path(sys.argv[1])
    with (root/"manifest.csv").open() as f:
        manifest=list(csv.DictReader(f))
    samples=defaultdict(lambda:defaultdict(dict))
    with (root/"samples.csv").open() as f:
        for r in csv.DictReader(f):
            group=samples[r["file"]][r["face"]]
            i=int(r["station"])
            p=tuple(float(r[k]) for k in ("x","y","z"))
            if i in group or not all(map(math.isfinite,p)):
                raise ValueError("duplicate/nonfinite source world station")
            group[i]=p
    if len(manifest)!=3 or {r["profile"] for r in manifest}!={"AP203-inch-complex","AP203-inch-simple","AP214-cm"} or set(samples)!={r["file"] for r in manifest}:
        raise ValueError("incomplete actual legacy source fixture manifest")
    results=[]
    for row in manifest:
        try:
            by_face=samples[row["file"]]
            if any(set(g)!=set(range(26)) for g in by_face.values()):
                raise ValueError("incomplete original source station identity")
            results.append(check(root,row,[[g[i] for i in range(26)] for g in by_face.values()]))
        except Exception as exc:
            results.append(dict(file=row["file"], profile=row["profile"],error=str(exc)))
    ok=[r for r in results if "error" not in r]
    # The pinned OCCT reader has a known, directly observed refusal of
    # the native-admitted complex length-measure encoding. Distinguish
    # this from the independently accepted simple equivalent. Never
    # count an externally refused body as an accepted unit conversion.
    known=[r for r in results if r["profile"]=="AP203-inch-complex" and "error" in r
           and "conversion_factor" in r.get("load_diagnostics","")
           and "illegal type" in r.get("load_diagnostics","")
           and abs(r.get("volume_mm3",0.)-8.5)<1e-8
           and r.get("valid") and r.get("closed")]
    for r in known:
        r["expected_external_refusal"]=True
    summary=dict(version=OCP.__version__,files=len(results),accepted=len(ok),
                 independently_observed_external_refusals=len(known),
                 actual_product_roots=sum(r["roots"] for r in ok),stations=sum(r["stations"] for r in ok),
                 max_gap_mm=max((r["gap_mm"] for r in ok),default=None),
                 max_absolute_volume_error_mm3=max((r["absolute_volume_error_mm3"] for r in ok),default=None),
                 max_relative_volume_error=max((r["relative_volume_error"] for r in ok),default=None))
    hashes={name:hashlib.sha256((root/name).read_bytes()).hexdigest()
            for name in sorted(set(samples)|{"manifest.csv","samples.csv"})}
    (root/"occt-legacy-curved-results.json").write_text(json.dumps(dict(summary=summary,cases=results,input_sha256=hashes),indent=2))
    print(json.dumps(summary,indent=2))
    if len(ok)!=2 or len(known)!=1 or {r["profile"] for r in ok}!={"AP203-inch-simple","AP214-cm"}:
        raise SystemExit(json.dumps([r for r in results if "error" in r],indent=2))
    print("STEP-LEGACY-CURVED-OCCT001 PASS: two physical-unit variants accepted; complex AP203 variant explicitly refused externally")


if __name__=="__main__":
    main()
