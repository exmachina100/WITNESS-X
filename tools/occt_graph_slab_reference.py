"""Optional independent OCCT six-face STEP acceptance, no runtime dependency.

Run the native fixture --emit DIR, then this script DIR. Distances compare
world-space points against actual trimmed B-rep faces, not matching UVs.
Transfer diagnostics are separate from final geometric acceptance; OCCT may
perform shape processing even when there are no reported warnings.
"""
import csv
import io
import itertools
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import OCP
from OCP.BRep import BRep_Tool
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone, IFSelect_ItemsByEntity
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_SOLID, TopAbs_SHELL, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX
from OCP.TopExp import TopExp
from OCP.TopTools import TopTools_IndexedMapOfShape
from OCP.gp import gp_Pnt

def shapes(shape, kind):
    m = TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(shape, kind, m)
    return [m.FindKey(i) for i in range(1, m.Extent() + 1)]

def point_gap(point, face):
    vertex = BRepBuilderAPI_MakeVertex(gp_Pnt(*point)).Vertex()
    distance = BRepExtrema_DistShapeShape(vertex, face)
    if not distance.IsDone() or not math.isfinite(distance.Value()):
        raise ValueError("world-space distance did not converge")
    return distance.Value()

def diagnostics(reader, method):
    stream = io.BytesIO()
    getattr(reader, method)(stream, False, IFSelect_ItemsByEntity)
    return stream.getvalue().decode("utf-8", errors="replace").strip()

def check(root, row, groups):
    reader = STEPControl_Reader()
    if reader.ReadFile(str(root / row["file"])) != IFSelect_RetDone:
        raise ValueError("STEP read failed")
    load = diagnostics(reader, "PrintCheckLoad")
    if not reader.TransferRoots():
        raise ValueError("STEP transfer failed")
    transfer = diagnostics(reader, "PrintCheckTransfer")
    shape = reader.OneShape()
    solids, shells, faces, edges, vertices = [
        shapes(shape, kind) for kind in
        (TopAbs_SOLID, TopAbs_SHELL, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX)
    ]
    inventory = list(map(len, (solids, shells, faces, edges, vertices)))
    if inventory != [1, 1, 6, 12, 8] or not BRepCheck_Analyzer(shape).IsValid() or not BRep_Tool.IsClosed_s(shells[0]):
        raise ValueError(f"invalid closed topology: {inventory}")
    if len(groups) != 6 or any(len(group) != 49 for group in groups):
        raise ValueError("wrong world-space station inventory")
    # Interior midpoint of each original face establishes a one-to-one
    # assignment; all 49 stations must then match its actual trimmed face.
    scores = [[point_gap(g[24], f) for f in faces] for g in groups]
    assignment = min(itertools.permutations(range(6)), key=lambda p: max(scores[i][j] for i,j in enumerate(p)))
    gap = max(point_gap(p, faces[j]) for i,j in enumerate(assignment) for p in groups[i])
    props = GProp_GProps()
    integration_error = BRepGProp.VolumeProperties_s(shape, props, 1e-10, True, False)
    volume = props.Mass()
    lo, hi = float(row["volume_min_mm3"]), float(row["volume_max_mm3"])
    if not math.isfinite(volume) or volume <= 0 or not math.isfinite(integration_error):
        raise ValueError("invalid volume")
    error = max(lo-volume, volume-hi, 0.)
    if gap > 0.001 or error/(0.5*(lo+hi)) > 1e-9:
        raise ValueError(f"world gap {gap}, interval exceedance {error}")
    return dict(file=row["file"], inventory=inventory, stations=294, gap_mm=gap, volume_mm3=volume,
                interval_exceedance_mm3=error, integration_error=integration_error,
                load_diagnostics=load, transfer_diagnostics=transfer)

def main():
    root=Path(sys.argv[1])
    manifest=list(csv.DictReader((root/"manifest.csv").open()))
    samples=defaultdict(lambda: defaultdict(list))
    for r in csv.DictReader((root/"samples.csv").open()):
        samples[r["file"]][r["face"]].append(tuple(float(r[k]) for k in ("x","y","z")))
    if len(manifest)!=40 or len({r["file"] for r in manifest})!=40 or {int(r["case"]) for r in manifest}!=set(range(40)) or set(samples)!={r["file"] for r in manifest}:
        raise ValueError("incomplete 40-case manifest")
    results=[]
    for row in manifest:
        try:
            results.append(check(root,row,list(samples[row["file"]].values())))
        except Exception as error:
            results.append(dict(file=row["file"],error=str(error)))
    ok=[r for r in results if "error" not in r]
    summary=dict(version=OCP.__version__, files=len(results), accepted=len(ok), stations=sum(r["stations"] for r in ok),
                 max_gap_mm=max((r["gap_mm"] for r in ok),default=None),
                 max_interval_exceedance_mm3=max((r["interval_exceedance_mm3"] for r in ok),default=None),
                 load_diagnostic_files=sum(bool(r["load_diagnostics"]) for r in ok),
                 transfer_diagnostic_files=sum(bool(r["transfer_diagnostics"]) for r in ok))
    (root/"occt-slab-results.json").write_text(json.dumps(dict(summary=summary,cases=results),indent=2))
    print(json.dumps(summary,indent=2))
    if len(ok)!=40 or summary["load_diagnostic_files"] or summary["transfer_diagnostic_files"]: raise SystemExit(json.dumps([r for r in results if "error" in r][:6], indent=2))
    print("STEP-SLAB-OCCT001 PASS")
if __name__=="__main__":
    main()
