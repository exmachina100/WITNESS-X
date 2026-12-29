"""Independent actual OCCT STEP readback of native fused/curved blend/offset solids.

Run the native emitter with --emit DIR, then this script DIR. No native
kernel runtime is called by this reader; distances are measured on OCCT
trimmed B-rep faces. This is interoperability evidence, not an OCCT
Boolean or blend speed/feature comparison.
"""
import csv
import json
import math
import sys
import time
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

from occt_graph_slab_reference import diagnostics, point_gap, shapes

MAX_GAP_MM = 0.001
MAX_REL_VOLUME_ERROR = 1e-9

def match_faces(groups, faces):
    """One-to-one matching using actual trimmed-face distances.
    Candidate edges require both the original interior center and all
    full-chart source samples to satisfy the same world-space tolerance.
    A deterministic augmenting path avoids factorial permutations."""
    candidates = []
    distances = {}
    for i, g in enumerate(groups):
        near = []
        for j, face in enumerate(faces):
            center = point_gap(g[0], face)
            if center > MAX_GAP_MM:
                continue
            worst = max(center, *(point_gap(p, face) for p in g[1:]))
            if worst <= MAX_GAP_MM:
                near.append((worst, j))
                distances[i,j] = worst
        candidates.append(sorted(near))
    owner = {}
    def augment(i, seen):
        for _, j in candidates[i]:
            if j in seen:
                continue
            seen.add(j)
            if j not in owner or augment(owner[j], seen):
                owner[j] = i
                return True
        return False
    for i in sorted(range(len(groups)), key=lambda i: len(candidates[i])):
        if not augment(i, set()):
            raise ValueError(f"no complete one-to-one trimmed-face correspondence (source {i})")
    return max(distances[i,j] for j,i in owner.items())

def check(root, row, groups):
    start = time.perf_counter()
    reader = STEPControl_Reader()
    if reader.ReadFile(str(root / row["file"])) != IFSelect_RetDone:
        raise ValueError("STEP read failed")
    load = diagnostics(reader, "PrintCheckLoad")
    if not reader.TransferRoots():
        raise ValueError("STEP transfer failed")
    transfer = diagnostics(reader, "PrintCheckTransfer")
    shape = reader.OneShape()
    solids, shells, faces, edges, vertices = [shapes(shape, kind) for kind in
        (TopAbs_SOLID, TopAbs_SHELL, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX)]
    inventory = list(map(len, (solids, shells, faces, edges, vertices)))
    expected = [1,1,*[int(row[k]) for k in ("faces","edges","vertices")]]
    if inventory != expected or not BRepCheck_Analyzer(shape).IsValid() or not BRep_Tool.IsClosed_s(shells[0]):
        raise ValueError(f"invalid/mismatched closed topology: actual {inventory} expected {expected}")
    if len(groups) != len(faces) or any(len(x) != 26 for x in groups):
        raise ValueError("missing original face stations")
    gap = match_faces(groups, faces)
    props = GProp_GProps()
    integration_error = BRepGProp.VolumeProperties_s(shape, props, 1e-10, True, False)
    volume = props.Mass()
    lo,hi,analytic = [float(row[k]) for k in ("volume_min_mm3","volume_max_mm3","analytic_volume_mm3")]
    if not (0 < lo <= analytic <= hi) or not math.isfinite(volume) or volume <= 0 or not math.isfinite(integration_error):
        raise ValueError("invalid volume or emitter enclosure")
    error = abs(volume-analytic)
    interval_exceedance = max(lo-volume,volume-hi,0.)
    if error/analytic > MAX_REL_VOLUME_ERROR or gap > MAX_GAP_MM:
        raise ValueError(f"world gap {gap}, analytic volume error {error}")
    return dict(file=row["file"],profile=row["profile"],inventory=inventory,
                stations=sum(len(x) for x in groups),gap_mm=gap,volume_mm3=volume,
                analytic_volume_error_mm3=error,interval_exceedance_mm3=interval_exceedance,
                integration_error=integration_error,load_diagnostics=load,
                transfer_diagnostics=transfer,elapsed_ms=1000*(time.perf_counter()-start))

def main():
    root=Path(sys.argv[1])
    with (root/"manifest.csv").open() as f:
        manifest=list(csv.DictReader(f))
    by_file=defaultdict(lambda: defaultdict(dict))
    with (root/"samples.csv").open() as f:
        for row in csv.DictReader(f):
            by_file[row["file"]][row["face"]][int(row["station"])]=tuple(float(row[k]) for k in ("x","y","z"))
    if len(manifest)!=10 or len({r["file"] for r in manifest})!=10 or set(by_file)!={r["file"] for r in manifest}:
        raise ValueError("incomplete fixture manifest")
    results=[]
    for row in manifest:
        try:
            by_face=by_file[row["file"]]
            if any(set(s)!=set(range(26)) for s in by_face.values()):
                raise ValueError("incomplete station IDs")
            groups=[[s[k] for k in range(26)] for s in by_face.values()]
            results.append(check(root,row,groups))
        except Exception as e:
            results.append(dict(file=row["file"],profile=row["profile"],error=str(e)))
    ok=[r for r in results if "error" not in r]
    summary=dict(version=OCP.__version__,files=len(results),accepted=len(ok),
                 stations=sum(r["stations"] for r in ok),
                 max_gap_mm=max((r["gap_mm"] for r in ok),default=None),
                 max_analytic_volume_error_mm3=max((r["analytic_volume_error_mm3"] for r in ok),default=None),
                 max_interval_exceedance_mm3=max((r["interval_exceedance_mm3"] for r in ok),default=None),
                 load_diagnostic_files=sum(bool(r["load_diagnostics"]) for r in ok),
                 transfer_diagnostic_files=sum(bool(r["transfer_diagnostics"]) for r in ok))
    (root/"occt-fused-blend-results.json").write_text(json.dumps(dict(summary=summary,cases=results),indent=2))
    print(json.dumps(summary,indent=2))
    if len(ok)!=len(manifest) or summary["load_diagnostic_files"] or summary["transfer_diagnostic_files"]:
        raise SystemExit(json.dumps([r for r in results if "error" in r or r.get("load_diagnostics") or r.get("transfer_diagnostics")],indent=2))
    print("STEP-FUSED-BLEND-OCCT001 PASS")
if __name__=="__main__":
    main()
