"""Independent actual OCCT readback of native annular curved STEP solids."""
import csv
import hashlib
import itertools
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
from OCP.TopAbs import TopAbs_SOLID, TopAbs_SHELL, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX, TopAbs_WIRE
from occt_graph_slab_reference import diagnostics, point_gap, shapes

GAP_MM = 0.001
REL_VOLUME = 1e-9


def check(root, row, source, probes):
    reader = STEPControl_Reader()
    if reader.ReadFile(str(root / row["file"])) != IFSelect_RetDone:
        raise ValueError("actual STEP read failed")
    load = diagnostics(reader, "PrintCheckLoad")
    if not reader.TransferRoots():
        raise ValueError("actual STEP transfer failed")
    transfer = diagnostics(reader, "PrintCheckTransfer")
    shape = reader.OneShape()
    solids, shells, faces, edges, vertices = [shapes(shape, k) for k in
        (TopAbs_SOLID, TopAbs_SHELL, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX)]
    inventory = list(map(len, (solids, shells, faces, edges, vertices)))
    valid = bool(BRepCheck_Analyzer(shape).IsValid())
    closed = len(shells)==1 and bool(BRep_Tool.IsClosed_s(shells[0]))
    wires = [len(shapes(face, TopAbs_WIRE)) for face in faces]
    result = dict(file=row["file"], profile=row["profile"], inventory=inventory, valid=valid,
                  closed=closed, wire_counts=wires, load_diagnostics=load, transfer_diagnostics=transfer)
    if inventory != [1,1,7,16,12] or not valid or not closed or sorted(wires) != [1,1,1,1,1,1,2]:
        return dict(result, error="missing genuine native annular closed topology")
    if set(source) != set(range(1,8)) or any(len(g)!=26 for g in source.values()) or set(probes)!={2,7}:
        return dict(result, error="missing actual original source station/probe inventory")
    scores = []
    for i in range(1,8):
        group = source[i]
        candidates = []
        for face in faces:
            first = point_gap(group[0], face)
            candidates.append(max(first, *(point_gap(p, face) for p in group[1:]))
                              if first <= GAP_MM else math.inf)
        scores.append(candidates)
    assignment = min(itertools.permutations(range(7)), key=lambda p: max(scores[i][j] for i,j in enumerate(p)))
    gap = max(scores[i][j] for i,j in enumerate(assignment))
    if not math.isfinite(gap) or gap > GAP_MM:
        return dict(result, error="no one-to-one original trimmed native face correspondence")
    annulus, disk = faces[assignment[1]], faces[assignment[6]]
    if wires[assignment[1]] != 2 or wires[assignment[6]] != 1:
        return dict(result, error="actual annular/inner-disk face identity changed")
    hole_center_gap = point_gap(probes[2], annulus)
    disk_center_gap = point_gap(probes[7], disk)
    # The hole's projected minimum semiaxis is 0.5 mm; the annular
    # source support center must be excluded from the actual trimmed face.
    if hole_center_gap <= 0.49 or disk_center_gap > GAP_MM:
        return dict(result,hole_center_gap_mm=hole_center_gap,disk_center_gap_mm=disk_center_gap,
                    error="actual OCCT hole exclusion/inner inclusion failed")
    props=GProp_GProps()
    integration_error=BRepGProp.VolumeProperties_s(shape,props,1e-10,True,False)
    volume=props.Mass()
    lo,hi,exact=[float(row[k]) for k in ("volume_min_mm3","volume_max_mm3","analytic_volume_mm3")]
    if not (0<lo<=exact<=hi) or not math.isfinite(volume) or volume<=0 or not math.isfinite(integration_error):
        return dict(result,error="invalid actual or analytic volume")
    discrepancy=abs(volume-exact)
    result.update(stations=182,gap_mm=gap,hole_center_gap_mm=hole_center_gap,
                  disk_center_gap_mm=disk_center_gap,volume_mm3=volume,analytic_volume_mm3=exact,
                  absolute_volume_error_mm3=discrepancy,relative_volume_error=discrepancy/exact,
                  interval_exceedance_mm3=max(lo-volume,volume-hi,0.),integration_error=integration_error)
    if discrepancy/exact > REL_VOLUME or load or transfer:
        return dict(result,error="actual analytic volume/reader diagnostic gate failed")
    return result


def main():
    root=Path(sys.argv[1])
    with (root/"manifest.csv").open() as f:
        manifest=list(csv.DictReader(f))
    samples=defaultdict(lambda:defaultdict(dict))
    with (root/"samples.csv").open() as f:
        for r in csv.DictReader(f):
            group=samples[r["file"]][int(r["face"])]
            i=int(r["station"])
            p=tuple(float(r[k]) for k in ("x","y","z"))
            if i in group or not all(map(math.isfinite,p)):
                raise ValueError("duplicate/nonfinite original source station")
            group[i]=p
    probes=defaultdict(dict)
    with (root/"hole-probes.csv").open() as f:
        for r in csv.DictReader(f):
            k=int(r["face"])
            p=tuple(float(r[v]) for v in ("x","y","z"))
            if k in probes[r["file"]] or not all(map(math.isfinite,p)):
                raise ValueError("duplicate/nonfinite original hole probe")
            probes[r["file"]][k]=p
    if (len(manifest)!=4 or {(r["axis_permutation"],r["profile"]) for r in manifest}
            !=set(itertools.product(("0","1"),("union","intersection")))
            or set(samples)!=set(probes) or set(samples)!={r["file"] for r in manifest}):
        raise ValueError("incomplete actual native annular manifest")
    results=[]
    for row in manifest:
        try:
            source=samples[row["file"]]
            if any(set(g)!=set(range(26)) for g in source.values()):
                raise ValueError("incomplete original station identity")
            results.append(check(root,row,{k:[g[i] for i in range(26)] for k,g in source.items()},probes[row["file"]]))
        except Exception as exc:
            results.append(dict(file=row["file"],profile=row["profile"],error=str(exc)))
    ok=[r for r in results if "error" not in r]
    summary=dict(version=OCP.__version__,files=len(results),accepted=len(ok),
                 stations=sum(r["stations"] for r in ok),
                 max_gap_mm=max((r["gap_mm"] for r in ok),default=None),
                 min_actual_hole_exclusion_gap_mm=min((r["hole_center_gap_mm"] for r in ok),default=None),
                 max_actual_disk_center_gap_mm=max((r["disk_center_gap_mm"] for r in ok),default=None),
                 max_absolute_volume_error_mm3=max((r["absolute_volume_error_mm3"] for r in ok),default=None),
                 max_relative_volume_error=max((r["relative_volume_error"] for r in ok),default=None))
    hashes={name:hashlib.sha256((root/name).read_bytes()).hexdigest()
            for name in sorted(set(samples)|{"manifest.csv","samples.csv","hole-probes.csv"})}
    (root/"occt-annular-results.json").write_text(json.dumps(dict(summary=summary,cases=results,input_sha256=hashes),indent=2))
    print(json.dumps(summary,indent=2))
    if len(ok)!=4:
        raise SystemExit(json.dumps([r for r in results if "error" in r],indent=2))
    print("STEP-ANNULAR-BOOLEAN-OCCT001 PASS")


if __name__=="__main__":
    main()
