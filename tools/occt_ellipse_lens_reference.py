"""Independent actual OCCT STEP readback of original rational ellipse lenses.

Use the native emitter; no Witness X code is called by this reader.
Evaluate distances to actual trimmed faces, not the underlying rectangle.
"""
import csv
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
from OCP.TopAbs import TopAbs_SOLID, TopAbs_SHELL, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX
from occt_graph_slab_reference import diagnostics, point_gap, shapes

PROFILES = {"direct", "swapped-reversed", "actual-difference"}
MAX_GAP_MM = 0.001
MAX_REL_VOLUME_ERROR = 1e-9


def check(root, row, groups):
    reader = STEPControl_Reader()
    if reader.ReadFile(str(root / row["file"])) != IFSelect_RetDone:
        raise ValueError("actual STEP read failed")
    load = diagnostics(reader, "PrintCheckLoad")
    if not reader.TransferRoots():
        raise ValueError("actual STEP transfer failed")
    transfer = diagnostics(reader, "PrintCheckTransfer")
    shape = reader.OneShape()
    solids, shells, faces, edges, vertices = [
        shapes(shape, kind)
        for kind in (TopAbs_SOLID, TopAbs_SHELL, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX)
    ]
    inventory = list(map(len, (solids, shells, faces, edges, vertices)))
    valid = bool(BRepCheck_Analyzer(shape).IsValid())
    closed = len(shells) == 1 and bool(BRep_Tool.IsClosed_s(shells[0]))
    result = dict(file=row["file"], profile=row["profile"], inventory=inventory,
                  valid=valid, closed=closed, load_diagnostics=load,
                  transfer_diagnostics=transfer)
    if inventory != [1, 1, 2, 4, 4] or not valid or not closed:
        return dict(result, error="native shape is not genuine closed 2F/4E/4V manifold")
    if len(groups) != 2 or any(len(g) != 49 for g in groups):
        return dict(result, error="wrong independently generated source station inventory")
    scores = [[max(point_gap(p, face) for p in group) for face in faces] for group in groups]
    permutation = min(itertools.permutations(range(2)), key=lambda p: max(scores[i][j] for i, j in enumerate(p)))
    gap = max(scores[i][j] for i, j in enumerate(permutation))
    props = GProp_GProps()
    integration_error = BRepGProp.VolumeProperties_s(shape, props, 1e-10, True, False)
    volume = props.Mass()
    lo, hi, exact = [float(row[k]) for k in ("volume_min_mm3", "volume_max_mm3", "analytic_volume_mm3")]
    if not (0 < lo <= exact <= hi) or not math.isfinite(volume) or volume <= 0 or not math.isfinite(integration_error):
        return dict(result, error="invalid volume or source enclosure")
    discrepancy = abs(volume - exact)
    result.update(stations=98, gap_mm=gap, volume_mm3=volume, analytic_volume_mm3=exact,
                  absolute_volume_error_mm3=discrepancy, relative_volume_error=discrepancy/exact,
                  interval_exceedance_mm3=max(lo-volume, volume-hi, 0.), integration_error=integration_error)
    if gap > MAX_GAP_MM or discrepancy/exact > MAX_REL_VOLUME_ERROR:
        return dict(result, error="world-space trimmed-face gap or volume error exceeds tolerance")
    if load or transfer:
        return dict(result, error="OCCT transfer diagnostics present")
    return result


def main():
    root = Path(sys.argv[1])
    with (root / "manifest.csv").open() as f:
        manifest = list(csv.DictReader(f))
    groups = defaultdict(lambda: defaultdict(dict))
    with (root / "samples.csv").open() as f:
        for r in csv.DictReader(f):
            stations = groups[r["file"]][r["face"]]
            i = int(r["station"])
            if i in stations:
                raise ValueError("duplicate native station")
            p = tuple(float(r[k]) for k in ("x", "y", "z"))
            if not all(map(math.isfinite, p)):
                raise ValueError("nonfinite native source station")
            stations[i] = p
    if (len(manifest) != 3 or {r["profile"] for r in manifest} != PROFILES
            or set(groups) != {r["file"] for r in manifest}):
        raise ValueError("incomplete original lens inventory")
    results = []
    for row in manifest:
        try:
            by_face = groups[row["file"]]
            if any(set(s) != set(range(49)) for s in by_face.values()):
                raise ValueError("missing source station")
            results.append(check(root, row, [[s[i] for i in range(49)] for s in by_face.values()]))
        except Exception as exc:
            results.append(dict(file=row["file"], profile=row["profile"], error=str(exc)))
    ok = [r for r in results if "error" not in r]
    summary = dict(version=OCP.__version__, files=len(results), accepted=len(ok),
                   stations=sum(r["stations"] for r in ok),
                   max_gap_mm=max((r["gap_mm"] for r in ok), default=None),
                   max_absolute_volume_error_mm3=max((r["absolute_volume_error_mm3"] for r in ok), default=None),
                   max_relative_volume_error=max((r["relative_volume_error"] for r in ok), default=None))
    (root / "occt-ellipse-lens-results.json").write_text(json.dumps(dict(summary=summary, cases=results), indent=2))
    print(json.dumps(summary, indent=2))
    if len(ok) != len(manifest):
        raise SystemExit(json.dumps([r for r in results if "error" in r], indent=2))
    print("STEP-ELLIPSE-LENS-OCCT001 PASS")


if __name__ == "__main__":
    main()
