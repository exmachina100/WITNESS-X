"""Independent OCCT offset on identical original rational support, both signs."""
import csv
import json
import math
import pathlib
import sys
from OCP.Geom import Geom_BSplineSurface, Geom_OffsetSurface
from OCP.gp import gp_Pnt
from OCP.TColgp import TColgp_Array2OfPnt
from OCP.TColStd import (
    TColStd_Array1OfReal, TColStd_Array1OfInteger, TColStd_Array2OfReal,
)

root = pathlib.Path(sys.argv[1])
poles = TColgp_Array2OfPnt(1, 4, 1, 4)
weights = TColStd_Array2OfReal(1, 4, 1, 4)
for row in csv.DictReader((root / "poles.csv").open()):
    i, j = int(row["i"]) + 1, int(row["j"]) + 1
    poles.SetValue(i, j, gp_Pnt(*(float(row[k]) for k in "xyz")))
    weights.SetValue(i, j, float(row["w"]))
def arr(cls, vals):
    a = cls(1, len(vals))
    for i, v in enumerate(vals, 1):
        a.SetValue(i, v)
    return a
source = Geom_BSplineSurface(
    poles, weights, arr(TColStd_Array1OfReal, [-2., .5, 3.]),
    arr(TColStd_Array1OfReal, [4., 6., 8.]),
    arr(TColStd_Array1OfInteger, [3, 1, 3]),
    arr(TColStd_Array1OfInteger, [3, 1, 3]), 2, 2,
)
reports = {}
for row in csv.DictReader((root / "sheet.csv").open()):
    d = float(row["d"])
    assert int(row["V"]) + int(row["F"]) == int(row["E"]) + 1
    assert 0 < float(row["bound"]) <= .01 and float(row["margin"]) > 0
    reports[d] = dict(faces=int(row["F"]), stations=0, max_mm=0., max_bound_ratio=0.)
offsets = {d: Geom_OffsetSurface(source, d) for d in reports}
for row in csv.DictReader((root / "stations.csv").open()):
    d, u, v = (float(row[k]) for k in ("d", "u", "v"))
    target = offsets[d].Value(u, v).Coord()
    candidate = tuple(float(row[k]) for k in "xyz")
    gap = math.dist(target, candidate)
    bound = float(row["bound"])
    assert 0 <= gap <= bound + 1e-10 and gap <= .01, (row, target, gap)
    report = reports[d]
    report["stations"] += 1
    report["max_mm"] = max(report["max_mm"], gap)
    report["max_bound_ratio"] = max(report["max_bound_ratio"], gap / bound if bound else 0.)
for report in reports.values():
    assert report["stations"] == 25 * report["faces"]
(root / "occt-report.json").write_text(json.dumps(reports, indent=2) + "\n")
print(json.dumps(reports, indent=2))
