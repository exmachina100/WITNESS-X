"""Independent OCCT readback of two genuine edited native AP242 product roots."""
import math
import sys
from pathlib import Path
from OCP.STEPControl import STEPControl_Reader
from OCP.IFSelect import IFSelect_RetDone
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer

path = sys.argv[1]
expected = [[float(v) for v in line.split()] for line in Path(path + ".metrics").read_text().splitlines()]
reader = STEPControl_Reader()
assert reader.ReadFile(path) == IFSelect_RetDone
assert reader.NbRootsForTransfer() == len(expected)
assert reader.TransferRoots() == len(expected)
actual = []
ex = TopExp_Explorer(reader.OneShape(), TopAbs_SOLID)
while ex.More():
    solid = ex.Current()
    assert BRepCheck_Analyzer(solid).IsValid()
    v, a = GProp_GProps(), GProp_GProps()
    BRepGProp.VolumeProperties_s(solid, v, 1e-10)
    BRepGProp.SurfaceProperties_s(solid, a, 1e-10)
    p = v.CentreOfMass()
    actual.append([v.Mass(), a.Mass(), p.X(), p.Y(), p.Z()])
    ex.Next()
assert len(actual) == len(expected)
# OCC root ordering not part of geometric acceptance. Compare unique solids by volume.
for a, e in zip(sorted(actual), sorted(expected)):
    errors = [abs(x-y) for x,y in zip(a,e)]
    print("OCCT edited product", a, "errors", errors)
    assert errors[0] <= 1e-5
    assert errors[1] <= 1e-4
    assert math.sqrt(sum(q*q for q in errors[2:])) <= 1e-5
