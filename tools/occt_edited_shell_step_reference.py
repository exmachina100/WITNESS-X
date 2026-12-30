"""Independent OCCT readback of the exact native edited-shell STEP file.
Run WX_EDITED_STEP=edited.stp cargo test --test edited_shell_step -- --nocapture,
then pass the original native volume, area and centroid printed by the test.
The native edge/pcurve whole-domain certificate is checked inside Rust.
"""
import math
import sys
from OCP.STEPControl import STEPControl_Reader
from OCP.IFSelect import IFSelect_RetDone
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer

reader = STEPControl_Reader()
assert reader.ReadFile(sys.argv[1]) == IFSelect_RetDone
assert reader.TransferRoots() > 0
shape = reader.OneShape()
ex = TopExp_Explorer(shape, TopAbs_SOLID)
assert ex.More()
solid = ex.Current()
ex.Next()
assert not ex.More()
assert BRepCheck_Analyzer(solid).IsValid()
v, a = GProp_GProps(), GProp_GProps()
BRepGProp.VolumeProperties_s(solid, v, 1e-10)
BRepGProp.SurfaceProperties_s(solid, a, 1e-10)
p = v.CentreOfMass()
expected = [float(q) for q in sys.argv[2:]]
actual = [v.Mass(), a.Mass(), p.X(), p.Y(), p.Z()]
assert len(expected) == 5
errors = [abs(x-y) for x,y in zip(expected,actual)]
print("OCCT edited STEP readback", actual, "errors", errors)
assert errors[0] <= 1e-5
assert errors[1] <= 1e-4
assert math.sqrt(sum(e*e for e in errors[2:])) <= 1e-5
