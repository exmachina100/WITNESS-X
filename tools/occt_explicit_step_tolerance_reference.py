"""Independent readback of the actual part-sized explicit-tolerance fixture."""
import math
import sys
import OCP
from OCP.STEPControl import STEPControl_Reader
from OCP.IFSelect import IFSelect_RetDone
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer

assert OCP.__version__ == "7.8.1.1"
reader = STEPControl_Reader()
assert reader.ReadFile(sys.argv[1]) == IFSelect_RetDone
assert reader.TransferRoots() > 0
explorer = TopExp_Explorer(reader.OneShape(), TopAbs_SOLID)
assert explorer.More()
solid = explorer.Current()
explorer.Next()
assert not explorer.More()
assert BRepCheck_Analyzer(solid).IsValid()
expected = [math.pi * 36**2 * 120, 2 * math.pi * 36 * (36 + 120), 256., 256., 60.]
# Original independent small-part absolute acceptance limits remain
# unchanged. A finer OCCT mass integral is necessary at this physical
# scale; independently compare two successive quadrature resolutions.
previous = None
for eps in (1e-12, 1e-14):
    v, a = GProp_GProps(), GProp_GProps()
    BRepGProp.VolumeProperties_s(solid, v, eps)
    BRepGProp.SurfaceProperties_s(solid, a, eps)
    p = v.CentreOfMass()
    result = [v.Mass(), a.Mass(), p.X(), p.Y(), p.Z()]
    errors = [abs(x-y) for x,y in zip(expected,result)]
    print("OCCT explicit STEP", eps, result, "errors", errors)
    assert errors[0] <= 1e-5 and errors[1] <= 1e-4
    assert math.sqrt(sum(x*x for x in errors[2:])) <= 1e-5
    if previous is not None:
        assert abs(previous[0] - result[0]) <= 1e-5
        assert abs(previous[1] - result[1]) <= 1e-4
    previous = result
