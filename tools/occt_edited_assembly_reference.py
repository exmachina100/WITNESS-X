"""Independent OCCT XDE assembly hierarchy and placed native-solid comparison."""
from pathlib import Path
import sys
import math
from OCP.STEPCAFControl import STEPCAFControl_Reader
from OCP.IFSelect import IFSelect_RetDone
from OCP.TDocStd import TDocStd_Document
from OCP.TCollection import TCollection_ExtendedString
from OCP.XCAFDoc import XCAFDoc_DocumentTool
from OCP.TDF import TDF_LabelSequence, TDF_Label
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer

path = sys.argv[1]
expected = [list(map(float, line.split())) for line in Path(path + ".metrics").read_text().splitlines()]
r = STEPCAFControl_Reader()
assert r.ReadFile(path) == IFSelect_RetDone
doc = TDocStd_Document(TCollection_ExtendedString("MDTV-XCAF"))
assert r.Transfer(doc)
s = XCAFDoc_DocumentTool.ShapeTool_s(doc.Main())
roots = TDF_LabelSequence()
s.GetFreeShapes(roots)
assert roots.Length() == 1
root = roots.Value(1)
assert s.IsAssembly_s(root)
children = TDF_LabelSequence()
assert s.GetComponents_s(root, children, False)
assert children.Length() == len(expected)
actual = []
for i in range(1, children.Length() + 1):
    label = children.Value(i)
    ref = TDF_Label()
    assert s.GetReferredShape_s(label, ref)
    assert not s.IsAssembly_s(ref)
    shape = s.GetShape_s(label)
    explorer = TopExp_Explorer(shape, TopAbs_SOLID)
    assert explorer.More()
    solid = explorer.Current()
    explorer.Next()
    assert not explorer.More()
    assert BRepCheck_Analyzer(solid).IsValid()
    v, a = GProp_GProps(), GProp_GProps()
    BRepGProp.VolumeProperties_s(solid, v, 1e-10)
    BRepGProp.SurfaceProperties_s(solid, a, 1e-10)
    p = v.CentreOfMass()
    actual.append((ref, [v.Mass(), a.Mass(), p.X(), p.Y(), p.Z()]))
matched = []
for part, *e in expected:
    match = min(range(len(actual)), key=lambda i: math.dist(actual[i][1][2:], e[2:]))
    ref, a = actual.pop(match)
    errors = [abs(x-y) for x,y in zip(a,e)]
    print("OCCT XDE occurrence part", int(part), a, "errors", errors)
    assert errors[0] <= 1e-5
    assert errors[1] <= 1e-4
    assert math.dist(a[2:],e[2:]) <= 1e-5
    for other_part, other_ref in matched:
        assert ref.IsEqual(other_ref) == (part == other_part)
    matched.append((part,ref))
assert not actual
print("OCCT XDE one assembly root, distinct part definitions", len(set(p for p,_ in matched)), "occurrences", len(matched))
