"""Independent OCCT XDE proper rigid assembly orientation and world geometry."""
from pathlib import Path
import sys
import math
from OCP.STEPCAFControl import STEPCAFControl_Reader
from OCP.IFSelect import IFSelect_RetDone
from OCP.TDocStd import TDocStd_Document
from OCP.TCollection import TCollection_ExtendedString
from OCP.XCAFDoc import XCAFDoc_DocumentTool
from OCP.TDF import TDF_LabelSequence, TDF_Label
from OCP.TopLoc import TopLoc_Location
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

def children(node):
    comps = TDF_LabelSequence()
    assert s.GetComponents_s(node, comps, False)
    out = []
    for i in range(1, comps.Length() + 1):
        label = comps.Value(i)
        ref = TDF_Label()
        assert s.GetReferredShape_s(label, ref)
        out.append((ref, s.GetLocation_s(label)))
    return out

top = children(root)
assert len(top) == 3
modules = [(ref,loc) for ref,loc in top if s.IsAssembly_s(ref)]
assert len(modules) == 2 and modules[0][0].IsEqual(modules[1][0])
module_children = children(modules[0][0])
assert len(module_children) == 2
assert all(not s.IsAssembly_s(ref) for ref,_ in module_children)

actual = []
def walk(node, world):
    for ref, local in children(node):
        location = world.Multiplied(local)
        if s.IsAssembly_s(ref):
            walk(ref, location)
            continue
        shape = s.GetShape_s(ref).Moved(location)
        explorer = TopExp_Explorer(shape, TopAbs_SOLID)
        assert explorer.More()
        solid = explorer.Current()
        explorer.Next()
        assert not explorer.More()
        assert BRepCheck_Analyzer(solid).IsValid()
        v,a = GProp_GProps(), GProp_GProps()
        BRepGProp.VolumeProperties_s(solid,v,1e-10)
        BRepGProp.SurfaceProperties_s(solid,a,1e-10)
        p=v.CentreOfMass()
        tr = location.Transformation()
        matrix = [tr.Value(i,j) for i in range(1,4) for j in range(1,4)]
        t = tr.TranslationPart()
        actual.append((ref,[v.Mass(),a.Mass(),p.X(),p.Y(),p.Z()],matrix,[t.X(),t.Y(),t.Z()]))

walk(root, TopLoc_Location())
assert len(actual) == len(expected)
matched = []
for part,*rest in expected:
    e = rest[:5]
    expected_matrix = rest[5:14]
    expected_translation = rest[14:17]
    i = min(range(len(actual)),key=lambda i:math.dist(actual[i][1][2:],e[2:]))
    ref,a,matrix,translation=actual.pop(i)
    errors=[abs(x-y) for x,y in zip(a,e)]
    rotation_error = max(abs(x-y) for x,y in zip(matrix,expected_matrix))
    translation_error = math.dist(translation,expected_translation)
    print("OCCT XDE rigid leaf",int(part),a,"errors",errors,"rotation_matrix_error",rotation_error,"translation_error_mm",translation_error)
    assert rotation_error <= 1e-12
    assert translation_error <= 1e-10
    assert errors[0]<=1e-5
    assert errors[1]<=1e-4
    assert math.dist(a[2:],e[2:])<=1e-5
    for other_part,other_ref in matched:
        assert ref.IsEqual(other_ref)==(part==other_part)
    matched.append((part,ref))
assert not actual
print("OCCT XDE one free root, two assembly definitions, reused module, distinct solid definitions",len(set(p for p,_ in matched)),"expanded leaves",len(matched))
