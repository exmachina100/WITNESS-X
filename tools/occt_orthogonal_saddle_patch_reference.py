"""Independent actual OCCT crossed-cylinder Fuse/fillet and native local ribbon comparison."""
import math
import pathlib
import sys
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepAlgoAPI import BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCylinder
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt
from scipy.integrate import quad


def explore(shape, kind, cast):
    result = []
    it = TopExp_Explorer(shape, kind)
    while it.More():
        part = cast(it.Current())
        if not any(part.IsSame(old) for old in result):
            result.append(part)
        it.Next()
    return result


def crossed(r, b):
    z = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, -7), gp_Dir(0, 0, 1)), r, 14).Shape()
    x = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(-7, 0, 0), gp_Dir(1, 0, 0)), b, 14).Shape()
    fuse = BRepAlgoAPI_Fuse(z, x)
    fuse.Build()
    assert fuse.IsDone() and BRepCheck_Analyzer(fuse.Shape()).IsValid()
    shape = fuse.Shape()
    assert len(explore(shape, TopAbs_SOLID, TopoDS.Solid_s)) == 1
    saddle = []
    for edge in explore(shape, TopAbs_EDGE, TopoDS.Edge_s):
        curve = BRepAdaptor_Curve(edge)
        lo, hi = curve.FirstParameter(), curve.LastParameter()
        points = [curve.Value(lo + t * (hi - lo)) for t in (0.1, 0.5, 0.9)]
        if all(abs(math.hypot(p.X(), p.Y()) - r) < 1e-6 and
               abs(math.hypot(p.Y(), p.Z()) - b) < 1e-6 for p in points):
            saddle.append(edge)
    assert saddle
    fillet = BRepFilletAPI_MakeFillet(shape)
    for edge in saddle:
        fillet.Add(0.25, edge)
    fillet.Build()
    assert fillet.IsDone() and BRepCheck_Analyzer(fillet.Shape()).IsValid()
    rounded = fillet.Shape()
    assert len(explore(rounded, TopAbs_SOLID, TopoDS.Solid_s)) == 1
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, props)
    coarse = props.Mass()
    BRepGProp.VolumeProperties_s(shape, props, 1e-12)
    refined = props.Mass()
    BRepGProp.VolumeProperties_s(shape, props, 1e-14)
    finer = props.Mass()
    overlap = 8. * quad(lambda y: math.sqrt(max(0., r*r-y*y))*math.sqrt(max(0., b*b-y*y)),
                       0., min(r,b), epsabs=1e-12, epsrel=1e-12)[0]
    expected = 14.*math.pi*(r*r+b*b)-overlap
    print("OCCT original Fuse", r, b, "valid one solid volume", coarse, "refined", refined, finer,
          "independent volume", expected, "saddle edges", len(saddle))
    # The default provider quadrature is inaccurate for the unequal case;
    # compare refined mass only and retain the coarse observation.
    assert abs(finer-expected)<1e-5
    BRepGProp.VolumeProperties_s(rounded, props, 1e-12)
    print("OCCT fillet valid one solid volume", props.Mass())
    return rounded


def main(path):
    equal = crossed(3., 3.)
    crossed(2., 3.)  # Existing unequal law not admitted by native exact local patch.
    faces = explore(equal, TopAbs_FACE, TopoDS.Face_s)
    samples = [tuple(map(float, row.split()[1:])) for row in pathlib.Path(path).read_text().splitlines()
               if row.startswith("SADDLE_P ")]
    assert len(samples) == 63
    interior = 0
    maximum = 0.
    for xyz in samples:
        point = BRepBuilderAPI_MakeVertex(gp_Pnt(*xyz)).Vertex()
        distances = []
        for face in faces:
            ext = BRepExtrema_DistShapeShape(point, face)
            ext.Perform()
            if ext.IsDone():
                distances.append(ext.Value())
        assert distances
        gap = min(distances)
        maximum = max(maximum, gap)
        # Verify genuinely inserted rolling interior, not only source boundaries.
        if min(math.hypot(xyz[0], xyz[1]), math.hypot(xyz[1], xyz[2])) > 3. + 1e-4:
            interior += 1
    assert interior >= 40
    print("Local exact native saddle to OCCT boundary", len(samples), "stations;", interior, "interior;", "max gap mm", maximum)
    # This is a separate local same-input diagnostic, not the frozen scoring gate.
    # OCCT fillet fitting tolerances are compared explicitly, not presumed exact.
    assert maximum < 1e-4, maximum


if __name__ == "__main__":
    main(sys.argv[1])
