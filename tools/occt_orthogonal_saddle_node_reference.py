"""Independent actual full OCCT fillet, local tangent-node sector diagnostic."""
import math
import pathlib
import sys
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.TopAbs import TopAbs_FACE
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt
from occt_orthogonal_saddle_patch_reference import crossed, explore


def main(path):
    shape = crossed(3., 3.)
    faces = explore(shape, TopAbs_FACE, TopoDS.Face_s)
    points = [tuple(map(float, line.split()[1:])) for line in pathlib.Path(path).read_text().splitlines()
              if line.startswith("NODE_P ")]
    assert len(points) == 200
    maximum, node, interior, interior_count = 0., 0., 0., 0
    for xyz in points:
        v = BRepBuilderAPI_MakeVertex(gp_Pnt(*xyz)).Vertex()
        distances = []
        for f in faces:
            ext = BRepExtrema_DistShapeShape(v, f)
            ext.Perform()
            if ext.IsDone():
                distances.append(ext.Value())
        assert distances
        gap = min(distances)
        maximum = max(maximum, gap)
        if abs(xyz[0]) + abs(xyz[2]) < 1e-12:
            node = max(node, gap)
        if min(math.hypot(xyz[0], xyz[1]), math.hypot(xyz[1], xyz[2])) > 3.0001:
            interior = max(interior, gap)
            interior_count += 1
    assert interior_count >= 80
    print("Native desingularized tangent sectors to actual OCCT boundary", len(points),
          "stations; interior", interior_count, "max gap mm", maximum,
          "node gap mm", node, "interior gap mm", interior)
    # The provider is a complete independently constructed fitted fillet;
    # this records its local near-node difference rather than asserting
    # equivalent exact topology, global sewing, or a frozen benchmark.
    assert all(map(math.isfinite, (maximum, node, interior)))


if __name__ == "__main__":
    main(sys.argv[1])
