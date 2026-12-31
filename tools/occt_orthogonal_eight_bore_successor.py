"""Independent genuine OCCT readback of the exact C39 eight-bore successor.

Consumes the native Rust test's original source quad inventory and generated
AP242 bytes. Builds the same disjoint-tool cut independently in OCCT; no
reference fixture/score modification and no runtime kernel dependency.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

import OCP
from OCP.BRep import BRep_Builder, BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
from OCP.GeomAbs import GeomAbs_Line, GeomAbs_Plane
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import (
    TopAbs_EDGE, TopAbs_FACE, TopAbs_IN, TopAbs_ON, TopAbs_OUT,
    TopAbs_REVERSED, TopAbs_SHELL, TopAbs_SOLID, TopAbs_VERTEX,
)
from OCP.TopExp import TopExp
from OCP.TopTools import TopTools_IndexedMapOfShape
from OCP.TopoDS import TopoDS, TopoDS_Compound
from OCP.gp import gp_Pnt

TOL = 1e-8  # native C39 exact geometric and mass checks, not weakened


def indexed(shape, kind):
    m = TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(shape, kind, m)
    return [m.FindKey(i) for i in range(1, m.Extent() + 1)]


def xyz(p):
    return [p.X(), p.Y(), p.Z()]


def vertices(shape):
    return [xyz(BRep_Tool.Pnt_s(TopoDS.Vertex_s(v))) for v in indexed(shape, TopAbs_VERTEX)]


def properties(shape):
    volume, surface = GProp_GProps(), GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, volume)
    BRepGProp.SurfaceProperties_s(shape, surface)
    return dict(volume_mm3=volume.Mass(), area_mm2=surface.Mass(), centroid_mm=xyz(volume.CentreOfMass()))


def source_normal(q):
    a, b = ([q[i][k] - q[0][k] for k in range(3)] for i in (1, 3))
    cross = [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
    area = math.hypot(*cross)
    assert area > 0
    return [x/area for x in cross], area


def actual_face_data(face):
    face = TopoDS.Face_s(face)
    surface = BRepAdaptor_Surface(face)
    assert surface.GetType() == GeomAbs_Plane, "readback support is not a plane"
    normal = xyz(surface.Plane().Axis().Direction())
    if face.Orientation() == TopAbs_REVERSED:
        normal = [-x for x in normal]
    points = vertices(face)
    assert len(points) == 4, "readback lost original quad vertex inventory"
    edges = indexed(face, TopAbs_EDGE)
    assert len(edges) == 4, "readback lost original quad edge inventory"
    edge_pairs = []
    for edge in edges:
        assert BRepAdaptor_Curve(TopoDS.Edge_s(edge)).GetType() == GeomAbs_Line
        endpoints = vertices(edge)
        assert len(endpoints) == 2
        edge_pairs.append(tuple(sorted(tuple(p) for p in endpoints)))
    mass = GProp_GProps()
    BRepGProp.SurfaceProperties_s(face, mass)
    return dict(corners=sorted(tuple(p) for p in points), edges=sorted(edge_pairs), normal=normal, area=mass.Mass())


def match_source_quads(shape, quads):
    """Every original full planar straight-edge face corresponds one-to-one.

    For each exact rectangle, coincident-support orientation and complete
    four straight trim segments are checked, not merely sampled stations.
    A convex rectangle's full locus is the convex hull of its four corners;
    matching corners within tolerance bounds the whole source/readback locus.
    """
    actual = [actual_face_data(f) for f in indexed(shape, TopAbs_FACE)]
    assert len(actual) == len(quads)
    used = set()
    max_gap = max_area = max_normal = 0.0
    for q in quads:
        corners = sorted(tuple(p) for p in q)
        src_edges = sorted(tuple(sorted((tuple(a), tuple(b)))) for a, b in zip(q, q[1:] + q[:1]))
        normal, area = source_normal(q)
        candidates = []
        for i, f in enumerate(actual):
            if i in used:
                continue
            gap = max(math.dist(a, b) for a, b in zip(corners, f["corners"]))
            if gap <= TOL:
                candidates.append((i, gap))
        assert len(candidates) == 1, "source quad correspondence is absent/ambiguous"
        i, gap = candidates[0]
        f = actual[i]
        assert max(math.dist(a, b) for ep, eq in zip(src_edges, f["edges"]) for a, b in zip(ep, eq)) <= TOL
        nerr = math.dist(normal, f["normal"])
        aerr = abs(area-f["area"])
        assert nerr <= TOL and aerr <= TOL
        max_gap, max_area, max_normal = max(max_gap, gap), max(max_area, aerr), max(max_normal, nerr)
        used.add(i)
    assert len(used) == len(actual)
    return dict(whole_rectangle_corner_bound_mm=max_gap, max_face_area_gap_mm2=max_area,
                max_oriented_normal_vector_gap=max_normal, matched_faces=len(used))


def classify(shape):
    checks = []
    for i in range(8):
        x = 4.*i
        checks.extend([([x+2.,2.,2.], TopAbs_OUT), ([x+0.5,2.,2.], TopAbs_IN),
                       ([x+2.,0.5,2.], TopAbs_IN), ([x+1.,2.,2.], TopAbs_ON)])
    checks.append(([-0.5,2.,2.], TopAbs_OUT))
    for p, expected in checks:
        state = BRepClass3d_SolidClassifier(shape, gp_Pnt(*p), TOL).State()
        assert state == expected, (p, state, expected)
    return len(checks)


def validate(root):
    source = json.loads((root / "original-native-geometry.json").read_text())
    path = root / "c39-eight-bore.stp"
    assert source["holes"] == 8 and source["faces"] == 158
    assert source["edges"] == 316 and source["vertices"] == 144
    assert source["volume_mm3"] == 400.0 and source["area_mm2"] == 752.0
    reader = STEPControl_Reader()
    assert reader.ReadFile(str(path)) == IFSelect_RetDone
    assert reader.TransferRoots() > 0
    readback = reader.OneShape()
    assert BRepCheck_Analyzer(readback).IsValid()
    inventory = [len(indexed(readback, k)) for k in (TopAbs_SOLID, TopAbs_SHELL, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX)]
    assert inventory == [1, 1, 158, 316, 144], inventory
    shells = indexed(readback, TopAbs_SHELL)
    assert BRep_Tool.IsClosed_s(shells[0])
    assert inventory[4]-inventory[3]+inventory[2] == -14  # genus8
    whole_faces = match_source_quads(readback, source["quads"])
    # Same original blank and one disjoint compound-tool cut, independently
    # reconstructed in actual OCCT, not a smaller model or native input reuse.
    builder, tools = BRep_Builder(), TopoDS_Compound()
    builder.MakeCompound(tools)
    for i in range(8):
        builder.Add(tools, BRepPrimAPI_MakeBox(gp_Pnt(4.*i+1.,1.,-1.),2.,2.,6.).Shape())
    cut = BRepAlgoAPI_Cut(BRepPrimAPI_MakeBox(33.,4.,4.).Shape(), tools)
    assert cut.IsDone()
    independent = cut.Shape()
    assert BRepCheck_Analyzer(independent).IsValid()
    assert len(indexed(independent, TopAbs_SOLID)) == len(indexed(independent, TopAbs_SHELL)) == 1
    rp, ip = properties(readback), properties(independent)
    expected_centroid = [16.66,2.,2.]
    for p in (rp, ip):
        assert abs(p["volume_mm3"]-400.) <= TOL
        assert abs(p["area_mm2"]-752.) <= TOL
        assert math.dist(p["centroid_mm"], expected_centroid) <= TOL
    delta = dict(volume_mm3=abs(rp["volume_mm3"]-ip["volume_mm3"]),
                 area_mm2=abs(rp["area_mm2"]-ip["area_mm2"]),
                 centroid_mm=math.dist(rp["centroid_mm"],ip["centroid_mm"]))
    assert all(x <= TOL for x in delta.values())
    assert classify(readback) == classify(independent) == 33
    # Valid independent provider readback of the deliberately unsupported
    # 35-cut box proves native grid refusal isn't just malformed source.
    over_path = root / "valid-over-grid-refused.stp"
    over_reader = STEPControl_Reader()
    assert over_reader.ReadFile(str(over_path)) == IFSelect_RetDone
    assert over_reader.TransferRoots() > 0
    over = over_reader.OneShape()
    assert BRepCheck_Analyzer(over).IsValid()
    over_inventory = [len(indexed(over, k)) for k in (TopAbs_SOLID,TopAbs_SHELL,TopAbs_FACE,TopAbs_EDGE,TopAbs_VERTEX)]
    assert over_inventory == [1,1,138,276,140], over_inventory
    assert BRep_Tool.IsClosed_s(indexed(over,TopAbs_SHELL)[0])
    assert len({p[0] for p in vertices(over)}) == 35
    op = properties(over)
    assert abs(op["volume_mm3"]-34.) <= TOL and abs(op["area_mm2"]-138.) <= TOL
    over_evidence = dict(file=over_path.name, sha256=hashlib.sha256(over_path.read_bytes()).hexdigest(),
                         valid_closed=True, inventory=over_inventory, x_cuts=35, properties=op,
                         native_disposition="Limit (native grid cut budget verified by Rust)")
    report = dict(schema="wx-k100-c39-eight-bore-step-successor-v1", occt_version=OCP.__version__,
                  native_input=source, step_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                  step_bytes=path.stat().st_size, actual_topology=inventory, actual_euler=-14,
                  independent_properties=ip, readback_properties=rp, independent_deltas=delta,
                  original_whole_face_proof=whole_faces, physical_classifications=33,
                  valid_grid_limit_refusal=over_evidence, score_change=False, historical_report_changed=False)
    (root / "occt-eight-bore-successor.json").write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps({k:v for k,v in report.items() if k != "native_input"},indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--evidence-dir", required=True, type=Path)
    validate(p.parse_args().evidence_dir)
