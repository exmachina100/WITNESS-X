#!/usr/bin/env python3
"""Independent OCCT/XDE source export & readback verification for Witness X
bounded countersunk external straight-edged plates/prisms (PlanarCountersunkPrism).

Generates genuine OCCT B-rep solids via BRepPrimAPI/BRepAlgoAPI_Cut + arbitrary
3D rigid placement (gp_Trsf), exports them via OCCT XDE (STEPCAFControl_Writer)
in AP214 mm and AP242 inch/mm schemas, computes independent OCCT ground truth
(volume, surface area, centroid, genus, cap/cone/cylinder counts, coaxial
transition circle edge incidence), invokes Witness X's native Rust verifier
(`examples/verify_countersunk_step.rs`), and independently reads back Witness X's
analytic and editable STEP exports into OCCT for BRepCheck + mass verification.

Requires `cadquery-ocp==7.8.1.1.post1` (Python `OCP` module) to run full OCCT
verification. Use `--check-only` to validate script syntax/plan without OCP.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import pathlib
import subprocess
import sys
from typing import Any


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def unit_vec(v: tuple[float, float, float]) -> tuple[float, float, float]:
    n = math.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
    return (v[0] / n, v[1] / n, v[2] / n)


def cross_vec(
    a: tuple[float, float, float], b: tuple[float, float, float]
) -> tuple[float, float, float]:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def make_occt_trsf(origin_mm, z_raw, x_hint):
    from OCP.gp import gp_Ax3, gp_Dir, gp_Pnt, gp_Trsf

    z = unit_vec(z_raw)
    proj = x_hint[0] * z[0] + x_hint[1] * z[1] + x_hint[2] * z[2]
    x = unit_vec((x_hint[0] - proj * z[0], x_hint[1] - proj * z[1], x_hint[2] - proj * z[2]))
    target = gp_Ax3(
        gp_Pnt(*origin_mm),
        gp_Dir(*z),
        gp_Dir(*x),
    )
    src = gp_Ax3(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0), gp_Dir(1.0, 0.0, 0.0))
    trsf = gp_Trsf()
    trsf.SetDisplacement(src, target)
    return trsf


def make_countersink_tool_mm(
    cx: float,
    cy: float,
    height: float,
    r_outer: float,
    r_pilot: float,
    cs_depth: float,
    from_top: bool,
    pilot_offset: tuple[float, float] = (0.0, 0.0),
    tilt_x_rad: float = 0.0,
    blind_pointed: bool = False,
    legacy_split_seam: bool = False,
):
    """Build an OCCT cutting tool for one countersunk hole in local plate mm frame."""
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Fuse
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeCone, BRepPrimAPI_MakeCylinder
    from OCP.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Pnt, gp_Trsf

    pad = 2.0  # extend tool cleanly past outer caps so boolean trim is crisp
    if blind_pointed:
        # Pointed-apex blind conical pocket from top cap (apex at z = height - cs_depth).
        z_apex = height - cs_depth
        slope = r_outer / cs_depth
        r_ext = r_outer + pad * slope
        ax = gp_Ax2(gp_Pnt(cx, cy, z_apex), gp_Dir(0.0, 0.0, 1.0))
        tool = BRepPrimAPI_MakeCone(ax, 0.0, r_ext, cs_depth + pad).Shape()
    else:
        slope = (r_outer - r_pilot) / cs_depth
        if from_top:
            z_step = height - cs_depth
            r_top_ext = r_outer + pad * slope
            cone_ax = gp_Ax2(gp_Pnt(cx, cy, z_step), gp_Dir(0.0, 0.0, 1.0))
            cone = BRepPrimAPI_MakeCone(cone_ax, r_pilot, r_top_ext, cs_depth + pad).Shape()
            cyl_ax = gp_Ax2(
                gp_Pnt(cx + pilot_offset[0], cy + pilot_offset[1], -pad),
                gp_Dir(0.0, 0.0, 1.0),
            )
            cyl = BRepPrimAPI_MakeCylinder(cyl_ax, r_pilot, z_step + pad + 1e-3).Shape()
        else:
            z_step = cs_depth
            r_bot_ext = r_outer + pad * slope
            # OCCT's default -Z axis chooses -X, while the +Z pilot chooses +X.
            # Matching physical seam meridians avoids artificial split transition rings;
            # original split topology remains a separately tested unsupported source.
            cone_ax = (
                gp_Ax2(gp_Pnt(cx, cy, z_step), gp_Dir(0.0, 0.0, -1.0))
                if legacy_split_seam
                else gp_Ax2(gp_Pnt(cx, cy, z_step), gp_Dir(0.0, 0.0, -1.0), gp_Dir(1.0, 0.0, 0.0))
            )
            cone = BRepPrimAPI_MakeCone(cone_ax, r_pilot, r_bot_ext, cs_depth + pad).Shape()
            cyl_ax = gp_Ax2(
                gp_Pnt(cx + pilot_offset[0], cy + pilot_offset[1], z_step - 1e-3),
                gp_Dir(0.0, 0.0, 1.0),
            )
            cyl = BRepPrimAPI_MakeCylinder(
                cyl_ax, r_pilot, (height - z_step) + pad + 1e-3
            ).Shape()
        fuse = BRepAlgoAPI_Fuse(cone, cyl)
        fuse.Build()
        if not fuse.IsDone():
            raise RuntimeError("OCCT BRepAlgoAPI_Fuse failed for countersink tool")
        tool = fuse.Shape()

    if abs(tilt_x_rad) > 0.0:
        rot = gp_Trsf()
        rot.SetRotation(
            gp_Ax1(gp_Pnt(cx, cy, 0.5 * height), gp_Dir(0.0, 1.0, 0.0)),
            tilt_x_rad,
        )
        tool = BRepBuilderAPI_Transform(tool, rot, True).Shape()
    return tool


def build_occt_countersunk_plate(spec: dict[str, Any]):
    """Construct a real OCCT B-rep countersunk plate solid in mm with tilted placement."""
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
    from OCP.BRepCheck import BRepCheck_Analyzer
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
    from OCP.gp import gp_Pnt

    lx, ly, lz = spec["box_mm"]
    shape = BRepPrimAPI_MakeBox(gp_Pnt(0.0, 0.0, 0.0), lx, ly, lz).Shape()
    for h in spec["holes"]:
        tool = make_countersink_tool_mm(
            cx=h["center_mm"][0],
            cy=h["center_mm"][1],
            height=lz,
            r_outer=h["r_outer_mm"],
            r_pilot=h["r_pilot_mm"],
            cs_depth=h["cs_depth_mm"],
            from_top=h["from_top"],
            pilot_offset=tuple(h.get("pilot_offset_mm", (0.0, 0.0))),
            tilt_x_rad=h.get("tilt_x_rad", 0.0),
            blind_pointed=h.get("blind_pointed", False),
            legacy_split_seam=h.get("legacy_split_seam", False),
        )
        cut = BRepAlgoAPI_Cut(shape, tool)
        cut.Build()
        if not cut.IsDone():
            raise RuntimeError(f"OCCT BRepAlgoAPI_Cut failed on fixture {spec['name']}")
        shape = cut.Shape()

    trsf = make_occt_trsf(spec["origin_mm"], spec["z_raw"], spec["x_hint"])
    placed = BRepBuilderAPI_Transform(shape, trsf, True).Shape()
    if not BRepCheck_Analyzer(placed).IsValid():
        raise RuntimeError(f"OCCT BRepCheck_Analyzer failed on source fixture {spec['name']}")
    return placed


def export_xde_step(shape, out_path: pathlib.Path, schema: str, unit: str) -> None:
    """Export an OCCT shape via real XDE (STEPCAFControl_Writer) with schema and unit."""
    from OCP.IFSelect import IFSelect_RetDone
    from OCP.Interface import Interface_Static
    from OCP.STEPCAFControl import STEPCAFControl_Writer
    from OCP.STEPControl import STEPControl_AsIs
    from OCP.TCollection import TCollection_ExtendedString
    from OCP.TDocStd import TDocStd_Document
    from OCP.XCAFDoc import XCAFDoc_DocumentTool

    doc = TDocStd_Document(TCollection_ExtendedString("MDTV-XCAF"))
    # The constructed source shape coordinates are millimetres. Set the
    # document's internal length unit explicitly so XDE converts the
    # numeric coordinates when writing INCH, rather than relabelling mm.
    XCAFDoc_DocumentTool.SetLengthUnit_s(doc, 0.001)
    shape_tool = XCAFDoc_DocumentTool.ShapeTool_s(doc.Main())
    shape_tool.AddShape(shape, False)

    # Initialize global parameters through a disposable writer before selecting schema.
    STEPCAFControl_Writer()
    # OCCT initializes STEP parameters when the writer is constructed.
    # Its enumeration spells inches INCH, not the manifest's IN.
    occt_unit = "INCH" if unit == "IN" else unit
    if not Interface_Static.SetCVal_s("write.step.schema", schema):
        raise RuntimeError(f"Unsupported OCCT STEP schema {schema}")
    if not Interface_Static.SetCVal_s("write.step.unit", occt_unit):
        raise RuntimeError(f"Unsupported OCCT STEP unit {unit}")
    if Interface_Static.CVal_s("write.step.unit") != occt_unit:
        raise RuntimeError(f"OCCT STEP writer did not select {occt_unit}")
    writer = STEPCAFControl_Writer()
    model = writer.ChangeWriter().Model()
    # OCCT 7.8.1.1 initializes its STEP model conversion separately
    # from the document unit and Interface_Static values.
    model.SetLocalLengthUnit(1.0)
    model.SetWriteLengthUnit(25.4 if unit == "IN" else 1.0)
    if not writer.Transfer(doc, STEPControl_AsIs):
        raise RuntimeError(f"OCCT STEPCAFControl_Writer.Transfer failed for {out_path}")
    status = writer.Write(str(out_path))
    if status != IFSelect_RetDone:
        raise RuntimeError(f"OCCT STEPCAFControl_Writer.Write failed for {out_path}: {status}")
    step_text = out_path.read_text()
    if schema == "AP214IS" and "AUTOMOTIVE_DESIGN" not in step_text:
        raise RuntimeError("OCCT did not export AP214")
    if schema == "AP242DIS" and "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING" not in step_text:
        raise RuntimeError("OCCT did not export AP242")
    if unit == "IN" and "CONVERSION_BASED_UNIT('INCH'" not in step_text.upper().replace(" ", ""):
        raise RuntimeError("OCCT did not export inch conversion units")


def measure_occt_shape(shape) -> dict[str, Any]:
    """Compute independent OCCT mass properties, surface counts, and manifold incidence."""
    from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
    from OCP.BRepCheck import BRepCheck_Analyzer
    from OCP.BRepGProp import BRepGProp
    from OCP.GeomAbs import (
        GeomAbs_Circle,
        GeomAbs_Cone,
        GeomAbs_Cylinder,
        GeomAbs_Plane,
    )
    from OCP.GProp import GProp_GProps
    from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SOLID, TopAbs_VERTEX
    from OCP.TopExp import TopExp, TopExp_Explorer
    from OCP.TopTools import TopTools_IndexedDataMapOfShapeListOfShape, TopTools_IndexedMapOfShape
    from OCP.TopoDS import TopoDS

    ex = TopExp_Explorer(shape, TopAbs_SOLID)
    assert ex.More(), "Expected at least 1 OCCT solid"
    solid = ex.Current()
    ex.Next()
    assert not ex.More(), "Expected exactly 1 OCCT solid"
    assert BRepCheck_Analyzer(solid).IsValid(), "OCCT BRepCheck_Analyzer failed"

    v_props = GProp_GProps()
    a_props = GProp_GProps()
    BRepGProp.VolumeProperties_s(solid, v_props, 1e-10)
    BRepGProp.SurfaceProperties_s(solid, a_props, 1e-10)
    com = v_props.CentreOfMass()

    f_map = TopTools_IndexedMapOfShape()
    e_map = TopTools_IndexedMapOfShape()
    v_map = TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(solid, TopAbs_FACE, f_map)
    TopExp.MapShapes_s(solid, TopAbs_EDGE, e_map)
    TopExp.MapShapes_s(solid, TopAbs_VERTEX, v_map)

    plane_count = 0
    cone_count = 0
    cyl_count = 0
    other_surf_count = 0
    for i in range(1, f_map.Extent() + 1):
        face = TopoDS.Face_s(f_map.FindKey(i))
        st = BRepAdaptor_Surface(face).GetType()
        if st == GeomAbs_Plane:
            plane_count += 1
        elif st == GeomAbs_Cone:
            cone_count += 1
        elif st == GeomAbs_Cylinder:
            cyl_count += 1
        else:
            other_surf_count += 1

    edge_faces = TopTools_IndexedDataMapOfShapeListOfShape()
    TopExp.MapShapesAndAncestors_s(solid, TopAbs_EDGE, TopAbs_FACE, edge_faces)
    manifold_all_2 = True
    cone_cyl_transition_circles = 0
    for i in range(1, edge_faces.Extent() + 1):
        edge = TopoDS.Edge_s(edge_faces.FindKey(i))
        adj = edge_faces.FindFromIndex(i)
        # Seam edges appear twice on one face, so adj.Extent() is 1 (seam) or 2 (shared).
        if adj.Extent() not in (1, 2):
            manifold_all_2 = False
        if adj.Extent() == 2 and BRepAdaptor_Curve(edge).GetType() == GeomAbs_Circle:
            s0 = BRepAdaptor_Surface(TopoDS.Face_s(adj.First())).GetType()
            s1 = BRepAdaptor_Surface(TopoDS.Face_s(adj.Last())).GetType()
            if {s0, s1} == {GeomAbs_Cone, GeomAbs_Cylinder}:
                cone_cyl_transition_circles += 1

    return {
        "valid": True,
        "volume_mm3": float(v_props.Mass()),
        "area_mm2": float(a_props.Mass()),
        "centroid_mm": [float(com.X()), float(com.Y()), float(com.Z())],
        "face_count": int(f_map.Extent()),
        "edge_count": int(e_map.Extent()),
        "vertex_count": int(v_map.Extent()),
        "plane_faces": plane_count,
        "cone_faces": cone_count,
        "cyl_faces": cyl_count,
        "other_faces": other_surf_count,
        "manifold_incidence": manifold_all_2,
        "cone_cyl_transition_circles": cone_cyl_transition_circles,
    }


def readback_occt_step(step_path: pathlib.Path) -> dict[str, Any]:
    from OCP.IFSelect import IFSelect_RetDone
    from OCP.STEPControl import STEPControl_Reader

    reader = STEPControl_Reader()
    status = reader.ReadFile(str(step_path))
    if status != IFSelect_RetDone:
        raise RuntimeError(f"OCCT STEPControl_Reader.ReadFile failed on {step_path}: {status}")
    if reader.TransferRoots() <= 0:
        raise RuntimeError(f"OCCT STEPControl_Reader.TransferRoots == 0 on {step_path}")
    return measure_occt_shape(reader.OneShape())


def fixture_specs() -> list[dict[str, Any]]:
    inch = 25.4
    specs = [
        {
            "name": "tilted_ap214_mm_multi_top_bottom",
            "expect_admit": True,
            "schema": "AP214IS",
            "unit": "MM",
            "expected_genus": 2,
            "box_mm": [100.0, 60.0, 20.0],
            "origin_mm": [12.0, -18.0, 8.0],
            "z_raw": [0.25, -0.35, 0.90],
            "x_hint": [0.92, 0.20, -0.10],
            "holes": [
                {
                    "center_mm": [28.0, 30.0],
                    "r_outer_mm": 10.0,
                    "r_pilot_mm": 5.0,
                    "cs_depth_mm": 5.0,  # 45 deg
                    "from_top": True,
                },
                {
                    "center_mm": [68.0, 30.0],
                    "r_outer_mm": 9.5,
                    "r_pilot_mm": 4.0,
                    "cs_depth_mm": 7.0,  # non-45 deg (~38.16 deg)
                    "from_top": False,
                },
            ],
        },
        {
            "name": "tilted_ap242_inch_non45_top",
            "expect_admit": True,
            "schema": "AP242DIS",
            "unit": "IN",
            "expected_genus": 1,
            "box_mm": [4.0 * inch, 2.5 * inch, 1.0 * inch],
            "origin_mm": [-0.4 * inch, 0.7 * inch, 0.2 * inch],
            "z_raw": [-0.25, 0.40, 0.88],
            "x_hint": [0.85, 0.20, 0.10],
            "holes": [
                {
                    "center_mm": [2.0 * inch, 1.25 * inch],
                    "r_outer_mm": 0.45 * inch,
                    "r_pilot_mm": 0.25 * inch,
                    "cs_depth_mm": 0.35 * inch,  # non-45 deg (~29.74 deg)
                    "from_top": True,
                },
            ],
        },
        {
            "name": "tilted_ap242_mm_bottom_non45",
            "expect_admit": True,
            "schema": "AP242DIS",
            "unit": "MM",
            "expected_genus": 1,
            "box_mm": [90.0, 55.0, 22.0],
            "origin_mm": [5.0, 14.0, -9.0],
            "z_raw": [0.15, 0.30, 0.94],
            "x_hint": [0.95, -0.15, 0.10],
            "holes": [
                {
                    "center_mm": [45.0, 27.5],
                    "r_outer_mm": 11.0,
                    "r_pilot_mm": 5.0,
                    "cs_depth_mm": 8.0,  # non-45 deg (~36.87 deg)
                    "from_top": False,
                },
            ],
        },
        # --- Invalid / rejected real OCCT source fixtures ---
        {
            "name": "invalid_tangent_holes",
            "expect_admit": False,
            "reason": "tangent countersunk openings (d == r_outer_1 + r_outer_2)",
            "schema": "AP242DIS",
            "unit": "MM",
            "box_mm": [80.0, 50.0, 20.0],
            "origin_mm": [0.0, 0.0, 0.0],
            "z_raw": [0.0, 0.0, 1.0],
            "x_hint": [1.0, 0.0, 0.0],
            "holes": [
                {
                    "center_mm": [30.0, 25.0],
                    "r_outer_mm": 10.0,
                    "r_pilot_mm": 5.0,
                    "cs_depth_mm": 5.0,
                    "from_top": True,
                },
                {
                    "center_mm": [50.0, 25.0],
                    "r_outer_mm": 10.0,
                    "r_pilot_mm": 5.0,
                    "cs_depth_mm": 5.0,
                    "from_top": True,
                },
            ],
        },
        {
            "name": "invalid_overlapping_holes",
            "expect_admit": False,
            "reason": "overlapping countersunk cavities (d < r_outer_1 + r_outer_2)",
            "schema": "AP242DIS",
            "unit": "MM",
            "box_mm": [80.0, 50.0, 20.0],
            "origin_mm": [0.0, 0.0, 0.0],
            "z_raw": [0.0, 0.0, 1.0],
            "x_hint": [1.0, 0.0, 0.0],
            "holes": [
                {
                    "center_mm": [34.0, 25.0],
                    "r_outer_mm": 10.0,
                    "r_pilot_mm": 5.0,
                    "cs_depth_mm": 5.0,
                    "from_top": True,
                },
                {
                    "center_mm": [46.0, 25.0],
                    "r_outer_mm": 10.0,
                    "r_pilot_mm": 5.0,
                    "cs_depth_mm": 5.0,
                    "from_top": True,
                },
            ],
        },
        {
            "name": "invalid_oblique_axis",
            "expect_admit": False,
            "reason": "oblique countersunk hole axis tilted 10 deg from plate normal",
            "schema": "AP242DIS",
            "unit": "MM",
            "box_mm": [80.0, 50.0, 20.0],
            "origin_mm": [0.0, 0.0, 0.0],
            "z_raw": [0.0, 0.0, 1.0],
            "x_hint": [1.0, 0.0, 0.0],
            "holes": [
                {
                    "center_mm": [40.0, 25.0],
                    "r_outer_mm": 10.0,
                    "r_pilot_mm": 5.0,
                    "cs_depth_mm": 5.0,
                    "from_top": True,
                    "tilt_x_rad": math.radians(10.0),
                },
            ],
        },
        {
            "name": "invalid_non_coaxial_pilot",
            "expect_admit": False,
            "reason": "non-coaxial pilot bore offset 1.0 mm from cone axis",
            "schema": "AP242DIS",
            "unit": "MM",
            "box_mm": [80.0, 50.0, 20.0],
            "origin_mm": [0.0, 0.0, 0.0],
            "z_raw": [0.0, 0.0, 1.0],
            "x_hint": [1.0, 0.0, 0.0],
            "holes": [
                {
                    "center_mm": [40.0, 25.0],
                    "r_outer_mm": 10.0,
                    "r_pilot_mm": 5.0,
                    "cs_depth_mm": 5.0,
                    "from_top": True,
                    "pilot_offset_mm": [1.0, 0.0],
                },
            ],
        },
        {
            "name": "invalid_pointed_apex_blind",
            "expect_admit": False,
            "reason": "blind pointed-apex conical pocket (apex singularity)",
            "schema": "AP242DIS",
            "unit": "MM",
            "box_mm": [80.0, 50.0, 20.0],
            "origin_mm": [0.0, 0.0, 0.0],
            "z_raw": [0.0, 0.0, 1.0],
            "x_hint": [1.0, 0.0, 0.0],
            "holes": [
                {
                    "center_mm": [40.0, 25.0],
                    "r_outer_mm": 10.0,
                    "r_pilot_mm": 0.0,
                    "cs_depth_mm": 8.0,
                    "from_top": True,
                    "blind_pointed": True,
                },
            ],
        },
    ]
    # Preserve the original provider-authentic fixture in its exact geometry,
    # but explicitly record its distinct split-ring topology as unsupported.
    import copy
    split = copy.deepcopy(specs[0])
    split["name"] = "unsupported_original_split_transition_ring"
    split["expect_admit"] = False
    split["reason"] = "separate cone/cylinder seam meridians split one transition ring"
    split["expected_split_transition_count"] = 3
    split["holes"][1]["legacy_split_seam"] = True
    specs.append(split)
    return specs


def assert_close(label: str, actual: float, expected: float, abs_tol: float) -> None:
    diff = abs(actual - expected)
    if diff > abs_tol:
        raise AssertionError(
            f"{label}: actual={actual:.12g}, expected={expected:.12g}, diff={diff:.3e} > {abs_tol:.3e}"
        )


def assert_pt_close(label: str, a: list[float], b: list[float], tol: float) -> None:
    d = math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))
    if d > tol:
        raise AssertionError(f"{label}: actual={a}, expected={b}, dist={d:.3e} > {tol:.3e}")


def run_verification(out_dir: pathlib.Path, rust_bin: pathlib.Path | None) -> int:
    try:
        import OCP  # noqa: F401
    except ImportError as exc:
        print(
            f"UNRUN: OCP (cadquery-ocp) is not installed in this environment ({exc}).",
            file=sys.stderr,
        )
        return 2

    out_dir.mkdir(parents=True, exist_ok=True)
    reexport_dir = out_dir / "reexport"
    reexport_dir.mkdir(parents=True, exist_ok=True)

    manifest_entries = []
    for spec in fixture_specs():
        name = spec["name"]
        step_path = out_dir / f"{name}.stp"
        solid = build_occt_countersunk_plate(spec)
        export_xde_step(solid, step_path, spec["schema"], spec["unit"])
        occt_metrics = measure_occt_shape(solid)
        # Verify physical source file itself, not only the pre-export shape.
        # This detects a unit label without the required numeric conversion.
        source_readback = readback_occt_step(step_path)
        if spec["expect_admit"]:
            assert_close(f"{name}.source_readback.volume", source_readback["volume_mm3"], occt_metrics["volume_mm3"], 1e-4)
            assert_close(f"{name}.source_readback.area", source_readback["area_mm2"], occt_metrics["area_mm2"], 1e-3)
            assert_pt_close(f"{name}.source_readback.centroid", source_readback["centroid_mm"], occt_metrics["centroid_mm"], 1e-5)
        # Refusal fixtures intentionally depart from the admitted analytic
        # profile; preserve both measured valid shapes and their numerical
        # discrepancy. No positive acceptance tolerance is applied or relaxed
        # for these out-of-scope shapes, which must be refused below.

        entry: dict[str, Any] = {
            "name": name,
            "expect_admit": spec["expect_admit"],
            "schema": spec["schema"],
            "unit": spec["unit"],
            "step_path": str(step_path),
            "step_sha256": sha256_file(step_path),
            "occt_source": occt_metrics,
            "occt_source_readback": source_readback,
            "occt_source_readback_abs_volume_delta_mm3": abs(source_readback["volume_mm3"] - occt_metrics["volume_mm3"]),
        }
        if "expected_genus" in spec:
            entry["expected_genus"] = spec["expected_genus"]
        if "reason" in spec:
            entry["reason"] = spec["reason"]

        if spec["expect_admit"]:
            k = len(spec["holes"])
            assert occt_metrics["cone_faces"] == k, f"{name}: expected {k} cone faces"
            assert occt_metrics["cyl_faces"] == k, f"{name}: expected {k} cyl faces"
            assert occt_metrics["other_faces"] == 0, f"{name}: unexpected non-analytic faces"
            assert occt_metrics["manifold_incidence"], f"{name}: non-manifold source"
            assert (
                occt_metrics["cone_cyl_transition_circles"] == k
            ), f"{name}: expected {k} coaxial cone-cyl transition circles"

        if "expected_split_transition_count" in spec:
            assert occt_metrics["cone_cyl_transition_circles"] == spec["expected_split_transition_count"]
            assert occt_metrics["valid"] and occt_metrics["manifold_incidence"]
            reference = manifest_entries[0]["occt_source"]
            assert_close("original_split.volume", occt_metrics["volume_mm3"], reference["volume_mm3"], 1e-4)
            assert_close("original_split.area", occt_metrics["area_mm2"], reference["area_mm2"], 1e-3)
            assert_pt_close("original_split.centroid", occt_metrics["centroid_mm"], reference["centroid_mm"], 1e-5)
            entry["expected_split_transition_count"] = spec["expected_split_transition_count"]

        if rust_bin is not None:
            cmd = [str(rust_bin), str(step_path), "--export-dir", str(reexport_dir / name)]
            proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
            if proc.returncode != 0:
                raise RuntimeError(
                    f"Rust verifier crashed on {name} (rc={proc.returncode}): {proc.stderr}"
                )
            wx = json.loads(proc.stdout.strip())
            entry["witness_x"] = wx
            if spec["expect_admit"]:
                assert wx["status"] == "admitted", f"{name}: expected admitted, got {wx}"
                assert wx["kind"] == "PlanarCountersunkPrism", f"{name}: wrong kind {wx['kind']}"
                expected_scale = 25.4 if spec["unit"] == "IN" else 1.0
                assert_close(f"{name}.units", wx["length_scale_mm"], expected_scale, 1e-12)
                assert wx["editable_genus"] == spec["expected_genus"]
                assert wx["max_boundary_gap_mm"] <= 1e-6
                assert wx["max_support_deviation_mm"] <= 1e-6
                assert_close(
                    f"{name}.admit.volume",
                    wx["volume_mm3"],
                    occt_metrics["volume_mm3"],
                    1e-5 * max(1.0, occt_metrics["volume_mm3"]) * 1e-3,
                )
                assert_close(
                    f"{name}.admit.area",
                    wx["area_mm2"],
                    occt_metrics["area_mm2"],
                    1e-4 * max(1.0, occt_metrics["area_mm2"]) * 1e-3,
                )
                assert_pt_close(
                    f"{name}.admit.centroid",
                    wx["centroid_mm"],
                    occt_metrics["centroid_mm"],
                    1e-5,
                )
                assert_close(
                    f"{name}.editable.volume",
                    wx["editable_volume_mm3"],
                    occt_metrics["volume_mm3"],
                    1e-4,
                )
                assert_close(
                    f"{name}.editable.area",
                    wx["editable_area_mm2"],
                    occt_metrics["area_mm2"],
                    1e-3,
                )
                assert_pt_close(
                    f"{name}.editable.centroid",
                    wx["editable_centroid_mm"],
                    occt_metrics["centroid_mm"],
                    1e-5,
                )

                # Independent OCCT readback of BOTH Witness X STEP exports.
                an_rb = readback_occt_step(pathlib.Path(wx["analytic_reexport_path"]))
                ed_rb = readback_occt_step(pathlib.Path(wx["edited_reexport_path"]))
                entry["occt_readback_analytic"] = an_rb
                entry["occt_readback_edited"] = ed_rb
                for tag, rb in [("analytic_reexport", an_rb), ("edited_reexport", ed_rb)]:
                    assert_close(
                        f"{name}.{tag}.volume",
                        rb["volume_mm3"],
                        occt_metrics["volume_mm3"],
                        1e-4,
                    )
                    assert_close(
                        f"{name}.{tag}.area",
                        rb["area_mm2"],
                        occt_metrics["area_mm2"],
                        1e-3,
                    )
                    assert_pt_close(
                        f"{name}.{tag}.centroid",
                        rb["centroid_mm"],
                        occt_metrics["centroid_mm"],
                        1e-5,
                    )
                print(
                    f"PASS {name}: vol={occt_metrics['volume_mm3']:.4f} mm3, "
                    f"genus={wx['editable_genus']}, editable_faces={wx['editable_face_count']}, "
                    f"occt_readback=OK"
                )
            else:
                assert wx["status"] == "rejected", f"{name}: invalid fixture was NOT rejected: {wx}"
                print(f"PASS {name} (rejected as expected): {wx.get('error')}")

        manifest_entries.append(entry)

    manifest_path = out_dir / "manifest.json"
    manifest_path.write_text(json.dumps({"fixtures": manifest_entries}, indent=2) + "\n")
    print(f"Wrote manifest: {manifest_path} ({len(manifest_entries)} fixtures)")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=pathlib.Path, default=pathlib.Path("/tmp/wx-occt-countersunk"))
    parser.add_argument("--rust-bin", type=pathlib.Path, default=None)
    parser.add_argument(
        "--check-only",
        action="store_true",
        help="Validate fixture definitions without importing OCP.",
    )
    args = parser.parse_args()
    specs = fixture_specs()
    if args.check_only:
        valid = [s["name"] for s in specs if s["expect_admit"]]
        invalid = [s["name"] for s in specs if not s["expect_admit"]]
        print(json.dumps({"valid_fixtures": valid, "invalid_fixtures": invalid}, indent=2))
        return 0
    return run_verification(args.out_dir, args.rust_bin)


if __name__ == "__main__":
    raise SystemExit(main())
