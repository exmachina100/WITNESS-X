#!/usr/bin/env python3
"""Genuine OCCT/XDE source export & independent readback verifier for Witness X's
bounded stepped/pocketed plate family (`PlanarSteppedPocketPrism`: blind
cylindrical flat-bottom pockets and coaxial 2-step through counterbores).

Exports real OCCT solids (AP214IS mm, AP242DIS mm/inch, and XDE AP242DIS mm),
invokes Witness X's native Rust admission + analytic re-export + editable native
shell bridge, and independently verifies BOTH re-exports in OCCT via
`STEPControl_Reader`, `BRepCheck_Analyzer`, exact volume/area/centroid, and
bidirectional 7x7 analytic support residuals. Also verifies that 5 genuine
OCCT-exported out-of-scope/invalid solids are strictly rejected.
"""

from __future__ import annotations

import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

import OCP
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepBuilderAPI import (
    BRepBuilderAPI_MakeEdge,
    BRepBuilderAPI_MakeFace,
    BRepBuilderAPI_MakeWire,
    BRepBuilderAPI_Transform,
)
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import (
    BRepPrimAPI_MakeBox,
    BRepPrimAPI_MakeCylinder,
    BRepPrimAPI_MakePrism,
)
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.Interface import Interface_Static
from OCP.STEPCAFControl import STEPCAFControl_Writer
from OCP.STEPControl import (
    STEPControl_AsIs,
    STEPControl_Controller,
    STEPControl_Reader,
    STEPControl_Writer,
)
from OCP.TCollection import TCollection_ExtendedString
from OCP.TDocStd import TDocStd_Document
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SOLID, TopAbs_VERTEX
from OCP.TopExp import TopExp
from OCP.TopTools import TopTools_IndexedMapOfShape
from OCP.TopoDS import TopoDS
from OCP.XCAFDoc import XCAFDoc_DocumentTool
from OCP.gp import gp_Ax2, gp_Ax3, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec


def xyz(p: gp_Pnt) -> list[float]:
    return [float(p.X()), float(p.Y()), float(p.Z())]


def dot(a: list[float], b: list[float]) -> float:
    return sum(x * y for x, y in zip(a, b))


def sub(a: list[float], b: list[float]) -> list[float]:
    return [a[i] - b[i] for i in range(3)]


def dist(a: list[float], b: list[float]) -> float:
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def metric(shape) -> dict:
    v_props = GProp_GProps()
    a_props = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, v_props, 1e-12)
    BRepGProp.SurfaceProperties_s(shape, a_props, 1e-12)
    com = v_props.CentreOfMass()
    counts = []
    maps = []
    for kind in (TopAbs_SOLID, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX):
        m = TopTools_IndexedMapOfShape()
        TopExp.MapShapes_s(shape, kind, m)
        counts.append(m.Extent())
        maps.append(m)
    degenerate = sum(
        1
        for i in range(1, maps[2].Extent() + 1)
        if BRep_Tool.Degenerated_s(TopoDS.Edge_s(maps[2].FindKey(i)))
    )
    face_kinds = sorted(
        int(BRepAdaptor_Surface(TopoDS.Face_s(maps[1].FindKey(i))).GetType())
        for i in range(1, maps[1].Extent() + 1)
    )
    return {
        "valid": bool(BRepCheck_Analyzer(shape).IsValid()),
        "topology": counts,
        "degenerate_edges": degenerate,
        "face_kinds": face_kinds,
        "volume_mm3": float(v_props.Mass()),
        "area_mm2": float(a_props.Mass()),
        "centroid_mm": xyz(com),
    }


def surface_adaptors(shape) -> list[BRepAdaptor_Surface]:
    m = TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(shape, TopAbs_FACE, m)
    return [
        BRepAdaptor_Surface(TopoDS.Face_s(m.FindKey(i)))
        for i in range(1, m.Extent() + 1)
    ]


def support_distance(surf: BRepAdaptor_Surface, pt: list[float]) -> float:
    kind = int(surf.GetType())
    if kind == 0:  # Plane
        pl = surf.Plane()
        return abs(dot(sub(pt, xyz(pl.Location())), xyz(pl.Axis().Direction())))
    if kind == 1:  # Cylinder
        cyl = surf.Cylinder()
        o = xyz(cyl.Location())
        n = xyz(cyl.Axis().Direction())
        d = sub(pt, o)
        z = dot(d, n)
        radial = math.sqrt(sum((d[i] - z * n[i]) ** 2 for i in range(3)))
        return abs(radial - cyl.Radius())
    raise AssertionError(f"unexpected analytic surface kind {kind}")


def sampled_support_gap_analytic(source, target) -> float:
    src_surfs = surface_adaptors(source)
    tgt_surfs = surface_adaptors(target)
    gaps = []
    for s in src_surfs:
        u0, u1 = s.FirstUParameter(), s.LastUParameter()
        v0, v1 = s.FirstVParameter(), s.LastVParameter()
        pts = [
            xyz(s.Value(u0 + (u1 - u0) * i / 6.0, v0 + (v1 - v0) * j / 6.0))
            for i in range(7)
            for j in range(7)
        ]
        q = min(
            max(support_distance(t, p) for p in pts)
            for t in tgt_surfs
            if int(t.GetType()) == int(s.GetType())
        )
        gaps.append(q)
    return max(gaps)


def sampled_nurbs_to_analytic_gap(nurbs_shape, analytic_source) -> float:
    nurbs_surfs = surface_adaptors(nurbs_shape)
    src_surfs = surface_adaptors(analytic_source)
    gaps = []
    for s in nurbs_surfs:
        u0, u1 = s.FirstUParameter(), s.LastUParameter()
        v0, v1 = s.FirstVParameter(), s.LastVParameter()
        pts = [
            xyz(s.Value(u0 + (u1 - u0) * i / 6.0, v0 + (v1 - v0) * j / 6.0))
            for i in range(7)
            for j in range(7)
        ]
        q = min(max(support_distance(t, p) for p in pts) for t in src_surfs)
        gaps.append(q)
    return max(gaps)


def read_step(path: Path):
    reader = STEPControl_Reader()
    status = reader.ReadFile(str(path))
    assert status == IFSelect_RetDone, f"STEPControl_Reader failed on {path}: {status}"
    assert reader.TransferRoots() > 0, f"no roots transferred for {path}"
    return reader.OneShape()


def write_step(shape, path: Path, schema: str, unit: str, use_xde: bool = False) -> None:
    STEPControl_Controller.Init_s()
    assert Interface_Static.SetCVal_s("write.step.schema", schema)
    assert Interface_Static.SetCVal_s("write.step.unit", unit)
    if use_xde:
        doc = TDocStd_Document(TCollection_ExtendedString("MDTV-XCAF"))
        shape_tool = XCAFDoc_DocumentTool.ShapeTool_s(doc.Main())
        shape_tool.AddShape(shape)
        writer = STEPCAFControl_Writer()
        assert writer.Transfer(doc, STEPControl_AsIs), f"XDE Transfer failed for {path}"
        assert writer.Write(str(path)) == IFSelect_RetDone, f"XDE Write failed for {path}"
    else:
        writer = STEPControl_Writer()
        assert writer.Transfer(shape, STEPControl_AsIs) == IFSelect_RetDone
        assert writer.Write(str(path)) == IFSelect_RetDone


def tilted_trsf(
    origin: tuple[float, float, float],
    z_dir: tuple[float, float, float],
    x_dir: tuple[float, float, float],
) -> gp_Trsf:
    ax = gp_Ax3(gp_Pnt(*origin), gp_Dir(*z_dir), gp_Dir(*x_dir))
    tr = gp_Trsf()
    tr.SetTransformation(ax)
    tr.Invert()
    return tr


def make_polygon_prism(pts_2d: list[tuple[float, float]], height: float):
    wb = BRepBuilderAPI_MakeWire()
    n = len(pts_2d)
    for i in range(n):
        x0, y0 = pts_2d[i]
        x1, y1 = pts_2d[(i + 1) % n]
        wb.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(x0, y0, 0.0), gp_Pnt(x1, y1, 0.0)).Edge())
    face = BRepBuilderAPI_MakeFace(wb.Wire(), True).Face()
    return BRepPrimAPI_MakePrism(face, gp_Vec(0.0, 0.0, height)).Shape()


def cut_cyl(shape, cx: float, cy: float, r: float, z_lo: float, z_hi: float):
    cyl = BRepPrimAPI_MakeCylinder(
        gp_Ax2(gp_Pnt(cx, cy, z_lo), gp_Dir(0.0, 0.0, 1.0)),
        r,
        z_hi - z_lo,
    ).Shape()
    return BRepAlgoAPI_Cut(shape, cyl).Shape()


def apply_trsf(shape, tr: gp_Trsf):
    return BRepBuilderAPI_Transform(shape, tr, True).Shape()


def build_positive_cases() -> dict[str, tuple[object, str, str, bool, int]]:
    tr_mm = tilted_trsf((18.0, -12.0, 10.0), (0.28, -0.42, 0.86), (0.91, 0.18, -0.1))
    tr_l = tilted_trsf((-15.0, 20.0, -6.0), (-0.22, 0.48, 0.85), (0.86, 0.25, 0.1))
    tr_in = tilted_trsf((0.4, -0.3, 0.8), (0.18, 0.32, 0.93), (0.92, -0.1, 0.15))

    # 1. Tilted AP214IS MM blind cylindrical pocket (top-entry), genus 0
    s1 = BRepPrimAPI_MakeBox(100.0, 60.0, 20.0).Shape()
    s1 = cut_cyl(s1, 45.0, 30.0, 12.0, 8.0, 25.0)
    s1 = apply_trsf(s1, tr_mm)

    # 2. Tilted AP214IS MM through counterbore (top-entry), genus 1
    s2 = BRepPrimAPI_MakeBox(100.0, 60.0, 20.0).Shape()
    s2 = cut_cyl(s2, 50.0, 30.0, 7.0, -5.0, 25.0)
    s2 = cut_cyl(s2, 50.0, 30.0, 13.0, 12.0, 25.0)
    s2 = apply_trsf(s2, tr_mm)

    # 3. Tilted AP242DIS MM concave L-plate with 1 blind pocket + 1 counterbore, genus 1
    l_poly = [(0.0, 0.0), (110.0, 0.0), (110.0, 45.0), (55.0, 45.0), (55.0, 85.0), (0.0, 85.0)]
    s3 = make_polygon_prism(l_poly, 22.0)
    s3 = cut_cyl(s3, 28.0, 62.0, 10.0, 10.0, 26.0)  # top-entry blind pocket
    s3 = cut_cyl(s3, 82.0, 22.5, 6.0, -4.0, 26.0)   # pilot
    s3 = cut_cyl(s3, 82.0, 22.5, 12.0, -4.0, 9.0)   # bottom-entry counterbore
    s3 = apply_trsf(s3, tr_l)

    # 4. Tilted AP242DIS INCH bottom-entry pocket + top-entry counterbore, genus 1
    s4 = BRepPrimAPI_MakeBox(5.0, 3.0, 1.0).Shape()
    s4 = cut_cyl(s4, 1.4, 1.5, 0.45, -0.2, 0.45)    # bottom-entry blind pocket
    s4 = cut_cyl(s4, 3.5, 1.5, 0.3, -0.2, 1.2)      # pilot
    s4 = cut_cyl(s4, 3.5, 1.5, 0.55, 0.6, 1.2)      # top-entry counterbore
    s4 = apply_trsf(s4, tr_in)

    # 5. XDE STEPCAFControl_Writer tilted counterbore (AP242DIS, MM), genus 1
    s5 = BRepPrimAPI_MakeBox(90.0, 55.0, 18.0).Shape()
    s5 = cut_cyl(s5, 45.0, 27.5, 6.0, -4.0, 22.0)
    s5 = cut_cyl(s5, 45.0, 27.5, 11.0, 11.0, 22.0)
    s5 = apply_trsf(s5, tr_mm)

    # 6. XDE STEPCAFControl_Writer tilted coaxial opposite-face blind pockets (100% XY overlap, 7 mm Z web), genus 0
    s6 = BRepPrimAPI_MakeBox(100.0, 60.0, 20.0).Shape()
    s6 = cut_cyl(s6, 50.0, 30.0, 14.0, 13.0, 25.0)  # top-entry blind pocket, depth 7
    s6 = cut_cyl(s6, 50.0, 30.0, 12.0, -5.0, 6.0)   # bottom-entry blind pocket, depth 6
    s6 = apply_trsf(s6, tr_mm)

    # 7. Tilted AP214IS MM partially XY-overlapping opposite-face blind pockets (4 mm Z web), genus 0
    s7 = BRepPrimAPI_MakeBox(100.0, 60.0, 20.0).Shape()
    s7 = cut_cyl(s7, 42.0, 30.0, 12.0, 12.0, 25.0)  # top-entry blind pocket, depth 8
    s7 = cut_cyl(s7, 56.0, 30.0, 12.0, -5.0, 8.0)   # bottom-entry blind pocket, depth 8
    s7 = apply_trsf(s7, tr_l)

    return {
        "blind_pocket_ap214_mm": (s1, "AP214IS", "MM", False, 0),
        "counterbore_ap214_mm": (s2, "AP214IS", "MM", False, 1),
        "concave_l_mixed_pocket_cbore_ap242_mm": (s3, "AP242DIS", "MM", False, 1),
        "bottom_pocket_top_cbore_ap242_inch": (s4, "AP242DIS", "INCH", False, 1),
        "xde_counterbore_ap242_mm": (s5, "AP242DIS", "MM", True, 1),
        "xde_opposite_face_coaxial_pockets_ap242_mm": (s6, "AP242DIS", "MM", True, 0),
        "opposite_face_partial_xy_overlap_pockets_ap214_mm": (s7, "AP214IS", "MM", False, 0),
    }


def build_invalid_cases() -> dict[str, tuple[object, str, str]]:
    box = BRepPrimAPI_MakeBox(100.0, 60.0, 20.0).Shape()

    # 1. Pure through-hole plate (out of scope on stepped-pocket-only candidate)
    pure_thru = cut_cyl(box, 50.0, 30.0, 10.0, -5.0, 25.0)

    # 2. Oblique blind pocket (axis tilted)
    oblique = BRepAlgoAPI_Cut(
        box,
        BRepPrimAPI_MakeCylinder(
            gp_Ax2(gp_Pnt(50.0, 30.0, 8.0), gp_Dir(0.2, 0.0, 1.0)), 10.0, 20.0
        ).Shape(),
    ).Shape()

    # 3. Overlapping blind pocket + counterbore
    overlap = cut_cyl(box, 42.0, 30.0, 10.0, 8.0, 25.0)
    overlap = cut_cyl(overlap, 54.0, 30.0, 6.0, -5.0, 25.0)
    overlap = cut_cyl(overlap, 54.0, 30.0, 10.0, 12.0, 25.0)

    # 4. 3-step double counterbore (3 coaxial cylindrical stages, unsupported)
    triple = cut_cyl(box, 50.0, 30.0, 5.0, -5.0, 25.0)
    triple = cut_cyl(triple, 50.0, 30.0, 9.0, 7.0, 25.0)
    triple = cut_cyl(triple, 50.0, 30.0, 14.0, 14.0, 25.0)

    # 5. Filleted outer edge on blind-pocket plate (unsupported blend surface)
    pk = cut_cyl(box, 50.0, 30.0, 10.0, 8.0, 25.0)
    edges = TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(pk, TopAbs_EDGE, edges)
    fillet = BRepFilletAPI_MakeFillet(pk)
    for i in range(1, edges.Extent() + 1):
        e = TopoDS.Edge_s(edges.FindKey(i))
        props = GProp_GProps()
        BRepGProp.LinearProperties_s(e, props)
        if props.Mass() > 80.0:
            fillet.Add(3.0, e)
            break
    filleted = fillet.Shape()

    # 6. Opposite-face blind pockets that overlap in both XY and Z (breakthrough)
    opp_overlap = cut_cyl(box, 42.0, 30.0, 12.0, 8.0, 25.0)
    opp_overlap = cut_cyl(opp_overlap, 54.0, 30.0, 12.0, -5.0, 12.0)

    return {
        "invalid_pure_through_hole": (pure_thru, "AP242DIS", "MM"),
        "invalid_oblique_pocket": (oblique, "AP242DIS", "MM"),
        "invalid_overlapping_cavities": (overlap, "AP242DIS", "MM"),
        "invalid_three_step_counterbore": (triple, "AP242DIS", "MM"),
        "invalid_filleted_pocket_plate": (filleted, "AP242DIS", "MM"),
        "invalid_opposite_face_z_overlapping_pockets": (opp_overlap, "AP242DIS", "MM"),
    }


def run_cli(
    cli_bin: Path,
    step_path: Path,
    analytic_out: Path | None = None,
    edited_out: Path | None = None,
) -> tuple[int, dict]:
    cmd = [str(cli_bin), str(step_path)]
    if analytic_out is not None:
        cmd += ["--reexport-analytic", str(analytic_out)]
    if edited_out is not None:
        cmd += ["--reexport-edited", str(edited_out)]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    out = proc.stdout.strip()
    assert out, f"empty CLI output (rc={proc.returncode}, stderr={proc.stderr})"
    return proc.returncode, json.loads(out)


def main() -> None:
    if len(sys.argv) != 3:
        print(
            "usage: occt_stepped_pocket_plate_verify.py <cli_bin> <work_dir>",
            file=sys.stderr,
        )
        sys.exit(2)
    cli_bin = Path(sys.argv[1])
    work_dir = Path(sys.argv[2])
    work_dir.mkdir(parents=True, exist_ok=True)

    positives_report = {}
    for name, (shape, schema, unit, use_xde, expected_genus) in build_positive_cases().items():
        src_path = work_dir / f"{name}.step"
        an_path = work_dir / f"{name}_analytic_reexport.step"
        ed_path = work_dir / f"{name}_edited_reexport.step"
        write_step(shape, src_path, schema, unit, use_xde=use_xde)

        occt_src = read_step(src_path)
        src_m = metric(occt_src)
        assert src_m["valid"], f"OCCT source invalid: {name}"

        rc, native = run_cli(cli_bin, src_path, analytic_out=an_path, edited_out=ed_path)
        assert rc == 0 and native["admitted"], f"Witness X rejected valid OCCT {name}: {native}"
        assert native["native_genus"] == expected_genus, (name, native["native_genus"], expected_genus)
        assert native["reread_edited_genus"] == expected_genus

        v_gap_admit = abs(native["volume_mm3"] - src_m["volume_mm3"])
        a_gap_admit = abs(native["area_mm2"] - src_m["area_mm2"])
        c_gap_admit = dist(native["centroid_mm"], src_m["centroid_mm"])
        v_gap_native = abs(native["native_volume_mm3"] - src_m["volume_mm3"])
        a_gap_native = abs(native["native_area_mm2"] - src_m["area_mm2"])
        c_gap_native = dist(native["native_centroid_mm"], src_m["centroid_mm"])
        assert v_gap_admit <= 1e-5 * max(src_m["volume_mm3"], 1.0), (name, v_gap_admit)
        assert a_gap_admit <= 1e-5 * max(src_m["area_mm2"], 1.0), (name, a_gap_admit)
        assert c_gap_admit <= 1e-5, (name, c_gap_admit)
        assert v_gap_native <= 1e-5 * max(src_m["volume_mm3"], 1.0), (name, v_gap_native)
        assert a_gap_native <= 1e-5 * max(src_m["area_mm2"], 1.0), (name, a_gap_native)
        assert c_gap_native <= 1e-5, (name, c_gap_native)

        # Independent OCCT readback of Witness X analytic AP242 re-export.
        occt_an = read_step(an_path)
        an_m = metric(occt_an)
        assert an_m["valid"], f"OCCT rejected analytic re-export for {name}"
        assert an_m["topology"] == src_m["topology"], (name, an_m["topology"], src_m["topology"])
        assert an_m["face_kinds"] == src_m["face_kinds"], (name, an_m["face_kinds"], src_m["face_kinds"])
        an_vg = abs(an_m["volume_mm3"] - src_m["volume_mm3"])
        an_ag = abs(an_m["area_mm2"] - src_m["area_mm2"])
        an_cg = dist(an_m["centroid_mm"], src_m["centroid_mm"])
        an_sg = max(
            sampled_support_gap_analytic(occt_src, occt_an),
            sampled_support_gap_analytic(occt_an, occt_src),
        )
        assert an_vg <= 1e-5 and an_ag <= 1e-4 and an_cg <= 1e-5 and an_sg <= 1e-6, (
            name,
            an_vg,
            an_ag,
            an_cg,
            an_sg,
        )

        # Independent OCCT readback of Witness X editable native NURBS shell re-export.
        occt_ed = read_step(ed_path)
        ed_m = metric(occt_ed)
        assert ed_m["valid"], f"OCCT rejected edited native shell re-export for {name}"
        ed_vg = abs(ed_m["volume_mm3"] - src_m["volume_mm3"])
        ed_ag = abs(ed_m["area_mm2"] - src_m["area_mm2"])
        ed_cg = dist(ed_m["centroid_mm"], src_m["centroid_mm"])
        ed_sg = sampled_nurbs_to_analytic_gap(occt_ed, occt_src)
        assert ed_vg <= 1e-4 and ed_ag <= 1e-3 and ed_cg <= 1e-5 and ed_sg <= 1e-6, (
            name,
            ed_vg,
            ed_ag,
            ed_cg,
            ed_sg,
        )

        positives_report[name] = {
            "schema": schema,
            "unit": unit,
            "xde": use_xde,
            "source_sha256": hashlib.sha256(src_path.read_bytes()).hexdigest(),
            "occt_source": src_m,
            "witness_x": native,
            "analytic_reexport_residuals": {
                "volume_gap_mm3": an_vg,
                "area_gap_mm2": an_ag,
                "centroid_gap_mm": an_cg,
                "bidirectional_7x7_support_gap_mm": an_sg,
            },
            "edited_shell_reexport_residuals": {
                "volume_gap_mm3": ed_vg,
                "area_gap_mm2": ed_ag,
                "centroid_gap_mm": ed_cg,
                "nurbs_to_analytic_7x7_support_gap_mm": ed_sg,
                "occt_valid": ed_m["valid"],
                "occt_topology": ed_m["topology"],
            },
        }

    negatives_report = {}
    for name, (shape, schema, unit) in build_invalid_cases().items():
        inv_path = work_dir / f"{name}.step"
        write_step(shape, inv_path, schema, unit, use_xde=False)
        rc, native = run_cli(cli_bin, inv_path)
        assert rc != 0 and not native["admitted"], f"invalid OCCT case {name} was unexpectedly admitted!"
        negatives_report[name] = {
            "rejected": True,
            "error": native["error"],
            "source_sha256": hashlib.sha256(inv_path.read_bytes()).hexdigest(),
        }

    summary = {
        "occt_version": OCP.__version__,
        "positive_count": len(positives_report),
        "negative_count": len(negatives_report),
        "positives": positives_report,
        "negatives": negatives_report,
    }
    (work_dir / "occt_stepped_pocket_plate_report.json").write_text(
        json.dumps(summary, indent=2)
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
