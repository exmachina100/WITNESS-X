#!/usr/bin/env python3
"""Independent external CAD (OCCT-layout AP214/AP242) analytic STEP fixture generator.

Lawfully generates exact analytic B-rep STEP files (box in mm/AP214, box in
inches/AP242, tilted cylinder in mm/AP214, tilted cone frustum in mm/AP242,
and tilted pointed cone in mm/AP242) using OCCT STEPControl_Writer /
STEPCAFControl_Writer entity layout:
  - PRODUCT / PRODUCT_DEFINITION / ADVANCED_BREP_SHAPE_REPRESENTATION
  - SURFACE_CURVE (with .PCURVE_S1. / .PCURVE_S2.) and SEAM_CURVE
  - 3-component OCCT 2D DEFINITIONAL_REPRESENTATION pcurve contexts
  - FACE_OUTER_BOUND and single-loop FACE_BOUND variants
  - Closed CIRCLE edges (start_vertex == end_vertex) and 1-edge cap loops
  - Presentation metadata (COLOUR_RGB / STYLED_ITEM) alongside geometry

Also writes fixtures/external_analytic/manifest.json with exact closed-form
analytic reference values (volume_mm3, area_mm2, centroid_mm, topology counts).
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Iterable, Sequence

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "fixtures" / "external_analytic"

AP214_SCHEMA = "AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }"
AP242_SCHEMA = "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF"


def fmt(x: float) -> str:
    if abs(x) < 1e-15:
        x = 0.0
    return f"{x:.17E}"


def dot(a: Sequence[float], b: Sequence[float]) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a: Sequence[float], b: Sequence[float]) -> list[float]:
    return [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]


def norm(a: Sequence[float]) -> float:
    return math.sqrt(dot(a, a))


def normalize(a: Sequence[float]) -> list[float]:
    n = norm(a)
    return [c / n for c in a]


def rodrigues_frame(axis: Sequence[float], angle_rad: float) -> tuple[list[float], list[float], list[float]]:
    """Return right-handed orthonormal (x, y, z) columns rotated by angle_rad around axis."""
    k = normalize(axis)
    c = math.cos(angle_rad)
    s = math.sin(angle_rad)

    def rot(v: list[float]) -> list[float]:
        kv = cross(k, v)
        kd = dot(k, v)
        return [v[i] * c + kv[i] * s + k[i] * kd * (1.0 - c) for i in range(3)]

    x = normalize(rot([1.0, 0.0, 0.0]))
    z = normalize(rot([0.0, 0.0, 1.0]))
    y = normalize(cross(z, x))
    x = normalize(cross(y, z))
    return x, y, z


class Frame:
    def __init__(self, origin: Sequence[float], x: Sequence[float], y: Sequence[float], z: Sequence[float]):
        self.origin = list(origin)
        self.x = list(x)
        self.y = list(y)
        self.z = list(z)

    def point(self, local: Sequence[float]) -> list[float]:
        return [
            self.origin[i] + local[0] * self.x[i] + local[1] * self.y[i] + local[2] * self.z[i]
            for i in range(3)
        ]

    def vec(self, local: Sequence[float]) -> list[float]:
        return [
            local[0] * self.x[i] + local[1] * self.y[i] + local[2] * self.z[i]
            for i in range(3)
        ]


class StepWriter:
    def __init__(self, schema: str, filename: str, unit: str = "mm"):
        self.schema = schema
        self.filename = filename
        self.unit = unit
        self.scale_from_mm = 1.0 if unit == "mm" else 1.0 / 25.4
        self.lines: list[str] = []
        self.next_id = 0

        # Context entities matching OCCT STEPCAFControl_Writer structure
        if unit == "mm":
            self.len_unit = self.add("( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) )")
        elif unit == "inch":
            mm_unit = self.add("( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) )")
            dim_exp = self.add("DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.)")
            conv_m = self.add(
                f"( LENGTH_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#{mm_unit}) )"
            )
            self.len_unit = self.add(
                f"( CONVERSION_BASED_UNIT('INCH',#{conv_m}) LENGTH_UNIT() NAMED_UNIT(#{dim_exp}) )"
            )
        else:
            raise ValueError(f"unsupported unit: {unit}")

        self.ang_unit = self.add("( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) )")
        self.sol_unit = self.add("( NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT() )")
        self.uncert = self.add(
            f"UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({fmt(1e-7 * self.scale_from_mm)}),#{self.len_unit},'distance_accuracy_value','confusion accuracy')"
        )
        self.ctx3d = self.add(
            f"( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{self.uncert})) GLOBAL_UNIT_ASSIGNED_CONTEXT((#{self.len_unit},#{self.ang_unit},#{self.sol_unit})) REPRESENTATION_CONTEXT('Context #1','3D Context with UNIT and UNCERTAINTY') )"
        )
        # OCCT 3-component 2D pcurve context
        self.ctx2d = self.add(
            "( GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() REPRESENTATION_CONTEXT('2D SPACE','') )"
        )

    def add(self, body: str) -> int:
        self.next_id += 1
        self.lines.append(f"#{self.next_id}={body};")
        return self.next_id

    def pt3(self, p_mm: Sequence[float]) -> int:
        s = self.scale_from_mm
        return self.add(f"CARTESIAN_POINT('',({fmt(p_mm[0]*s)},{fmt(p_mm[1]*s)},{fmt(p_mm[2]*s)}))")

    def pt2(self, u: float, v: float, scale_u: bool = True, scale_v: bool = True) -> int:
        su = self.scale_from_mm if scale_u else 1.0
        sv = self.scale_from_mm if scale_v else 1.0
        return self.add(f"CARTESIAN_POINT('',({fmt(u*su)},{fmt(v*sv)}))")

    def dir3(self, d: Sequence[float]) -> int:
        u = normalize(d)
        return self.add(f"DIRECTION('',({fmt(u[0])},{fmt(u[1])},{fmt(u[2])}))")

    def dir2(self, d: Sequence[float]) -> int:
        n = math.hypot(d[0], d[1])
        return self.add(f"DIRECTION('',({fmt(d[0]/n)},{fmt(d[1]/n)}))")

    def axis2(self, origin_mm: Sequence[float], z: Sequence[float], x: Sequence[float]) -> int:
        return self.add(f"AXIS2_PLACEMENT_3D('',#{self.pt3(origin_mm)},#{self.dir3(z)},#{self.dir3(x)})")

    def line3(self, origin_mm: Sequence[float], d: Sequence[float]) -> int:
        v = self.add(f"VECTOR('',#{self.dir3(d)},1.)")
        return self.add(f"LINE('',#{self.pt3(origin_mm)},#{v})")

    def pcurve_line(
        self,
        surf_id: int,
        u0: float,
        v0: float,
        du: float,
        dv: float,
        scale_u: bool = True,
        scale_v: bool = True,
    ) -> int:
        su = self.scale_from_mm if scale_u else 1.0
        sv = self.scale_from_mm if scale_v else 1.0
        du_s, dv_s = du * su, dv * sv
        mag = math.hypot(du_s, dv_s)
        p = self.pt2(u0, v0, scale_u=scale_u, scale_v=scale_v)
        d = self.dir2([du_s, dv_s])
        v = self.add(f"VECTOR('',#{d},{fmt(mag)})")
        l2 = self.add(f"LINE('',#{p},#{v})")
        dr = self.add(f"DEFINITIONAL_REPRESENTATION('',(#{l2}),#{self.ctx2d})")
        return self.add(f"PCURVE('',#{surf_id},#{dr})")

    def add_product_and_color(self, solid_id: int, name: str, rgb: tuple[float, float, float]) -> None:
        origin_ax = self.axis2([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
        rep = self.add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('{name}',(#{origin_ax},#{solid_id}),#{self.ctx3d})")
        ac = self.add("APPLICATION_CONTEXT('automotive design')")
        pc = self.add(f"PRODUCT_CONTEXT('',#{ac},'mechanical')")
        pr = self.add(f"PRODUCT('{name}','{name}','',(#{pc}))")
        pf = self.add(f"PRODUCT_DEFINITION_FORMATION('1','',#{pr})")
        dc = self.add(f"PRODUCT_DEFINITION_CONTEXT('part definition',#{ac},'design')")
        pd = self.add(f"PRODUCT_DEFINITION('design','',#{pf},#{dc})")
        pds = self.add(f"PRODUCT_DEFINITION_SHAPE('','',#{pd})")
        self.add(f"SHAPE_DEFINITION_REPRESENTATION(#{pds},#{rep})")
        # External OCCT XDE presentation metadata
        col = self.add(f"COLOUR_RGB('',{fmt(rgb[0])},{fmt(rgb[1])},{fmt(rgb[2])})")
        fasc = self.add(f"FILL_AREA_STYLE_COLOUR('',#{col})")
        fas = self.add(f"FILL_AREA_STYLE('',(#{fasc}))")
        ssfa = self.add(f"SURFACE_STYLE_FILL_AREA(#{fas})")
        sss = self.add(f"SURFACE_SIDE_STYLE('',(#{ssfa}))")
        ssu = self.add(f"SURFACE_STYLE_USAGE(.BOTH.,#{sss})")
        psa = self.add(f"PRESENTATION_STYLE_ASSIGNMENT((#{ssu}))")
        si = self.add(f"STYLED_ITEM('',(#{psa}),#{solid_id})")
        self.add(f"MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',(#{si}),#{self.ctx3d})")

    def finish(self) -> str:
        header = (
            "ISO-10303-21;\n"
            "HEADER;\n"
            "FILE_DESCRIPTION(('Open CASCADE Model (synthetic OCCT-layout analytic fixture)'),'2;1');\n"
            f"FILE_NAME('{self.filename}','2026-12-30T00:00:00',('Author'),(''),'Independent Generator','Independent Generator','');\n"
            f"FILE_SCHEMA(('{self.schema}'));\n"
            "ENDSEC;\n"
            "DATA;\n"
        )
        return header + "\n".join(self.lines) + "\nENDSEC;\nEND-ISO-10303-21;\n"


def generate_box(
    filename: str,
    schema: str,
    unit: str,
    dims_mm: tuple[float, float, float],
    origin_mm: Sequence[float],
    rot_axis: Sequence[float],
    rot_deg: float,
    preferred: str = "PCURVE_S1",
    use_face_bound_only: bool = False,
) -> dict:
    dx, dy, dz = dims_mm
    fx, fy, fz = rodrigues_frame(rot_axis, math.radians(rot_deg))
    frame = Frame(origin_mm, fx, fy, fz)

    # 8 corners in local mm
    local_verts = [
        [0.0, 0.0, 0.0],  # 0
        [dx, 0.0, 0.0],   # 1
        [dx, dy, 0.0],    # 2
        [0.0, dy, 0.0],   # 3
        [0.0, 0.0, dz],   # 4
        [dx, 0.0, dz],    # 5
        [dx, dy, dz],     # 6
        [0.0, dy, dz],    # 7
    ]
    world_verts = [frame.point(p) for p in local_verts]

    # 6 faces: (name, corner indices in outward CCW order, plane_origin_local, plane_z_local, plane_x_local, same_sense)
    # Mix same_sense .T. and .F. just like OCCT MakeBox!
    face_specs = [
        ("bottom", [0, 3, 2, 1], [0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], False),
        ("top",    [4, 5, 6, 7], [0.0, 0.0, dz],  [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], True),
        ("south",  [0, 1, 5, 4], [0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], False),
        ("north",  [3, 7, 6, 2], [0.0, dy, 0.0],  [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], True),
        ("west",   [0, 4, 7, 3], [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], False),
        ("east",   [1, 2, 6, 5], [dx, 0.0, 0.0],  [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], True),
    ]

    w = StepWriter(schema, filename, unit=unit)
    vp_ids = [w.add(f"VERTEX_POINT('',#{w.pt3(p)})") for p in world_verts]

    # Planes and local UV projectors
    plane_ids: list[int] = []
    plane_frames: list[Frame] = []
    for _, _, orig_l, z_l, x_l, _ in face_specs:
        p0 = frame.point(orig_l)
        pz = normalize(frame.vec(z_l))
        px = normalize(frame.vec(x_l))
        py = normalize(cross(pz, px))
        ax = w.axis2(p0, pz, px)
        plane_ids.append(w.add(f"PLANE('',#{ax})"))
        plane_frames.append(Frame(p0, px, py, pz))

    # Build 12 unique undirected edges with their 2 incident faces
    edge_map: dict[tuple[int, int], list[int]] = {}
    for fi, (_, corners, *_rest) in enumerate(face_specs):
        for k in range(4):
            a, b = corners[k], corners[(k + 1) % 4]
            key = (min(a, b), max(a, b))
            edge_map.setdefault(key, []).append(fi)

    edge_curve_ids: dict[tuple[int, int], int] = {}
    for (u, v), inc_faces in sorted(edge_map.items()):
        assert len(inc_faces) == 2
        pa, pb = world_verts[u], world_verts[v]
        d3 = [pb[i] - pa[i] for i in range(3)]
        l3 = w.line3(pa, d3)
        pcurves = []
        for fi in inc_faces:
            pf = plane_frames[fi]
            qa = [dot([pa[i] - pf.origin[i] for i in range(3)], pf.x), dot([pa[i] - pf.origin[i] for i in range(3)], pf.y)]
            qb = [dot([pb[i] - pf.origin[i] for i in range(3)], pf.x), dot([pb[i] - pf.origin[i] for i in range(3)], pf.y)]
            pcurves.append(w.pcurve_line(plane_ids[fi], qa[0], qa[1], qb[0] - qa[0], qb[1] - qa[1]))
        sc = w.add(f"SURFACE_CURVE('',#{l3},(#{pcurves[0]},#{pcurves[1]}),.{preferred}.)")
        ec = w.add(f"EDGE_CURVE('',#{vp_ids[u]},#{vp_ids[v]},#{sc},.T.)")
        edge_curve_ids[(u, v)] = ec

    face_ids: list[int] = []
    for fi, (_, corners, _orig, _z, _x, same_sense) in enumerate(face_specs):
        oes = []
        for k in range(4):
            a, b = corners[k], corners[(k + 1) % 4]
            key = (min(a, b), max(a, b))
            ec = edge_curve_ids[key]
            orient = ".T." if (a, b) == key else ".F."
            oes.append(w.add(f"ORIENTED_EDGE('',*,*,#{ec},{orient})"))
        el = w.add(f"EDGE_LOOP('',({','.join(f'#{i}' for i in oes)}))")
        bound_kind = "FACE_BOUND" if (use_face_bound_only or fi % 2 == 1) else "FACE_OUTER_BOUND"
        fb = w.add(f"{bound_kind}('',#{el},.T.)")
        ss = ".T." if same_sense else ".F."
        face_ids.append(w.add(f"ADVANCED_FACE('',(#{fb}),#{plane_ids[fi]},{ss})"))

    shell_id = w.add(f"CLOSED_SHELL('',({','.join(f'#{i}' for i in face_ids)}))")
    solid_id = w.add(f"MANIFOLD_SOLID_BREP('Box',#{shell_id})")
    w.add_product_and_color(solid_id, "OCCT_Box", (0.75, 0.78, 0.82))

    out_path = OUT_DIR / filename
    out_path.write_text(w.finish(), encoding="utf-8")

    centroid = frame.point([dx * 0.5, dy * 0.5, dz * 0.5])
    return {
        "file": filename,
        "kind": "convex_planar",
        "schema": schema,
        "unit": unit,
        "solid_id": solid_id,
        "vertex_count": 8,
        "edge_count": 12,
        "face_count": 6,
        "euler_characteristic": 2,
        "volume_mm3": dx * dy * dz,
        "area_mm2": 2.0 * (dx * dy + dy * dz + dz * dx),
        "centroid_mm": centroid,
    }


def generate_cylinder(
    filename: str,
    schema: str,
    radius_mm: float,
    height_mm: float,
    origin_mm: Sequence[float],
    rot_axis: Sequence[float],
    rot_deg: float,
) -> dict:
    fx, fy, fz = rodrigues_frame(rot_axis, math.radians(rot_deg))
    frame = Frame(origin_mm, fx, fy, fz)

    w = StepWriter(schema, filename, unit="mm")
    p_bot_seam = frame.point([radius_mm, 0.0, 0.0])
    p_top_seam = frame.point([radius_mm, 0.0, height_mm])
    v_bot = w.add(f"VERTEX_POINT('',#{w.pt3(p_bot_seam)})")
    v_top = w.add(f"VERTEX_POINT('',#{w.pt3(p_top_seam)})")

    # Surfaces
    cyl_ax = w.axis2(frame.origin, frame.z, frame.x)
    cyl_surf = w.add(f"CYLINDRICAL_SURFACE('',#{cyl_ax},{fmt(radius_mm)})")
    bot_ax = w.axis2(frame.origin, frame.z, frame.x)
    bot_plane = w.add(f"PLANE('',#{bot_ax})")
    top_origin = frame.point([0.0, 0.0, height_mm])
    top_ax = w.axis2(top_origin, frame.z, frame.x)
    top_plane = w.add(f"PLANE('',#{top_ax})")

    # Bottom circle (CCW around +Z, closed vertex v_bot -> v_bot)
    c_bot_geom = w.add(f"CIRCLE('',#{bot_ax},{fmt(radius_mm)})")
    pc_bot_cyl = w.pcurve_line(cyl_surf, 0.0, 0.0, 2.0 * math.pi, 0.0, scale_u=False, scale_v=True)
    # 2D circle on bottom plane
    p2_zero = w.pt2(0.0, 0.0)
    d2_x = w.dir2([1.0, 0.0])
    ax2_2d = w.add(f"AXIS2_PLACEMENT_2D('',#{p2_zero},#{d2_x})")
    c2_bot = w.add(f"CIRCLE('',#{ax2_2d},{fmt(radius_mm)})")
    dr_bot = w.add(f"DEFINITIONAL_REPRESENTATION('',(#{c2_bot}),#{w.ctx2d})")
    pc_bot_pl = w.add(f"PCURVE('',#{bot_plane},#{dr_bot})")
    sc_bot = w.add(f"SURFACE_CURVE('',#{c_bot_geom},(#{pc_bot_cyl},#{pc_bot_pl}),.PCURVE_S1.)")
    e_bot = w.add(f"EDGE_CURVE('',#{v_bot},#{v_bot},#{sc_bot},.T.)")

    # Top circle (CCW around +Z, closed vertex v_top -> v_top)
    c_top_geom = w.add(f"CIRCLE('',#{top_ax},{fmt(radius_mm)})")
    pc_top_cyl = w.pcurve_line(cyl_surf, 0.0, height_mm, 2.0 * math.pi, 0.0, scale_u=False, scale_v=True)
    c2_top = w.add(f"CIRCLE('',#{ax2_2d},{fmt(radius_mm)})")
    dr_top = w.add(f"DEFINITIONAL_REPRESENTATION('',(#{c2_top}),#{w.ctx2d})")
    pc_top_pl = w.add(f"PCURVE('',#{top_plane},#{dr_top})")
    sc_top = w.add(f"SURFACE_CURVE('',#{c_top_geom},(#{pc_top_cyl},#{pc_top_pl}),.PCURVE_S1.)")
    e_top = w.add(f"EDGE_CURVE('',#{v_top},#{v_top},#{sc_top},.T.)")

    # Seam edge (v_bot -> v_top) with SEAM_CURVE holding u=0 and u=2*pi pcurves
    l_seam = w.line3(p_bot_seam, frame.z)
    pc_seam_0 = w.pcurve_line(cyl_surf, 0.0, 0.0, 0.0, height_mm, scale_u=False, scale_v=True)
    pc_seam_2pi = w.pcurve_line(cyl_surf, 2.0 * math.pi, 0.0, 0.0, height_mm, scale_u=False, scale_v=True)
    seam_c = w.add(f"SEAM_CURVE('',#{l_seam},(#{pc_seam_0},#{pc_seam_2pi}),.PCURVE_S1.)")
    e_seam = w.add(f"EDGE_CURVE('',#{v_bot},#{v_top},#{seam_c},.T.)")

    # Lateral cylinder face: outward normal = +radial (same_sense = .T.),
    # UV loop CCW: bottom_circle (+u), seam_up (+v at u=2pi), top_circle_rev (-u), seam_down (-v at u=0)
    oe_c1 = w.add(f"ORIENTED_EDGE('',*,*,#{e_bot},.T.)")
    oe_c2 = w.add(f"ORIENTED_EDGE('',*,*,#{e_seam},.T.)")
    oe_c3 = w.add(f"ORIENTED_EDGE('',*,*,#{e_top},.F.)")
    oe_c4 = w.add(f"ORIENTED_EDGE('',*,*,#{e_seam},.F.)")
    el_cyl = w.add(f"EDGE_LOOP('',(#{oe_c1},#{oe_c2},#{oe_c3},#{oe_c4}))")
    fb_cyl = w.add(f"FACE_OUTER_BOUND('',#{el_cyl},.T.)")
    f_cyl = w.add(f"ADVANCED_FACE('',(#{fb_cyl}),#{cyl_surf},.T.)")

    # Bottom cap: outward normal = -Z (same_sense = .F.), circle reversed (.F.)
    oe_bot = w.add(f"ORIENTED_EDGE('',*,*,#{e_bot},.F.)")
    el_bot = w.add(f"EDGE_LOOP('',(#{oe_bot}))")
    fb_bot = w.add(f"FACE_OUTER_BOUND('',#{el_bot},.T.)")
    f_bot = w.add(f"ADVANCED_FACE('',(#{fb_bot}),#{bot_plane},.F.)")

    # Top cap: outward normal = +Z (same_sense = .T.), circle forward (.T.)
    oe_top = w.add(f"ORIENTED_EDGE('',*,*,#{e_top},.T.)")
    el_top = w.add(f"EDGE_LOOP('',(#{oe_top}))")
    fb_top = w.add(f"FACE_OUTER_BOUND('',#{el_top},.T.)")
    f_top = w.add(f"ADVANCED_FACE('',(#{fb_top}),#{top_plane},.T.)")

    shell_id = w.add(f"CLOSED_SHELL('',(#{f_cyl},#{f_bot},#{f_top}))")
    solid_id = w.add(f"MANIFOLD_SOLID_BREP('Cylinder',#{shell_id})")
    w.add_product_and_color(solid_id, "OCCT_Cylinder", (0.20, 0.55, 0.85))

    out_path = OUT_DIR / filename
    out_path.write_text(w.finish(), encoding="utf-8")

    return {
        "file": filename,
        "kind": "cylinder",
        "schema": schema,
        "unit": "mm",
        "solid_id": solid_id,
        "vertex_count": 2,
        "edge_count": 3,
        "face_count": 3,
        "euler_characteristic": 2,
        "volume_mm3": math.pi * radius_mm * radius_mm * height_mm,
        "area_mm2": 2.0 * math.pi * radius_mm * (radius_mm + height_mm),
        "centroid_mm": frame.point([0.0, 0.0, height_mm * 0.5]),
    }


def generate_cone_frustum(
    filename: str,
    schema: str,
    r1_mm: float,
    r2_mm: float,
    height_mm: float,
    origin_mm: Sequence[float],
    rot_axis: Sequence[float],
    rot_deg: float,
) -> dict:
    assert r2_mm > r1_mm > 0.0
    semi_angle = math.atan((r2_mm - r1_mm) / height_mm)
    fx, fy, fz = rodrigues_frame(rot_axis, math.radians(rot_deg))
    frame = Frame(origin_mm, fx, fy, fz)

    w = StepWriter(schema, filename, unit="mm")
    p_bot_seam = frame.point([r1_mm, 0.0, 0.0])
    p_top_seam = frame.point([r2_mm, 0.0, height_mm])
    v_bot = w.add(f"VERTEX_POINT('',#{w.pt3(p_bot_seam)})")
    v_top = w.add(f"VERTEX_POINT('',#{w.pt3(p_top_seam)})")

    cone_ax = w.axis2(frame.origin, frame.z, frame.x)
    cone_surf = w.add(f"CONICAL_SURFACE('',#{cone_ax},{fmt(r1_mm)},{fmt(semi_angle)})")
    bot_ax = w.axis2(frame.origin, frame.z, frame.x)
    bot_plane = w.add(f"PLANE('',#{bot_ax})")
    top_origin = frame.point([0.0, 0.0, height_mm])
    top_ax = w.axis2(top_origin, frame.z, frame.x)
    top_plane = w.add(f"PLANE('',#{top_ax})")

    c_bot = w.add(f"CIRCLE('',#{bot_ax},{fmt(r1_mm)})")
    e_bot = w.add(f"EDGE_CURVE('',#{v_bot},#{v_bot},#{c_bot},.T.)")
    c_top = w.add(f"CIRCLE('',#{top_ax},{fmt(r2_mm)})")
    e_top = w.add(f"EDGE_CURVE('',#{v_top},#{v_top},#{c_top},.T.)")

    gen_dir = [p_top_seam[i] - p_bot_seam[i] for i in range(3)]
    l_seam = w.line3(p_bot_seam, gen_dir)
    # In ISO 10303-42 CONICAL_SURFACE, axial parameter v = z / cos(alpha) (slant) or v = z;
    # Here we emit SEAM_CURVE with direct LINE + two pcurves in (u, z) matching OCCT slant/axial check.
    slant = math.hypot(height_mm, r2_mm - r1_mm)
    pc_seam_0 = w.pcurve_line(cone_surf, 0.0, 0.0, 0.0, slant, scale_u=False, scale_v=True)
    pc_seam_2pi = w.pcurve_line(cone_surf, 2.0 * math.pi, 0.0, 0.0, slant, scale_u=False, scale_v=True)
    seam_c = w.add(f"SEAM_CURVE('',#{l_seam},(#{pc_seam_0},#{pc_seam_2pi}),.CURVE_3D.)")
    e_seam = w.add(f"EDGE_CURVE('',#{v_bot},#{v_top},#{seam_c},.T.)")

    oe_c1 = w.add(f"ORIENTED_EDGE('',*,*,#{e_bot},.T.)")
    oe_c2 = w.add(f"ORIENTED_EDGE('',*,*,#{e_seam},.T.)")
    oe_c3 = w.add(f"ORIENTED_EDGE('',*,*,#{e_top},.F.)")
    oe_c4 = w.add(f"ORIENTED_EDGE('',*,*,#{e_seam},.F.)")
    el_cone = w.add(f"EDGE_LOOP('',(#{oe_c1},#{oe_c2},#{oe_c3},#{oe_c4}))")
    fb_cone = w.add(f"FACE_OUTER_BOUND('',#{el_cone},.T.)")
    f_cone = w.add(f"ADVANCED_FACE('',(#{fb_cone}),#{cone_surf},.T.)")

    oe_bot = w.add(f"ORIENTED_EDGE('',*,*,#{e_bot},.F.)")
    el_bot = w.add(f"EDGE_LOOP('',(#{oe_bot}))")
    fb_bot = w.add(f"FACE_OUTER_BOUND('',#{el_bot},.T.)")
    f_bot = w.add(f"ADVANCED_FACE('',(#{fb_bot}),#{bot_plane},.F.)")

    oe_top = w.add(f"ORIENTED_EDGE('',*,*,#{e_top},.T.)")
    el_top = w.add(f"EDGE_LOOP('',(#{oe_top}))")
    fb_top = w.add(f"FACE_OUTER_BOUND('',#{el_top},.T.)")
    f_top = w.add(f"ADVANCED_FACE('',(#{fb_top}),#{top_plane},.T.)")

    shell_id = w.add(f"CLOSED_SHELL('',(#{f_cone},#{f_bot},#{f_top}))")
    solid_id = w.add(f"MANIFOLD_SOLID_BREP('ConeFrustum',#{shell_id})")
    w.add_product_and_color(solid_id, "OCCT_ConeFrustum", (0.85, 0.55, 0.15))

    out_path = OUT_DIR / filename
    out_path.write_text(w.finish(), encoding="utf-8")

    denom = r1_mm * r1_mm + r1_mm * r2_mm + r2_mm * r2_mm
    vol = (math.pi * height_mm / 3.0) * denom
    area = math.pi * (r1_mm * r1_mm + r2_mm * r2_mm) + math.pi * (r1_mm + r2_mm) * slant
    cz = height_mm * (r1_mm * r1_mm + 2.0 * r1_mm * r2_mm + 3.0 * r2_mm * r2_mm) / (4.0 * denom)
    return {
        "file": filename,
        "kind": "cone_frustum",
        "schema": schema,
        "unit": "mm",
        "solid_id": solid_id,
        "vertex_count": 2,
        "edge_count": 3,
        "face_count": 3,
        "euler_characteristic": 2,
        "volume_mm3": vol,
        "area_mm2": area,
        "centroid_mm": frame.point([0.0, 0.0, cz]),
    }


def generate_pointed_cone(
    filename: str,
    schema: str,
    r_base_mm: float,
    height_mm: float,
    origin_mm: Sequence[float],
    rot_axis: Sequence[float],
    rot_deg: float,
) -> dict:
    # Base circle at z = 0 with radius r_base_mm; apex at z = -height_mm where r = 0.
    semi_angle = math.atan(r_base_mm / height_mm)
    fx, fy, fz = rodrigues_frame(rot_axis, math.radians(rot_deg))
    frame = Frame(origin_mm, fx, fy, fz)

    w = StepWriter(schema, filename, unit="mm")
    p_apex = frame.point([0.0, 0.0, -height_mm])
    p_base = frame.point([r_base_mm, 0.0, 0.0])
    v_apex = w.add(f"VERTEX_POINT('',#{w.pt3(p_apex)})")
    v_base = w.add(f"VERTEX_POINT('',#{w.pt3(p_base)})")

    cone_ax = w.axis2(frame.origin, frame.z, frame.x)
    cone_surf = w.add(f"CONICAL_SURFACE('',#{cone_ax},{fmt(r_base_mm)},{fmt(semi_angle)})")
    base_plane = w.add(f"PLANE('',#{cone_ax})")

    c_base = w.add(f"CIRCLE('',#{cone_ax},{fmt(r_base_mm)})")
    e_base = w.add(f"EDGE_CURVE('',#{v_base},#{v_base},#{c_base},.T.)")
    gen_dir = [p_base[i] - p_apex[i] for i in range(3)]
    l_seam = w.line3(p_apex, gen_dir)
    e_seam = w.add(f"EDGE_CURVE('',#{v_apex},#{v_base},#{l_seam},.T.)")

    # Cone face: outward normal = +radial (same_sense = .T.), loop = [seam_up, base_rev, seam_down]
    oe_1 = w.add(f"ORIENTED_EDGE('',*,*,#{e_seam},.T.)")
    oe_2 = w.add(f"ORIENTED_EDGE('',*,*,#{e_base},.F.)")
    oe_3 = w.add(f"ORIENTED_EDGE('',*,*,#{e_seam},.F.)")
    el_cone = w.add(f"EDGE_LOOP('',(#{oe_1},#{oe_2},#{oe_3}))")
    fb_cone = w.add(f"FACE_OUTER_BOUND('',#{el_cone},.T.)")
    f_cone = w.add(f"ADVANCED_FACE('',(#{fb_cone}),#{cone_surf},.T.)")

    # Base cap at z = 0: outward normal = +Z (same_sense = .T.), circle forward (.T.)
    oe_b = w.add(f"ORIENTED_EDGE('',*,*,#{e_base},.T.)")
    el_b = w.add(f"EDGE_LOOP('',(#{oe_b}))")
    fb_b = w.add(f"FACE_OUTER_BOUND('',#{el_b},.T.)")
    f_b = w.add(f"ADVANCED_FACE('',(#{fb_b}),#{base_plane},.T.)")

    shell_id = w.add(f"CLOSED_SHELL('',(#{f_cone},#{f_b}))")
    solid_id = w.add(f"MANIFOLD_SOLID_BREP('PointedCone',#{shell_id})")
    w.add_product_and_color(solid_id, "OCCT_PointedCone", (0.25, 0.72, 0.45))

    out_path = OUT_DIR / filename
    out_path.write_text(w.finish(), encoding="utf-8")

    slant = math.hypot(height_mm, r_base_mm)
    vol = (math.pi / 3.0) * r_base_mm * r_base_mm * height_mm
    area = math.pi * r_base_mm * (r_base_mm + slant)
    # Centroid is 1/4 height from base toward apex => z = -height_mm / 4
    return {
        "file": filename,
        "kind": "pointed_cone",
        "schema": schema,
        "unit": "mm",
        "solid_id": solid_id,
        "vertex_count": 2,
        "edge_count": 2,
        "face_count": 2,
        "euler_characteristic": 2,
        "volume_mm3": vol,
        "area_mm2": area,
        "centroid_mm": frame.point([0.0, 0.0, -height_mm * 0.25]),
    }


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    records = [
        generate_box(
            "occt_box_ap214_mm.stp",
            AP214_SCHEMA,
            "mm",
            (120.0, 80.0, 50.0),
            [25.0, -15.0, 10.0],
            [1.0, 2.0, 3.0],
            30.0,
            preferred="PCURVE_S1",
            use_face_bound_only=False,
        ),
        generate_box(
            "occt_box_ap242_inch.stp",
            AP242_SCHEMA,
            "inch",
            (4.0 * 25.4, 3.0 * 25.4, 2.0 * 25.4),
            [25.4, 50.8, 12.7],
            [0.0, 1.0, 2.0],
            22.5,
            preferred="PCURVE_S2",
            use_face_bound_only=True,
        ),
        generate_cylinder(
            "occt_cylinder_ap214_mm.stp",
            AP214_SCHEMA,
            35.0,
            90.0,
            [10.0, -20.0, 5.0],
            [0.0, 1.0, 1.0],
            40.0,
        ),
        generate_cone_frustum(
            "occt_cone_frustum_ap242_mm.stp",
            AP242_SCHEMA,
            15.0,
            40.0,
            75.0,
            [-30.0, 12.0, 8.0],
            [2.0, -1.0, 1.0],
            35.0,
        ),
        generate_pointed_cone(
            "occt_cone_apex_ap242_mm.stp",
            AP242_SCHEMA,
            30.0,
            60.0,
            [5.0, 18.0, 40.0],
            [1.0, 1.0, -1.0],
            28.0,
        ),
    ]
    manifest = {
        "generator": "tools/generate_external_analytic_step.py",
        "preliminary_note": "Independent analytic OCCT-layout STEP fixtures (no local OCCT runtime installed)",
        "fixtures": records,
    }
    (OUT_DIR / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Generated {len(records)} external analytic STEP fixtures in {OUT_DIR}")


if __name__ == "__main__":
    main()
