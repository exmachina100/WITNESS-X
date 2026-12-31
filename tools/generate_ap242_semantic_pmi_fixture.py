#!/usr/bin/env python3
"""Independent lawful AP242 semantic PMI plate/bracket STEP fixture generator.

Generates fixtures/semantic_pmi/ap242_plate_pmi_mm.stp:
  - Exact 120 mm x 80 mm x 20 mm planar solid plate (6F / 12E / 8V)
  - Explicit AP242 product chain (PRODUCT -> PRODUCT_DEFINITION_SHAPE ->
    SHAPE_DEFINITION_REPRESENTATION -> ADVANCED_BREP_SHAPE_REPRESENTATION)
  - Explicit SHAPE_ASPECT + GEOMETRIC_ITEM_SPECIFIC_USAGE attached to exact
    ADVANCED_FACE and EDGE_CURVE entity IDs
  - DIMENSIONAL_LOCATION ('plate_thickness', 20.0 mm +/- 0.05 mm) between
    bottom and top faces
  - DIMENSIONAL_SIZE ('plate_length', 120.0 mm +/- 0.10 mm) on front-bottom edge
  - DIMENSIONAL_LOCATION ('orthogonality_angle', pi/2 rad +/- 0.002 rad)
    between bottom and front faces (validates PLANE_ANGLE_MEASURE)
  - FLATNESS_TOLERANCE ('top_face_flatness', 0.02 mm) on top face

Also writes fixtures/semantic_pmi/manifest.json with exact analytic targets and SHA-256.
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "fixtures" / "semantic_pmi"


def fmt(x: float) -> str:
    if abs(x) < 1e-15:
        x = 0.0
    return f"{x:.17E}"


class Writer:
    def __init__(self) -> None:
        self.lines: list[str] = []
        self.next_id = 0

    def add(self, body: str) -> int:
        self.next_id += 1
        self.lines.append(f"#{self.next_id}={body};")
        return self.next_id

    def pt3(self, p: tuple[float, float, float]) -> int:
        return self.add(f"CARTESIAN_POINT('',({fmt(p[0])},{fmt(p[1])},{fmt(p[2])}))")

    def dir3(self, d: tuple[float, float, float]) -> int:
        n = math.sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2])
        return self.add(f"DIRECTION('',({fmt(d[0]/n)},{fmt(d[1]/n)},{fmt(d[2]/n)}))")

    def axis2(
        self,
        origin: tuple[float, float, float],
        z: tuple[float, float, float],
        x: tuple[float, float, float],
    ) -> int:
        return self.add(f"AXIS2_PLACEMENT_3D('',#{self.pt3(origin)},#{self.dir3(z)},#{self.dir3(x)})")

    def line3(self, a: tuple[float, float, float], b: tuple[float, float, float]) -> int:
        d = (b[0] - a[0], b[1] - a[1], b[2] - a[2])
        v = self.add(f"VECTOR('',#{self.dir3(d)},1.)")
        return self.add(f"LINE('',#{self.pt3(a)},#{v})")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    dx, dy, dz = 120.0, 80.0, 20.0
    w = Writer()

    # Units & 3D context
    u_len = w.add("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))")
    u_ang = w.add("(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))")
    u_sol = w.add("(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT())")
    ctx3d = w.add(
        f"(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#{u_len},#{u_ang},#{u_sol})) REPRESENTATION_CONTEXT('Context #1','3D Context'))"
    )

    verts = [
        (0.0, 0.0, 0.0),   # 0
        (dx, 0.0, 0.0),    # 1
        (dx, dy, 0.0),     # 2
        (0.0, dy, 0.0),    # 3
        (0.0, 0.0, dz),    # 4
        (dx, 0.0, dz),     # 5
        (dx, dy, dz),      # 6
        (0.0, dy, dz),     # 7
    ]
    vp = [w.add(f"VERTEX_POINT('',#{w.pt3(p)})") for p in verts]

    # Outward CCW corner lists & outward plane frames
    face_specs = [
        ("bottom", [0, 3, 2, 1], (0.0, 0.0, 0.0), (0.0, 0.0, -1.0), (1.0, 0.0, 0.0)),
        ("top",    [4, 5, 6, 7], (0.0, 0.0, dz),  (0.0, 0.0, 1.0),  (1.0, 0.0, 0.0)),
        ("front",  [0, 1, 5, 4], (0.0, 0.0, 0.0), (0.0, -1.0, 0.0), (1.0, 0.0, 0.0)),
        ("back",   [3, 7, 6, 2], (0.0, dy, 0.0),  (0.0, 1.0, 0.0),  (-1.0, 0.0, 0.0)),
        ("left",   [0, 4, 7, 3], (0.0, 0.0, 0.0), (-1.0, 0.0, 0.0), (0.0, 0.0, 1.0)),
        ("right",  [1, 2, 6, 5], (dx, 0.0, 0.0),  (1.0, 0.0, 0.0),  (0.0, 1.0, 0.0)),
    ]

    edge_ids: dict[tuple[int, int], int] = {}
    for _, corners, *_ in face_specs:
        for k in range(4):
            a, b = corners[k], corners[(k + 1) % 4]
            key = (min(a, b), max(a, b))
            if key not in edge_ids:
                l3 = w.line3(verts[key[0]], verts[key[1]])
                edge_ids[key] = w.add(f"EDGE_CURVE('',#{vp[key[0]]},#{vp[key[1]]},#{l3},.T.)")

    face_ids: dict[str, int] = {}
    for fname, corners, orig, nz, nx in face_specs:
        pl = w.add(f"PLANE('{fname}',#{w.axis2(orig, nz, nx)})")
        oes = []
        for k in range(4):
            a, b = corners[k], corners[(k + 1) % 4]
            key = (min(a, b), max(a, b))
            ori = ".T." if (a, b) == key else ".F."
            oes.append(w.add(f"ORIENTED_EDGE('',*,*,#{edge_ids[key]},{ori})"))
        el = w.add(f"EDGE_LOOP('',({','.join(f'#{i}' for i in oes)}))")
        fb = w.add(f"FACE_OUTER_BOUND('',#{el},.T.)")
        face_ids[fname] = w.add(f"ADVANCED_FACE('{fname}',(#{fb}),#{pl},.T.)")

    shell_id = w.add(f"CLOSED_SHELL('plate_shell',({','.join(f'#{face_ids[n]}' for n, *_ in face_specs)}))")
    solid_id = w.add(f"MANIFOLD_SOLID_BREP('plate_solid',#{shell_id})")
    rep_id = w.add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('PLATE_BRACKET',(#{solid_id}),#{ctx3d})")

    ac = w.add("APPLICATION_CONTEXT('managed model based 3d engineering')")
    pc = w.add(f"PRODUCT_CONTEXT('',#{ac},'mechanical')")
    pr = w.add(f"PRODUCT('WX-PLATE-PMI','Datum Plate Bracket','',(#{pc}))")
    pf = w.add(f"PRODUCT_DEFINITION_FORMATION('1','',#{pr})")
    dc = w.add(f"PRODUCT_DEFINITION_CONTEXT('part definition',#{ac},'design')")
    pd = w.add(f"PRODUCT_DEFINITION('design','',#{pf},#{dc})")
    pds = w.add(f"PRODUCT_DEFINITION_SHAPE('','',#{pd})")
    w.add(f"SHAPE_DEFINITION_REPRESENTATION(#{pds},#{rep_id})")

    # --- Semantic PMI (ISO 10303-242) ---
    bottom_fid = face_ids["bottom"]
    top_fid = face_ids["top"]
    front_fid = face_ids["front"]
    length_eid = edge_ids[(0, 1)]

    sa_bottom = w.add(f"SHAPE_ASPECT('SA_BOTTOM_FACE','Bottom datum face',#{pds},.T.)")
    w.add(f"GEOMETRIC_ITEM_SPECIFIC_USAGE('','Bottom face link',#{sa_bottom},#{rep_id},#{bottom_fid})")
    sa_top = w.add(f"SHAPE_ASPECT('SA_TOP_FACE','Top planar face',#{pds},.T.)")
    w.add(f"GEOMETRIC_ITEM_SPECIFIC_USAGE('','Top face link',#{sa_top},#{rep_id},#{top_fid})")
    sa_front = w.add(f"SHAPE_ASPECT('SA_FRONT_FACE','Front planar face',#{pds},.T.)")
    w.add(f"GEOMETRIC_ITEM_SPECIFIC_USAGE('','Front face link',#{sa_front},#{rep_id},#{front_fid})")
    sa_len_edge = w.add(f"SHAPE_ASPECT('SA_LENGTH_EDGE','Front bottom edge',#{pds},.T.)")
    w.add(f"GEOMETRIC_ITEM_SPECIFIC_USAGE('','Length edge link',#{sa_len_edge},#{rep_id},#{length_eid})")

    # 1. DIMENSIONAL_LOCATION: plate_thickness = 20.0 mm [-0.05, +0.05]
    dim_thick = w.add(f"DIMENSIONAL_LOCATION('plate_thickness','Overall plate thickness',#{sa_bottom},#{sa_top})")
    m_thick = w.add(
        f"(LENGTH_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT(LENGTH_MEASURE({fmt(dz)}),#{u_len}) MEASURE_REPRESENTATION_ITEM() REPRESENTATION_ITEM('nominal value'))"
    )
    sdr_thick = w.add(f"SHAPE_DIMENSION_REPRESENTATION('plate_thickness',(#{m_thick}),#{ctx3d})")
    w.add(f"DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#{dim_thick},#{sdr_thick})")
    t_thick_lo = w.add(f"(LENGTH_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT(LENGTH_MEASURE({fmt(-0.05)}),#{u_len}))")
    t_thick_hi = w.add(f"(LENGTH_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT(LENGTH_MEASURE({fmt(0.05)}),#{u_len}))")
    tv_thick = w.add(f"TOLERANCE_VALUE(#{t_thick_lo},#{t_thick_hi})")
    w.add(f"PLUS_MINUS_TOLERANCE(#{tv_thick},#{dim_thick})")

    # 2. DIMENSIONAL_SIZE: plate_length = 120.0 mm [-0.10, +0.10]
    dim_len = w.add(f"DIMENSIONAL_SIZE(#{sa_len_edge},'plate_length')")
    m_len = w.add(
        f"(LENGTH_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT(LENGTH_MEASURE({fmt(dx)}),#{u_len}) MEASURE_REPRESENTATION_ITEM() REPRESENTATION_ITEM('nominal value'))"
    )
    sdr_len = w.add(f"SHAPE_DIMENSION_REPRESENTATION('plate_length',(#{m_len}),#{ctx3d})")
    w.add(f"DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#{dim_len},#{sdr_len})")
    t_len_lo = w.add(f"(LENGTH_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT(LENGTH_MEASURE({fmt(-0.10)}),#{u_len}))")
    t_len_hi = w.add(f"(LENGTH_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT(LENGTH_MEASURE({fmt(0.10)}),#{u_len}))")
    tv_len = w.add(f"TOLERANCE_VALUE(#{t_len_lo},#{t_len_hi})")
    w.add(f"PLUS_MINUS_TOLERANCE(#{tv_len},#{dim_len})")

    # 3. DIMENSIONAL_LOCATION (angular): orthogonality_angle = pi/2 rad [-0.002, +0.002]
    dim_ang = w.add(f"DIMENSIONAL_LOCATION('orthogonality_angle','Bottom-to-front angle',#{sa_bottom},#{sa_front})")
    m_ang = w.add(
        f"(MEASURE_REPRESENTATION_ITEM() MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE({fmt(math.pi / 2.0)}),#{u_ang}) PLANE_ANGLE_MEASURE_WITH_UNIT() REPRESENTATION_ITEM('nominal value'))"
    )
    sdr_ang = w.add(f"SHAPE_DIMENSION_REPRESENTATION('orthogonality_angle',(#{m_ang}),#{ctx3d})")
    w.add(f"DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#{dim_ang},#{sdr_ang})")
    t_ang_lo = w.add(f"(MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE({fmt(-0.002)}),#{u_ang}) PLANE_ANGLE_MEASURE_WITH_UNIT())")
    t_ang_hi = w.add(f"(MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE({fmt(0.002)}),#{u_ang}) PLANE_ANGLE_MEASURE_WITH_UNIT())")
    tv_ang = w.add(f"TOLERANCE_VALUE(#{t_ang_lo},#{t_ang_hi})")
    w.add(f"PLUS_MINUS_TOLERANCE(#{tv_ang},#{dim_ang})")

    # 4. FLATNESS_TOLERANCE: top_face_flatness = 0.02 mm on SA_TOP_FACE
    m_flat = w.add(f"(LENGTH_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT(LENGTH_MEASURE({fmt(0.02)}),#{u_len}))")
    gt_flat = w.add(f"FLATNESS_TOLERANCE('top_face_flatness','Top mounting face flatness',#{m_flat},#{sa_top})")

    header = (
        "ISO-10303-21;\n"
        "HEADER;\n"
        "FILE_DESCRIPTION(('Witness X independent AP242 semantic PMI plate fixture'),'2;1');\n"
        "FILE_NAME('ap242_plate_pmi_mm.stp','2026-12-30T00:00:00',('Author'),(''),'Independent Generator','Independent Generator','');\n"
        "FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));\n"
        "ENDSEC;\n"
        "DATA;\n"
    )
    content = header + "\n".join(w.lines) + "\nENDSEC;\nEND-ISO-10303-21;\n"
    out_path = OUT_DIR / "ap242_plate_pmi_mm.stp"
    out_path.write_text(content, encoding="utf-8")
    digest = hashlib.sha256(content.encode("utf-8")).hexdigest()

    manifest = {
        "generator": "tools/generate_ap242_semantic_pmi_fixture.py",
        "file": "ap242_plate_pmi_mm.stp",
        "sha256": digest,
        "solid_id": solid_id,
        "shell_id": shell_id,
        "representation_id": rep_id,
        "faces": face_ids,
        "length_edge_id": length_eid,
        "shape_aspects": {
            "SA_BOTTOM_FACE": sa_bottom,
            "SA_TOP_FACE": sa_top,
            "SA_FRONT_FACE": sa_front,
            "SA_LENGTH_EDGE": sa_len_edge,
        },
        "dimensions": {
            "plate_thickness": {"id": dim_thick, "nominal_mm": dz, "lower_mm": -0.05, "upper_mm": 0.05},
            "plate_length": {"id": dim_len, "nominal_mm": dx, "lower_mm": -0.10, "upper_mm": 0.10},
            "orthogonality_angle": {"id": dim_ang, "nominal_rad": math.pi / 2.0, "lower_rad": -0.002, "upper_rad": 0.002},
        },
        "geometric_tolerances": {
            "top_face_flatness": {"id": gt_flat, "magnitude_mm": 0.02, "aspect_id": sa_top},
        },
    }
    (OUT_DIR / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Generated {out_path} (sha256={digest})")


if __name__ == "__main__":
    main()
