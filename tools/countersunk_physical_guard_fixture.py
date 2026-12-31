#!/usr/bin/env python3
"""Verify exact source guard mutations and independent physical residuals.

Standard library only. The provider source is a genuine OCCT AP214-mm
60x40x20 plate, center(30,20), countersink R10/r5/depth5, top entry.
The canonical source is its verified analytic Witness X re-export.
"""
import hashlib
import json
from decimal import Decimal, localcontext
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent / "fixtures/external_analytic_actual/countersunk_source_adversaries"

def replace_unique(s, replacements):
    for old, new in replacements.items():
        assert s.count(old) == 1, old
        s = s.replace(old, new)
    return s

def main():
    p = (ROOT / "provider_identity_top.stp").read_text()
    c = (ROOT / "canonical_identity_top.stp").read_text()
    lever = replace_unique(p, {
        "#391 = CARTESIAN_POINT('',(30.,20.,-2.));": "#391 = CARTESIAN_POINT('',(30.,20.,-10000000.0));",
        "#392 = DIRECTION('',(0.,0.,1.));": "#392 = DIRECTION('',(5.00000000000000031E-10,0.,1.));",
        "#396 = CARTESIAN_POINT('',(0.,2.));": "#396 = CARTESIAN_POINT('',(0.,1.00000000000000019E+07));",
        "#452 = CARTESIAN_POINT('',(0.,17.));": "#452 = CARTESIAN_POINT('',(0.,1.00000150000000019E+07));",
    })
    valid = replace_unique(p, {
        "#391 = CARTESIAN_POINT('',(30.,20.,-2.));": "#391 = CARTESIAN_POINT('',(30.,20.,-10000000.));",
        "#396 = CARTESIAN_POINT('',(0.,2.));": "#396 = CARTESIAN_POINT('',(0.,10000000.));",
        "#452 = CARTESIAN_POINT('',(0.,17.));": "#452 = CARTESIAN_POINT('',(0.,10000015.));",
    })
    cap = replace_unique(c, {
        "#169=DIRECTION('',(0.00000000000000000E0,0.00000000000000000E0,1.00000000000000000E0));":
            "#169=DIRECTION('',(0.,5.0E-8,1.));",
    })
    for name, expected in [
        ("bad_axis_lever.stp", lever), ("valid_remote_axis.stp", valid), ("bad_cap_plane.stp", cap)
    ]:
        assert (ROOT / name).read_bytes() == expected.encode(), name
    with localcontext() as ctx:
        ctx.prec = 60
        e = Decimal("5.00000000000000031E-10")
        n = (1 + e * e).sqrt()
        center_gap = Decimal("1e7") * e / n
        radial_gap = Decimal(5) - (Decimal(5) - Decimal("1e7") * e) / n
        t = Decimal("5e-8")
        plane_gap = Decimal(40) * t / (1 + t * t).sqrt()
        assert center_gap > Decimal("0.001")
        assert radial_gap > Decimal("0.001")
        assert plane_gap > Decimal("0.000001")
        result = {
            "axis_center_gap_mm": str(center_gap),
            "actual_seam_radial_gap_mm": str(radial_gap),
            "actual_outer_vertex_plane_gap_mm": str(plane_gap),
            "valid_remote_axis_gap_mm": "0",
            "source_sha256": {
                p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                for p in sorted(ROOT.glob("*.stp"))
            },
        }
    print(json.dumps(result, indent=2))

if __name__ == "__main__":
    main()
