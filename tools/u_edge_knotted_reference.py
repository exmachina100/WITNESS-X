"""Exact audit of knotted sides on U edges, from retained binary64 dumps.

Segments and interior lines use `curved_trim_transition_reference`, and the
four protected boundaries the whole-domain rational certificate of
`x55_protected_rail_reference`. All arithmetic is in Fractions.
"""
import argparse
import json
import sys
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import curved_trim_transition_reference as ref  # noqa: E402
import x55_protected_rail_reference as rail  # noqa: E402


def fractions(knots):
    """Exact edge fractions. Boundaries are compared at equal fractions."""
    lo, hi = knots[0], knots[-1]
    return [(k - lo) / (hi - lo) for k in knots]


def rails(case):
    """Certify all four boundaries over their whole length."""
    sides = []
    for s in (case["candidate"], case["surface"]):
        points = [s["P"][i : i + 3] for i in range(0, len(s["P"]), 3)]
        sides.append(
            {"degree": [s["pu"], s["pv"]], "knots": [fractions(s["U"]), fractions(s["V"])], "poles": points, "weights": s["W"]}
        )
    found = {n: rail.bound(*sides, i) for i, n in enumerate(["UMin", "UMax", "VMin", "VMax"])}
    native = F(case["rail_mm"])
    ok = native <= rail.T and all(
        r["status"] == "certified_below_gate" and F(r["lower_squared"]) <= native**2
        for r in found.values()
    )
    return {
        "case": case["name"],
        "native_bound_mm": case["rail_mm"],
        "exact_upper_mm": {n: r.get("upper_mm") for n, r in found.items()},
        "ok": ok,
    }


def audit(case, points):
    """Load one case and return its segment, line and rail records."""
    for s in [case["surface"], case["candidate"]] + [e["support"] for e in case["edges"]]:
        ref.load(s)
    return (
        [{"edge": e.get("edge", "V"), **ref.audit(case, e, points)} for e in case["edges"]],
        [ref.audit_line(case, n, 16) for n in case["lines"]],
        rails(case),
    )


def main():
    a = argparse.ArgumentParser()
    a.add_argument("--points", type=int, default=64)
    a.add_argument("dumps", nargs="+")
    a = a.parse_args()
    edges, lines, sides = [], [], []
    for path in a.dumps:
        for case in json.loads(Path(path).read_text()):
            x, y, z = audit(case, a.points)
            edges, lines = edges + x, lines + y
            sides.append(z)
    ok = bool(edges) and all(e["bounds_dominate"] for e in edges)
    ok = ok and all(n["derivatives_equal"] for n in lines) and all(r["ok"] for r in sides)
    json.dump({"schema": 1, "ok": ok, "edges": edges, "lines": lines, "rails": sides}, sys.stdout, indent=1)
    print()
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
