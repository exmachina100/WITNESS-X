"""Exact audit of clearance certificates for rotated rectangular volumes.

  oriented_space_reference.py DUMP.json [DUMP.json ...]

Works from retained binary64 dumps with standard library Fractions and shares
no kernel code. Subdivision and planes come from `negative_space_reference.py`.
For every case:

- frame: the stored axes are exactly perpendicular.
- lower: the surface is mapped exactly to coordinates along the axes, and the
  reference proves by its own subdivision that no point of it is nearer than
  the native lower bound.
- upper: the surface point that the kernel names is not farther than the
  native upper bound. This is measured in the world, by the point of the
  volume that is nearest to it, and not in the frame.
- verdict: follows from these numbers and the unchanged 1e-8 mm gate.
- world_box_near: an exact surface point is nearer than required to the
  axis-aligned box around the volume, which would be a false refusal if the
  verdict is clear.

An irrational inverse length is bounded by an exact rational lower value.
Exact squared comparisons verify the enclosure. The contracted coordinate
map can only decrease signed distance, so its lower proof is conservative
at any finite scale. Interior witness upper bounds use exact squared
inequalities with the original axes. Outside, an explicitly proved feasible
world point of the box gives a squared Euclidean upper bound. The original
1e-40 mm reference reserve is retained as an extra conservative margin, not
used as an estimate of absolute rounding error.
"""
import argparse
import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import negative_space_reference as base  # noqa: E402

BITS = 220
RESERVE = F(1, 10**40)
COMPONENT = [F(1e-100), F(1e100)]
WEIGHT_MIN = F(1e-12)
MAX_CELLS = 4096


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def inverse_length(a):
    """Inverse length and whether it is exact."""
    q = dot(a, a)
    n, d = math.isqrt(q.numerator), math.isqrt(q.denominator)
    if n * n == q.numerator and d * d == q.denominator:
        return F(d, n), True
    # 1/sqrt(q), scaled so that the integer root has more than BITS bits.
    size = max(0, q.numerator.bit_length() - q.denominator.bit_length()) // 2 + BITS
    return F(math.isqrt((q.denominator << 2 * size) // q.numerator), 1 << size), False


def admitted_surface(case):
    """Check the exact stored native source shape; no refit or normalization."""
    source = case["surface"]
    counts, cells = [], []
    for degree, knots in ((source["pu"], source["ku"]), (source["pv"], source["kv"])):
        if type(degree) is not int or not 1 <= degree <= 12:
            return False
        k = [base.num(v) for v in knots]
        count = len(k) - degree - 1
        if not degree + 1 <= count <= 256 or any(a > b for a, b in zip(k, k[1:])):
            return False
        start, end = k[degree], k[count]
        if (start >= end or not math.isfinite(float(end - start))
                or any(v != start for v in k[:degree + 1])
                or any(v != end for v in k[count:])):
            return False
        previous, multiplicity = start, 0
        for v in k[degree + 1:count]:
            multiplicity = multiplicity + 1 if v == previous else 1
            if not start < v < end or multiplicity > degree:
                return False
            previous = v
        counts.append(count)
        cells.append(len(base.intervals(k)))
    count = counts[0] * counts[1]
    weights = [base.num(x) for x in source["weights"]]
    poles = [base.num(x) for x in source["poles"]]
    return (cells[0] * cells[1] <= MAX_CELLS
            and len(poles) == 3 * count and len(weights) == count
            and max(weights) == 1 and all(WEIGHT_MIN <= w <= 1 for w in weights))


def load(case):
    s = base.load({**case, "box": case["center"] + case["center"]})
    center = [base.num(x) for x in case["center"]]
    half = [base.num(x) for x in case["half"]]
    axes = [base.num(x) for x in case["axes"]]
    if len(axes) != 9 or len(center) != 3 or len(half) != 3:
        return s, center, [], half, False
    axes = [axes[i : i + 3] for i in (0, 3, 6)]
    frame = (all(x == 0 or COMPONENT[0] <= abs(x) <= COMPONENT[1]
                 for a in axes for x in a)
             and all(dot(axes[i], axes[j]) == 0 for i, j in ((0, 1), (0, 2), (1, 2)))
             and all(any(a) for a in axes))
    return s, center, axes, half, frame and min(half) > 0


def local(s, center, unit, half):
    """The surface in the frame of the volume."""
    h = []
    for p in s["h"]:
        q = [p[k] - center[k] * p[3] for k in range(3)]
        h.append([dot(e, q) for e in unit] + [p[3]])
    return {**s, "h": h, "lo": [-x for x in half], "hi": list(half)}


def not_farther(p, center, axes, unit, half, upper):
    """Exact signed upper for inside; proved feasible world point outside."""
    r = [x - c for x, c in zip(p, center)]
    projections = [dot(a, r) for a in axes]
    norm_squared = [dot(a, a) for a in axes]
    # True classification must not depend on a contracted irrational frame.
    if all(d * d <= h * h * q for d, h, q in zip(projections, half, norm_squared)):
        # d_abs/sqrt(q) - h <= upper exactly, including face contact.
        return all(h + upper >= 0 and d * d <= (h + upper)**2 * q
                   for d, h, q in zip(projections, half, norm_squared))
    if upper < 0:
        return False
    # A rational world point, not necessarily the closest one. Even when
    # approximate local coordinates appear inside, check exact feasibility.
    y = [dot(e, r) for e in unit]
    t = [min(max(a, -h), h) for a, h in zip(y, half)]
    x = [center[k] + sum(t[i] * unit[i][k] for i in range(3)) for k in range(3)]
    displacement = [v - c for v, c in zip(x, center)]
    if not all(dot(a, displacement)**2 <= h*h*q
               for a, h, q in zip(axes, half, norm_squared)):
        return False
    return sum((a - b)**2 for a, b in zip(p, x)) <= upper * upper


def source_point(s, near):
    """Only a point of a real closed native knot cell is a witness."""
    span = near["span"]
    f = [base.num(x) for x in near["fraction"]]
    if (len(span) != 2 or len(f) != 2
            or any(type(i) is not int or not 0 <= i < len(base.intervals(k))
                   for i, k in zip(span, s["knots"]))
            or any(not 0 <= x <= 1 for x in f)):
        return None
    return base.point(s, span, f)


def audit(case):
    # Invalid or unadmitted data are never a certificate.
    try:
        return audit_valid_input(case)
    except (ValueError, OverflowError, ZeroDivisionError, IndexError, KeyError, TypeError):
        return {"case": case.get("name"), "frame": False, "ok": False}


def audit_valid_input(case):
    s, center, axes, half, frame = load(case)
    required, lower, margin = (base.num(case[k][0]) for k in ("required", "lower", "margin"))
    near = case["nearest"]
    upper = base.num(near["upper"][0])
    if not frame:
        return {"case": case["name"], "frame": False, "ok": False}
    if not admitted_surface(case) or required < 0:
        return {"case": case["name"], "frame": True, "ok": False}
    scale = [inverse_length(a) for a in axes]
    # Verify the inverse bounds with exact squares. Each contracted axis
    # coordinate has smaller absolute magnitude; the centered rectangular
    # signed distance is monotone in those magnitudes.
    tiny = F(1, 2**200)
    if not all(r > 0 and r*r*dot(a, a) <= 1 <= (r*(1+tiny))**2*dot(a, a)
               for a, (r, _) in zip(axes, scale)):
        return {"case": case["name"], "frame": True, "ok": False}
    exact = all(e for _, e in scale)
    reserve = F(0) if exact else RESERVE
    unit = [[x * r for x in a] for a, (r, _) in zip(axes, scale)]
    used = base.whole(local(s, center, unit, half), lower + reserve)
    p = source_point(s, near)
    reached = p is not None and not_farther(p, center, axes, unit, half, upper - reserve)
    regular = base.normals(s)
    clear = lower > required + base.GATE
    follows = {
        "clear": clear and regular,
        "singular": clear and not regular,
        "breach": upper < required,
        "unresolved": not clear and upper >= required,
    }[case["verdict"]] and margin <= lower - required
    # A contracted world AABB is contained in the true world AABB, so
    # a near station here is also near the actual axis-aligned enclosure.
    size = [sum(h * abs(e[k]) for h, e in zip(half, unit)) for k in range(3)]
    world = {**s, "lo": [c - x for c, x in zip(center, size)], "hi": [c + x for c, x in zip(center, size)]}
    return {
        "case": case["name"],
        "frame": True,
        "rational_lengths": exact,
        "verdict": case["verdict"],
        "required_mm": float(required),
        "native_lower_mm": float(lower),
        "native_upper_mm": float(upper),
        "native_cells": case["cells"],
        "reference_cells": used,
        "lower_proved": used is not None,
        "upper_reached": reached,
        "verdict_follows": follows,
        "corner_normals": regular,
        "world_box_near": base.stations(world, required, 16) > 0,
        "ok": used is not None and reached and follows,
    }


def report(cases):
    out = [audit(c) for c in cases]
    return {"schema": 1, "ok": bool(out) and all(c["ok"] for c in out), "cases": out}


def main():
    a = argparse.ArgumentParser()
    a.add_argument("dumps", nargs="+")
    cases = [c for p in a.parse_args().dumps for c in json.loads(Path(p).read_text())]
    out = report(cases)
    json.dump(out, sys.stdout, indent=1)
    print()
    return 0 if out["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
