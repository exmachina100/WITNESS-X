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

A length of an axis can be irrational. Its inverse is then replaced by a
rational value with a relative error below 2^-200, and every comparison keeps
a reserve of 1e-40 mm, far above the effect of that error on coordinates below
1e12 mm. Rational lengths are exact and need no reserve.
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


def load(case):
    s = base.load({**case, "box": case["center"] + case["center"]})
    center = [base.num(x) for x in case["center"]]
    half = [base.num(x) for x in case["half"]]
    axes = [base.num(x) for x in case["axes"]]
    axes = [axes[i : i + 3] for i in (0, 3, 6)]
    frame = all(dot(axes[i], axes[j]) == 0 for i, j in ((0, 1), (0, 2), (1, 2))) and all(any(a) for a in axes)
    return s, center, axes, half, frame and min(half) > 0


def local(s, center, unit, half):
    """The surface in the frame of the volume."""
    h = []
    for p in s["h"]:
        q = [p[k] - center[k] * p[3] for k in range(3)]
        h.append([dot(e, q) for e in unit] + [p[3]])
    return {**s, "h": h, "lo": [-x for x in half], "hi": list(half)}


def not_farther(p, center, unit, half, upper):
    """Is a world point at most `upper` from the volume, in the world?"""
    r = [x - c for x, c in zip(p, center)]
    y = [dot(e, r) for e in unit]
    t = [min(max(a, -h), h) for a, h in zip(y, half)]
    if t == y:
        return max(abs(a) - h for a, h in zip(y, half)) <= upper
    x = [center[k] + sum(t[i] * unit[i][k] for i in range(3)) for k in range(3)]
    return upper >= 0 and sum((a - b) ** 2 for a, b in zip(p, x)) <= upper * upper


def audit(case):
    s, center, axes, half, frame = load(case)
    required, lower, margin = (base.num(case[k][0]) for k in ("required", "lower", "margin"))
    near = case["nearest"]
    upper = base.num(near["upper"][0])
    if not frame:
        return {"case": case["name"], "frame": False, "ok": False}
    scale = [inverse_length(a) for a in axes]
    exact = all(e for _, e in scale)
    reserve = F(0) if exact else RESERVE
    unit = [[x * r for x in a] for a, (r, _) in zip(axes, scale)]
    used = base.whole(local(s, center, unit, half), lower + reserve)
    p = base.point(s, near["span"], [base.num(x) for x in near["fraction"]])
    reached = not_farther(p, center, unit, half, upper - reserve)
    regular = base.normals(s)
    clear = lower > required + base.GATE
    follows = {
        "clear": clear and regular,
        "singular": clear and not regular,
        "breach": upper < required,
        "unresolved": not clear and upper >= required,
    }[case["verdict"]] and margin <= lower - required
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
