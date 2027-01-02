"""Exact audit of protected-volume clearance certificates.

  negative_space_reference.py DUMP.json [DUMP.json ...]

Works from retained binary64 dumps with standard library Fractions and shares
no kernel code. For every case:

- lower: the reference does its own subdivision of the homogeneous surface in
  rational numbers and proves that NO point of the whole surface is nearer
  than the native lower bound. Distances are compared as exact squares.
- upper: the surface point that the kernel names is evaluated exactly and is
  not farther than the native upper bound.
- verdict: clear, breach and unresolved follow from these two numbers and the
  unchanged 1e-8 mm gate. Corner normals of all knot cells are exact.
- uniform stations are counted only to show what sampling would have missed.
"""
import argparse
import json
import math
import struct
import sys
from fractions import Fraction as F
from pathlib import Path

GATE = F(1, 10**8)
LIMIT = 20000


def num(h):
    return F(struct.unpack(">d", bytes.fromhex(h))[0])


def load(case):
    s = case["surface"]
    k = [[num(x) for x in s["ku"]], [num(x) for x in s["kv"]]]
    p = [num(x) for x in s["poles"]]
    w = [num(x) for x in s["weights"]]
    h = [[p[3 * i] * w[i], p[3 * i + 1] * w[i], p[3 * i + 2] * w[i], w[i]] for i in range(len(w))]
    b = [num(x) for x in case["box"]]
    return {"degree": [s["pu"], s["pv"]], "knots": k, "h": h, "lo": b[:3], "hi": b[3:]}


def blossom(k, c, p, r, args):
    """Polar value of a spline piece on the knot interval r."""
    d = [list(x) for x in c[r - p : r + 1]]
    for l, x in enumerate(args):
        for j in range(p, l, -1):
            i = r - p + j
            f = (x - k[i]) / (k[i + p - l] - k[i])
            d[j] = [(1 - f) * a + f * b for a, b in zip(d[j - 1], d[j])]
    return d[p]


def intervals(k):
    return [i for i in range(len(k) - 1) if k[i] < k[i + 1]]


def bezier(s, i, j):
    """Exact homogeneous net of one knot cell, rows along V."""
    (p, q), (ku, kv) = s["degree"], s["knots"]
    n = len(ku) - p - 1
    a, b = ku[i], ku[i + 1]
    rows = {
        r: [blossom(ku, s["h"][r * n : (r + 1) * n], p, i, [b] * m + [a] * (p - m)) for m in range(p + 1)]
        for r in range(j - q, j + 1)
    }
    a, b = kv[j], kv[j + 1]
    column = lambda m: [[F(0)] * 4] * (j - q) + [rows[r][m] for r in range(j - q, j + 1)]
    return [[blossom(kv, column(m), q, j, [b] * l + [a] * (q - l)) for m in range(p + 1)] for l in range(q + 1)]


def halve(grid, axis):
    lines = grid if axis == 0 else [list(x) for x in zip(*grid)]
    low, high = [], []
    for line in lines:
        w, a, b = [list(x) for x in line], [line[0]], [line[-1]]
        while len(w) > 1:
            w = [[(x + y) / 2 for x, y in zip(c, d)] for c, d in zip(w, w[1:])]
            a.append(w[0])
            b.append(w[-1])
        low.append(a)
        high.append(b[::-1])
    return [g if axis == 0 else [list(x) for x in zip(*g)] for g in (low, high)]


def faces(p, q, s):
    """Distance beyond the two faces of each axis of a hull [p, q]."""
    return [max(s["lo"][k] - q[k], p[k] - s["hi"][k]) for k in range(3)]


def at_least(d, bound):
    """Is the signed distance with face distances d at least bound?"""
    if all(x <= 0 for x in d):
        return max(d) >= bound
    return bound <= 0 or sum(x * x for x in d if x > 0) >= bound * bound


def supported(points, n, s, bound):
    """Does the plane with normal n prove the bound for all points?"""
    h = sum(x * (s["hi"][k] if x > 0 else s["lo"][k]) for k, x in enumerate(n))
    low = min(sum(a * b for a, b in zip(n, p)) for p in points) - h
    size = sum(x * x for x in n)
    if not size:
        return False
    if bound <= 0:
        return low >= 0 or low * low <= bound * bound * size
    return low >= 0 and low * low >= bound * bound * size


def directions(points, grid, s):
    """Rational candidates: the cell normal and the way to the volume."""
    c = [[float(x) for x in p] for p in points]
    m = len(grid[0])
    a = [c[-1][k] - c[0][k] for k in range(3)]
    b = [c[-m][k] - c[m - 1][k] for k in range(3)]
    n = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
    mean = [sum(p[k] for p in c) / len(c) for k in range(3)]
    way = [mean[k] - min(max(mean[k], float(s["lo"][k])), float(s["hi"][k])) for k in range(3)]
    for v in (n, [-x for x in n], way):
        size = max(map(abs, v))
        if size > 0:
            yield [F(x / size) for x in v]


def proved(grid, s, bound):
    points = [[h[k] / h[3] for k in range(3)] for row in grid for h in row]
    low, high = ([f(p[k] for p in points) for k in range(3)] for f in (min, max))
    if at_least(faces(low, high, s), bound):
        return True
    return any(supported(points, n, s, bound) for n in directions(points, grid, s))


def curved(grid):
    """Direction that bends more, or else the longer one."""
    c = [[[float(h[k] / h[3]) for k in range(3)] for h in row] for row in grid]
    out = []
    for lines in (c, [list(x) for x in zip(*c)]):
        bend = max((abs(x - 2 * y + z) for l in lines for a, b, d in zip(l, l[1:], l[2:]) for x, y, z in zip(a, b, d)), default=0.0)
        out.append((bend if bend > 1e-12 else 0.0, max(math.dist(l[0], l[-1]) for l in lines)))
    return 1 if out[1] > out[0] else 0


def whole(s, bound):
    """Cells used to prove that all points are at least `bound` away."""
    work = [bezier(s, i, j) for j in intervals(s["knots"][1]) for i in intervals(s["knots"][0])]
    used = 0
    while work:
        grid = work.pop()
        used += 1
        if min(h[3] for row in grid for h in row) <= 0 or used > LIMIT:
            return None
        if not proved(grid, s, bound):
            work += halve(grid, curved(grid))
    return used


def point(s, span, f):
    grid = bezier(s, intervals(s["knots"][0])[span[0]], intervals(s["knots"][1])[span[1]])
    line = lambda c, t: blossom([F(0)] * len(c) + [F(1)] * len(c), c, len(c) - 1, len(c) - 1, [t] * (len(c) - 1))
    h = line([line(row, f[0]) for row in grid], f[1])
    return [x / h[3] for x in h[:3]]


def normals(s):
    """Is the normal exactly nonzero at every corner of every knot cell?"""
    for j in intervals(s["knots"][1]):
        for i in intervals(s["knots"][0]):
            grid = [[[h[k] / h[3] for k in range(3)] for h in row] for row in bezier(s, i, j)]
            for rows in (grid, grid[::-1]):
                for flip in (1, -1):
                    o, a, b = rows[0][::flip][0], rows[0][::flip][1], rows[1][::flip][0]
                    a, b = ([x - y for x, y in zip(c, o)] for c in (a, b))
                    if not any(a[k - 2] * b[k - 1] - a[k - 1] * b[k - 2] for k in range(3)):
                        return False
    return True


def stations(s, required, n):
    """Uniform points nearer than required, out of (n + 1)^2."""
    near = 0
    ku, kv = s["knots"]
    place = lambda k, f: next((c, (x - k[i]) / (k[i + 1] - k[i])) for c, i in enumerate(intervals(k)) for x in [k[0] + (k[-1] - k[0]) * f] if x <= k[i + 1])
    for a in range(n + 1):
        for b in range(n + 1):
            (i, f), (j, g) = place(ku, F(a, n)), place(kv, F(b, n))
            p = point(s, [i, j], [f, g])
            near += not at_least(faces(p, p, s), required)
    return near


def audit(case):
    s = load(case)
    required, lower, margin = (num(case[k][0]) for k in ("required", "lower", "margin"))
    near = case["nearest"]
    upper = num(near["upper"][0])
    p = point(s, near["span"], [num(x) for x in near["fraction"]])
    d = faces(p, p, s)
    # Not farther than the upper bound: d <= upper.
    inside = all(x <= 0 for x in d)
    reached = max(d) <= upper if inside else upper >= 0 and sum(x * x for x in d if x > 0) <= upper * upper
    used = whole(s, lower)
    regular = normals(s)
    verdict = {
        "clear": lower > required + GATE and regular,
        "singular": lower > required + GATE and not regular,
        "breach": upper < required,
        "unresolved": lower <= required + GATE and upper >= required,
    }[case["verdict"]]
    return {
        "case": case["name"],
        "verdict": case["verdict"],
        "required_mm": float(required),
        "native_lower_mm": float(lower),
        "native_upper_mm": float(upper),
        "native_cells": case["cells"],
        "reference_cells": used,
        "lower_proved": used is not None,
        "upper_reached": reached,
        "verdict_follows": verdict and margin <= lower - required,
        "corner_normals": regular,
        "near_of_81_stations": stations(s, required, 8),
        "ok": used is not None and reached and verdict and margin <= lower - required,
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
