#!/usr/bin/env python3
"""Independent audit of certified trim edges, standard library only.

  curved_trim_transition_reference.py [--points N] DUMP.json [DUMP.json ...]

The dumps hold exact binary64 values written by the native tests. Every double
becomes an exact Fraction. The solved edge and the ORIGINAL support, at the
ORIGINAL trim point phi(f), are evaluated exactly from their B-spline
definitions, with no kernel code. Square roots are the only inexact steps and
are enclosed by integer square roots, so every reported value is an upper
bound of the actual residual at that point.

Points are finite, so this is supporting evidence and not a whole-edge proof.
The native whole-edge bounds are only compared with it. Within the native
certificate, G1 compares tangent planes: the reported angle is the acute
angle between unoriented normals.
"""
import argparse
import json
import struct
import sys
from fractions import Fraction as F
from functools import lru_cache
from math import comb, inf, isfinite, isqrt, nextafter

# pi > PI_LOWER, so dividing by it rounds an angle in degrees upward.
PI_LOWER = F(314159265358979323846264338327950288, 10**35)
SCALE = 1 << 200


def num(h):
    return F(struct.unpack(">d", bytes.fromhex(h))[0])


def vec(a):
    return [num(h) for h in a]


def root(x):
    """Rational [lo, hi] with lo^2 <= x <= hi^2."""
    assert x >= 0
    n = x.numerator * SCALE * SCALE // x.denominator
    r = isqrt(n)
    lo, hi = F(r, SCALE), F(r + 1, SCALE)
    if lo * lo == x:
        hi = lo
    assert lo * lo <= x <= hi * hi
    return lo, hi


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def angle_upper_deg(a, b):
    """Upper bound of the acute angle between two exact normal directions.

    tan(t) = |a x b| / |a . b| and t <= tan(t) on [0, 90). The sine is NOT an
    upper bound of the angle and must not be used here.
    """
    c = cross(a, b)
    square, d = dot(c, c), abs(dot(a, b))
    assert dot(a, a) > 0 and dot(b, b) > 0
    if d == 0:
        return F(90)
    return min(F(90), 180 * root(square)[1] / (d * PI_LOWER))


def find_span(p, k, t, left=False):
    """Knot span of t, closed at the domain ends.

    At an interior knot the right span is used, or the left one on request.
    """
    n = len(k) - p - 1
    if left and t > k[p]:
        return max(i for i in range(p, n) if k[i] < t)
    if t >= k[n]:
        return max(i for i in range(p, n) if k[i] < k[i + 1])
    return max(i for i in range(p, n) if k[i] <= t)


def basis(p, k, t, order, left=False):
    """Exact B-spline basis derivatives, as {index: value}."""
    span = find_span(p, k, t, left)

    @lru_cache(None)
    def b(i, q, o):
        if q == 0:
            return F(int(i == span)) if o == 0 else F(0)
        left, right = k[i + q] - k[i], k[i + q + 1] - k[i + 1]
        r = F(0)
        if o:
            if left:
                r += q * b(i, q - 1, o - 1) / left
            if right:
                r -= q * b(i + 1, q - 1, o - 1) / right
            return r
        if left:
            r += (t - k[i]) / left * b(i, q - 1, 0)
        if right:
            r += (k[i + q + 1] - t) / right * b(i + 1, q - 1, 0)
        return r

    return {i: b(i, p, order) for i in range(span - p, span + 1)}


def load(s):
    s["U"], s["V"] = vec(s["ku"]), vec(s["kv"])
    s["P"], s["W"] = vec(s["poles"]), vec(s["weights"])


def jets(s, u, v, left=False):
    """Exact Cartesian jets through total order two, from one side in U."""
    nu = len(s["U"]) - s["pu"] - 1
    bu = [basis(s["pu"], s["U"], u, k, left) for k in range(3)]
    bv = [basis(s["pv"], s["V"], v, k) for k in range(3)]
    h, out = {}, {}
    for a, b in [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]:
        acc = [F(0)] * 4
        for j, y in bv[b].items():
            for i, x in bu[a].items():
                k = j * nu + i
                c = x * y * s["W"][k]
                if c:
                    for d in range(3):
                        acc[d] += c * s["P"][3 * k + d]
                    acc[3] += c
        h[a, b] = acc
        q = acc[:3]
        for i in range(a + 1):
            for j in range(b + 1):
                if i or j:
                    c = comb(a, i) * comb(b, j) * h[i, j][3]
                    q = [x - c * y for x, y in zip(q, out[a - i, b - j])]
        assert h[0, 0][3] > 0
        out[a, b] = [x / h[0, 0][3] for x in q]
    return out


def exchange(s):
    """The same surface with U and V exchanged, a permutation of its data."""
    nu, nv = len(s["U"]) - s["pu"] - 1, len(s["V"]) - s["pv"] - 1
    order = [j * nu + i for i in range(nu) for j in range(nv)]
    return {
        "pu": s["pv"],
        "pv": s["pu"],
        "U": s["V"],
        "V": s["U"],
        "P": [x for k in order for x in s["P"][3 * k : 3 * k + 3]],
        "W": [s["W"][k] for k in order],
    }


def shape(j):
    """World shape operator times |N| exactly, with N and |N|^2."""
    a, b = j[1, 0], j[0, 1]
    n = cross(a, b)
    m = dot(n, n)
    da = [x / m for x in cross(b, n)]
    db = [x / m for x in cross(n, a)]
    l, k, r = (dot(j[i], n) for i in [(2, 0), (1, 1), (0, 2)])
    mat = [
        l * da[i] * da[c] + k * (da[i] * db[c] + db[i] * da[c]) + r * db[i] * db[c]
        for i in range(3)
        for c in range(3)
    ]
    return mat, n, m


def over(x, r):
    """Enclosure of x / [r]."""
    q = (x / r[0], x / r[1])
    return min(q), max(q)


def shape_gap_upper(x, g):
    (sx, nx, mx), (sg, ng, mg) = x, g
    sign = 1 if dot(nx, ng) > 0 else -1
    rx, rg = root(mx), root(mg)
    total = F(0)
    for p, q in zip(sx, sg):
        a, b = over(p, rx), over(sign * q, rg)
        total += max(abs(a[1] - b[0]), abs(a[0] - b[1])) ** 2
    return root(total)[1]


def curve(coords, weights, knots, t):
    p = len(weights) - 1
    b = basis(p, knots, t, 0)
    d = len(coords) // len(weights)
    w = sum(c * weights[i] for i, c in b.items())
    assert w > 0
    return [sum(c * weights[i] * coords[d * i + k] for i, c in b.items()) / w for k in range(d)]


def unit_knots(n):
    return [F(0)] * n + [F(1)] * n


def up(x):
    """Decimal string whose exact decimal value is not below x >= 0.

    The printed decimal itself is compared: repr() of a double can lie below
    that double, as "0.1" does.
    """
    if x < 0:
        raise ValueError("report bounds are nonnegative")
    if x == 0:
        return "0"
    f = float(x)  # OverflowError beyond the binary64 range
    while isfinite(f) and F(repr(f)) < x:
        f = nextafter(f, inf)
    if not isfinite(f):
        raise OverflowError("unrepresentable report bound")
    return repr(f)


def residuals(case, e, count):
    """Exact rational upper bounds of the three residuals over the points."""
    s = exchange(case["surface"]) if e.get("edge") == "U" else case["surface"]
    arc, aw = vec(e["arc_poles"]), vec(e["arc_weights"])
    ak = vec(e["arc_knots"]) if "arc_knots" in e else unit_knots(len(aw))
    span = vec(e["span"]) if "span" in e else [F(0), F(1)]
    phi, pw = vec(e["phi"]), vec(e["phi_weights"])
    lo, hi = s["U"][0], s["U"][-1]
    # A record may cover only part of the edge. Its map is local to it.
    a, b = vec(e["interval"]) if "interval" in e else (F(0), F(1))
    across = s["V"][-1] if e["end"] else s["V"][0]
    worst = [F(0)] * 3
    for i, f in enumerate([F(i, count) for i in range(count + 1)] + e.get("extra_points", [])):
        y = curve(phi, pw, unit_knots(len(pw)), f)[0]
        y = 1 - y if e["reverse"] else y
        u, v = curve(arc, aw, ak, span[0] + (span[1] - span[0]) * y)
        # A one-sided record ends at a junction where the patch may have
        # lower continuity, so its last point is taken from its own side.
        left = e.get("one_sided", False) and i == count
        x = jets(s, lo + (hi - lo) * (a + (b - a) * f), across, left)
        g = jets(e["support"], u, v)
        d = [p - q for p, q in zip(x[0, 0], g[0, 0])]
        sx, sg = shape(x), shape(g)
        point = [root(dot(d, d))[1], angle_upper_deg(sx[1], sg[1]), shape_gap_upper(sx, sg)]
        worst = [max(p, q) for p, q in zip(worst, point)]
    return worst


def audit(case, e, count):
    worst = residuals(case, e, count)
    proved = [F(p) for p in e["proved"]]
    gates = [F(1, 10**8), F(1, 10), F(1, 10**7)]
    good = all(worst[k] <= proved[k] <= gates[k] for k in range(e["order"] + 1))
    part = {"interval": [float(x) for x in vec(e["interval"])]} if "interval" in e else {}
    return {
        "case": case["name"],
        **part,
        "end": e["end"],
        "order": e["order"],
        "reversed_arc": e["reverse"],
        "points": count + 1,
        "position_upper_mm": up(worst[0]),
        "angle_upper_deg": up(worst[1]),
        "shape_gap_upper_per_mm": up(worst[2]),
        "proved": e["proved"][: e["order"] + 1],
        "bounds_dominate": good,
    }


def audit_line(case, line, count):
    """Exact one-sided jets on both sides of an interior line of the patch.

    Derivatives up to the claimed order must be equal as rational numbers.
    """
    s = exchange(case["surface"]) if case.get("cut") == "V" else case["surface"]
    f, order = vec(line["fraction"])[0], line["continuity"]
    u = s["U"][0] + (s["U"][-1] - s["U"][0]) * f
    assert u in s["U"]
    equal, worst = True, [F(0)] * 3
    for i in range(count + 1):
        v = s["V"][0] + (s["V"][-1] - s["V"][0]) * F(i, count)
        x, y = jets(s, u, v, True), jets(s, u, v)
        equal &= all(x[k] == y[k] for k in x if k[0] <= order)
        d = [p - q for p, q in zip(x[0, 0], y[0, 0])]
        sx, sy = shape(x), shape(y)
        point = [root(dot(d, d))[1], angle_upper_deg(sx[1], sy[1]), shape_gap_upper(sx, sy)]
        worst = [max(p, q) for p, q in zip(worst, point)]
    return {
        "case": case["name"],
        "fraction": float(f),
        "continuity": order,
        "points": count + 1,
        "derivatives_equal": equal,
        "angle_upper_deg": up(worst[1]),
        "shape_gap_upper_per_mm": up(worst[2]),
    }


def main():
    a = argparse.ArgumentParser()
    a.add_argument("--points", type=int, default=64)
    a.add_argument("dumps", nargs="+")
    a = a.parse_args()
    report, lines = [], []
    for path in a.dumps:
        with open(path) as h:
            cases = json.load(h)
        for case in cases:
            for s in [case["surface"]] + [e["support"] for e in case["edges"]]:
                load(s)
            report += [audit(case, e, a.points) for e in case["edges"]]
            lines += [audit_line(case, n, 16) for n in case.get("lines", [])]
    ok = bool(report) and all(r["bounds_dominate"] for r in report)
    ok = ok and all(n["derivatives_equal"] for n in lines)
    extra = {"lines": lines} if lines else {}
    json.dump({"schema": 3, "ok": ok, "edges": report, **extra}, sys.stdout, indent=1)
    print()
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
