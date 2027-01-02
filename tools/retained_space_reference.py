"""Exact audit of clearance certificates for trimmed faces.

  retained_space_reference.py DUMP.json [DUMP.json ...]

Works from retained binary64 dumps with standard library Fractions and shares
no kernel code. Surface cells, distances and planes come from
`negative_space_reference.py`. Trims are handled here. For every case:

- lower: the whole support is subdivided in rational numbers. Each part is
  either certainly outside the loops and their closed boundary band, or proved as a whole to be no nearer
  than the native lower bound. So NO retained point is nearer.
- upper: the point that the kernel names is strictly inside the loops by an
  exact crossing parity, separated from every arc by the closed boundary band,
  and is not farther than the native upper bound.
- verdict: follows from these numbers and the unchanged 1e-8 mm gate. Corner
  normals of knot cells count where the corner is not outside the loops.
- whole_face_near tells whether an exact point of the untrimmed support is
  nearer than required, i.e. whether trims make the difference.
"""
import argparse
import json
import sys
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import negative_space_reference as base  # noqa: E402

LIMIT = 6000
DEPTH = 60
GRAIN = 2**44
# Twice the existing normalized 1e-10 classifier boundary width, matching
# the conservative native admission envelope. This is an exact rational
# enclosure, not an acceptance tolerance change.
BAND = F(2, 10**10)
POINT_LIMIT = 4096


def bands(s):
    return [(k[-1] - k[0]) * BAND for k in s["knots"]]


def apart(b, r, band):
    """Closed rectangles separated by strictly more than the band."""
    return any(b[k][1] + band[k] < r[k][0]
               or r[k][1] + band[k] < b[k][0] for k in range(2))


def arc(c):
    p, w = [base.num(x) for x in c["poles"]], [base.num(x) for x in c["weights"]]
    return [[p[2 * i] * w[i], p[2 * i + 1] * w[i], w[i]] for i in range(len(w))]


def box(h):
    c = [[x / q[2] for x in q[:2]] for q in h]
    return [[min(p[k] for p in c), max(p[k] for p in c)] for k in range(2)]


def split(h):
    a, b, w = [h[0]], [h[-1]], h
    while len(w) > 1:
        w = [[(x + y) / 2 for x, y in zip(p, q)] for p, q in zip(w, w[1:])]
        a.append(w[0])
        b.append(w[-1])
    return a, b[::-1]


def crossings(h, p, depth=0):
    """Parity of a ray toward larger U, or None if p may be on the arc."""
    u, v = box(h)
    # Half-open rule: an end level with p counts as below.
    if v[1] < p[1] or v[0] > p[1] or u[1] < p[0]:
        return 0
    if u[0] > p[0]:
        return (h[0][1] / h[0][2] > p[1]) ^ (h[-1][1] / h[-1][2] > p[1])
    if len(h) == 2:
        a, b = ([x / q[2] for x in q[:2]] for q in h)
        cross = (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])
        if cross == 0 and all(min(a[k], b[k]) <= p[k] <= max(a[k], b[k]) for k in range(2)):
            return None
        if (a[1] > p[1]) == (b[1] > p[1]):
            return 0
        x = a[0] + (p[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1])
        return None if x == p[0] else int(x > p[0])
    if depth == DEPTH:
        return None
    parts = [crossings(x, p, depth + 1) for x in split(h)]
    return None if None in parts else parts[0] ^ parts[1]


def inside(loops, p):
    """Exact side of a point that no arc passes. None if that is open."""
    parity = []
    for ring in loops:
        n = [crossings(h, p) for h in ring]
        if None in n:
            return None
        parity.append(sum(n) % 2)
    return parity[0] == 1 and not any(parity[1:])


def separated_point(arcs, p, band):
    """Prove a point is outside every closed arc hull expanded by the band."""
    r = [[x, x] for x in p]
    work = [(h, 0) for h in arcs]
    used = 0
    while work:
        h, n = work.pop()
        used += 1
        if used > POINT_LIMIT:
            return False
        if apart(box(h), r, band):
            continue
        # An endpoint in the band disproves separation; no exact boundary
        # can be made a strict witness by the half-open ray convention.
        if any(all(abs(q[k] / q[2] - p[k]) <= band[k] for k in range(2))
               for q in (h[0], h[-1])):
            return False
        if n == DEPTH:
            return False
        work += [(x, n + 1) for x in split(h)]
    return True


def reach(arcs, r, band):
    """Parts of arcs whose closed expanded hulls may reach the rectangle."""
    out, work = [], [(h, 0) for h in arcs]
    while work:
        h, n = work.pop()
        b = box(h)
        if apart(b, r, band):
            continue
        if n < 9 and len(out) + len(work) < 40 and any(b[k][1] - b[k][0] > (r[k][1] - r[k][0]) / 2 for k in range(2)):
            work += [(x, n + 1) for x in split(h)]
        else:
            out.append(h)
    return out


def middle(r):
    """A point of the open rectangle that is level with few corners."""
    return [a + (b - a) * F(4093, 9999) for a, b in r]


def cut(grid, axis, t):
    """Exact net on both sides of the place t from 0 to 1."""
    lines = grid if axis == 0 else [list(x) for x in zip(*grid)]
    low, high = [], []
    for line in lines:
        w, a, b = line, [line[0]], [line[-1]]
        while len(w) > 1:
            w = [[(1 - t) * x + t * y for x, y in zip(c, d)] for c, d in zip(w, w[1:])]
            a.append(w[0])
            b.append(w[-1])
        low.append(a)
        high.append(b[::-1])
    return [g if axis == 0 else [list(x) for x in zip(*g)] for g in (low, high)]


def shrink(loops, grid, r, near, band):
    """Drop strips beside all arcs that are outside the loops."""
    for k in (0, 1):
        for high in (False, True):
            a, b = r[k]
            e = [box(h)[k] for h in near]
            x = max(c[1] for c in e) + band[k] if high else min(c[0] for c in e) - band[k]
            t = F(round((x - a) / (b - a) * GRAIN) + (1 if high else -1), GRAIN)
            if not 0 < t < 1:
                continue
            x = a + (b - a) * t
            strip = list(r)
            strip[k] = [x, b] if high else [a, x]
            if reach(near, strip, band) or inside(loops, middle(strip)) is not False:
                continue
            grid = cut(grid, k, t)[0 if high else 1]
            r = list(r)
            r[k] = [a, x] if high else [x, b]
    return grid, r


def retained(s, loops, bound):
    """Cells used to prove that retained points are at least bound away."""
    (ku, kv), every = s["knots"], [h for ring in loops for h in ring]
    band = bands(s)
    work = [
        (base.bezier(s, i, j), [[ku[i], ku[i + 1]], [kv[j], kv[j + 1]]], every)
        for j in base.intervals(kv)
        for i in base.intervals(ku)
    ]
    used = 0
    while work:
        grid, r, near = work.pop()
        used += 1
        if min(h[3] for row in grid for h in row) <= 0 or used > LIMIT:
            return None
        if base.proved(grid, s, bound):
            continue
        near = reach(near, r, band)
        if near:
            grid, r = shrink(loops, grid, r, near, band)
            if base.proved(grid, s, bound):
                continue
        else:
            side = inside(loops, middle(r))
            if side is False:
                continue
        options = []
        for k in (0, 1):
            a, b = r[k]
            m = (a + b) / 2
            parts = []
            for g, c in zip(base.halve(grid, k), ([a, m], [m, b])):
                q = list(r)
                q[k] = c
                parts.append((g, q, near))
            good = sum(base.proved(g, s, bound) or (not reach(near, q, band) and inside(loops, middle(q)) is False) for g, q, _ in parts)
            options.append((good, k == base.curved(grid), parts))
        work += max(options, key=lambda o: o[:2])[2]
    return used


def normals(s, loops):
    """Is the normal nonzero at every knot cell corner that may be retained?"""
    ku, kv = s["knots"]
    for j in base.intervals(kv):
        for i in base.intervals(ku):
            grid = [[[h[k] / h[3] for k in range(3)] for h in row] for row in base.bezier(s, i, j)]
            for rows, v in ((grid, kv[j]), (grid[::-1], kv[j + 1])):
                for flip, u in ((1, ku[i]), (-1, ku[i + 1])):
                    o, a, b = rows[0][::flip][0], rows[0][::flip][1], rows[1][::flip][0]
                    a, b = ([x - y for x, y in zip(c, o)] for c in (a, b))
                    n = [a[k - 2] * b[k - 1] - a[k - 1] * b[k - 2] for k in range(3)]
                    near = not separated_point([h for ring in loops for h in ring], [u, v], bands(s))
                    if not any(n) and (near or inside(loops, [u, v]) is not False):
                        return False
    return True


def audit(case):
    s = base.load(case)
    loops = [[arc(c) for c in ring] for ring in case["loops"]]
    required, lower, margin = (base.num(case[k][0]) for k in ("required", "lower", "margin"))
    near, upper, reached, kept = case["nearest"], None, True, True
    if near:
        upper = base.num(near["upper"][0])
        f = [base.num(x) for x in near["fraction"]]
        knots = [base.intervals(k)[i] for k, i in zip(s["knots"], near["span"])]
        uv = [k[i] + (k[i + 1] - k[i]) * x for k, i, x in zip(s["knots"], knots, f)]
        kept = separated_point([h for ring in loops for h in ring], uv, bands(s)) and inside(loops, uv) is True
        p = base.point(s, near["span"], f)
        d = base.faces(p, p, s)
        reached = max(d) <= upper if all(x <= 0 for x in d) else upper >= 0 and sum(x * x for x in d if x > 0) <= upper * upper
    used = retained(s, loops, lower)
    regular = normals(s, loops)
    clear = lower > required + base.GATE
    follows = {
        "clear": clear and regular,
        "singular": clear and not regular,
        "breach": near is not None and upper < required,
        "unresolved": not clear and (near is None or upper >= required),
    }[case["verdict"]] and margin <= lower - required
    return {
        "case": case["name"],
        "verdict": case["verdict"],
        "required_mm": float(required),
        "native_lower_mm": float(lower),
        "native_upper_mm": None if upper is None else float(upper),
        "native_cells": case["cells"],
        "reference_cells": used,
        "lower_proved": used is not None,
        "witness_retained": kept,
        "upper_reached": reached,
        "verdict_follows": follows,
        "corner_normals": regular,
        "whole_face_near": base.stations(s, required, 16) > 0,
        "ok": used is not None and kept and reached and follows,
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
