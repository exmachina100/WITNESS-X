"""Exact audit of whole-support deviation certificates.

  support_error_reference.py DUMP.json [DUMP.json ...]

Works from retained binary64 dumps with standard library Fractions and shares
no kernel code. Every number is exact; nothing is rounded before a comparison.
For every case:

- admission: exact stored native source shapes, common knot intervals, closed
  dyadic fractions, admitted limit, selected tree size and nonnegative bounds.
- cover: the cells fill the chart between the knots of both supports once.
- cell bounds: Bezier nets of both supports on each cell are made by exact knot
  insertion. With S = A/W and T = B/V the Bernstein coefficients of A V - B W
  and W V are formed directly. Their quotients enclose S - T, so the longest
  one bounds the deviation. It must not exceed the native bound of the cell,
  and no coefficient of W V may be below the native denominator bound.
- witness: the deviation at the named parameter, evaluated with the recursion
  of the basis functions, is not below the native lower bound.
- stations: no deviation on an exact 7 by 7 grid exceeds the native bound.
  This only corroborates.
- verdict: follows from these numbers and the requested limit.
"""
import argparse
import json
import math
import struct
import sys
from fractions import Fraction as F
from pathlib import Path


MAX_CELLS = 4096
MAX_HALVINGS = 48
MAX_LIMIT = F(1e-8)
WEIGHT_MIN = F(1e-12)


def num(h):
    return F(struct.unpack(">d", bytes.fromhex(h))[0])


def nums(x):
    return [num(h) for h in x]


def admitted_surface(s):
    """Proof source is the exact stored native shape, not a repaired input."""
    counts = []
    for p, raw in ((s["pu"], s["ku"]), (s["pv"], s["kv"])):
        if type(p) is not int or not 1 <= p <= 12:
            return False
        k = nums(raw)
        count = len(k) - p - 1
        if not p + 1 <= count <= 256 or any(a > b for a, b in zip(k, k[1:])):
            return False
        a, b = k[p], k[count]
        if (a >= b or not math.isfinite(float(b - a))
                or any(x != a for x in k[:p + 1]) or any(x != b for x in k[count:])):
            return False
        previous, multiplicity = a, 0
        for x in k[p + 1:count]:
            multiplicity = multiplicity + 1 if previous == x else 1
            if not a < x < b or multiplicity > p:
                return False
            previous = x
        counts.append(count)
    count = counts[0] * counts[1]
    q, w = nums(s["poles"]), nums(s["weights"])
    return (len(q) == 3 * count and len(w) == count
            and max(w) == 1 and all(WEIGHT_MIN <= x <= 1 for x in w))


def load(s):
    q, w = nums(s["poles"]), nums(s["weights"])
    h = [[c * v for c in q[3 * i : 3 * i + 3]] + [v] for i, v in enumerate(w)]
    return {"p": (s["pu"], s["pv"]), "k": (nums(s["ku"]), nums(s["kv"])), "h": h, "positive": min(w) > 0}


def insert(k, p, d, t):
    """Boehm's insertion of one knot."""
    r = max(i for i in range(len(k) - 1) if k[i] <= t)
    out = []
    for i in range(len(d) + 1):
        if i <= r - p:
            out.append(d[i])
        elif i > r:
            out.append(d[i - 1])
        else:
            a = (t - k[i]) / (k[i + p] - k[i])
            out.append([a * y + (1 - a) * x for x, y in zip(d[i - 1], d[i])])
    return k[: r + 1] + [t] + k[r + 1 :], out


def bezier(k, p, d, a, b):
    """Poles on [a, b], which lies in one knot span."""
    for t in (a, b):
        while k[0] < t < k[-1] and k.count(t) < p:
            k, d = insert(k, p, d, t)
    first = max(i for i, x in enumerate(k) if x == a) - p
    return d[first : first + p + 1]


def patch(s, u, v):
    """Homogeneous Bezier net on a cell: rows in V of poles in U."""
    (p, q), (ku, kv) = s["p"], s["k"]
    n = len(ku) - p - 1
    rows = [bezier(ku, p, s["h"][i : i + n], *u) for i in range(0, len(s["h"]), n)]
    columns = [bezier(kv, q, [r[i] for r in rows], *v) for i in range(p + 1)]
    return [[c[j] for c in columns] for j in range(q + 1)]


def product(x, y):
    """Bernstein product of two scalar nets."""
    (q, p), (s, r) = [(len(z) - 1, len(z[0]) - 1) for z in (x, y)]
    c = math.comb
    out = [[F(0)] * (p + r + 1) for _ in range(q + s + 1)]
    for j, l in ((j, l) for j in range(q + 1) for l in range(s + 1)):
        f = F(c(q, j) * c(s, l), c(q + s, j + l))
        for i, k in ((i, k) for i in range(p + 1) for k in range(r + 1)):
            out[j + l][i + k] += f * F(c(p, i) * c(r, k), c(p + r, i + k)) * x[j][i] * y[l][k]
    return out


def enclosure(a, b, u, v):
    """Square of the longest quotient, and the least denominator coefficient."""
    x, y = patch(a, u, v), patch(b, u, v)
    part = lambda z, k: [[h[k] for h in row] for row in z]
    w, z = part(x, 3), part(y, 3)
    n = [(product(part(x, k), z), product(part(y, k), w)) for k in range(3)]
    d = product(w, z)
    if min(map(min, d)) <= 0:
        return None, F(0)
    at = ((j, i) for j in range(len(d)) for i in range(len(d[0])))
    far = max(sum((l[j][i] - r[j][i]) ** 2 for l, r in n) / d[j][i] ** 2 for j, i in at)
    return far, min(map(min, d))


def basis(k, p, t):
    """Nonzero basis functions by their recursion: index to value."""
    i = max(j for j in range(len(k) - 1) if k[j] < k[j + 1] and k[j] <= t)
    b = {i: F(1)}
    for d in range(1, p + 1):
        new = {}
        for j in range(i - d, i + 1):
            x = F(0)
            if j in b:
                x += (t - k[j]) / (k[j + d] - k[j]) * b[j]
            if j + 1 in b:
                x += (k[j + d + 1] - t) / (k[j + d + 1] - k[j + 1]) * b[j + 1]
            new[j] = x
        b = new
    return b


def point(s, u, v):
    n = len(s["k"][0]) - s["p"][0] - 1
    bu, bv = (basis(s["k"][k], s["p"][k], t) for k, t in enumerate((u, v)))
    h = [sum(x * y * s["h"][j * n + i][c] for j, y in bv.items() for i, x in bu.items()) for c in range(4)]
    return [x / h[3] for x in h[:3]]


def gap(a, b, u, v):
    """Square of the deviation at a parameter."""
    return sum((x - y) ** 2 for x, y in zip(point(a, u, v), point(b, u, v)))


def place(c):
    k, f = nums(c["knots"]), nums(c["fraction"])
    n = len(f) // 2
    return [[k[2 * d] + x * (k[2 * d + 1] - k[2 * d]) for x in f[n * d : n * d + n]] for d in (0, 1)]


def common_knots(a, b):
    return [sorted(set(a["k"][d]) | set(b["k"][d])) for d in (0, 1)]


def admitted_place(c, common, witness=False):
    """Require exact common knot pair and native closed dyadic subcell."""
    knots, f = nums(c["knots"]), nums(c["fraction"])
    n = 1 if witness else 2
    if len(knots) != 4 or len(f) != 2 * n:
        return False
    if any(not 0 <= x <= 1 or x.denominator > 2**MAX_HALVINGS for x in f):
        return False
    for d in (0, 1):
        a, b = knots[2*d:2*d+2]
        if (a, b) not in zip(common[d], common[d][1:]):
            return False
        if not witness:
            lo, hi = f[2*d:2*d+2]
            width = hi - lo
            if width <= 0 or width.numerator != 1 or (lo / width).denominator != 1:
                return False
    return True


def admitted_cell_count(common, count):
    initial = math.prod(len(k) - 1 for k in common)
    # Each selected split replaces one leaf by two and adds two tree cells.
    # Custom smaller per-call budgets are not recorded in these dumps.
    return 1 <= initial <= count and 2*count - initial <= MAX_CELLS


def covered(a, b, cells):
    """Do the cells fill the chart once, each within one span of both?"""
    knots = common_knots(a, b)
    for c in cells:
        for d in (0, 1):
            lo, hi = c[d]
            if not (lo < hi and any(x <= lo and hi <= y for x, y in zip(knots[d], knots[d][1:]))):
                return False
    size = math.prod(k[-1] - k[0] for k in knots)
    if sum((u[1] - u[0]) * (v[1] - v[0]) for u, v in cells) != size:
        return False
    apart = lambda x, y: any(x[d][1] <= y[d][0] or y[d][1] <= x[d][0] for d in (0, 1))
    return all(apart(x, y) for i, x in enumerate(cells) for y in cells[:i])


def size(square):
    """A rounded root, for the report only."""
    if square == 0:
        return 0.0
    e = (square.numerator.bit_length() - square.denominator.bit_length()) // 2
    return math.ldexp(math.sqrt(square / F(4) ** e), e)


def rejected(case):
    return {"case": case.get("name"), "verdict": case.get("verdict"),
            "covered": False, "bounds_proved": False, "witness_proved": False,
            "verdict_follows": False, "ok": False}


def audit(case):
    try:
        return audit_valid(case)
    except (ValueError, OverflowError, ZeroDivisionError, IndexError, KeyError, TypeError):
        return rejected(case)


def audit_valid(case):
    if not admitted_surface(case["first"]) or not admitted_surface(case["second"]):
        return rejected(case)
    a, b = load(case["first"]), load(case["second"])
    limit, upper, least = (num(case[k][0]) for k in ("limit", "upper", "denominator"))
    w = case["witness"]
    lower = num(w["lower"][0])
    chart = a["positive"] and b["positive"] and all(
        [a["k"][d][i] for i in (0, -1)] == [b["k"][d][i] for i in (0, -1)] for d in (0, 1)
    )
    common = common_knots(a, b)
    raw = case["cells"]
    if not chart or not admitted_cell_count(common, len(raw)):
        return rejected(case)
    place_ok = all(admitted_place(c, common) for c in raw)
    cells = [place(c) for c in raw] if place_ok else []
    cover = place_ok and covered(a, b, cells)
    scalar_ok = 0 <= limit <= MAX_LIMIT and 0 <= lower <= upper and least > 0
    bounded, far, smallest = cover and scalar_ok, F(0), None
    if cover:
        owns, denominators = [], []
        for c, (u, v) in zip(raw, cells):
            q, d = enclosure(a, b, u, v)
            own, own_least = num(c["upper"][0]), num(c["denominator"][0])
            owns.append(own)
            denominators.append(own_least)
            bounded &= q is not None and 0 <= own <= upper and q <= own * own and least <= own_least <= d
            far = max(far, q or F(0))
            smallest = d if smallest is None else min(smallest, d)
        bounded &= upper == max(owns) and least == min(denominators)
    witness_ok = admitted_place(w, common, witness=True)
    at = F(0)
    if witness_ok:
        (u,), (v,) = place(w)
        at = gap(a, b, u, v)
    reached = witness_ok and 0 <= lower <= upper and lower * lower <= at <= upper * upper
    grid = [[k[0] + (k[-1] - k[0]) * F(i, 6) for i in range(7)] for k in a["k"]]
    stations = max(gap(a, b, u, v) for u in grid[0] for v in grid[1])
    follows = scalar_ok and {
        "certified": upper <= limit,
        "exceeded": lower > limit,
        "unresolved": lower <= limit < upper,
    }[case["verdict"]]
    ok = bounded and reached and follows and stations <= upper * upper
    return {
        "case": case["name"],
        "verdict": case["verdict"],
        "limit_mm": float(limit),
        "native_lower_mm": float(lower),
        "exact_at_witness_mm": size(at),
        "exact_station_maximum_mm": size(stations),
        "exact_cell_bound_mm": size(far),
        "native_upper_mm": float(upper),
        "exact_denominator": float(smallest or 0),
        "native_denominator": float(least),
        "cells": len(raw),
        "covered": cover,
        "bounds_proved": bounded,
        "witness_proved": reached,
        "verdict_follows": follows,
        "ok": ok,
    }


def report(cases):
    out = [audit(c) for c in cases]
    return {"schema": 1, "ok": bool(out) and all(c["ok"] for c in out), "cases": out}


def main():
    a = argparse.ArgumentParser()
    a.add_argument("dumps", nargs="+")
    out = report([c for p in a.parse_args().dumps for c in json.loads(Path(p).read_text())])
    json.dump(out, sys.stdout, indent=1)
    print()
    return 0 if out["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
