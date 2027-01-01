"""Exact audit of patches with knotted sides on U edges and V edges at once.

  mixed_axis_reference.py [--points N] DUMP.json [DUMP.json ...]

Works from retained binary64 dumps with standard library Fractions and shares
no kernel code. Segments, interior lines and whole boundaries are judged as in
`u_edge_knotted_reference`. In addition:

- corners: the pullback S(C(phi(t)) - n c d) of every ORIGINAL face that meets
  a corner is expanded exactly as a truncated power series in the edge fraction
  t and the inward fraction n. Its derivatives through (2, 2) are compared with
  the patch, and for a refusal with each other and the boundary.
- weights: the homogeneous weight of patch and candidate are compared as
  polynomials on every cell, not at samples.
- budgets: spans and normal pairs are counted again on the stored knots.
- line_spreads: the edge fraction of every knot and order change is found on
  the original faces, and the largest distance of any two on one line is taken.
- segments are also sampled at 2^-42 and 2^-40 of the edge beside every line.
"""
import argparse
import json
import sys
from fractions import Fraction as F
from math import factorial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import curved_trim_transition_reference as ref  # noqa: E402
import u_edge_knotted_reference as uref  # noqa: E402

GATE = F(1, 10**8)
SPAN = [(i, j) for i in range(3) for j in range(3)]
ORDER = sorted(SPAN, key=lambda d: (d[0] + d[1], d[0]))


# Truncated power series in two variables, each through power two.
def mul(a, b):
    out = {}
    for (i, j), x in a.items():
        for (k, l), y in b.items():
            if i + k < 3 and j + l < 3 and x and y:
                out[i + k, j + l] = out.get((i + k, j + l), 0) + x * y
    return out


def add(a, b, f=1):
    out = dict(a)
    for k, y in b.items():
        out[k] = out.get(k, 0) + f * y
    return out


def divide(a, b):
    out = {}
    for d in sorted(SPAN):
        x = a.get(d, F(0))
        for e, y in b.items():
            r = (d[0] - e[0], d[1] - e[1])
            if e != (0, 0) and r in out:
                x -= y * out[r]
        out[d] = x / b[0, 0]
    return out


def compose(s, u, v):
    """Cartesian series of a surface at the series u and v."""
    u0, v0 = u[0, 0], v[0, 0]
    du, dv = ({k: x for k, x in a.items() if k != (0, 0)} for a in (u, v))
    nu = len(s["U"]) - s["pu"] - 1
    powers = [[{(0, 0): F(1)}] for _ in range(2)]
    for p, d in zip(powers, (du, dv)):
        while len(p) < 5:
            p.append(mul(p[-1], d))
    bu = [ref.basis(s["pu"], s["U"], u0, a) if a <= s["pu"] else {} for a in range(5)]
    bv = [ref.basis(s["pv"], s["V"], v0, b) if b <= s["pv"] else {} for b in range(5)]
    h = [{} for _ in range(4)]
    for a in range(5):
        for b in range(5 - a):
            m = mul(powers[0][a], powers[1][b])
            if not m:
                continue
            c = [F(0)] * 4
            for j, y in bv[b].items():
                for i, x in bu[a].items():
                    k = j * nu + i
                    w = x * y * s["W"][k]
                    for d in range(3):
                        c[d] += w * s["P"][3 * k + d]
                    c[3] += w
            f = F(1, factorial(a) * factorial(b))
            h = [add(z, m, f * x) for z, x in zip(h, c)]
    return [divide(x, h[3]) for x in h[:3]]


def rational(coords, weights, t):
    """Series components of a rational Bezier curve at the series t."""
    n = len(weights) - 1
    knots = ref.unit_knots(n + 1)
    d = {k: x for k, x in t.items() if k != (0, 0)}
    size = len(coords) // len(weights)
    h, p = [{} for _ in range(size + 1)], {(0, 0): F(1)}
    for a in range(min(n, 4) + 1):
        b = ref.basis(n, knots, t[0, 0], a)
        f = F(1, factorial(a))
        for k in range(size + 1):
            c = sum(x * weights[i] * (coords[size * i + k] if k < size else 1) for i, x in b.items())
            h[k] = add(h[k], p, f * c)
        p = mul(p, d)
    return [divide(x, h[size]) for x in h[:size]]


def pullback(e, last, along_u):
    """Face beside one corner as a series in inward U and V fractions."""
    a, b = ref.vec(e["interval"])
    sign = -1 if last else 1
    t = {(0, 0): F(int(last)), ((1, 0) if along_u else (0, 1)): sign / (b - a)}
    y = rational(ref.vec(e["phi"]), ref.vec(e["phi_weights"]), t)[0]
    if e["reverse"]:
        y = add({(0, 0): F(1)}, y, -1)
    lo, hi = ref.vec(e["span"])
    y = add({(0, 0): lo}, y, hi - lo)
    knots = ref.vec(e["arc_knots"])
    y = add({(0, 0): -knots[0] / (knots[-1] - knots[0])}, y, 1 / (knots[-1] - knots[0]))
    c = rational(ref.vec(e["arc_poles"]), ref.vec(e["arc_weights"]), y)
    x, y, speed = ref.vec(e["offset"])
    n = (0, 1) if along_u else (1, 0)
    c = [add(c[0], {n: -x * speed}), add(c[1], {n: -y * speed})]
    return compose(e["support"], *c)


def corner_series(s, last):
    """The surface itself in inward U and V fractions."""
    out = []
    for k, n, l in (("U", (1, 0), last[0]), ("V", (0, 1), last[1])):
        lo, hi = s[k][0], s[k][-1]
        out.append({(0, 0): hi if l else lo, n: (lo - hi if l else hi - lo)})
    return compose(s, *out)


def gap(x, y, d):
    """Derivative gap in mm per unit edge fractions, squared."""
    f = factorial(d[0]) * factorial(d[1])
    g = [f * (a.get(d, 0) - b.get(d, 0)) for a, b in zip(x, y)]
    return ref.dot(g, g)


def sources(case, last):
    """Derivatives prescribed at a corner, as (kind, allowed, series)."""
    found = [("boundary", lambda d: 0 in d, corner_series(case["candidate"], last))]
    for e in case["edges"]:
        on_u = e.get("edge") == "U"
        a, b = ref.vec(e["interval"])
        own, other = (last[0], last[1]) if on_u else (last[1], last[0])
        if e["end"] != own or (b != 1 if other else a != 0):
            continue
        k, order = (0 if on_u else 1), e["order"]
        found.append((e.get("edge", "V"), lambda d, k=k, o=order: d[k] <= o, pullback(e, other, not on_u)))
    return found


def falling(p, w, n):
    """Size of the n-th end derivative for a unit move of its pole."""
    out = F(1)
    for i in range(n):
        out *= (p - i) / w
    return out


def corner(case, last):
    """Largest distance of the patch from every prescribed derivative."""
    s = case["surface"]
    size = []
    for k, p, l in (("U", "pu", last[0]), ("V", "pv", last[1])):
        z = uref.fractions(s[k])
        size.append((s[p], z[-1] - z[-2 - s[p]] if l else z[s[p] + 1]))
    own, worst, number = corner_series(s, last), F(0), 0
    derivative = F(0)
    for _, allowed, x in sources(case, last):
        for d in filter(allowed, ORDER):
            g = gap(own, x, d)
            f = falling(*size[0], d[0]) * falling(*size[1], d[1])
            worst, number = max(worst, g / f**2), number + 1
            derivative = max(derivative, g)
    return {
        "case": case["name"],
        "corner": last,
        "derivatives_compared": number,
        "pole_gap_upper_mm": ref.up(ref.root(worst)[1]),
        "derivative_gap_upper_mm": ref.up(ref.root(derivative)[1]),
        "ok": worst <= GATE**2,
    }


def end_rows(s, k, p, last):
    """First three poles in the inward end derivatives, from actual knots."""
    z = uref.fractions(s[k])
    z = [1 - x for x in reversed(z)] if last else z
    n = s[p]
    a, b = z[n + 1], z[n + 2]
    f = n * (n - 1) / a
    return [[F(1), F(0), F(0)], [-n / a, n / a, F(0)], [f / a, -f * (1 / a + 1 / b), f / b]]


def weight_block(s, last):
    """Weights of the nine corner poles and the homogeneous weight series."""
    nu, nv = len(s["U"]) - s["pu"] - 1, len(s["V"]) - s["pv"] - 1
    w = {(i, j): s["W"][(nv - 1 - j if last[1] else j) * nu + (nu - 1 - i if last[0] else i)] for i, j in SPAN}
    e = end_rows(s, "U", "pu", last[0]), end_rows(s, "V", "pv", last[1])
    h = {
        (a, b): sum(e[0][a][i] * e[1][b][j] * w[i, j] for i in range(a + 1) for j in range(b + 1))
        / (factorial(a) * factorial(b))
        for a, b in SPAN
    }
    return w, h, e


def pole_gaps(s, last, x, y):
    """Distances, squared, of the poles that two corner series prescribe."""
    w, h, e = weight_block(s, last)
    d = [mul(add(a, b, -1), h) for a, b in zip(x, y)]
    out, poles = {}, {}
    for a, b in sorted(SPAN):
        f = factorial(a) * factorial(b)
        p = []
        for k in range(3):
            v = f * d[k].get((a, b), F(0))
            v -= sum(e[0][a][i] * e[1][b][j] * poles[i, j][k] for i in range(a + 1) for j in range(b + 1) if (i, j) != (a, b))
            p.append(v / (e[0][a][a] * e[1][b][b]))
        poles[a, b] = p
        out[a, b] = ref.dot(p, p) / w[a, b] ** 2
    return out


def refusal(case):
    """The first contradiction, found without the kernel's numbers.

    The deciding pole follows from the exact derivatives of both sources. The
    reported derivative gap may differ from the exact one by what a rounding
    of 5e-12 mm in every pole can cause, and by no more than 1e-5 of itself.
    """
    r, s = case["refused"], case["candidate"]
    last = r["corner"]
    given = sources(case, last)
    w, _, e = weight_block(s, last)
    for a, b in ORDER:
        xs = [x for _, allowed, x in given if allowed((a, b))]
        # As in the solver, a boundary value is the reference if there is one.
        for x in xs[1:]:
            pole = pole_gaps(s, last, xs[0], x)[a, b]
            if pole <= GATE**2:
                continue
            exact = ref.root(gap(xs[0], x, (a, b)))
            size = sum(abs(z) for z in e[0][a]) * sum(abs(z) for z in e[1][b]) * max(w.values()) / w[0, 0]
            error = max(abs(F(r["gap_mm"]) - g) for g in exact)
            leading = ref.root(pole * (e[0][a][a] * e[1][b][b] * w[a, b] / w[0, 0]) ** 2)[1]
            return {
                "case": case["name"],
                "derivative": [a, b],
                "gap_mm": [float(g) for g in exact],
                "native_gap_mm": r["gap_mm"],
                "own_pole_term_mm": float(leading),
                "pole_gap_mm": float(ref.root(pole)[1]),
                "error_in_pole_rounding_mm": ref.up(error / size),
                "ok": [a, b] == r["derivative"]
                and error <= min(F(5, 10**12) * size, F(1, 10**5) * exact[0]),
            }
    return {"case": case["name"], "ok": False}


def budget(case):
    """Limits counted again on the stored knots of the patch."""
    s = case["surface"]
    spans = [sum(a < b for a, b in zip(s[k], s[k][1:])) for k in "UV"]
    p, q = s["pu"], s["pv"]
    nets = [(2 * p - r) * (2 * q + 1) * (2 * p + 1) * (2 * q - r) for r in (0, 1)]
    pairs = next(n for n in nets if n <= 65536) * spans[0] * spans[1]
    return {
        "case": case["name"],
        "spans": spans,
        "normal_pairs": pairs,
        "shortest_span": float(min(b - a for k in "UV" for z in [uref.fractions(s[k])] for a, b in zip(z, z[1:]) if a < b)),
        "ok": spans == case["spans"] and pairs == case["normal_pairs"] and pairs <= 262144 and spans[0] * spans[1] <= 17,
    }


def crossings(e):
    """Edge fractions at which a segment meets inner knots of its own face."""
    a, b = ref.vec(e["interval"])
    lo, hi = ref.vec(e["span"])
    arc = ref.vec(e["arc_knots"])
    phi, arc_data = [[ref.vec(e[k]) for k in n] for n in (("phi", "phi_weights"), ("arc_poles", "arc_weights"))]

    def place(t):
        y = rational(*phi, {(0, 0): t})[0][0, 0]
        y = lo + (hi - lo) * (1 - y if e["reverse"] else y)
        y = (y - arc[0]) / (arc[-1] - arc[0])
        return [x[0, 0] for x in rational(*arc_data, {(0, 0): y})]

    out, ends = [], (place(F(0)), place(F(1)))
    for d, k in enumerate(("U", "V")):
        s = e["support"][k]
        for z in sorted({z for z in s if s[0] < z < s[-1]}):
            left = ends[0][d] < z
            if ends[0][d] == z or ends[1][d] == z or left == (ends[1][d] < z):
                continue
            x, y = F(0), F(1)
            for _ in range(64):
                m = (x + y) / 2
                x, y = (m, y) if (place(m)[d] < z) == left else (x, m)
            out.append(a + (b - a) * (x + y) / 2)
    return out


def line_spread(case):
    """Distance between any two sources of one line, from the given data."""
    records = []
    for cut, along in (("U", "V"), ("V", "U")):
        edges = [e for e in case["edges"] if e.get("edge", "V") == along]
        found = [f for f in uref.fractions(case["candidate"][cut]) if 0 < f < 1]
        for e in edges:
            found += crossings(e) + [f for f in ref.vec(e["interval"]) if 0 < f < 1]
        for n in case["lines"]:
            if n["cut"] == cut:
                name = ref.vec(n["fraction"])[0]
                near = [f for f in set(found) if abs(f - name) <= F(1, 10**12)]
                records.append((max(near) - min(near), max(abs(f - name) for f in near), len(near)))
    worst = max(records)
    return {
        "case": case["name"],
        "distinct_positions": worst[2],
        "spread": float(worst[0]),
        "native_spread": case["line_spread"],
        "from_line_name": float(worst[1]),
        "ok": abs(F(case["line_spread"]) - worst[0]) <= F(1, 10**15),
    }


def beside(case, e):
    """Local fractions of an edge record at and close to all interior lines."""
    a, b = ref.vec(e["interval"])
    knots = uref.fractions(case["surface"]["V" if e.get("edge") == "U" else "U"])
    near = [k + n * F(1, 2**42) for k in sorted(set(knots)) for n in (-4, -1, 0, 1, 4)]
    return [(f - a) / (b - a) for f in near if a < f < b]


def polar(p, k, c, span, args):
    d = list(c[span - p : span + 1])
    for r, x in enumerate(args):
        for j in range(p, r, -1):
            i = span - p + j
            f = (x - k[i]) / (k[i + p - r] - k[i])
            d[j] = (1 - f) * d[j - 1] + f * d[j]
    return d[p]


def weights(case):
    """Whole-domain relative deviation of the weight functions."""
    a, b = case["candidate"], case["surface"]
    p, q = b["pu"], b["pv"]
    same = (a["pu"], a["pv"]) == (p, q)
    worst, least = F(0), min(b["W"])
    knots = [[uref.fractions(s[k]) for k in "UV"] for s in (a, b)]
    # Cells of both knot sets. Breaks closer than rounding are one.
    u, v = ([x for x, y in zip(k, k[1:] + [F(2)]) if y - x > F(1, 10**12)] for k in (sorted(set(knots[0][d] + knots[1][d])) for d in (0, 1)))
    for u0, u1 in zip(u, u[1:]) if same else []:
        for v0, v1 in zip(v, v[1:]):
            grids = []
            for s, k in zip((a, b), knots):
                n = len(k[0]) - p - 1
                i = max(r for r, x in enumerate(k[0]) if x <= (u0 + u1) / 2)
                j = max(r for r, x in enumerate(k[1]) if x <= (v0 + v1) / 2)
                rows = [
                    [polar(p, k[0], s["W"][r * n : (r + 1) * n], i, [u1] * m + [u0] * (p - m)) for m in range(p + 1)]
                    for r in range(j - q, j + 1)
                ]
                pad = [None] * (j - q)
                grids += [polar(q, k[1], pad + [r[m] for r in rows], j, [v1] * l + [v0] * (q - l)) for l in range(q + 1) for m in range(p + 1)],
            worst = max([worst] + [abs(x / y - 1) for x, y in zip(*grids)])
    return {
        "case": case["name"],
        "domains_equal": all(a[k][i] == b[k][i] for k in "UV" for i in (0, -1)),
        "least_weight": float(least),
        "relative_deviation_upper": ref.up(worst),
        "ok": same and least > 0 and worst <= F(1, 10**12),
    }


def audit(case, points):
    """Segment, line, rail, corner, weight and refusal records of one case."""
    for s in [case["candidate"]] + [e["support"] for e in case["edges"]] + [case[k] for k in ["surface"] if k in case]:
        ref.load(s)
    if "refused" in case:
        return [], [], [], [], [], [], [], [refusal(case)]
    return (
        [{"edge": e.get("edge", "V"), **ref.audit(case, {**e, "extra_points": beside(case, e)}, points)} for e in case["edges"]],
        [{"cut": n["cut"], **ref.audit_line({**case, "cut": n["cut"]}, n, 16)} for n in case["lines"]],
        [uref.rails(case)],
        [corner(case, [i, j]) for j in (0, 1) for i in (0, 1)],
        [weights(case)],
        [budget(case)],
        [line_spread(case)],
        [],
    )


NAMES = ["edges", "lines", "rails", "corners", "weights", "budgets", "line_spreads", "refusals"]


def report(cases, points):
    out = {n: [] for n in NAMES}
    for case in cases:
        for n, x in zip(NAMES, audit(case, points)):
            out[n] += x
    ok = bool(out["edges"] or out["refusals"]) and all(e["bounds_dominate"] for e in out["edges"])
    ok = ok and all(n["derivatives_equal"] for n in out["lines"])
    ok = ok and all(r["ok"] for n in NAMES[2:] for r in out[n])
    return {"schema": 1, "ok": ok, **out}


def main():
    a = argparse.ArgumentParser()
    a.add_argument("--points", type=int, default=64)
    a.add_argument("dumps", nargs="+")
    a = a.parse_args()
    cases = [c for p in a.dumps for c in json.loads(Path(p).read_text())]
    out = report(cases, a.points)
    json.dump(out, sys.stdout, indent=1)
    print()
    return 0 if out["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
