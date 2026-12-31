#!/usr/bin/env python3
"""Independent check of solved curved-trim transitions, standard library only.

Input: the exact binary64 dump written by
  WITNESS_CURVED_TRIM_DUMP=dump.json cargo test \
      --test boundary_curved_cylinder_transition dump_for

Every stored double is converted to an exact Fraction. Surface edge jets and
original support jets at the original trim point are evaluated exactly by
homogeneous Bernstein derivatives, with no kernel code. Only the final square
roots use 60-digit Decimal. Points are dense but finite: this is independent
numerical evidence, not the whole-domain proof, whose bounds are only
compared here.
"""
import json
import struct
import sys
from decimal import Decimal, getcontext
from fractions import Fraction as F
from math import comb

getcontext().prec = 60


def num(h):
    return F(struct.unpack(">d", bytes.fromhex(h))[0])


def vec(a):
    return [num(h) for h in a]


def bern(n, t, k):
    """k-th derivatives of the degree-n Bernstein basis at t."""
    if k == 0:
        return [comb(n, i) * t**i * (1 - t) ** (n - i) for i in range(n + 1)]
    if n == 0:
        return [F(0)]
    low = bern(n - 1, t, k - 1)
    pad = [F(0)] + low + [F(0)]
    return [n * (pad[i] - pad[i + 1]) for i in range(n + 1)]


def bezier_only(p, knots):
    assert knots == [F(0)] * (p + 1) + [F(1)] * (p + 1)


def jets(s, u, v):
    """Exact Cartesian jets through total order two."""
    pu, pv = s["pu"], s["pv"]
    bezier_only(pu, vec(s["ku"]))
    bezier_only(pv, vec(s["kv"]))
    p, w = s["P"], s["W"]
    bu = [bern(pu, u, k) for k in range(3)]
    bv = [bern(pv, v, k) for k in range(3)]
    h = {}
    for a in range(3):
        for b in range(3 - a):
            acc = [F(0)] * 4
            for j in range(pv + 1):
                for i in range(pu + 1):
                    c = bu[a][i] * bv[b][j]
                    if c:
                        k = j * (pu + 1) + i
                        c *= w[k]
                        for d in range(3):
                            acc[d] += c * p[3 * k + d]
                        acc[3] += c
            h[a, b] = acc
    out = {}
    for a, b in sorted(h, key=sum):
        q = h[a, b][:3]
        for i in range(a + 1):
            for j in range(b + 1):
                if i or j:
                    c = comb(a, i) * comb(b, j) * h[i, j][3]
                    q = [x - c * y for x, y in zip(q, out[a - i, b - j])]
        out[a, b] = [x / h[0, 0][3] for x in q]
    return out


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def dec(x):
    return Decimal(x.numerator) / Decimal(x.denominator)


def root(x):
    return dec(x).sqrt()


def shape(j):
    """World shape operator times |N|, exact, with N and |N|^2."""
    a, b = j[1, 0], j[0, 1]
    n = cross(a, b)
    m = dot(n, n)
    da = [x / m for x in cross(b, n)]
    db = [x / m for x in cross(n, a)]
    l, k, r = (dot(j[i], n) for i in [(2, 0), (1, 1), (0, 2)])
    mat = [
        [
            l * da[i] * da[c] + k * (da[i] * db[c] + db[i] * da[c]) + r * db[i] * db[c]
            for c in range(3)
        ]
        for i in range(3)
    ]
    return mat, n, m


def rational(coords, weights, t):
    n = len(weights) - 1
    b = bern(n, t, 0)
    d = len(coords) // (n + 1)
    w = sum(x * y for x, y in zip(b, weights))
    return [sum(b[i] * weights[i] * coords[d * i + k] for i in range(n + 1)) / w for k in range(d)]


def main():
    cases = json.load(open(sys.argv[1]))
    count = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    report = []
    ok = True
    for case in cases:
        for s in [case["surface"]] + [e["support"] for e in case["edges"]]:
            s["P"], s["W"] = vec(s["poles"]), vec(s["weights"])
        for e in case["edges"]:
            arc, aw = vec(e["arc_poles"]), vec(e["arc_weights"])
            phi, pw = vec(e["phi"]), vec(e["phi_weights"])
            worst = [Decimal(0)] * 3
            for i in range(count + 1):
                f = F(i, count)
                y = rational(phi, pw, f)[0]
                u, v = rational(arc, aw, 1 - y if e["reverse"] else y)
                x = jets(case["surface"], f, F(e["end"]))
                g = jets(e["support"], u, v)
                worst[0] = max(worst[0], root(dot(*[[a - b for a, b in zip(x[0, 0], g[0, 0])]] * 2)))
                sx, nx, mx = shape(x)
                sg, ng, mg = shape(g)
                c = cross(nx, ng)
                sine = (dec(dot(c, c)) / (dec(mx) * dec(mg))).sqrt()
                worst[1] = max(worst[1], sine * 180 / Decimal("3.14159265358979323846264338327950288"))
                rx, rg = root(mx), root(mg)
                sign = 1 if dot(nx, ng) > 0 else -1
                gap = sum(
                    (dec(sx[a][b]) / rx - sign * dec(sg[a][b]) / rg) ** 2
                    for a in range(3)
                    for b in range(3)
                ).sqrt()
                worst[2] = max(worst[2], gap)
            order = e["order"]
            proved = [Decimal(repr(p)) for p in e["proved"]]
            gates = [Decimal("1e-8"), Decimal("0.1"), Decimal("1e-7")]
            good = all(worst[k] <= proved[k] <= gates[k] for k in range(order + 1))
            # A G1 end of these fixtures genuinely differs in curvature.
            honest = order == 2 or worst[2] > Decimal("1e-3")
            ok &= good and honest
            report.append(
                {
                    "case": case["name"],
                    "end": e["end"],
                    "order": order,
                    "reversed_arc": e["reverse"],
                    "points": count + 1,
                    "actual_gap_mm": f"{worst[0]:.6e}",
                    "actual_angle_deg": f"{worst[1]:.6e}",
                    "actual_shape_gap_per_mm": f"{worst[2]:.6e}",
                    "proved": e["proved"][: order + 1],
                    "bounds_dominate": good,
                }
            )
    json.dump({"schema": 1, "ok": ok, "edges": report}, sys.stdout, indent=1)
    print()
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
