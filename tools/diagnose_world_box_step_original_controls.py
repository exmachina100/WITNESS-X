"""Independent diagnostic of the actual stored native rounded-box nets.

Input is the JSON written by the existing native fixture when
WX_WORLD_BOX_NETS is set. No generated idealized geometry or provider
fit is substituted. Compare the old maximum32 polynomial Hermite
approximation to the exact original full quadratic rational ISO controls.
"""
import json
import sys
import numpy as np
from measure_box_fillet_original_controls import basis, derivative, rational_curve


def lift(f, c, t):
    uv, dt = rational_curve(c, t)
    p, q = f["degrees"]
    w = np.array(f["weights"]).reshape(q + 1, p + 1)
    poles = np.array(f["poles"]).reshape(q + 1, p + 1, 3)
    h = np.concatenate([poles * w[:, :, None], w[:, :, None]], axis=2)
    u, v = uv[:, 0], uv[:, 1]
    bu, bv = basis(p, u), basis(q, v)
    du, dv = derivative(p, u), derivative(q, v)
    a = np.einsum("ni,nj,jik->nk", bu, bv, h)
    au = np.einsum("ni,nj,jik->nk", du, bv, h)
    av = np.einsum("ni,nj,jik->nk", bu, dv, h)
    xyz = a[:, :3] / a[:, 3, None]
    xu = (au[:, :3] - xyz * au[:, 3, None]) / a[:, 3, None]
    xv = (av[:, :3] - xyz * av[:, 3, None]) / a[:, 3, None]
    return xyz, xu * dt[:, 0, None] + xv * dt[:, 1, None]


def main(path):
    data = json.load(open(path))
    edges = {}
    for f in data["faces"]:
        for c in f["rings"][0]:
            ends, _ = lift(f, c, np.array([0.0, 1.0]))
            key = tuple(sorted(tuple(np.round(v, 7)) for v in ends))
            edges.setdefault(key, []).append((f, c))
    assert len(edges) == 56 and all(len(p) == 2 for p in edges.values())
    exact_count, failed_count, max_exact, max_old = 0, 0, 0.0, 0.0
    for (a, ca), (b, cb) in edges.values():
        ends, _ = lift(a, ca, np.array([0.0, 1.0]))
        other, _ = lift(b, cb, np.array([0.0, 1.0]))
        rev = np.linalg.norm(ends[0] - other[1]) < np.linalg.norm(ends[0] - other[0])
        worst = 0.0
        for i in range(32):
            t = np.linspace(0.0, 1.0, 33)
            stations = (i + t) / 32
            p, d = lift(a, ca, np.array([i / 32, (i + 1) / 32]))
            poly = np.array([p[0], p[0] + d[0] / 96, p[1] - d[1] / 96, p[1]])
            approx = basis(3, t) @ poly
            pa, _ = lift(a, ca, stations)
            pb, _ = lift(b, cb, 1 - stations if rev else stations)
            worst = max(worst, np.max(np.linalg.norm(approx - pa, axis=-1)),
                        np.max(np.linalg.norm(approx - pb, axis=-1)))
        failed_count += int(worst > 1e-6)
        max_old = max(max_old, worst)
        if a["degrees"] != [2, 1]:
            a, b, ca, cb = b, a, cb, ca
        uv = np.array(ca["poles"])
        if (a["degrees"] != [2, 1] or b["degrees"] != [2, 2]
                or len(ca["weights"]) != 2 or uv[0, 1] != uv[1, 1]
                or uv[0, 1] not in [0.0, 1.0] or sorted(uv[:, 0]) != [0.0, 1.0]):
            continue
        side = int(uv[0, 1])
        idx = np.arange(3 * side, 3 * side + 3)
        if uv[0, 0] > uv[1, 0]:
            idx = idx[::-1]
        p, w = np.array(a["poles"])[idx], np.array(a["weights"])[idx]
        if np.all(w == w[0]):
            continue
        t = np.linspace(0.0, 1.0, 4097)
        pa, _ = lift(a, ca, t)
        pb, _ = lift(b, cb, t)
        if np.linalg.norm(pa[0] - pb[-1]) < np.linalg.norm(pa[0] - pb[0]):
            pb = pb[::-1]
        r = basis(2, t) * w
        exact = (r @ p) / r.sum(axis=1)[:, None]
        max_exact = max(max_exact, np.max(np.linalg.norm(pa - exact, axis=-1)),
                        np.max(np.linalg.norm(pb - exact, axis=-1)))
        exact_count += 1
    print("old maximum32 actual sample failures", failed_count, "worst mm", max_old)
    print("exact stored ISO pairs", exact_count, "direct paired stations",
          2 * 4097 * exact_count, "worst mm", max_exact)
    assert failed_count == exact_count == 16 and max_exact < 1e-10


if __name__ == "__main__":
    main(sys.argv[1])
