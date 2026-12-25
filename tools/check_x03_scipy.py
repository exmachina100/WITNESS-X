"""Supplemental X0.3 recurrence cross-check; does not execute the Rust code.
Run with Python, NumPy and SciPy installed. No runtime kernel dependency.
"""
import numpy as np
from scipy.interpolate import BSpline
from math import comb


def basis(k, p, t):
    n = len(k) - p - 1
    span = n - 1 if t == k[n] else np.searchsorted(k, t, side="right") - 1
    old = np.zeros((len(k) - 1, 4))
    old[span, 0] = 1.0
    for q in range(1, p + 1):
        new = np.zeros((len(old) - 1, 4))
        for i, d in enumerate(new):
            a, b = k[i + q] - k[i], k[i + q + 1] - k[i + 1]
            if a > 0 and old[i, 0] != 0:
                d[0] += (t - k[i]) / a * old[i, 0]
            if b > 0 and old[i + 1, 0] != 0:
                d[0] += (k[i + q + 1] - t) / b * old[i + 1, 0]
            for order in range(1, min(q, 3) + 1):
                if a > 0 and old[i, order - 1] != 0:
                    d[order] += q / a * old[i, order - 1]
                if b > 0 and old[i + 1, order - 1] != 0:
                    d[order] -= q / b * old[i + 1, order - 1]
        old = new
    return old


def jet(ku, pu, kv, pv, poles, weights, u, v):
    bu, bv = basis(ku, pu, u), basis(kv, pv, v)
    h, out = np.zeros((4, 4, 4)), np.zeros((4, 4, 3))
    for a in range(4):
        for b in range(4 - a):
            f = np.outer(bv[:, b], bu[:, a]) * weights
            h[a, b, :3] = (f[:, :, None] * poles).sum(axis=(0, 1))
            h[a, b, 3] = f.sum()
    for total in range(4):
        for a in range(total + 1):
            b = total - a
            p = h[a, b, :3].copy()
            for i in range(a + 1):
                for j in range(b + 1):
                    if i + j:
                        p -= comb(a, i) * comb(b, j) * h[i, j, 3] * out[a - i, b - j]
            out[a, b] = p / h[0, 0, 3]
    return out


def main():
    rng = np.random.default_rng(42)
    maxerr, count = 0.0, 0
    for p in range(1, 13):
        for _ in range(5):
            interior = np.sort(rng.uniform(0.1, 0.9, 5))
            k = np.r_[np.zeros(p + 1), interior, np.ones(p + 1)]
            n = len(k) - p - 1
            reference = BSpline(k, np.eye(n), p)
            for t in np.r_[0, interior, 1, rng.uniform(0, 1, 10)]:
                got = basis(k, p, t)
                for d in range(4):
                    expected = reference(t, nu=d) if d <= p else np.zeros(n)
                    err = np.max(np.abs(got[:, d] - expected) / (1 + np.abs(expected)))
                    maxerr = max(maxerr, err)
                    count += 1
                    assert np.allclose(got[:, d], expected, rtol=1e-10, atol=1e-8)
    print(f"Basis comparison: {count} derivative-vector cases; max scaled error {maxerr:.3g}")
    ku = np.array([0, 0, 0, 1, 1, 1.0])
    kv = np.array([0, 0, 1, 1.0])
    poles = np.array([[[1, 0, z], [1, 1, z], [0, 1, z]] for z in [0.0, 2.0]])
    weights = np.array([[1, 2**-0.5, 1]] * 2)
    errors = []
    for t in np.linspace(0, 1, 101):
        j = jet(ku, 2, kv, 1, poles, weights, t, 0.25)
        r, d, dd, ddd = j[0, 0, :2], j[1, 0, :2], j[2, 0, :2], j[3, 0, :2]
        errors.extend([abs(r @ r - 1), abs(r @ d), abs(d @ d + r @ dd),
                       abs(3 * d @ dd + r @ ddd), abs(j[0, 1, 2] - 2)])
    assert max(errors) < 1e-9
    print(f"Quarter-cylinder identities: {len(errors)} checks; max absolute residual {max(errors):.3g}")


if __name__ == "__main__":
    main()
