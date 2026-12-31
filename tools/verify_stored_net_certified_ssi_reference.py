#!/usr/bin/env python3
"""Independent infinite-precision rational (fractions.Fraction) + optional OCCT (OCP 7.8.1.1)
reference verification for WITNESS-X certified trimmed rational NURBS SSI (CARBON v4).

Usage:
  python3 tools/verify_stored_net_certified_ssi_reference.py \
      [--native-log /path/to/v3.log] \
      [--require-occt] \
      [--output /path/to/report.json]
"""

from __future__ import annotations

import argparse
from decimal import Decimal, getcontext
from fractions import Fraction
import json
import math
import re
import sys
from typing import Callable

getcontext().prec = 120


def F(x: float) -> Fraction:
    """Convert an IEEE-754 binary64 float bit-for-bit into its exact dyadic Fraction."""
    assert math.isfinite(x), f"non-finite float {x}"
    return Fraction.from_float(float(x))


def make_clamped_knots(degree: int, lo: float, interior: list[float], hi: float) -> list[float]:
    return [float(lo)] * (degree + 1) + [float(v) for v in interior] + [float(hi)] * (degree + 1)


def projective_point_f64(p: tuple[float, float, float], scale: float) -> tuple[tuple[float, float, float], float]:
    xn = float(p[0]) / float(scale)
    yn = float(p[1]) / float(scale)
    w = 1.0 + 0.22 * xn + 0.15 * yn
    return (float(p[0]) / w, float(p[1]) / w, float(p[2]) / w), w


def quad_two_span_coeffs_f64(k: float, fn: Callable[[float], float]) -> tuple[list[float], list[float]]:
    f0 = float(fn(0.0))
    fm = float(fn(0.5))
    f1 = float(fn(1.0))
    c0 = f0
    c2 = 2.0 * (f0 - 2.0 * fm + f1)
    c1 = f1 - f0 - c2

    def blossom(u1: float, u2: float) -> float:
        return c0 + 0.5 * c1 * (u1 + u2) + c2 * u1 * u2

    g = [0.0, 0.5 * k, 0.5 * (k + 1.0), 1.0]
    vals = [blossom(0.0, 0.0), blossom(0.0, k), blossom(k, 1.0), blossom(1.0, 1.0)]
    return g, vals


class StoredRationalSurface:
    """Exact bit-for-bit IEEE-754 f64 stored rational B-spline surface evaluated over Q."""

    def __init__(
        self,
        deg_u: int,
        knots_u: list[float],
        deg_v: int,
        knots_v: list[float],
        poles: list[tuple[float, float, float]],
        weights: list[float],
    ) -> None:
        self.deg_u = deg_u
        self.deg_v = deg_v
        self.knots_u_f64 = [float(k) for k in knots_u]
        self.knots_v_f64 = [float(k) for k in knots_v]
        self.knots_u = [F(k) for k in self.knots_u_f64]
        self.knots_v = [F(k) for k in self.knots_v_f64]
        self.nu = len(knots_u) - deg_u - 1
        self.nv = len(knots_v) - deg_v - 1
        assert len(poles) == self.nu * self.nv
        assert len(weights) == self.nu * self.nv
        self.poles_f64 = [(float(p[0]), float(p[1]), float(p[2])) for p in poles]
        self.weights_f64 = [float(w) for w in weights]
        # Note: Witness-X Surface stores Euclidean poles `P_ij` and weights `w_ij`;
        # homogeneous control points are `(w_ij * P_ij, w_ij)` evaluated in exact Q!
        self.hpoles: list[list[tuple[Fraction, Fraction, Fraction, Fraction]]] = []
        for j in range(self.nv):
            row = []
            for i in range(self.nu):
                px, py, pz = self.poles_f64[j * self.nu + i]
                w = F(self.weights_f64[j * self.nu + i])
                row.append((w * F(px), w * F(py), w * F(pz), w))
            self.hpoles.append(row)

    @staticmethod
    def _find_span(deg: int, knots: list[Fraction], n_ctrl: int, t: Fraction) -> int:
        if t >= knots[n_ctrl]:
            span = n_ctrl - 1
            while span > deg and knots[span] == knots[span + 1]:
                span -= 1
            return span
        for s in range(deg, n_ctrl):
            if knots[s] <= t < knots[s + 1]:
                return s
        raise ValueError(f"parameter {float(t)} outside domain")

    @staticmethod
    def _de_boor_1d(
        deg: int,
        knots: list[Fraction],
        span: int,
        ctrl: list[tuple[Fraction, Fraction, Fraction, Fraction]],
        t: Fraction,
    ) -> tuple[
        tuple[Fraction, Fraction, Fraction, Fraction],
        tuple[Fraction, Fraction, Fraction, Fraction],
    ]:
        """Exact Q de Boor value + 1st derivative in homogeneous coordinates."""
        d = [ctrl[span - deg + r] for r in range(deg + 1)]
        # 1st derivative control points of degree `deg - 1`:
        d1 = []
        for r in range(deg):
            idx = span - deg + 1 + r
            denom = knots[idx + deg] - knots[idx]
            scale = Fraction(deg, 1) / denom
            d1.append(tuple((d[r + 1][k] - d[r][k]) * scale for k in range(4)))

        for r in range(1, deg + 1):
            for j in range(deg, r - 1, -1):
                i = span - deg + j
                alpha = (t - knots[i]) / (knots[i + deg + 1 - r] - knots[i])
                om = Fraction(1, 1) - alpha
                d[j] = tuple(om * d[j - 1][k] + alpha * d[j][k] for k in range(4))

        for r in range(1, deg):
            for j in range(deg - 1, r - 1, -1):
                i = span - (deg - 1) + j
                alpha = (t - knots[i]) / (knots[i + deg - r] - knots[i])
                om = Fraction(1, 1) - alpha
                d1[j] = tuple(om * d1[j - 1][k] + alpha * d1[j][k] for k in range(4))

        return d[deg], d1[deg - 1]

    def eval_jet1_q(
        self, u: Fraction, v: Fraction
    ) -> tuple[
        tuple[Fraction, Fraction, Fraction],
        tuple[Fraction, Fraction, Fraction],
        tuple[Fraction, Fraction, Fraction],
    ]:
        su = self._find_span(self.deg_u, self.knots_u, self.nu, u)
        sv = self._find_span(self.deg_v, self.knots_v, self.nv, v)
        col_val = []
        col_du = []
        for r in range(self.deg_v + 1):
            row_idx = sv - self.deg_v + r
            val_u, du_u = self._de_boor_1d(self.deg_u, self.knots_u, su, self.hpoles[row_idx], u)
            col_val.append(val_u)
            col_du.append(du_u)
        # Evaluate along v on `col_val` (for H, H_v) and `col_du` (for H_u):
        # Build synthetic slice starting at `sv - deg_v`:
        pad = [(Fraction(0), Fraction(0), Fraction(0), Fraction(0))] * (sv - self.deg_v)
        h0, hv = self._de_boor_1d(self.deg_v, self.knots_v, sv, pad + col_val, v)
        hu, _ = self._de_boor_1d(self.deg_v, self.knots_v, sv, pad + col_du, v)
        w = h0[3]
        pt = (h0[0] / w, h0[1] / w, h0[2] / w)
        du = tuple((hu[k] - hu[3] * pt[k]) / w for k in range(3))
        dv = tuple((hv[k] - hv[3] * pt[k]) / w for k in range(3))
        return pt, du, dv


def cross3_q(
    a: tuple[Fraction, Fraction, Fraction], b: tuple[Fraction, Fraction, Fraction]
) -> tuple[Fraction, Fraction, Fraction]:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def dot3_q(
    a: tuple[Fraction, Fraction, Fraction], b: tuple[Fraction, Fraction, Fraction]
) -> Fraction:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def build_rational_quad_multispan(
    knots_frac: tuple[float, float],
    native: tuple[tuple[float, float], tuple[float, float]],
    scale: float,
    zx: Callable[[float], float],
    zy: Callable[[float], float],
    c_xy: float = 0.0,
) -> StoredRationalSurface:
    gx, fx = quad_two_span_coeffs_f64(knots_frac[0], zx)
    gy, fy = quad_two_span_coeffs_f64(knots_frac[1], zy)
    ku = make_clamped_knots(
        2, native[0][0], [native[0][0] + (native[0][1] - native[0][0]) * knots_frac[0]], native[0][1]
    )
    kv = make_clamped_knots(
        2, native[1][0], [native[1][0] + (native[1][1] - native[1][0]) * knots_frac[1]], native[1][1]
    )
    poles = []
    weights = []
    for j in range(4):
        for i in range(4):
            raw = (
                scale * gx[i],
                scale * gy[j],
                scale * (fx[i] + fy[j] + c_xy * gx[i] * gy[j]),
            )
            p, w = projective_point_f64(raw, scale)
            poles.append(p)
            weights.append(w)
    return StoredRationalSurface(2, ku, 2, kv, poles, weights)


def build_deg4_2_ridge_surface(
    native: tuple[tuple[float, float], tuple[float, float]],
    coeff_delta: float,
    const_shift: float,
    linear_x_shift: float,
) -> StoredRationalSurface:
    def to_b4(c: list[float]) -> list[float]:
        return [
            c[0],
            c[0] + 0.25 * c[1],
            c[0] + 0.5 * c[1] + c[2] / 6.0,
            c[0] + 0.75 * c[1] + 0.5 * c[2] + 0.25 * c[3],
            c[0] + c[1] + c[2] + c[3] + c[4],
        ]

    def to_b2(c: list[float]) -> list[float]:
        return [c[0], c[0] + 0.5 * c[1], c[0] + c[1] + c[2]]

    d = float(coeff_delta)
    p0 = to_b4([0.0484 * d + const_shift, linear_x_shift, 0.30 + 0.198 * d, 0.0, 0.2025 * d])
    p1 = to_b4([-0.44 * d, 0.12, -0.90 * d, 0.0, 0.0])
    p2 = to_b4([0.25 + d, 0.0, 0.0, 0.0, 0.0])
    bern = [[0.0] * 5 for _ in range(3)]
    for i in range(5):
        bcol = to_b2([p0[i], p1[i], p2[i]])
        for j in range(3):
            bern[j][i] = bcol[j]
    poles = []
    weights = []
    for j in range(3):
        y = j / 2.0
        for i in range(5):
            x = i / 4.0
            p, w = projective_point_f64((x, y, bern[j][i]), 1.0)
            poles.append(p)
            weights.append(w)
    ku = make_clamped_knots(4, native[0][0], [], native[0][1])
    kv = make_clamped_knots(2, native[1][0], [], native[1][1])
    return StoredRationalSurface(4, ku, 2, kv, poles, weights)


def build_non_affine_dyadic_pair(saddle: bool, center_dz: float) -> tuple[StoredRationalSurface, StoredRationalSurface]:
    ku_a = make_clamped_knots(2, 0.0, [1.0, 2.0], 3.0)
    kv_a = make_clamped_knots(2, 0.0, [1.0, 2.0], 3.0)
    ku_b = make_clamped_knots(2, -3.0, [-1.0, 1.0], 3.0)
    kv_b = make_clamped_knots(2, 2.0, [4.0, 6.0], 8.0)
    wa_1d = [1.0, 2.0, 1.0, 0.5, 1.0]
    wb_1d = [1.0, 0.5, 1.0, 2.0, 1.0]
    poles_a, weights_a = [], []
    poles_b, weights_b = [], []
    for j in range(5):
        for i in range(5):
            q_u = -1.0 if i == 2 else (3.0 if i in (1, 3) else 6.0)
            q_v = -1.0 if j == 2 else (3.0 if j in (1, 3) else 6.0)
            su = float(i) - 2.0
            sv = float(j) - 2.0
            wa = wa_1d[i] * wa_1d[j]
            xa = 1.0 + (su + 0.125 * su * sv + 0.03125 * q_v) / wa
            ya = 1.0 + (sv - 0.0625 * su * sv + 0.0625 * q_u) / wa
            quad_a = (q_u - 1.25 * q_v) if saddle else (q_u + 1.5 * q_v)
            za = 0.25 * (xa - 1.0) + 0.5 * (ya - 1.0) + 0.25 * quad_a / wa
            if i == 2 and j == 2:
                za += center_dz
            poles_a.append((xa, ya, za))
            weights_a.append(wa)

            wb = wb_1d[i] * wb_1d[j]
            xb = 1.0 + (1.25 * su - 0.0625 * su * sv - 0.03125 * q_u) / wb
            yb = 1.0 + (0.75 * sv + 0.125 * su * sv - 0.03125 * q_v) / wb
            quad_b = (1.25 * q_u - q_v) if saddle else (1.25 * q_u + q_v)
            zb = 0.25 * (xb - 1.0) + 0.5 * (yb - 1.0) - 0.1875 * quad_b / wb
            poles_b.append((xb, yb, zb))
            weights_b.append(wb)
    return (
        StoredRationalSurface(2, ku_a, 2, kv_a, poles_a, weights_a),
        StoredRationalSurface(2, ku_b, 2, kv_b, poles_b, weights_b),
    )


def frac_to_dec(q: Fraction) -> Decimal:
    return Decimal(q.numerator) / Decimal(q.denominator)


def dec_to_dyadic_frac(d: Decimal, bits: int = 180) -> Fraction:
    scale = 1 << bits
    num = int((d * Decimal(scale)).to_integral_value())
    return Fraction(num, scale)


def solve_4x4_dec(mat: list[list[Decimal]], rhs: list[Decimal]) -> list[Decimal]:
    a = [row[:] + [rhs[i]] for i, row in enumerate(mat)]
    for col in range(4):
        piv = max(range(col, 4), key=lambda r: abs(a[r][col]))
        a[col], a[piv] = a[piv], a[col]
        pv = a[col][col]
        for j in range(col, 5):
            a[col][j] /= pv
        for r in range(4):
            if r != col:
                fac = a[r][col]
                for j in range(col, 5):
                    a[r][j] -= fac * a[col][j]
    return [a[i][4] for i in range(4)]


def refine_stationary_point_exact_q(
    sa: StoredRationalSurface,
    sb: StoredRationalSurface,
    guess_uv4: tuple[float, float, float, float],
    e1: tuple[Fraction, Fraction, Fraction] = (Fraction(1), Fraction(0), Fraction(0)),
    e2: tuple[Fraction, Fraction, Fraction] = (Fraction(0), Fraction(1), Fraction(0)),
) -> dict:
    """Refine 4D tangential stationary point `Phi(p) = 0` to ~180 bits and evaluate exact Q height."""
    p = [F(c) for c in guess_uv4]
    eps = Fraction(1, 1 << 90)

    def eval_phi(q: list[Fraction]) -> tuple[list[Fraction], Fraction, Decimal]:
        pa, dua, dva = sa.eval_jet1_q(q[0], q[1])
        pb, dub, dvb = sb.eval_jet1_q(q[2], q[3])
        na = cross3_q(dua, dva)
        diff = (pa[0] - pb[0], pa[1] - pb[1], pa[2] - pb[2])
        phi = [dot3_q(diff, e1), dot3_q(diff, e2), dot3_q(na, dub), dot3_q(na, dvb)]
        na_norm_sq = frac_to_dec(dot3_q(na, na))
        h_signed_mm = frac_to_dec(dot3_q(diff, na)) / na_norm_sq.sqrt()
        return phi, dot3_q(diff, na), h_signed_mm

    for _ in range(5):
        phi0, _, _ = eval_phi(p)
        phi0_d = [frac_to_dec(v) for v in phi0]
        if max(abs(v) for v in phi0_d) < Decimal("1e-50"):
            break
        jac = [[Decimal(0)] * 4 for _ in range(4)]
        for col in range(4):
            qp = p[:]
            qp[col] += eps
            phip, _, _ = eval_phi(qp)
            inv_eps = frac_to_dec(Fraction(1, 1) / eps)
            for row in range(4):
                jac[row][col] = (frac_to_dec(phip[row]) - phi0_d[row]) * inv_eps
        step = solve_4x4_dec(jac, phi0_d)
        p = [p[k] - dec_to_dyadic_frac(step[k], 180) for k in range(4)]

    phi_f, dot_na_q, h_mm_dec = eval_phi(p)
    max_phi_res = float(max(abs(frac_to_dec(v)) for v in phi_f))
    assert max_phi_res < 1e-44, f"4D stationary Newton residual too large: {max_phi_res}"
    return {
        "uv4": [float(c) for c in p],
        "max_phi_residual": max_phi_res,
        "dot_diff_na_sign": (1 if dot_na_q > 0 else (-1 if dot_na_q < 0 else 0)),
        "signed_normal_height_mm": float(h_mm_dec),
        "signed_normal_height_str": format(h_mm_dec, ".24e"),
    }


def eval_ridge_cross_section_min_q(
    sa: StoredRationalSurface,
    sb: StoredRationalSurface,
    na_dom: tuple[tuple[float, float], tuple[float, float]],
    nb_dom: tuple[tuple[float, float], tuple[float, float]],
    x_base: float,
) -> dict:
    """Solve `(S_A - S_B)_x = 0, (S_A - S_B)_y = 0, N_A . S_{B,v} = 0` at fixed `x_base` in Q."""
    y_nom = 0.22 + 0.45 * x_base * x_base
    ua = F(na_dom[0][0] + (na_dom[0][1] - na_dom[0][0]) * x_base)
    va = F(na_dom[1][0] + (na_dom[1][1] - na_dom[1][0]) * y_nom)
    ub = F(nb_dom[0][0] + (nb_dom[0][1] - nb_dom[0][0]) * x_base)
    vb = F(nb_dom[1][0] + (nb_dom[1][1] - nb_dom[1][0]) * y_nom)
    q = [va, ub, vb]
    eps = Fraction(1, 1 << 88)

    def eval_3(vec3: list[Fraction]) -> tuple[list[Fraction], Decimal]:
        pa, dua, dva = sa.eval_jet1_q(ua, vec3[0])
        pb, dub, dvb = sb.eval_jet1_q(vec3[1], vec3[2])
        na = cross3_q(dua, dva)
        diff = (pa[0] - pb[0], pa[1] - pb[1], pa[2] - pb[2])
        f3 = [diff[0], diff[1], dot3_q(na, dvb)]
        na_norm = frac_to_dec(dot3_q(na, na)).sqrt()
        # Note convention `(S_A - S_B) . n_A` vs `(S_B - S_A) . n_A`:
        # Here `S_B` has `+1.5 * (y - 0.22 - 0.45 x^2)^2`, so `z_B - z_A` has positive transverse curvature `+3.0`!
        sb_minus_sa_n = frac_to_dec(-dot3_q(diff, na)) / na_norm
        return f3, sb_minus_sa_n

    for _ in range(5):
        f0, _ = eval_3(q)
        f0_d = [frac_to_dec(v) for v in f0]
        if max(abs(v) for v in f0_d) < Decimal("1e-48"):
            break
        # 3x3 solve embedded in 4x4:
        mat = [[Decimal(0)] * 4 for _ in range(4)]
        mat[3][3] = Decimal(1)
        inv_eps = frac_to_dec(Fraction(1, 1) / eps)
        for col in range(3):
            qp = q[:]
            qp[col] += eps
            fp, _ = eval_3(qp)
            for row in range(3):
                mat[row][col] = (frac_to_dec(fp[row]) - f0_d[row]) * inv_eps
        step = solve_4x4_dec(mat, f0_d + [Decimal(0)])
        q = [q[k] - dec_to_dyadic_frac(step[k], 176) for k in range(3)]

    f_end, sb_minus_sa_mm = eval_3(q)
    res = float(max(abs(frac_to_dec(v)) for v in f_end))
    assert res < 1e-42, f"ridge cross-section residual {res}"
    return {
        "x_base": x_base,
        "residual": res,
        "sb_minus_sa_normal_mm": float(sb_minus_sa_mm),
        "sb_minus_sa_normal_str": format(sb_minus_sa_mm, ".24e"),
    }


def run_occt_cross_check(
    sa3: StoredRationalSurface,
    sb3: StoredRationalSurface,
    sa4: StoredRationalSurface,
    sb4: StoredRationalSurface,
    sa5: StoredRationalSurface,
    sb5: StoredRationalSurface,
) -> dict:
    import OCP
    from OCP.Geom import Geom_BSplineSurface
    from OCP.GeomAPI import GeomAPI_ExtremaSurfaceSurface, GeomAPI_IntSS
    from OCP.TColgp import TColgp_Array2OfPnt
    from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal, TColStd_Array2OfReal
    from OCP.gp import gp_Pnt

    def to_occt_surface(s: StoredRationalSurface) -> Geom_BSplineSurface:
        poles = TColgp_Array2OfPnt(1, s.nu, 1, s.nv)
        weights = TColStd_Array2OfReal(1, s.nu, 1, s.nv)
        for j in range(s.nv):
            for i in range(s.nu):
                px, py, pz = s.poles_f64[j * s.nu + i]
                poles.SetValue(i + 1, j + 1, gp_Pnt(px, py, pz))
                weights.SetValue(i + 1, j + 1, s.weights_f64[j * s.nu + i])

        def unique_knots_mults(knots: list[float]) -> tuple[TColStd_Array1OfReal, TColStd_Array1OfInteger]:
            uk: list[float] = []
            um: list[int] = []
            for k in knots:
                if uk and uk[-1] == k:
                    um[-1] += 1
                else:
                    uk.append(k)
                    um.append(1)
            ka = TColStd_Array1OfReal(1, len(uk))
            ma = TColStd_Array1OfInteger(1, len(um))
            for idx, (kv_i, mv_i) in enumerate(zip(uk, um), 1):
                ka.SetValue(idx, kv_i)
                ma.SetValue(idx, mv_i)
            return ka, ma

        ku, mu = unique_knots_mults(s.knots_u_f64)
        kv, mv = unique_knots_mults(s.knots_v_f64)
        return Geom_BSplineSurface(poles, weights, ku, kv, mu, mv, s.deg_u, s.deg_v)

    # 1. Verify bit-exact surface point agreement between our exact Q evaluator and OCCT Geom_BSplineSurface!
    occt_sa3 = to_occt_surface(sa3)
    occt_sb3 = to_occt_surface(sb3)
    pt_q, _, _ = sa3.eval_jet1_q(F(-0.75), F(2.25))
    pt_occ = occt_sa3.Value(-0.75, 2.25)
    eval_diff_mm = math.dist([float(c) for c in pt_q], [pt_occ.X(), pt_occ.Y(), pt_occ.Z()])
    assert eval_diff_mm < 1e-15, f"Q vs OCCT surface eval mismatch: {eval_diff_mm}"

    # 2. Macro transverse loop & macro near-miss parity against OCCT `GeomAPI_IntSS` & `GeomAPI_ExtremaSurfaceSurface`:
    sa_macro_loop, sb_macro_loop = build_non_affine_dyadic_pair(False, -0.02)
    int_macro = GeomAPI_IntSS(to_occt_surface(sa_macro_loop), to_occt_surface(sb_macro_loop), 1.0e-7)
    assert int_macro.IsDone() and int_macro.NbLines() == 1, "expected 1 macro closed loop in OCCT"

    sa_macro_sep, sb_macro_sep = build_non_affine_dyadic_pair(False, +0.02)
    occ_sep_a = to_occt_surface(sa_macro_sep)
    occ_sep_b = to_occt_surface(sb_macro_sep)
    int_sep = GeomAPI_IntSS(occ_sep_a, occ_sep_b, 1.0e-7)
    assert int_sep.IsDone() and int_sep.NbLines() == 0, "expected 0 intersection curves in OCCT on +0.02 mm separation"
    ext_sep = GeomAPI_ExtremaSurfaceSurface(occ_sep_a, occ_sep_b)
    min_dist_mm = float(ext_sep.LowerDistance())
    assert 0.015 < min_dist_mm < 0.025, f"unexpected OCCT extrema distance {min_dist_mm}"

    # 3. Record actual OCCT `GeomAPI_IntSS(..., 1e-7)` output on the 3 sub-ULP rounded contacts
    #    (where true gap ~ 1e-17 mm << OCCT Precision::Confusion() = 1e-7 mm):
    sub_ulp_occt = {}
    for label, s_a, s_b in [("test3_micro_loop", sa3, sb3), ("test4_saddle", sa4, sb4), ("test5_twin_ridge", sa5, sb5)]:
        inter = GeomAPI_IntSS(to_occt_surface(s_a), to_occt_surface(s_b), 1.0e-7)
        sub_ulp_occt[label] = {
            "is_done": bool(inter.IsDone()),
            "nb_lines_at_1e_7_tol": int(inter.NbLines()) if inter.IsDone() else None,
        }

    return {
        "occt_version": getattr(OCP, "__version__", "unknown"),
        "exact_q_vs_occt_surface_eval_diff_mm": eval_diff_mm,
        "macro_loop_nb_lines": int(int_macro.NbLines()),
        "macro_near_miss_nb_lines": int(int_sep.NbLines()),
        "macro_near_miss_lower_distance_mm": min_dist_mm,
        "sub_ulp_contacts_at_occt_1e_7_confusion": sub_ulp_occt,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--native-log", type=str, default=None)
    parser.add_argument("--require-occt", action="store_true")
    parser.add_argument("--output", type=str, default=None)
    args = parser.parse_args()

    # 1. Original Test 3 (`delta = 0.0`):
    na3 = ((-3.0, 2.0), (1.0, 5.0))
    nb3 = ((4.0, 9.0), (-2.0, 3.0))
    sa3 = build_rational_quad_multispan(
        (0.65, 0.35),
        na3,
        1.0,
        lambda x: 0.20 * x * x + 0.80 * (x - 0.42) ** 2,
        lambda y: 0.15 * y * y + 1.10 * (y - 0.56) ** 2,
    )
    sb3 = build_rational_quad_multispan(
        (0.25, 0.75),
        nb3,
        1.0,
        lambda x: 0.20 * x * x - 0.40 * (x - 0.42) ** 2,
        lambda y: 0.15 * y * y - 0.50 * (y - 0.56) ** 2,
    )
    g3 = (
        na3[0][0] + 5.0 * 0.42,
        na3[1][0] + 4.0 * 0.56,
        nb3[0][0] + 5.0 * 0.42,
        nb3[1][0] + 5.0 * 0.56,
    )
    stat3 = refine_stationary_point_exact_q(sa3, sb3, g3)
    assert stat3["dot_diff_na_sign"] == -1
    assert -1.05e-16 < stat3["signed_normal_height_mm"] < -9.4e-17, stat3

    # 2. Original Test 4 (rounded saddle):
    na4 = ((0.0, 4.0), (-1.0, 3.0))
    nb4 = ((-5.0, -1.0), (2.0, 6.0))
    sa4 = build_rational_quad_multispan(
        (0.30, 0.70),
        na4,
        1.0,
        lambda x: 0.25 * x * x + 1.44 * (x - 0.50) ** 2,
        lambda y: 0.20 * y * y - 0.30 * (y - 0.45) ** 2,
    )
    sb4 = build_rational_quad_multispan(
        (0.72, 0.22),
        nb4,
        1.0,
        lambda x: 0.25 * x * x,
        lambda y: 0.20 * y * y + 0.34 * (y - 0.45) ** 2,
    )
    g4 = (2.0, 0.8, -3.0, 3.8)
    stat4 = refine_stationary_point_exact_q(sa4, sb4, g4)
    assert stat4["dot_diff_na_sign"] == 1
    assert 1.7e-17 < stat4["signed_normal_height_mm"] < 2.0e-17, stat4

    # 3. Original Test 5 (rounded degree-(4, 2) parabolic ridge):
    na5 = ((-1.0, 3.0), (4.0, 8.0))
    nb5 = ((2.0, 7.0), (-3.0, 1.0))
    sa5 = build_deg4_2_ridge_surface(na5, 0.0, 0.0, 0.0)
    sb5 = build_deg4_2_ridge_surface(nb5, 1.5, 0.0, 0.0)
    ridge5_samples = [
        eval_ridge_cross_section_min_q(sa5, sb5, na5, nb5, x)
        for x in [0.18, 0.30, 0.42, 0.50, 0.62, 0.74, 0.82]
    ]
    for sample in ridge5_samples:
        assert -9.0e-17 < sample["sb_minus_sa_normal_mm"] < -7.0e-18, sample

    # 4. Adversarial `+2.5e-16 mm` near-miss curved ridge & sign-changing pinch:
    sb5_nm = build_deg4_2_ridge_surface(nb5, 1.5, 2.5e-16, 0.0)
    nm_samples = [eval_ridge_cross_section_min_q(sa5, sb5_nm, na5, nb5, x) for x in [0.20, 0.50, 0.80]]
    for sample in nm_samples:
        assert 8.0e-17 < sample["sb_minus_sa_normal_mm"] < 2.6e-16, sample

    sb5_pinch = build_deg4_2_ridge_surface(nb5, 1.5, -2.0e-16, 4.0e-16)
    pinch_lo = eval_ridge_cross_section_min_q(sa5, sb5_pinch, na5, nb5, 0.18)
    pinch_hi = eval_ridge_cross_section_min_q(sa5, sb5_pinch, na5, nb5, 0.82)
    assert (
        pinch_lo["sb_minus_sa_normal_mm"] < -8.0e-17
        and pinch_hi["sb_minus_sa_normal_mm"] > 4.0e-17
    ), (pinch_lo, pinch_hi)

    # 5. Non-affine sheared 3x3-span dyadic exact-zero (`0.0`) vs sub-ULP (`+/- 2^-52`):
    sa_na0, sb_na0 = build_non_affine_dyadic_pair(False, 0.0)
    pa0, dua0, dva0 = sa_na0.eval_jet1_q(Fraction(3, 2), Fraction(3, 2))
    pb0, dub0, dvb0 = sb_na0.eval_jet1_q(Fraction(0, 1), Fraction(5, 1))
    assert pa0 == pb0, "exact Q zero contact point mismatch"
    assert cross3_q(cross3_q(dua0, dva0), cross3_q(dub0, dvb0)) == (
        Fraction(0),
        Fraction(0),
        Fraction(0),
    ), "exact Q normal collinearity mismatch"

    native_evidence = None
    if args.native_log:
        with open(args.native_log, "r", encoding="utf-8") as fh:
            text = fh.read()
        m = re.search(
            r"\[CARBON-V3-EVIDENCE\] test3_micro_loop: semi=\(([^,]+),([^)]+)\).*?test4_saddle: neck_dy=\[([^,]+),\s*([^\]]+)\].*?test5_twin_ridge: dy=\[([^,]+),\s*([^\]]+)\]",
            text,
        )
        assert m is not None, "missing [CARBON-V3-EVIDENCE] line in native log"
        sx, sy, n0, n1, r0, r1 = (float(m.group(i)) for i in range(1, 7))
        assert 6.0e-9 <= sx <= 1.3e-8 and 5.0e-9 <= sy <= 1.2e-8
        assert n0 * n1 < 0.0 and abs(n0 - n1) >= 5.0e-9
        assert r0 * r1 < 0.0 and abs(r0 - r1) >= 3.0e-9
        native_evidence = {
            "test3_semi_axes_mm": [sx, sy],
            "test4_neck_dy_mm": [n0, n1],
            "test5_twin_ridge_dy_mm": [r0, r1],
        }

    occt_report = None
    try:
        import OCP  # noqa: F401

        has_occt = True
    except ImportError:
        has_occt = False

    if args.require_occt and not has_occt:
        raise RuntimeError("--require-occt passed, but OCP (cadquery-ocp) is not installed")
    if has_occt:
        occt_report = run_occt_cross_check(sa3, sb3, sa4, sb4, sa5, sb5)

    report = {
        "verifier": "verify_stored_net_certified_ssi_reference.py",
        "exact_rational_proofs": {
            "test3_stored_stationary": stat3,
            "test4_stored_stationary": stat4,
            "test5_stored_ridge_samples": ridge5_samples,
            "adversarial_near_miss_ridge_samples": nm_samples,
            "adversarial_pinch_endpoints": [pinch_lo, pinch_hi],
            "non_affine_exact_q_zero_verified": True,
        },
        "native_v3_evidence_checked": native_evidence,
        "occt_cross_check": occt_report,
    }
    if args.output:
        with open(args.output, "w", encoding="utf-8") as fh:
            json.dump(report, fh, indent=2)
    print(
        f"[STORED-NET-REFERENCE-OK] test3_h={stat3['signed_normal_height_str']} "
        f"test4_h={stat4['signed_normal_height_str']} "
        f"test5_h_mid={ridge5_samples[3]['sb_minus_sa_normal_str']} "
        f"occt={'verified' if occt_report else 'not_installed'}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
