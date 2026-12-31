//! Singularity discovery, Morse relative-curvature Hessian classification,
//! 4D interval Krawczyk & Monge convexity verification, saddle branch-point
//! 4-leg continuation, and rank-1 tangential intersection curve tracing.
use super::interval::{
    active_span_indices, add3, cross3, dot3, eval_surface_box_jets, invert_3x3, scale3, sub3, Iv,
    IvR,
};
use crate::{
    cross, distance,
    enclosure::RefinedCandidate,
    intersection::{
        validate_paired_pcurves, KnotCellId, KnotEvent, KnotJoint, PairedPcurveSegment,
    },
    norm,
    nurbs::{Axis, Surface},
    trim::UvCurve,
    Error, Point,
};

fn dot(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn sub(a: Point, b: Point) -> Point {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn scale(a: Point, c: f64) -> Point {
    [a[0] * c, a[1] * c, a[2] * c]
}

fn unit(v: Point) -> Option<Point> {
    let n = norm(v);
    (n.is_finite() && n > 1e-15).then(|| scale(v, 1.0 / n))
}

/// Orthonormal frame `(e1, e2, n)` with `n` unit surface normal.
pub(super) fn tangent_frame(n: Point) -> Option<(Point, Point, Point)> {
    let n = unit(n)?;
    let seed = if n[0].abs() < 0.8 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let e1 = unit(cross(seed, n))?;
    let e2 = unit(cross(n, e1))?;
    Some((e1, e2, n))
}

fn solve_4x4(mut m: [[f64; 5]; 4]) -> Option<[f64; 4]> {
    for row in &mut m {
        let s = row[..4].iter().map(|x| x.abs()).fold(0.0_f64, f64::max);
        if !s.is_finite() || s <= 1e-18 {
            return None;
        }
        for x in row {
            *x /= s;
        }
    }
    for k in 0..4 {
        let piv = (k..4).max_by(|&i, &j| m[i][k].abs().total_cmp(&m[j][k].abs()))?;
        m.swap(k, piv);
        let p = m[k][k];
        if !p.is_finite() || p.abs() <= 1e-13 {
            return None;
        }
        for x in &mut m[k][k..] {
            *x /= p;
        }
        let prow = m[k];
        for (i, row) in m.iter_mut().enumerate() {
            if i == k {
                continue;
            }
            let f = row[k];
            for (x, &y) in row[k..].iter_mut().zip(&prow[k..]) {
                *x -= f * y;
            }
        }
    }
    let out = m.map(|r| r[4]);
    out.iter().all(|x| x.is_finite()).then_some(out)
}

fn invert_4x4(a: [[f64; 4]; 4]) -> Option<[[f64; 4]; 4]> {
    let mut cols = [[0.0; 4]; 4];
    for (c, col) in cols.iter_mut().enumerate() {
        let mut aug = [[0.0; 5]; 4];
        for r in 0..4 {
            aug[r][..4].copy_from_slice(&a[r]);
            aug[r][4] = if r == c { 1.0 } else { 0.0 };
        }
        *col = solve_4x4(aug)?;
    }
    Some(std::array::from_fn(|r| std::array::from_fn(|c| cols[c][r])))
}

fn invert_2x2(m: [[f64; 2]; 2]) -> Option<[[f64; 2]; 2]> {
    let det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
    let scale = (m[0][0].hypot(m[0][1])) * (m[1][0].hypot(m[1][1]));
    if !det.is_finite() || !scale.is_finite() || det.abs() <= 1e-12 * scale.max(1e-30) {
        return None;
    }
    Some([
        [m[1][1] / det, -m[0][1] / det],
        [-m[1][0] / det, m[0][0] / det],
    ])
}

#[derive(Clone, Copy, Debug)]
pub(super) struct RelativeHessianInfo {
    pub e1: Point,
    pub e2: Point,
    pub normal_a: Point,
    pub ja_inv: [[f64; 2]; 2],
    pub jb_inv: [[f64; 2]; 2],
    pub eigenvalues: [f64; 2],
    pub eigenvectors_2d: [[f64; 2]; 2],
    pub det: f64,
    pub xyz_a: Point,
    pub xyz_b: Point,
    pub gap_mm: f64,
    pub signed_normal_gap_mm: f64,
    pub normal_angle_deg: f64,
}

/// Evaluate exact 2-jet relative geometry and world-frame Relative Curvature
/// Hessian `H_rel = J_A^{-T} L_A J_A^{-1} - J_B^{-T} L_B J_B^{-1}` at `p`.
pub(super) fn analyze_relative_hessian(
    a: &Surface,
    b: &Surface,
    p: [f64; 4],
) -> Option<RelativeHessianInfo> {
    let ja = a.jet_ordered(p[0], p[1], 2).ok()?;
    let jb = b.jet_ordered(p[2], p[3], 2).ok()?;
    let na_raw = cross(ja[1][0], ja[0][1]);
    let nb_raw = cross(jb[1][0], jb[0][1]);
    let na = unit(na_raw)?;
    let nb = unit(nb_raw)?;
    let (e1, e2, _) = tangent_frame(na)?;

    let j_mat_a = [
        [dot(e1, ja[1][0]), dot(e1, ja[0][1])],
        [dot(e2, ja[1][0]), dot(e2, ja[0][1])],
    ];
    let j_mat_b = [
        [dot(e1, jb[1][0]), dot(e1, jb[0][1])],
        [dot(e2, jb[1][0]), dot(e2, jb[0][1])],
    ];
    let ja_inv = invert_2x2(j_mat_a)?;
    let jb_inv = invert_2x2(j_mat_b)?;

    // Both second fundamental matrices projected onto `na` so normal sign is consistent.
    let la = [
        [dot(na, ja[2][0]), dot(na, ja[1][1])],
        [dot(na, ja[1][1]), dot(na, ja[0][2])],
    ];
    let lb_sign = dot(nb, na);
    if !lb_sign.is_finite() || lb_sign.abs() <= 0.1 {
        return None;
    }
    let lb = [
        [dot(nb, jb[2][0]) / lb_sign, dot(nb, jb[1][1]) / lb_sign],
        [dot(nb, jb[1][1]) / lb_sign, dot(nb, jb[0][2]) / lb_sign],
    ];
    let cong = |inv: [[f64; 2]; 2], l: [[f64; 2]; 2]| -> [[f64; 2]; 2] {
        // inv^T * l * inv
        let mut out = [[0.0; 2]; 2];
        for i in 0..2 {
            for j in 0..2 {
                let mut s = 0.0;
                for r in 0..2 {
                    for c in 0..2 {
                        s += inv[r][i] * l[r][c] * inv[c][j];
                    }
                }
                out[i][j] = s;
            }
        }
        out
    };
    let ha = cong(ja_inv, la);
    let hb = cong(jb_inv, lb);
    let h11 = ha[0][0] - hb[0][0];
    let h22 = ha[1][1] - hb[1][1];
    let h12 = 0.5 * ((ha[0][1] - hb[0][1]) + (ha[1][0] - hb[1][0]));

    let tr = h11 + h22;
    let disc = ((h11 - h22) * (h11 - h22) + 4.0 * h12 * h12).sqrt();
    let k1 = 0.5 * (tr - disc);
    let k2 = 0.5 * (tr + disc);
    let det = h11 * h22 - h12 * h12;
    let w1 = {
        let c1 = [h12, k1 - h11];
        let c2 = [k1 - h22, h12];
        let n1 = c1[0].hypot(c1[1]);
        let n2 = c2[0].hypot(c2[1]);
        if n1 >= n2 && n1 > 1e-15 {
            [c1[0] / n1, c1[1] / n1]
        } else if n2 > 1e-15 {
            [c2[0] / n2, c2[1] / n2]
        } else {
            [1.0, 0.0]
        }
    };
    let w2 = [-w1[1], w1[0]];

    let angle = norm(cross(na, nb)).atan2(dot(na, nb).abs()).to_degrees();
    let diff = sub(ja[0][0], jb[0][0]);
    let gap_mm = norm(diff);
    let signed_normal_gap_mm = dot(na, diff);
    if !k1.is_finite() || !k2.is_finite() || !det.is_finite() || !gap_mm.is_finite() {
        return None;
    }
    Some(RelativeHessianInfo {
        e1,
        e2,
        normal_a: na,
        ja_inv,
        jb_inv,
        eigenvalues: [k1, k2],
        eigenvectors_2d: [w1, w2],
        det,
        xyz_a: ja[0][0],
        xyz_b: jb[0][0],
        gap_mm,
        signed_normal_gap_mm,
        normal_angle_deg: angle,
    })
}

/// Damped Newton solver for the 4x4 tangential stationary point equations
/// `Phi(u_A, v_A, u_B, v_B) = 0` inside `bounds`.
pub(super) fn solve_tangential_stationary_point(
    a: &Surface,
    b: &Surface,
    bounds: [[f64; 2]; 4],
    guess: [f64; 4],
    char_len: f64,
) -> Option<([f64; 4], RelativeHessianInfo)> {
    let ja0 = a.jet_ordered(guess[0], guess[1], 1).ok()?;
    let jb0 = b.jet_ordered(guess[2], guess[3], 1).ok()?;
    let na0 = cross(ja0[1][0], ja0[0][1]);
    let area_a0 = norm(na0);
    let sbu0 = norm(jb0[1][0]);
    let sbv0 = norm(jb0[0][1]);
    if area_a0 <= 1e-15 || sbu0 <= 1e-15 || sbv0 <= 1e-15 {
        return None;
    }
    let (e1, e2, _) = tangent_frame(na0)?;
    let s0 = 1.0 / char_len.max(1e-6);
    let s2 = 1.0 / (area_a0 * sbu0);
    let s3 = 1.0 / (area_a0 * sbv0);

    let eval_phi = |q: [f64; 4]| -> Option<([f64; 4], [[f64; 4]; 4])> {
        for (x, [lo, hi]) in q.into_iter().zip(bounds) {
            if !x.is_finite() || x < lo || x > hi {
                return None;
            }
        }
        let ja = a.jet_ordered(q[0], q[1], 2).ok()?;
        let jb = b.jet_ordered(q[2], q[3], 2).ok()?;
        let d = sub(ja[0][0], jb[0][0]);
        let na = cross(ja[1][0], ja[0][1]);
        let dna_du = [
            cross(ja[2][0], ja[0][1])[0] + cross(ja[1][0], ja[1][1])[0],
            cross(ja[2][0], ja[0][1])[1] + cross(ja[1][0], ja[1][1])[1],
            cross(ja[2][0], ja[0][1])[2] + cross(ja[1][0], ja[1][1])[2],
        ];
        let dna_dv = [
            cross(ja[1][1], ja[0][1])[0] + cross(ja[1][0], ja[0][2])[0],
            cross(ja[1][1], ja[0][1])[1] + cross(ja[1][0], ja[0][2])[1],
            cross(ja[1][1], ja[0][1])[2] + cross(ja[1][0], ja[0][2])[2],
        ];
        let phi = [
            s0 * dot(e1, d),
            s0 * dot(e2, d),
            s2 * dot(na, jb[1][0]),
            s3 * dot(na, jb[0][1]),
        ];
        let jac = [
            [
                s0 * dot(e1, ja[1][0]),
                s0 * dot(e1, ja[0][1]),
                -s0 * dot(e1, jb[1][0]),
                -s0 * dot(e1, jb[0][1]),
            ],
            [
                s0 * dot(e2, ja[1][0]),
                s0 * dot(e2, ja[0][1]),
                -s0 * dot(e2, jb[1][0]),
                -s0 * dot(e2, jb[0][1]),
            ],
            [
                s2 * dot(dna_du, jb[1][0]),
                s2 * dot(dna_dv, jb[1][0]),
                s2 * dot(na, jb[2][0]),
                s2 * dot(na, jb[1][1]),
            ],
            [
                s3 * dot(dna_du, jb[0][1]),
                s3 * dot(dna_dv, jb[0][1]),
                s3 * dot(na, jb[1][1]),
                s3 * dot(na, jb[0][2]),
            ],
        ];
        Some((phi, jac))
    };

    let norm_phi = |f: [f64; 4]| (f[0] * f[0] + f[1] * f[1] + f[2] * f[2] + f[3] * f[3]).sqrt();
    let mut p = std::array::from_fn(|k| guess[k].clamp(bounds[k][0], bounds[k][1]));
    for _ in 0..24 {
        let (phi, jac) = eval_phi(p)?;
        let res = norm_phi(phi);
        if res <= 1e-13 {
            let info = analyze_relative_hessian(a, b, p)?;
            return Some((p, info));
        }
        let mut aug = [[0.0; 5]; 4];
        for r in 0..4 {
            for c in 0..4 {
                aug[r][c] = jac[r][c];
            }
            aug[r][4] = -phi[r];
        }
        let step = solve_4x4(aug)?;
        let mut accepted = None;
        for j in 0..12 {
            let f = 0.5_f64.powi(j);
            let trial: [f64; 4] =
                std::array::from_fn(|k| (p[k] + f * step[k]).clamp(bounds[k][0], bounds[k][1]));
            if let Some((phi_next, _)) = eval_phi(trial) {
                if norm_phi(phi_next) < res {
                    accepted = Some(trial);
                    break;
                }
            }
        }
        p = accepted?;
    }
    let (phi, _) = eval_phi(p)?;
    if norm_phi(phi) <= 1e-11 {
        let info = analyze_relative_hessian(a, b, p)?;
        Some((p, info))
    } else {
        None
    }
}

#[derive(Clone, Copy, Debug)]
pub(super) enum MorseBoxCertificate {
    /// Strictly convex/concave Monge difference on surjective 2D Monge charts covering
    /// `box4` with strictly same-signed critical height `h(x*)`: proves `S_A != S_B`
    /// everywhere on `box4` with positive 3D Euclidean lower bound!
    NearMissSeparated { gap_lower_mm: f64 },
    /// Strictly convex/concave Monge difference with strictly opposite-signed critical
    /// height `h(x*)` (`pos_def && h_star.hi < 0` or `neg_def && h_star.lo > 0`):
    /// proves a genuine closed penetration loop surrounds `p*` (never an isolated tangency!).
    PenetrationMicroLoop,
    /// 192-bit Krawczyk-certified sub-ULP opposite-signed elliptic stationary height
    /// (`|h(p*)| > 0`, e.g. `~1e-17 mm` from IEEE-754 control-net rounding):
    /// proves a genuine closed penetration micro-loop surrounds `p_star_bf`.
    SubUlpPenetrationMicroLoop {
        p_star_bf: [super::big_float::Bf; 4],
        signed_height_bf: super::big_float::Bf,
    },
    /// 192-bit Krawczyk-certified non-zero hyperbolic saddle stationary height
    /// (`det(H_rel) < 0` and `0 notin h_192(p*)`):
    /// proves the true level set is two disjoint smooth hyperbola branches across the neck.
    SubUlpSaddleHyperbolas {
        p_star_bf: [super::big_float::Bf; 4],
        signed_height_bf: super::big_float::Bf,
    },
    /// Krawczyk-unique stationary point with `S_A(p*) - S_B(p*) == [0, 0]^3` and
    /// `Phi(p*) == [0, 0]^4` in outward interval arithmetic + strictly definite Monge Hessian.
    IsolatedTangency,
    /// Krawczyk-unique stationary point with `S_A(p*) - S_B(p*) == [0, 0]^3` and
    /// `Phi(p*) == [0, 0]^4` in outward interval arithmetic + strictly indefinite Monge Hessian.
    BranchPoint,
}

pub(super) fn find_owning_span(axis: &Axis, range: [f64; 2]) -> Option<usize> {
    active_span_indices(axis)
        .into_iter()
        .find(|&i| axis.knots()[i] <= range[0] && range[1] <= axis.knots()[i + 1])
}

pub(super) fn interval_invert_2x2(m: [[Iv; 2]; 2]) -> IvR<[[Iv; 2]; 2]> {
    let det = m[0][0].mul(m[1][1])?.sub(m[0][1].mul(m[1][0])?)?;
    Ok([
        [
            m[1][1].div_nonzero(det)?,
            Iv::ZERO.sub(m[0][1])?.div_nonzero(det)?,
        ],
        [
            Iv::ZERO.sub(m[1][0])?.div_nonzero(det)?,
            m[0][0].div_nonzero(det)?,
        ],
    ])
}

pub(super) fn monge_xy_box_iv(
    surface: &Surface,
    span: [usize; 2],
    uv: [[f64; 2]; 2],
    origin: Point,
    e1: Point,
    e2: Point,
) -> IvR<[Iv; 2]> {
    let orig = [
        Iv::point(origin[0])?,
        Iv::point(origin[1])?,
        Iv::point(origin[2])?,
    ];
    let e1v = [Iv::point(e1[0])?, Iv::point(e1[1])?, Iv::point(e1[2])?];
    let e2v = [Iv::point(e2[0])?, Iv::point(e2[1])?, Iv::point(e2[2])?];
    let c = [
        (uv[0][0] + 0.5 * (uv[0][1] - uv[0][0])).clamp(uv[0][0], uv[0][1]),
        (uv[1][0] + 0.5 * (uv[1][1] - uv[1][0])).clamp(uv[1][0], uv[1][1]),
    ];
    let pc = eval_surface_box_jets(surface, span, [[c[0], c[0]], [c[1], c[1]]], 0)?.point;
    let j = eval_surface_box_jets(surface, span, uv, 1)?;
    let du = Iv::checked(uv[0][0], uv[0][1])?.sub(Iv::point(c[0])?)?;
    let dv = Iv::checked(uv[1][0], uv[1][1])?.sub(Iv::point(c[1])?)?;

    let d_box = sub3(j.point, orig)?;
    let direct0 = dot3(e1v, d_box)?;
    let direct1 = dot3(e2v, d_box)?;

    let dc = sub3(pc, orig)?;
    let mvt0 = dot3(e1v, dc)?
        .add(dot3(e1v, j.du)?.mul(du)?)?
        .add(dot3(e1v, j.dv)?.mul(dv)?)?;
    let mvt1 = dot3(e2v, dc)?
        .add(dot3(e2v, j.du)?.mul(du)?)?
        .add(dot3(e2v, j.dv)?.mul(dv)?)?;
    Ok([
        mvt0.intersect(direct0).unwrap_or(mvt0),
        mvt1.intersect(direct1).unwrap_or(mvt1),
    ])
}

#[allow(clippy::too_many_arguments)]
pub(super) fn monge_xy_hull_of_box4(
    a: &Surface,
    span_a: [usize; 2],
    uv_a: [[f64; 2]; 2],
    b: &Surface,
    span_b: [usize; 2],
    uv_b: [[f64; 2]; 2],
    origin: Point,
    e1: Point,
    e2: Point,
) -> IvR<[Iv; 2]> {
    let xa = monge_xy_box_iv(a, span_a, uv_a, origin, e1, e2)?;
    let xb = monge_xy_box_iv(b, span_b, uv_b, origin, e1, e2)?;
    Ok([xa[0].hull(xb[0]), xa[1].hull(xb[1])])
}

#[allow(clippy::too_many_arguments)]
pub(super) fn build_monge_hat_uv(
    surface: &Surface,
    span: [usize; 2],
    cell_uv: [[f64; 2]; 2],
    base_uv: [[f64; 2]; 2],
    center_uv: [f64; 2],
    origin: Point,
    target_x: [Iv; 2],
    e1: Point,
    e2: Point,
) -> IvR<Option<[[f64; 2]; 2]>> {
    if !(cell_uv[0][0] < center_uv[0]
        && center_uv[0] < cell_uv[0][1]
        && cell_uv[1][0] < center_uv[1]
        && center_uv[1] < cell_uv[1][1])
    {
        return Ok(None);
    }
    let orig = [
        Iv::point(origin[0])?,
        Iv::point(origin[1])?,
        Iv::point(origin[2])?,
    ];
    let e1v = [Iv::point(e1[0])?, Iv::point(e1[1])?, Iv::point(e1[2])?];
    let e2v = [Iv::point(e2[0])?, Iv::point(e2[1])?, Iv::point(e2[2])?];
    let jc = eval_surface_box_jets(
        surface,
        span,
        [[center_uv[0], center_uv[0]], [center_uv[1], center_uv[1]]],
        1,
    )?;
    let dc = sub3(jc.point, orig)?;
    let xc = [dot3(e1v, dc)?, dot3(e2v, dc)?];
    let rx0 = target_x[0].hull(xc[0]).sub(xc[0])?.abs_max();
    let rx1 = target_x[1].hull(xc[1]).sub(xc[1])?.abs_max();
    let m = [
        [dot3(e1v, jc.du)?.mid(), dot3(e1v, jc.dv)?.mid()],
        [dot3(e2v, jc.du)?.mid(), dot3(e2v, jc.dv)?.mid()],
    ];
    let Some(inv) = invert_2x2(m) else {
        return Ok(None);
    };
    let pre_u = inv[0][0].abs() * rx0 + inv[0][1].abs() * rx1;
    let pre_v = inv[1][0].abs() * rx0 + inv[1][1].abs() * rx1;
    let box_u = (center_uv[0] - base_uv[0][0])
        .max(base_uv[0][1] - center_uv[0])
        .max(0.0);
    let box_v = (center_uv[1] - base_uv[1][0])
        .max(base_uv[1][1] - center_uv[1])
        .max(0.0);
    let cell_w_u = (cell_uv[0][1] - cell_uv[0][0]).max(1e-12);
    let cell_w_v = (cell_uv[1][1] - cell_uv[1][0]).max(1e-12);
    let infl_hat = if pre_u.max(box_u) <= 0.05 * cell_w_u && pre_v.max(box_v) <= 0.05 * cell_w_v {
        1.18
    } else {
        1.35
    };
    let eps_u = (64.0 * f64::EPSILON * cell_w_u.max(1.0)).next_up();
    let eps_v = (64.0 * f64::EPSILON * cell_w_v.max(1.0)).next_up();
    let half_u = (infl_hat * pre_u.max(box_u) + eps_u).next_up();
    let half_v = (infl_hat * pre_v.max(box_v) + eps_v).next_up();
    let hat = [
        [
            (center_uv[0] - half_u).next_down().max(cell_uv[0][0]),
            (center_uv[0] + half_u).next_up().min(cell_uv[0][1]),
        ],
        [
            (center_uv[1] - half_v).next_down().max(cell_uv[1][0]),
            (center_uv[1] + half_v).next_up().min(cell_uv[1][1]),
        ],
    ];
    if !hat[0][0].is_finite()
        || !hat[0][1].is_finite()
        || !hat[1][0].is_finite()
        || !hat[1][1].is_finite()
        || hat[0][0] > base_uv[0][0]
        || base_uv[0][1] > hat[0][1]
        || hat[1][0] > base_uv[1][0]
        || base_uv[1][1] > hat[1][1]
    {
        return Ok(None);
    }
    Ok(Some(hat))
}

/// Verify that `p -> ((S(p) - origin).e1, (S(p) - origin).e2)` on `hat_uv` is a
/// global Monge diffeomorphism covering the entire convex 2D rectangle `target_x`,
/// returning `Ok(Some(max_monge_slope))` where `max_monge_slope >= ||\nabla_x z_S||_2`.
#[allow(clippy::too_many_arguments)]
pub(super) fn verify_monge_preimage_and_slope(
    surface: &Surface,
    span: [usize; 2],
    hat_uv: [[f64; 2]; 2],
    center_uv: [f64; 2],
    origin: Point,
    target_x: [Iv; 2],
    e1: Point,
    e2: Point,
    n0: Point,
) -> IvR<Option<f64>> {
    if !(hat_uv[0][0] < center_uv[0]
        && center_uv[0] < hat_uv[0][1]
        && hat_uv[1][0] < center_uv[1]
        && center_uv[1] < hat_uv[1][1])
    {
        return Ok(None);
    }
    let orig = [
        Iv::point(origin[0])?,
        Iv::point(origin[1])?,
        Iv::point(origin[2])?,
    ];
    let e1v = [Iv::point(e1[0])?, Iv::point(e1[1])?, Iv::point(e1[2])?];
    let e2v = [Iv::point(e2[0])?, Iv::point(e2[1])?, Iv::point(e2[2])?];
    let n0v = [Iv::point(n0[0])?, Iv::point(n0[1])?, Iv::point(n0[2])?];

    let pc = eval_surface_box_jets(
        surface,
        span,
        [[center_uv[0], center_uv[0]], [center_uv[1], center_uv[1]]],
        0,
    )?
    .point;
    let dc = sub3(pc, orig)?;
    let xc = [dot3(e1v, dc)?, dot3(e2v, dc)?];

    let j = eval_surface_box_jets(surface, span, hat_uv, 1)?;
    let ns = cross3(j.du, j.dv)?;
    let ns_n0 = dot3(ns, n0v)?;
    if ns_n0.lo <= 0.0 && ns_n0.hi >= 0.0 {
        return Ok(None);
    }
    let js = [
        [dot3(e1v, j.du)?, dot3(e1v, j.dv)?],
        [dot3(e2v, j.du)?, dot3(e2v, j.dv)?],
    ];
    let Ok(js_inv) = interval_invert_2x2(js) else {
        return Ok(None);
    };

    let dx0 = target_x[0].hull(xc[0]).sub(xc[0])?;
    let dx1 = target_x[1].hull(xc[1]).sub(xc[1])?;
    let pre_u = Iv::point(center_uv[0])?
        .add(js_inv[0][0].mul(dx0)?)?
        .add(js_inv[0][1].mul(dx1)?)?;
    let pre_v = Iv::point(center_uv[1])?
        .add(js_inv[1][0].mul(dx0)?)?
        .add(js_inv[1][1].mul(dx1)?)?;
    if !pre_u.lo.is_finite()
        || !pre_u.hi.is_finite()
        || !pre_v.lo.is_finite()
        || !pre_v.hi.is_finite()
        || !(hat_uv[0][0] < pre_u.lo && pre_u.hi < hat_uv[0][1])
        || !(hat_uv[1][0] < pre_v.lo && pre_v.hi < hat_uv[1][1])
    {
        return Ok(None);
    }

    let zu = dot3(n0v, j.du)?;
    let zv = dot3(n0v, j.dv)?;
    let gz1 = zu.mul(js_inv[0][0])?.add(zv.mul(js_inv[1][0])?)?;
    let gz2 = zu.mul(js_inv[0][1])?.add(zv.mul(js_inv[1][1])?)?;
    let slope = gz1.abs_max().hypot(gz2.abs_max()).next_up();
    if !slope.is_finite() {
        return Ok(None);
    }
    Ok(Some(slope))
}

/// Exact interval Monge Hessian `\nabla_x^2 z_S(x) = J_S^{-T} \tilde{L}_S J_S^{-1}`
/// over `uv` on `surface`, plus check that `p -> x(p)` is an orientation-preserving
/// Monge chart (`N_S . n0 != 0` and condition upper bound of `J_S`).
fn interval_monge_hessian(
    surface: &Surface,
    span: [usize; 2],
    uv: [[f64; 2]; 2],
    e1: Point,
    e2: Point,
    n0: Point,
) -> IvR<Option<([[Iv; 2]; 2], f64)>> {
    let j = eval_surface_box_jets(surface, span, uv, 2)?;
    let e1v = [Iv::point(e1[0])?, Iv::point(e1[1])?, Iv::point(e1[2])?];
    let e2v = [Iv::point(e2[0])?, Iv::point(e2[1])?, Iv::point(e2[2])?];
    let n0v = [Iv::point(n0[0])?, Iv::point(n0[1])?, Iv::point(n0[2])?];

    let ns = cross3(j.du, j.dv)?;
    let ns_n0 = dot3(ns, n0v)?;
    if ns_n0.lo <= 0.0 && ns_n0.hi >= 0.0 {
        return Ok(None);
    }

    let js = [
        [dot3(e1v, j.du)?, dot3(e1v, j.dv)?],
        [dot3(e2v, j.du)?, dot3(e2v, j.dv)?],
    ];
    let Ok(js_inv) = interval_invert_2x2(js) else {
        return Ok(None);
    };
    let frob_j = (js[0][0].abs_max().hypot(js[0][1].abs_max()))
        .hypot(js[1][0].abs_max().hypot(js[1][1].abs_max()));
    let frob_inv = (js_inv[0][0].abs_max().hypot(js_inv[0][1].abs_max()))
        .hypot(js_inv[1][0].abs_max().hypot(js_inv[1][1].abs_max()));
    let cond_upper = (frob_j * frob_inv).next_up();
    if !cond_upper.is_finite() || cond_upper > 1e6 {
        return Ok(None);
    }

    let l_tilde = [
        [
            dot3(ns, j.duu)?.div_nonzero(ns_n0)?,
            dot3(ns, j.duv)?.div_nonzero(ns_n0)?,
        ],
        [
            dot3(ns, j.duv)?.div_nonzero(ns_n0)?,
            dot3(ns, j.dvv)?.div_nonzero(ns_n0)?,
        ],
    ];
    let mut h = [[Iv::ZERO; 2]; 2];
    for r in 0..2 {
        for c in 0..2 {
            let mut sum = Iv::ZERO;
            for p in 0..2 {
                for q in 0..2 {
                    let term = js_inv[p][r].mul(l_tilde[p][q])?.mul(js_inv[q][c])?;
                    sum = sum.add(term)?;
                }
            }
            h[r][c] = sum;
        }
    }
    Ok(Some((h, cond_upper)))
}

fn min_quad_on_interval(b: Iv, c: f64, t: Iv) -> IvR<f64> {
    if !c.is_finite() || c <= 0.0 {
        return Err(Error::Singular);
    }
    let min_nonneg = |beta_lo: f64, l_pos: f64, u_pos: f64| -> IvR<f64> {
        let b_iv = Iv::point(beta_lo)?;
        let c_iv = Iv::point(c)?;
        let half_c = Iv::point((0.5 * c).next_down().max(0.0))?;
        let l_iv = Iv::point(l_pos)?;
        let u_iv = Iv::point(u_pos)?;
        if b_iv.add(c_iv.mul(l_iv)?)?.lo >= 0.0 {
            return Ok(b_iv.mul(l_iv)?.add(half_c.mul(l_iv.square()?)?)?.lo);
        }
        if b_iv.add(c_iv.mul(u_iv)?)?.hi <= 0.0 {
            return Ok(b_iv.mul(u_iv)?.add(half_c.mul(u_iv.square()?)?)?.lo);
        }
        let denom = (2.0 * c).next_down();
        if denom <= 0.0 {
            return Err(Error::Singular);
        }
        let drop = ((beta_lo * beta_lo).next_up() / denom).next_up();
        Ok(-drop)
    };

    let mut mn = f64::INFINITY;
    if t.hi >= 0.0 {
        mn = mn.min(min_nonneg(b.lo, t.lo.max(0.0), t.hi)?);
    }
    if t.lo <= 0.0 {
        mn = mn.min(min_nonneg(-b.hi, (-t.hi).max(0.0), -t.lo)?);
    }
    Ok(mn)
}

/// Second-order Monge Taylor + constrained completing-the-square separation theorem for
/// near-tangential boxes (curved parabolic ridge near-misses, elliptic near-misses,
/// saddle necks, and micro-loop interior disks). Returns `Ok(Some(gap_lower_mm))`
/// with `gap_lower_mm > 0` ONLY when `S_A(q_A) != S_B(q_B)` for ALL `(q_A, q_B)`
/// in `uv_a x uv_b`.
#[allow(clippy::too_many_arguments)]
pub(super) fn certified_second_order_monge_separation(
    a: &Surface,
    span_a: [usize; 2],
    uv_a: [[f64; 2]; 2],
    b: &Surface,
    span_b: [usize; 2],
    uv_b: [[f64; 2]; 2],
    cell_bounds: [[f64; 2]; 4],
) -> IvR<Option<f64>> {
    let mut ca = uv_a.map(|r| 0.5 * (r[0] + r[1]));
    let cb = uv_b.map(|r| 0.5 * (r[0] + r[1]));

    let align_b_to_a = |qa: [f64; 2], mut qb: [f64; 2]| -> Option<[f64; 2]> {
        let ja0 = a.jet_ordered(qa[0], qa[1], 1).ok()?;
        let na0 = unit(cross(ja0[1][0], ja0[0][1]))?;
        let (f1, f2, _) = tangent_frame(na0)?;
        let pad_u = 1e-12 * (cell_bounds[2][1] - cell_bounds[2][0]);
        let pad_v = 1e-12 * (cell_bounds[3][1] - cell_bounds[3][0]);
        qb[0] = qb[0].clamp(cell_bounds[2][0] + pad_u, cell_bounds[2][1] - pad_u);
        qb[1] = qb[1].clamp(cell_bounds[3][0] + pad_v, cell_bounds[3][1] - pad_v);
        for _ in 0..6 {
            let jb = b.jet_ordered(qb[0], qb[1], 1).ok()?;
            let d = sub(jb[0][0], ja0[0][0]);
            let r = [-dot(f1, d), -dot(f2, d)];
            if r[0].hypot(r[1]) <= 1e-15 {
                break;
            }
            let m = [
                [dot(f1, jb[1][0]), dot(f1, jb[0][1])],
                [dot(f2, jb[1][0]), dot(f2, jb[0][1])],
            ];
            let inv = invert_2x2(m)?;
            qb[0] = (qb[0] + inv[0][0] * r[0] + inv[0][1] * r[1])
                .clamp(cell_bounds[2][0] + pad_u, cell_bounds[2][1] - pad_u);
            qb[1] = (qb[1] + inv[1][0] * r[0] + inv[1][1] * r[1])
                .clamp(cell_bounds[3][0] + pad_v, cell_bounds[3][1] - pad_v);
        }
        Some(qb)
    };

    let Some(mut cb0) = align_b_to_a(ca, cb) else {
        return Ok(None);
    };
    let Some(mut info) = analyze_relative_hessian(a, b, [ca[0], ca[1], cb0[0], cb0[1]]) else {
        return Ok(None);
    };
    if info.normal_angle_deg > 18.0 {
        return Ok(None);
    }

    // When a rank-1 ridge passes inside/near `uv_a`, shift the Taylor center `ca`
    // up to 0.75 * box_width along the transverse curvature axis to zero out `g_perp`,
    // eliminating off-ridge curvature-interval amplification `g_perp^2 * (1/k_min - 1/k)`.
    let ca_clamp = [
        [
            uv_a[0][0].max(cell_bounds[0][0] + 1e-12 * (cell_bounds[0][1] - cell_bounds[0][0])),
            uv_a[0][1].min(cell_bounds[0][1] - 1e-12 * (cell_bounds[0][1] - cell_bounds[0][0])),
        ],
        [
            uv_a[1][0].max(cell_bounds[1][0] + 1e-12 * (cell_bounds[1][1] - cell_bounds[1][0])),
            uv_a[1][1].min(cell_bounds[1][1] - 1e-12 * (cell_bounds[1][1] - cell_bounds[1][0])),
        ],
    ];
    for _ in 0..3 {
        let [k1, k2] = info.eigenvalues;
        let idx = usize::from(k2.abs() > k1.abs());
        let k_steep = info.eigenvalues[idx];
        if k_steep.abs() <= 1e-6 {
            break;
        }
        let w = info.eigenvectors_2d[idx];
        let dir_xyz = [
            w[0] * info.e1[0] + w[1] * info.e2[0],
            w[0] * info.e1[1] + w[1] * info.e2[1],
            w[0] * info.e1[2] + w[1] * info.e2[2],
        ];
        let Ok(jb) = b.jet_ordered(cb0[0], cb0[1], 1) else {
            break;
        };
        let Some(nb) = unit(cross(jb[1][0], jb[0][1])) else {
            break;
        };
        let nb_n0 = dot(nb, info.normal_a);
        if nb_n0.abs() <= 0.2 {
            break;
        }
        // Monge slope of `z_A - z_B` along `dir_xyz` at `x_A(ca)` (`z_A` has 0 slope in `info.normal_a` frame!):
        // `dz_B / dx_steep = -(nb . dir_xyz) / (nb . n0)`, so `g_steep = -dz_B / dx_steep = +(nb . dir_xyz) / (nb . n0)`.
        let g_steep = dot(nb, dir_xyz) / nb_n0;
        let step_x = -g_steep / k_steep;
        if !step_x.is_finite() || step_x.abs() <= 1e-14 {
            break;
        }
        let dx_2d = [step_x * w[0], step_x * w[1]];
        let dua = [
            info.ja_inv[0][0] * dx_2d[0] + info.ja_inv[0][1] * dx_2d[1],
            info.ja_inv[1][0] * dx_2d[0] + info.ja_inv[1][1] * dx_2d[1],
        ];
        let next_ca = [
            (ca[0] + dua[0]).clamp(ca_clamp[0][0], ca_clamp[0][1]),
            (ca[1] + dua[1]).clamp(ca_clamp[1][0], ca_clamp[1][1]),
        ];
        if (next_ca[0] - ca[0]).hypot(next_ca[1] - ca[1]) <= 1e-14 {
            break;
        }
        let Some(next_cb) = align_b_to_a(next_ca, cb0) else {
            break;
        };
        let Some(next_info) =
            analyze_relative_hessian(a, b, [next_ca[0], next_ca[1], next_cb[0], next_cb[1]])
        else {
            break;
        };
        ca = next_ca;
        cb0 = next_cb;
        info = next_info;
    }

    // Rotate `(e1, e2)` into the principal curvature directions at `(ca, cb0)` so `H_12 ~ 0`!
    let v0 = info.eigenvectors_2d[0];
    let n0 = info.normal_a;
    let Some(e1) = unit([
        v0[0] * info.e1[0] + v0[1] * info.e2[0],
        v0[0] * info.e1[1] + v0[1] * info.e2[1],
        v0[0] * info.e1[2] + v0[1] * info.e2[2],
    ]) else {
        return Ok(None);
    };
    let Some(e2) = unit(cross(n0, e1)) else {
        return Ok(None);
    };
    let origin = info.xyz_a;
    let orig = [
        Iv::point(origin[0])?,
        Iv::point(origin[1])?,
        Iv::point(origin[2])?,
    ];
    let e1v = [Iv::point(e1[0])?, Iv::point(e1[1])?, Iv::point(e1[2])?];
    let e2v = [Iv::point(e2[0])?, Iv::point(e2[1])?, Iv::point(e2[2])?];
    let n0v = [Iv::point(n0[0])?, Iv::point(n0[1])?, Iv::point(n0[2])?];

    // 2D (e1, e2) overlap `X_int = x_A(uv_a) \cap x_B(uv_b)`: any 3D intersection must lie in `X_int`.
    let xa = monge_xy_box_iv(a, span_a, uv_a, origin, e1, e2)?;
    let xb = monge_xy_box_iv(b, span_b, uv_b, origin, e1, e2)?;
    if xa[0].hi < xb[0].lo || xb[0].hi < xa[0].lo || xa[1].hi < xb[1].lo || xb[1].hi < xa[1].lo {
        let gx = (xb[0].lo - xa[0].hi).max(xa[0].lo - xb[0].hi).max(0.0);
        let gy = (xb[1].lo - xa[1].hi).max(xa[1].lo - xb[1].hi).max(0.0);
        let g = gx.hypot(gy).next_down();
        if g > 0.0 {
            return Ok(Some(g));
        }
    }
    let x_int = [
        Iv::checked(xa[0].lo.max(xb[0].lo), xa[0].hi.min(xb[0].hi))?,
        Iv::checked(xa[1].lo.max(xb[1].lo), xa[1].hi.min(xb[1].hi))?,
    ];

    let ja_ca = eval_surface_box_jets(a, span_a, [[ca[0], ca[0]], [ca[1], ca[1]]], 1)?;
    let da_ca = sub3(ja_ca.point, orig)?;
    let x0 = [dot3(e1v, da_ca)?, dot3(e2v, da_ca)?];
    let x_target = [x_int[0].hull(x0[0]), x_int[1].hull(x0[1])];
    let x_full_b = [xa[0].hull(xb[0]).hull(x0[0]), xa[1].hull(xb[1]).hull(x0[1])];

    let base_a = [
        [uv_a[0][0].min(ca[0]), uv_a[0][1].max(ca[0])],
        [uv_a[1][0].min(ca[1]), uv_a[1][1].max(ca[1])],
    ];
    let Some(hat_uv_a) = build_monge_hat_uv(
        a,
        span_a,
        [cell_bounds[0], cell_bounds[1]],
        base_a,
        ca,
        origin,
        x_target,
        e1,
        e2,
    )?
    else {
        return Ok(None);
    };
    let base_b = [
        [uv_b[0][0].min(cb0[0]), uv_b[0][1].max(cb0[0])],
        [uv_b[1][0].min(cb0[1]), uv_b[1][1].max(cb0[1])],
    ];
    let Some(hat_uv_b) = build_monge_hat_uv(
        b,
        span_b,
        [cell_bounds[2], cell_bounds[3]],
        base_b,
        cb0,
        origin,
        x_full_b,
        e1,
        e2,
    )?
    else {
        return Ok(None);
    };

    if verify_monge_preimage_and_slope(a, span_a, hat_uv_a, ca, origin, x_target, e1, e2, n0)?
        .is_none()
    {
        return Ok(None);
    }
    let Some(slope_b) =
        verify_monge_preimage_and_slope(b, span_b, hat_uv_b, cb0, origin, x_full_b, e1, e2, n0)?
    else {
        return Ok(None);
    };

    // Enclose the exact preimage `q_B* = x_B^{-1}(x0)` inside a tiny verified box `tiny_b \subset hat_uv_b`:
    let jb_cb0 = eval_surface_box_jets(b, span_b, [[cb0[0], cb0[0]], [cb0[1], cb0[1]]], 1)?;
    let db_cb0 = sub3(jb_cb0.point, orig)?;
    let res_x = [
        x0[0].sub(dot3(e1v, db_cb0)?)?,
        x0[1].sub(dot3(e2v, db_cb0)?)?,
    ];
    let jb0_2x2 = [
        [dot3(e1v, jb_cb0.du)?.mid(), dot3(e1v, jb_cb0.dv)?.mid()],
        [dot3(e2v, jb_cb0.du)?.mid(), dot3(e2v, jb_cb0.dv)?.mid()],
    ];
    let Some(jb0_inv) = invert_2x2(jb0_2x2) else {
        return Ok(None);
    };
    let est_du = (jb0_inv[0][0].abs() * res_x[0].abs_max()
        + jb0_inv[0][1].abs() * res_x[1].abs_max())
    .max(64.0 * f64::EPSILON * (hat_uv_b[0][1] - hat_uv_b[0][0]).max(1.0));
    let est_dv = (jb0_inv[1][0].abs() * res_x[0].abs_max()
        + jb0_inv[1][1].abs() * res_x[1].abs_max())
    .max(64.0 * f64::EPSILON * (hat_uv_b[1][1] - hat_uv_b[1][0]).max(1.0));
    let tiny_b = [
        [
            (cb0[0] - 4.0 * est_du).next_down(),
            (cb0[0] + 4.0 * est_du).next_up(),
        ],
        [
            (cb0[1] - 4.0 * est_dv).next_down(),
            (cb0[1] + 4.0 * est_dv).next_up(),
        ],
    ];
    if tiny_b[0][0] < hat_uv_b[0][0]
        || tiny_b[0][1] > hat_uv_b[0][1]
        || tiny_b[1][0] < hat_uv_b[1][0]
        || tiny_b[1][1] > hat_uv_b[1][1]
        || verify_monge_preimage_and_slope(b, span_b, tiny_b, cb0, origin, x0, e1, e2, n0)?
            .is_none()
    {
        return Ok(None);
    }

    // Evaluate `h(x0)` and `\nabla_x h(x0)` in outward interval arithmetic using `ca` and `tiny_b`:
    let jb_tiny = eval_surface_box_jets(b, span_b, tiny_b, 1)?;
    let h0 = dot3(n0v, sub3(ja_ca.point, jb_tiny.point)?)?;
    let ja_2x2 = [
        [dot3(e1v, ja_ca.du)?, dot3(e1v, ja_ca.dv)?],
        [dot3(e2v, ja_ca.du)?, dot3(e2v, ja_ca.dv)?],
    ];
    let jb_2x2 = [
        [dot3(e1v, jb_tiny.du)?, dot3(e1v, jb_tiny.dv)?],
        [dot3(e2v, jb_tiny.du)?, dot3(e2v, jb_tiny.dv)?],
    ];
    let (Ok(ja_inv), Ok(jb_inv)) = (interval_invert_2x2(ja_2x2), interval_invert_2x2(jb_2x2))
    else {
        return Ok(None);
    };
    let zau = dot3(n0v, ja_ca.du)?;
    let zav = dot3(n0v, ja_ca.dv)?;
    let zbu = dot3(n0v, jb_tiny.du)?;
    let zbv = dot3(n0v, jb_tiny.dv)?;
    let g1 = zau
        .mul(ja_inv[0][0])?
        .add(zav.mul(ja_inv[1][0])?)?
        .sub(zbu.mul(jb_inv[0][0])?.add(zbv.mul(jb_inv[1][0])?)?)?;
    let g2 = zau
        .mul(ja_inv[0][1])?
        .add(zav.mul(ja_inv[1][1])?)?
        .sub(zbu.mul(jb_inv[0][1])?.add(zbv.mul(jb_inv[1][1])?)?)?;

    let Some((ha_m, _)) = interval_monge_hessian(a, span_a, hat_uv_a, e1, e2, n0)? else {
        return Ok(None);
    };
    let Some((hb_m, _)) = interval_monge_hessian(b, span_b, hat_uv_b, e1, e2, n0)? else {
        return Ok(None);
    };
    let h11 = ha_m[0][0].sub(hb_m[0][0])?;
    let h22 = ha_m[1][1].sub(hb_m[1][1])?;
    let h12 = ha_m[0][1]
        .sub(hb_m[0][1])?
        .hull(ha_m[1][0].sub(hb_m[1][0])?);

    let dx1 = x_int[0].sub(x0[0])?;
    let dx2 = x_int[1].sub(x0[1])?;
    let dx1_sq = dx1.square()?;
    let dx2_sq = dx2.square()?;

    let mut best_abs_h = 0.0_f64;

    // 1. Direct nonnegative-square 2D Taylor enclosure:
    let direct = h0
        .add(g1.mul(dx1)?)?
        .add(g2.mul(dx2)?)?
        .add(h11.mul(dx1_sq)?.scale(0.5)?)?
        .add(h22.mul(dx2_sq)?.scale(0.5)?)?
        .add(h12.mul(dx1)?.mul(dx2)?)?;
    if direct.lo > 0.0 {
        best_abs_h = best_abs_h.max(direct.lo);
    } else if direct.hi < 0.0 {
        best_abs_h = best_abs_h.max(-direct.hi);
    }

    // 2. Constrained completing-the-square in `dx2 in [dx2.lo, dx2.hi]` when H22 is strictly definite:
    let base1 = h0.add(g1.mul(dx1)?)?.add(h11.mul(dx1_sq)?.scale(0.5)?)?;
    let b2 = g2.add(h12.mul(dx1)?)?;
    if h22.lo > 0.0 {
        let q_min = min_quad_on_interval(b2, h22.lo, dx2)?;
        let lo = (base1.lo + q_min).next_down();
        if lo.is_finite() && lo > 0.0 {
            best_abs_h = best_abs_h.max(lo);
        }
    } else if h22.hi < 0.0 {
        let neg_b2 = Iv {
            lo: -b2.hi,
            hi: -b2.lo,
        };
        let q_max = -min_quad_on_interval(neg_b2, -h22.hi, dx2)?;
        let hi = (base1.hi + q_max).next_up();
        if hi.is_finite() && hi < 0.0 {
            best_abs_h = best_abs_h.max(-hi);
        }
    }

    // 3. Constrained completing-the-square in `dx1 in [dx1.lo, dx1.hi]` when H11 is strictly definite:
    let base2 = h0.add(g2.mul(dx2)?)?.add(h22.mul(dx2_sq)?.scale(0.5)?)?;
    let b1 = g1.add(h12.mul(dx2)?)?;
    if h11.lo > 0.0 {
        let q_min = min_quad_on_interval(b1, h11.lo, dx1)?;
        let lo = (base2.lo + q_min).next_down();
        if lo.is_finite() && lo > 0.0 {
            best_abs_h = best_abs_h.max(lo);
        }
    } else if h11.hi < 0.0 {
        let neg_b1 = Iv {
            lo: -b1.hi,
            hi: -b1.lo,
        };
        let q_max = -min_quad_on_interval(neg_b1, -h11.hi, dx1)?;
        let hi = (base2.hi + q_max).next_up();
        if hi.is_finite() && hi < 0.0 {
            best_abs_h = best_abs_h.max(-hi);
        }
    }

    if best_abs_h > 0.0 {
        let denom = (1.0_f64 + (slope_b * slope_b).next_up())
            .next_up()
            .sqrt()
            .next_up();
        let euclid_lower = (best_abs_h / denom).next_down();
        if euclid_lower.is_finite() && euclid_lower > 0.0 {
            return Ok(Some(euclid_lower));
        }
    }
    Ok(None)
}

/// Certify a 4D box `box4` around a converged Morse stationary point `p_star`
/// using strict parameter-wise 4D Krawczyk inclusion on `Phi(p) = 0`, surjective
/// 2D Monge chart verification, and outward interval evaluation of the global
/// Monge Hessian `\nabla_x^2 (z_A - z_B)`.
///
/// NEVER certifies a near-zero stationary gap as `IsolatedTangency` or `BranchPoint`:
/// singularity certificates require `S_A([p_star]) - S_B([p_star]) == [0, 0]^3` AND
/// `Phi([p_star]) == [0, 0]^4` identically in outward interval arithmetic.
#[allow(clippy::too_many_arguments)]
pub(super) fn certify_morse_stationary_box(
    a: &Surface,
    b: &Surface,
    cell_bounds: [[f64; 2]; 4],
    box4: [[f64; 2]; 4],
    p_star: [f64; 4],
    info: &RelativeHessianInfo,
    char_len: f64,
    allow_sub_ulp_stored_net: bool,
) -> IvR<Option<MorseBoxCertificate>> {
    for k in 0..4 {
        if !(cell_bounds[k][0] <= box4[k][0]
            && box4[k][0] < p_star[k]
            && p_star[k] < box4[k][1]
            && box4[k][1] <= cell_bounds[k][1])
        {
            return Ok(None);
        }
    }
    let Some(span_a) = find_owning_span(a.axes().0, box4[0])
        .zip(find_owning_span(a.axes().1, box4[1]))
        .map(|(u, v)| [u, v])
    else {
        return Ok(None);
    };
    let Some(span_b) = find_owning_span(b.axes().0, box4[2])
        .zip(find_owning_span(b.axes().1, box4[3]))
        .map(|(u, v)| [u, v])
    else {
        return Ok(None);
    };

    // Rotate `(e1, e2)` to the principal curvature directions at `p_star` so diagonal
    // dominance holds on both elliptic bowls and hyperbolic saddles!
    let v0 = info.eigenvectors_2d[0];
    let n0 = info.normal_a;
    let Some(e1) = unit([
        v0[0] * info.e1[0] + v0[1] * info.e2[0],
        v0[0] * info.e1[1] + v0[1] * info.e2[1],
        v0[0] * info.e1[2] + v0[1] * info.e2[2],
    ]) else {
        return Ok(None);
    };
    let Some(e2) = unit(cross(n0, e1)) else {
        return Ok(None);
    };
    let e1v = [Iv::point(e1[0])?, Iv::point(e1[1])?, Iv::point(e1[2])?];
    let e2v = [Iv::point(e2[0])?, Iv::point(e2[1])?, Iv::point(e2[2])?];
    let n0v = [Iv::point(n0[0])?, Iv::point(n0[1])?, Iv::point(n0[2])?];

    // 1. Evaluate Phi([p_star, p_star]) and DPhi(box4) in outward interval arithmetic.
    let ja_pt = eval_surface_box_jets(
        a,
        span_a,
        [[p_star[0], p_star[0]], [p_star[1], p_star[1]]],
        1,
    )?;
    let jb_pt = eval_surface_box_jets(
        b,
        span_b,
        [[p_star[2], p_star[2]], [p_star[3], p_star[3]]],
        1,
    )?;
    let na_pt = cross3(ja_pt.du, ja_pt.dv)?;
    let d_pt = sub3(ja_pt.point, jb_pt.point)?;
    let area_mid = cross(
        [ja_pt.du[0].mid(), ja_pt.du[1].mid(), ja_pt.du[2].mid()],
        [ja_pt.dv[0].mid(), ja_pt.dv[1].mid(), ja_pt.dv[2].mid()],
    );
    let area_a0 = norm(area_mid);
    let sbu0 = norm([jb_pt.du[0].mid(), jb_pt.du[1].mid(), jb_pt.du[2].mid()]);
    let sbv0 = norm([jb_pt.dv[0].mid(), jb_pt.dv[1].mid(), jb_pt.dv[2].mid()]);
    if area_a0 <= 1e-15 || sbu0 <= 1e-15 || sbv0 <= 1e-15 {
        return Ok(None);
    }
    let s0 = Iv::point(1.0 / char_len.max(1e-6))?;
    let s2 = Iv::point(1.0 / (area_a0 * sbu0))?;
    let s3 = Iv::point(1.0 / (area_a0 * sbv0))?;

    let t_jb_u = dot3(na_pt, jb_pt.du)?;
    let t_jb_v = dot3(na_pt, jb_pt.dv)?;
    let phi_pt = [
        s0.mul(dot3(e1v, d_pt)?)?,
        s0.mul(dot3(e2v, d_pt)?)?,
        s2.mul(t_jb_u)?,
        s3.mul(t_jb_v)?,
    ];
    let exact_zero_root = d_pt.iter().all(|c| c.lo <= 0.0 && c.hi >= 0.0)
        && t_jb_u.lo <= 0.0
        && t_jb_u.hi >= 0.0
        && t_jb_v.lo <= 0.0
        && t_jb_v.hi >= 0.0
        && super::exact_rat::exact_surface_tangential_contact_f64(
            a,
            span_a,
            [p_star[0], p_star[1]],
            b,
            span_b,
            [p_star[2], p_star[3]],
        )?;

    let ja = eval_surface_box_jets(a, span_a, [box4[0], box4[1]], 2)?;
    let jb = eval_surface_box_jets(b, span_b, [box4[2], box4[3]], 2)?;
    let na = cross3(ja.du, ja.dv)?;
    let dna_du = add3(cross3(ja.duu, ja.dv)?, cross3(ja.du, ja.duv)?)?;
    let dna_dv = add3(cross3(ja.duv, ja.dv)?, cross3(ja.du, ja.dvv)?)?;

    let neg = |v: Iv| Iv {
        lo: -v.hi,
        hi: -v.lo,
    };
    let dphi = [
        [
            s0.mul(dot3(e1v, ja.du)?)?,
            s0.mul(dot3(e1v, ja.dv)?)?,
            neg(s0.mul(dot3(e1v, jb.du)?)?),
            neg(s0.mul(dot3(e1v, jb.dv)?)?),
        ],
        [
            s0.mul(dot3(e2v, ja.du)?)?,
            s0.mul(dot3(e2v, ja.dv)?)?,
            neg(s0.mul(dot3(e2v, jb.du)?)?),
            neg(s0.mul(dot3(e2v, jb.dv)?)?),
        ],
        [
            s2.mul(dot3(dna_du, jb.du)?)?,
            s2.mul(dot3(dna_dv, jb.du)?)?,
            s2.mul(dot3(na, jb.duu)?)?,
            s2.mul(dot3(na, jb.duv)?)?,
        ],
        [
            s3.mul(dot3(dna_du, jb.dv)?)?,
            s3.mul(dot3(dna_dv, jb.dv)?)?,
            s3.mul(dot3(na, jb.duv)?)?,
            s3.mul(dot3(na, jb.dvv)?)?,
        ],
    ];
    let dphi_mid: [[f64; 4]; 4] =
        std::array::from_fn(|r| std::array::from_fn(|c| dphi[r][c].mid()));
    let Some(y_inv) = invert_4x4(dphi_mid) else {
        return Ok(None);
    };

    let dx: [Iv; 4] = std::array::from_fn(|k| {
        Iv::checked(box4[k][0], box4[k][1])
            .and_then(|iv| iv.sub(Iv::point(p_star[k])?))
            .unwrap_or(Iv {
                lo: f64::NEG_INFINITY,
                hi: f64::INFINITY,
            })
    });
    if dx.iter().any(|x| !x.lo.is_finite() || !x.hi.is_finite()) {
        return Ok(None);
    }

    let mut rho = 0.0_f64;
    let mut k_box = [[0.0; 2]; 4];
    for r in 0..4 {
        let mut y_phi = Iv::ZERO;
        let mut r_dx = Iv::ZERO;
        let mut row_norm = 0.0_f64;
        for c in 0..4 {
            y_phi = y_phi.add(Iv::point(y_inv[r][c])?.mul(phi_pt[c])?)?;
            let mut prod = Iv::ZERO;
            for m in 0..4 {
                prod = prod.add(Iv::point(y_inv[r][m])?.mul(dphi[m][c])?)?;
            }
            let r_rc = if r == c {
                Iv::ONE.sub(prod)?
            } else {
                Iv::ZERO.sub(prod)?
            };
            row_norm = (row_norm + r_rc.abs_max()).next_up();
            r_dx = r_dx.add(r_rc.mul(dx[c])?)?;
        }
        rho = rho.max(row_norm);
        let kr = Iv::point(p_star[r])?.sub(y_phi)?.add(r_dx)?;
        if !kr.lo.is_finite() || !kr.hi.is_finite() || !(box4[r][0] < kr.lo && kr.hi < box4[r][1]) {
            return Ok(None);
        }
        k_box[r] = [kr.lo, kr.hi];
    }
    if !rho.is_finite() || rho >= 0.90 {
        return Ok(None);
    }

    // 2. Contract `k_box` onto the unique root `p_true* in k_box` via 4 nested 4D Krawczyk
    //    intersections `k_box <- K(k_box) \cap k_box` (preserving `p_true* in k_box` by MVT),
    //    then evaluate `h(p_true*)` via 1st-order Mean-Value centering around `mid(k_box)`!
    let mut root_box = k_box;
    for _ in 0..4 {
        let c_r: [f64; 4] = std::array::from_fn(|k| {
            (root_box[k][0] + 0.5 * (root_box[k][1] - root_box[k][0]))
                .clamp(root_box[k][0], root_box[k][1])
        });
        let ja_c = eval_surface_box_jets(a, span_a, [[c_r[0], c_r[0]], [c_r[1], c_r[1]]], 1)?;
        let jb_c = eval_surface_box_jets(b, span_b, [[c_r[2], c_r[2]], [c_r[3], c_r[3]]], 1)?;
        let na_c = cross3(ja_c.du, ja_c.dv)?;
        let d_c = sub3(ja_c.point, jb_c.point)?;
        let phi_c = [
            s0.mul(dot3(e1v, d_c)?)?,
            s0.mul(dot3(e2v, d_c)?)?,
            s2.mul(dot3(na_c, jb_c.du)?)?,
            s3.mul(dot3(na_c, jb_c.dv)?)?,
        ];
        let ja_r = eval_surface_box_jets(a, span_a, [root_box[0], root_box[1]], 2)?;
        let jb_r = eval_surface_box_jets(b, span_b, [root_box[2], root_box[3]], 2)?;
        let na_r = cross3(ja_r.du, ja_r.dv)?;
        let dna_du_r = add3(cross3(ja_r.duu, ja_r.dv)?, cross3(ja_r.du, ja_r.duv)?)?;
        let dna_dv_r = add3(cross3(ja_r.duv, ja_r.dv)?, cross3(ja_r.du, ja_r.dvv)?)?;
        let dphi_r = [
            [
                s0.mul(dot3(e1v, ja_r.du)?)?,
                s0.mul(dot3(e1v, ja_r.dv)?)?,
                neg(s0.mul(dot3(e1v, jb_r.du)?)?),
                neg(s0.mul(dot3(e1v, jb_r.dv)?)?),
            ],
            [
                s0.mul(dot3(e2v, ja_r.du)?)?,
                s0.mul(dot3(e2v, ja_r.dv)?)?,
                neg(s0.mul(dot3(e2v, jb_r.du)?)?),
                neg(s0.mul(dot3(e2v, jb_r.dv)?)?),
            ],
            [
                s2.mul(dot3(dna_du_r, jb_r.du)?)?,
                s2.mul(dot3(dna_dv_r, jb_r.du)?)?,
                s2.mul(dot3(na_r, jb_r.duu)?)?,
                s2.mul(dot3(na_r, jb_r.duv)?)?,
            ],
            [
                s3.mul(dot3(dna_du_r, jb_r.dv)?)?,
                s3.mul(dot3(dna_dv_r, jb_r.dv)?)?,
                s3.mul(dot3(na_r, jb_r.duv)?)?,
                s3.mul(dot3(na_r, jb_r.dvv)?)?,
            ],
        ];
        let mut next_box = root_box;
        let mut ok_step = true;
        for r in 0..4 {
            let mut y_phi = Iv::ZERO;
            let mut r_dx = Iv::ZERO;
            for c in 0..4 {
                y_phi = y_phi.add(Iv::point(y_inv[r][c])?.mul(phi_c[c])?)?;
                let mut prod = Iv::ZERO;
                for m in 0..4 {
                    prod = prod.add(Iv::point(y_inv[r][m])?.mul(dphi_r[m][c])?)?;
                }
                let r_rc = if r == c {
                    Iv::ONE.sub(prod)?
                } else {
                    Iv::ZERO.sub(prod)?
                };
                let dxc = Iv::checked(root_box[c][0], root_box[c][1])?.sub(Iv::point(c_r[c])?)?;
                r_dx = r_dx.add(r_rc.mul(dxc)?)?;
            }
            let kr = Iv::point(c_r[r])?.sub(y_phi)?.add(r_dx)?;
            if let Ok(inter) = Iv::checked(root_box[r][0], root_box[r][1])?.intersect(kr) {
                next_box[r] = [inter.lo, inter.hi];
            } else {
                ok_step = false;
                break;
            }
        }
        if !ok_step {
            break;
        }
        root_box = next_box;
    }

    let c_k: [f64; 4] = std::array::from_fn(|k| {
        (root_box[k][0] + 0.5 * (root_box[k][1] - root_box[k][0]))
            .clamp(root_box[k][0], root_box[k][1])
    });
    let ja_ck = eval_surface_box_jets(a, span_a, [[c_k[0], c_k[0]], [c_k[1], c_k[1]]], 0)?;
    let jb_ck = eval_surface_box_jets(b, span_b, [[c_k[2], c_k[2]], [c_k[3], c_k[3]]], 0)?;
    let ja_k = eval_surface_box_jets(a, span_a, [root_box[0], root_box[1]], 1)?;
    let jb_k = eval_surface_box_jets(b, span_b, [root_box[2], root_box[3]], 1)?;
    let h_direct = dot3(n0v, sub3(ja_k.point, jb_k.point)?)?;
    let mut h_mvt = dot3(n0v, sub3(ja_ck.point, jb_ck.point)?)?;
    let h_slopes = [
        dot3(n0v, ja_k.du)?,
        dot3(n0v, ja_k.dv)?,
        neg(dot3(n0v, jb_k.du)?),
        neg(dot3(n0v, jb_k.dv)?),
    ];
    for k in 0..4 {
        let dk = Iv::checked(root_box[k][0], root_box[k][1])?.sub(Iv::point(c_k[k])?)?;
        h_mvt = h_mvt.add(h_slopes[k].mul(dk)?)?;
    }
    let h_star = h_mvt.intersect(h_direct).unwrap_or(h_mvt);

    // 3. Build Jacobian-sized `hat_box` inside `cell_bounds`, verify global 2D Monge
    //    surjectivity covering `x(box4)`, and evaluate the global Monge Hessian!
    let x_target = monge_xy_hull_of_box4(
        a,
        span_a,
        [box4[0], box4[1]],
        b,
        span_b,
        [box4[2], box4[3]],
        info.xyz_a,
        e1,
        e2,
    )?;
    let Some(hat_a) = build_monge_hat_uv(
        a,
        span_a,
        [cell_bounds[0], cell_bounds[1]],
        [box4[0], box4[1]],
        [p_star[0], p_star[1]],
        info.xyz_a,
        x_target,
        e1,
        e2,
    )?
    else {
        return Ok(None);
    };
    let Some(hat_b) = build_monge_hat_uv(
        b,
        span_b,
        [cell_bounds[2], cell_bounds[3]],
        [box4[2], box4[3]],
        [p_star[2], p_star[3]],
        info.xyz_a,
        x_target,
        e1,
        e2,
    )?
    else {
        return Ok(None);
    };
    let hat_box = [hat_a[0], hat_a[1], hat_b[0], hat_b[1]];
    if verify_monge_preimage_and_slope(
        a,
        span_a,
        [hat_box[0], hat_box[1]],
        [p_star[0], p_star[1]],
        info.xyz_a,
        x_target,
        e1,
        e2,
        n0,
    )?
    .is_none()
    {
        return Ok(None);
    }
    let Some(slope_b) = verify_monge_preimage_and_slope(
        b,
        span_b,
        [hat_box[2], hat_box[3]],
        [p_star[2], p_star[3]],
        info.xyz_a,
        x_target,
        e1,
        e2,
        n0,
    )?
    else {
        return Ok(None);
    };

    let Some((ha_hat, _)) =
        interval_monge_hessian(a, span_a, [hat_box[0], hat_box[1]], e1, e2, n0)?
    else {
        return Ok(None);
    };
    let Some((hb_hat, _)) =
        interval_monge_hessian(b, span_b, [hat_box[2], hat_box[3]], e1, e2, n0)?
    else {
        return Ok(None);
    };
    let h11 = ha_hat[0][0].sub(hb_hat[0][0])?;
    let h22 = ha_hat[1][1].sub(hb_hat[1][1])?;
    let h12 = ha_hat[0][1]
        .sub(hb_hat[0][1])?
        .hull(ha_hat[1][0].sub(hb_hat[1][0])?);
    let det_hat = h11.mul(h22)?.sub(h12.square()?)?;

    // Hyperbolic saddle (`det_hat < 0` with opposite-sign diagonal curvatures in principal frame):
    // ONLY certified as `BranchPoint` when `exact_zero_root` proves `h(p*) == 0` identically!
    if det_hat.hi < 0.0 && ((h11.lo > 0.0 && h22.hi < 0.0) || (h11.hi < 0.0 && h22.lo > 0.0)) {
        if exact_zero_root {
            return Ok(Some(MorseBoxCertificate::BranchPoint));
        }
        if !allow_sub_ulp_stored_net {
            return Ok(None);
        }
        return super::sub_ulp::certify_sub_ulp_morse_box_bf(
            a, span_a, b, span_b, box4, hat_box, p_star, e1, e2, char_len, true,
        );
    }
    if det_hat.lo <= 0.0 {
        return Ok(None);
    }
    let pos_def = h11.lo > 0.0 && h22.lo > 0.0;
    let neg_def = h11.hi < 0.0 && h22.hi < 0.0;
    if !pos_def && !neg_def {
        return Ok(None);
    }

    // Elliptic bowl (`det_hat > 0`):
    // 1. Strictly same-signed critical height -> rigorous 3D Euclidean near-miss separation!
    if (pos_def && h_star.lo > 0.0) || (neg_def && h_star.hi < 0.0) {
        let raw_h = if pos_def { h_star.lo } else { -h_star.hi };
        let denom = (1.0_f64 + (slope_b * slope_b).next_up())
            .next_up()
            .sqrt()
            .next_up();
        let gap_lower_mm = (raw_h / denom).next_down();
        if gap_lower_mm.is_finite() && gap_lower_mm > 0.0 {
            return Ok(Some(MorseBoxCertificate::NearMissSeparated {
                gap_lower_mm,
            }));
        }
        return Ok(None);
    }
    // 2. Strictly opposite-signed critical height -> genuine closed penetration micro-loop!
    if (pos_def && h_star.hi < 0.0) || (neg_def && h_star.lo > 0.0) {
        return Ok(Some(MorseBoxCertificate::PenetrationMicroLoop));
    }
    // 3. Exact zero stationary root (`[0.0, 0.0]` in outward interval arithmetic) -> IsolatedTangency!
    if exact_zero_root {
        return Ok(Some(MorseBoxCertificate::IsolatedTangency));
    }
    // 4. `0.0 in h_star` without exact zero root proof:
    //    - In `BaselineConservative` mode, refuse to speculate (`Ok(None)` -> `IncompleteUnresolved`);
    //    - In `StoredControlNet192` mode, run 192-bit exact stored-control-net Krawczyk + Monge height proof!
    if !allow_sub_ulp_stored_net {
        return Ok(None);
    }
    super::sub_ulp::certify_sub_ulp_morse_box_bf(
        a, span_a, b, span_b, box4, hat_box, p_star, e1, e2, char_len, false,
    )
}

/// Generate 4 interior seed guesses around a micro-penetration elliptic bowl
/// (`det(H_rel) > 0` and `d_n * k1 < 0`) using the quadratic Taylor radius
/// `r_i = sqrt(-2 d_n / k_i)`.
pub(super) fn micro_loop_seed_guesses(
    p_star: [f64; 4],
    info: &RelativeHessianInfo,
    domains: [[f64; 2]; 4],
) -> Vec<[f64; 4]> {
    let [k1, k2] = info.eigenvalues;
    let dn = info.signed_normal_gap_mm;
    if k1 * k2 <= 0.0 || dn * k1 >= 0.0 {
        return Vec::new();
    }
    let mut seeds = Vec::with_capacity(4);
    for (eig_idx, &k) in [k1, k2].iter().enumerate() {
        let r = (-2.0 * dn / k).sqrt();
        if !r.is_finite() || r <= 0.0 {
            continue;
        }
        let w = info.eigenvectors_2d[eig_idx];
        for sign in [-1.0, 1.0] {
            let dx = [sign * r * w[0], sign * r * w[1]];
            let dua = [
                info.ja_inv[0][0] * dx[0] + info.ja_inv[0][1] * dx[1],
                info.ja_inv[1][0] * dx[0] + info.ja_inv[1][1] * dx[1],
            ];
            let dub = [
                info.jb_inv[0][0] * dx[0] + info.jb_inv[0][1] * dx[1],
                info.jb_inv[1][0] * dx[0] + info.jb_inv[1][1] * dx[1],
            ];
            let cand = [
                p_star[0] + dua[0],
                p_star[1] + dua[1],
                p_star[2] + dub[0],
                p_star[3] + dub[1],
            ];
            if cand
                .iter()
                .zip(domains)
                .all(|(&x, [lo, hi])| x.is_finite() && lo < x && x < hi)
            {
                seeds.push(cand);
            }
        }
    }
    seeds
}

/// Compute the 2 asymptotic world unit crossing directions `[t_plus, t_minus]`
/// and 4 outgoing normalized-chart unit rays `[+v_plus, -v_plus, +v_minus, -v_minus]`
/// at a saddle `BranchPoint` (`k1 < 0 < k2`).
pub(super) fn branch_point_asymptotic_rays(
    info: &RelativeHessianInfo,
    domains: [[f64; 2]; 4],
) -> Option<([Point; 2], [[f64; 4]; 4], f64)> {
    let [k1, k2] = info.eigenvalues;
    if !(k1 < 0.0 && k2 > 0.0) {
        return None;
    }
    let a1 = (k2 / (k2 - k1)).sqrt();
    let a2 = ((-k1) / (k2 - k1)).sqrt();
    let w1 = info.eigenvectors_2d[0];
    let w2 = info.eigenvectors_2d[1];
    let d_plus = [a1 * w1[0] + a2 * w2[0], a1 * w1[1] + a2 * w2[1]];
    let d_minus = [a1 * w1[0] - a2 * w2[0], a1 * w1[1] - a2 * w2[1]];

    let lift_xyz = |d: [f64; 2]| -> Option<Point> {
        unit([
            d[0] * info.e1[0] + d[1] * info.e2[0],
            d[0] * info.e1[1] + d[1] * info.e2[1],
            d[0] * info.e1[2] + d[1] * info.e2[2],
        ])
    };
    let t_plus = lift_xyz(d_plus)?;
    let t_minus = lift_xyz(d_minus)?;
    let crossing_angle_deg = norm(cross(t_plus, t_minus))
        .atan2(dot(t_plus, t_minus).abs())
        .to_degrees();

    let widths = domains.map(|r| r[1] - r[0]);
    let lift_uv_norm = |d: [f64; 2]| -> Option<[f64; 4]> {
        let raw = [
            (info.ja_inv[0][0] * d[0] + info.ja_inv[0][1] * d[1]) / widths[0],
            (info.ja_inv[1][0] * d[0] + info.ja_inv[1][1] * d[1]) / widths[1],
            (info.jb_inv[0][0] * d[0] + info.jb_inv[0][1] * d[1]) / widths[2],
            (info.jb_inv[1][0] * d[0] + info.jb_inv[1][1] * d[1]) / widths[3],
        ];
        let len = (raw[0] * raw[0] + raw[1] * raw[1] + raw[2] * raw[2] + raw[3] * raw[3]).sqrt();
        (len.is_finite() && len > 1e-15).then(|| raw.map(|x| x / len))
    };
    let vp = lift_uv_norm(d_plus)?;
    let vm = lift_uv_norm(d_minus)?;
    let rays = [vp, vp.map(|x| -x), vm, vm.map(|x| -x)];
    Some(([t_plus, t_minus], rays, crossing_angle_deg))
}

#[derive(Clone, Debug)]
pub(super) struct RawTracedSupportBranch {
    pub segments: Vec<PairedPcurveSegment>,
    pub closed: bool,
    pub knot_events: Vec<KnotEvent>,
    pub cells: Vec<[KnotCellId; 2]>,
    pub min_crossing_angle_deg: f64,
    /// `[start_bp, end_bp]`: `Some(sing_idx)` if that end terminates at a `BranchPoint`.
    pub branch_point_ends: [Option<usize>; 2],
}

pub(super) fn spans_of(axis: &Axis) -> Vec<[f64; 2]> {
    axis.knots()
        .windows(2)
        .filter(|w| w[0] < w[1])
        .map(|w| [w[0], w[1]])
        .collect()
}

pub(super) fn locate_owning_cell(
    p_native: [f64; 4],
    dir_native: [f64; 4],
    all_spans: &[Vec<[f64; 2]>; 4],
) -> Option<([KnotCellId; 2], [[f64; 2]; 4])> {
    let mut idx = [0usize; 4];
    let mut bounds = [[0.0; 2]; 4];
    for k in 0..4 {
        let sp = &all_spans[k];
        let x = p_native[k];
        let d = dir_native[k];
        let found = sp.iter().position(|r| {
            if r[0] < x && x < r[1] {
                true
            } else if x == r[0] {
                d >= 0.0
            } else if x == r[1] {
                d < 0.0
            } else {
                false
            }
        })?;
        idx[k] = found;
        bounds[k] = sp[found];
    }
    Some((
        [
            KnotCellId {
                u: idx[0],
                v: idx[1],
            },
            KnotCellId {
                u: idx[2],
                v: idx[3],
            },
        ],
        bounds,
    ))
}

fn transverse_tangent_norm4(
    a: &Surface,
    b: &Surface,
    domains: [[f64; 2]; 4],
    p_native: [f64; 4],
    prefer_norm: [f64; 4],
) -> Option<([f64; 4], Point, f64)> {
    let ja = a.jet_ordered(p_native[0], p_native[1], 1).ok()?;
    let jb = b.jet_ordered(p_native[2], p_native[3], 1).ok()?;
    let widths = domains.map(|r| r[1] - r[0]);
    let cols = [
        scale(ja[1][0], widths[0]),
        scale(ja[0][1], widths[1]),
        scale(jb[1][0], -widths[2]),
        scale(jb[0][1], -widths[3]),
    ];
    let na = unit(cross(unit(cols[0])?, unit(cols[1])?))?;
    let nb = unit(cross(unit(cols[2])?, unit(cols[3])?))?;
    let angle = norm(cross(na, nb)).atan2(dot(na, nb).abs()).to_degrees();
    if !angle.is_finite() || angle < 1e-8 {
        return None;
    }
    let t_xyz = unit(cross(na, nb))?;
    let mut best: Option<([f64; 4], f64)> = None;
    for fixed in 0..4 {
        let free: Vec<usize> = (0..4).filter(|&i| i != fixed).collect();
        let m = [
            [cols[free[0]][0], cols[free[1]][0], cols[free[2]][0]],
            [cols[free[0]][1], cols[free[1]][1], cols[free[2]][1]],
            [cols[free[0]][2], cols[free[1]][2], cols[free[2]][2]],
        ];
        let lens = [
            norm(cols[free[0]]),
            norm(cols[free[1]]),
            norm(cols[free[2]]),
        ];
        if lens.iter().any(|&l| l <= 1e-15) {
            continue;
        }
        let u0 = scale(cols[free[0]], 1.0 / lens[0]);
        let u1 = scale(cols[free[1]], 1.0 / lens[1]);
        let u2 = scale(cols[free[2]], 1.0 / lens[2]);
        let det = dot(u0, cross(u1, u2)).abs();
        if !det.is_finite() || det <= 1e-11 {
            continue;
        }
        let Some(inv) = invert_3x3(m) else {
            continue;
        };
        let rhs = scale(cols[fixed], -1.0);
        let mut t = [0.0; 4];
        t[fixed] = 1.0;
        for r in 0..3 {
            t[free[r]] = inv[r][0] * rhs[0] + inv[r][1] * rhs[1] + inv[r][2] * rhs[2];
        }
        let len = (t[0] * t[0] + t[1] * t[1] + t[2] * t[2] + t[3] * t[3]).sqrt();
        if len.is_finite() && len > 0.0 && best.as_ref().is_none_or(|&(_, d)| det > d) {
            best = Some((t.map(|x| x / len), det));
        }
    }
    let (mut t, _) = best?;
    let align: f64 = t.into_iter().zip(prefer_norm).map(|(x, y)| x * y).sum();
    if align < 0.0 {
        t = t.map(|x| -x);
    }
    let world_dir = [
        cols[0][0] * t[0] + cols[1][0] * t[1],
        cols[0][1] * t[0] + cols[1][1] * t[1],
        cols[0][2] * t[0] + cols[1][2] * t[1],
    ];
    let t_xyz = if dot(world_dir, t_xyz) < 0.0 {
        scale(t_xyz, -1.0)
    } else {
        t_xyz
    };
    Some((t, t_xyz, angle))
}

#[allow(clippy::too_many_arguments)]
fn correct_transverse_hyperplane(
    a: &Surface,
    b: &Surface,
    domains: [[f64; 2]; 4],
    cell_bounds: [[f64; 2]; 4],
    guess_native: [f64; 4],
    center_norm: [f64; 4],
    normal_norm: [f64; 4],
    pinned_axis: Option<(usize, f64)>,
    tol_mm: f64,
) -> Option<[f64; 4]> {
    let widths = domains.map(|r| r[1] - r[0]);
    let to_norm =
        |p: [f64; 4]| -> [f64; 4] { std::array::from_fn(|i| (p[i] - domains[i][0]) / widths[i]) };
    let mut p =
        std::array::from_fn(|i| guess_native[i].clamp(cell_bounds[i][0], cell_bounds[i][1]));
    if let Some((ax, val)) = pinned_axis {
        p[ax] = val;
    }
    for _ in 0..24 {
        let ja = a.jet_ordered(p[0], p[1], 1).ok()?;
        let jb = b.jet_ordered(p[2], p[3], 1).ok()?;
        let rhs = sub(jb[0][0], ja[0][0]);
        let gap = norm(rhs);
        let pn = to_norm(p);
        let plane_res = if let Some((ax, val)) = pinned_axis {
            (p[ax] - val) / widths[ax]
        } else {
            (0..4)
                .map(|i| (pn[i] - center_norm[i]) * normal_norm[i])
                .sum::<f64>()
        };
        if gap <= tol_mm && plane_res.abs() <= 1e-12 {
            return Some(p);
        }
        let cols = [
            scale(ja[1][0], widths[0]),
            scale(ja[0][1], widths[1]),
            scale(jb[1][0], -widths[2]),
            scale(jb[0][1], -widths[3]),
        ];
        let mut mat = [[0.0; 5]; 4];
        for r in 0..3 {
            for c in 0..4 {
                mat[r][c] = cols[c][r];
            }
            mat[r][4] = rhs[r];
        }
        if let Some((ax, _)) = pinned_axis {
            mat[3][ax] = 1.0;
            mat[3][4] = -plane_res;
        } else {
            mat[3] = [
                normal_norm[0],
                normal_norm[1],
                normal_norm[2],
                normal_norm[3],
                -plane_res,
            ];
        }
        let d_norm = solve_4x4(mat)?;
        let merit = |q: [f64; 4]| -> Option<f64> {
            for k in 0..4 {
                if q[k] < cell_bounds[k][0] || q[k] > cell_bounds[k][1] {
                    return None;
                }
            }
            let qa = a.jet_ordered(q[0], q[1], 0).ok()?[0][0];
            let qb = b.jet_ordered(q[2], q[3], 0).ok()?[0][0];
            let qn = to_norm(q);
            let pr = if let Some((ax, val)) = pinned_axis {
                (q[ax] - val) / widths[ax]
            } else {
                (0..4)
                    .map(|i| (qn[i] - center_norm[i]) * normal_norm[i])
                    .sum::<f64>()
            };
            Some(distance(qa, qb) / tol_mm + pr.abs() / 1e-11)
        };
        let cur_m = merit(p)?;
        let mut accepted = None;
        for j in 0..12 {
            let f = 0.5_f64.powi(j);
            let mut trial: [f64; 4] = std::array::from_fn(|i| {
                (p[i] + f * d_norm[i] * widths[i]).clamp(cell_bounds[i][0], cell_bounds[i][1])
            });
            if let Some((ax, val)) = pinned_axis {
                trial[ax] = val;
            }
            if let Some(nm) = merit(trial) {
                if nm < cur_m {
                    accepted = Some(trial);
                    break;
                }
            }
        }
        p = accepted?;
    }
    None
}

#[allow(clippy::too_many_arguments)]
fn build_certified_hermite_span(
    a: &Surface,
    b: &Surface,
    domains: [[f64; 2]; 4],
    cell_bounds: [[f64; 2]; 4],
    left: ([f64; 4], [f64; 4]),
    right: ([f64; 4], [f64; 4]),
    cursor: &mut f64,
    curve_tol_mm: f64,
    station_tol_mm: f64,
    depth: usize,
    out: &mut Vec<PairedPcurveSegment>,
) -> Result<(), Error> {
    let widths = domains.map(|r| r[1] - r[0]);
    let d_norm: [f64; 4] = std::array::from_fn(|k| (right.0[k] - left.0[k]) / widths[k]);
    let chord = (d_norm[0] * d_norm[0]
        + d_norm[1] * d_norm[1]
        + d_norm[2] * d_norm[2]
        + d_norm[3] * d_norm[3])
        .sqrt();
    if !chord.is_finite() || chord <= 1e-12 {
        return Err(Error::ConstraintViolation);
    }
    let t0 = *cursor;
    let t1 = t0 + chord;
    let poles4: [[f64; 4]; 4] = [
        left.0,
        std::array::from_fn(|k| left.0[k] + (chord / 3.0) * left.1[k] * widths[k]),
        std::array::from_fn(|k| right.0[k] - (chord / 3.0) * right.1[k] * widths[k]),
        right.0,
    ];
    let inside_cell = poles4
        .iter()
        .all(|q| (0..4).all(|k| cell_bounds[k][0] <= q[k] && q[k] <= cell_bounds[k][1]));
    if inside_cell {
        let ax = Axis::new(3, vec![t0, t0, t0, t0, t1, t1, t1, t1])?;
        let ca = UvCurve::new(
            ax.clone(),
            poles4.iter().map(|q| [q[0], q[1]]).collect(),
            vec![1.0; 4],
        )?;
        let cb = UvCurve::new(
            ax,
            poles4.iter().map(|q| [q[2], q[3]]).collect(),
            vec![1.0; 4],
        )?;
        if let Ok(evidence) = validate_paired_pcurves(a, b, &ca, &cb, curve_tol_mm) {
            *cursor = t1;
            out.push(PairedPcurveSegment {
                a: ca,
                b: cb,
                evidence,
            });
            return Ok(());
        }
    }
    if depth >= 8 {
        return Err(Error::ConstraintViolation);
    }
    // Midpoint secant solve inside `cell_bounds`:
    let mid_guess: [f64; 4] = std::array::from_fn(|k| 0.5 * (left.0[k] + right.0[k]));
    let mid_norm: [f64; 4] = std::array::from_fn(|k| (mid_guess[k] - domains[k][0]) / widths[k]);
    let sec_unit = d_norm.map(|x| x / chord);
    let mid_p = correct_transverse_hyperplane(
        a,
        b,
        domains,
        cell_bounds,
        mid_guess,
        mid_norm,
        sec_unit,
        None,
        station_tol_mm,
    )
    .ok_or(Error::ConstraintViolation)?;
    let (mid_t, _, _) =
        transverse_tangent_norm4(a, b, domains, mid_p, left.1).ok_or(Error::ConstraintViolation)?;
    build_certified_hermite_span(
        a,
        b,
        domains,
        cell_bounds,
        left,
        (mid_p, mid_t),
        cursor,
        curve_tol_mm,
        station_tol_mm,
        depth + 1,
        out,
    )?;
    build_certified_hermite_span(
        a,
        b,
        domains,
        cell_bounds,
        (mid_p, mid_t),
        right,
        cursor,
        curve_tol_mm,
        station_tol_mm,
        depth + 1,
        out,
    )
}

/// Construct a bit-exact closed, C1-continuous, whole-span Bernstein-certified
/// cubic Bezier loop around a small elliptic penetration bowl `(p_star, info)`
/// wholly contained inside a single knot-cell pair `(cell_pair, cell_bounds)`.
#[allow(clippy::too_many_arguments)]
pub(super) fn trace_certified_micro_ellipse(
    a: &Surface,
    b: &Surface,
    cell_pair: [KnotCellId; 2],
    cell_bounds: [[f64; 2]; 4],
    p_star: [f64; 4],
    info: &RelativeHessianInfo,
    station_tol_mm: f64,
    curve_tol_mm: f64,
) -> Option<RawTracedSupportBranch> {
    let [k1, k2] = info.eigenvalues;
    let dn = info.signed_normal_gap_mm;
    if k1 * k2 <= 0.0 || dn * k1 >= 0.0 {
        return None;
    }
    let r1 = (-2.0 * dn / k1).sqrt();
    let r2 = (-2.0 * dn / k2).sqrt();
    if !r1.is_finite() || !r2.is_finite() || r1 <= 0.0 || r2 <= 0.0 {
        return None;
    }
    let map_dx = |dx: [f64; 2]| -> [f64; 4] {
        [
            info.ja_inv[0][0] * dx[0] + info.ja_inv[0][1] * dx[1],
            info.ja_inv[1][0] * dx[0] + info.ja_inv[1][1] * dx[1],
            info.jb_inv[0][0] * dx[0] + info.jb_inv[0][1] * dx[1],
            info.jb_inv[1][0] * dx[0] + info.jb_inv[1][1] * dx[1],
        ]
    };
    let w1 = info.eigenvectors_2d[0];
    let w2 = info.eigenvectors_2d[1];
    let dq1 = map_dx([r1 * w1[0], r1 * w1[1]]);
    let dq2 = map_dx([r2 * w2[0], r2 * w2[1]]);

    // Only use local polar constructor when the entire 1.8x ellipse margin fits
    // strictly inside `cell_bounds` (larger loops use the general multi-cell tracer).
    for k in 0..4 {
        let reach = 1.8 * (dq1[k].abs() + dq2[k].abs());
        if reach <= 0.0
            || p_star[k] - reach <= cell_bounds[k][0]
            || p_star[k] + reach >= cell_bounds[k][1]
        {
            return None;
        }
    }

    let domains = [
        a.axes().0.domain(),
        a.axes().1.domain(),
        b.axes().0.domain(),
        b.axes().1.domain(),
    ];
    let widths = domains.map(|r| r[1] - r[0]);
    let to_norm =
        |p: [f64; 4]| -> [f64; 4] { std::array::from_fn(|i| (p[i] - domains[i][0]) / widths[i]) };
    let dot4 =
        |u: [f64; 4], v: [f64; 4]| -> f64 { u[0] * v[0] + u[1] * v[1] + u[2] * v[2] + u[3] * v[3] };
    let unit4 = |u: [f64; 4]| -> Option<[f64; 4]> {
        let l = dot4(u, u).sqrt();
        (l.is_finite() && l > 1e-15).then(|| u.map(|x| x / l))
    };

    let center_norm = to_norm(p_star);
    let v1_norm: [f64; 4] = std::array::from_fn(|i| dq1[i] / widths[i]);
    let v2_norm: [f64; 4] = std::array::from_fn(|i| dq2[i] / widths[i]);
    let eu = unit4(v1_norm)?;
    let proj = dot4(v2_norm, eu);
    let ev = unit4(std::array::from_fn(|i| v2_norm[i] - proj * eu[i]))?;

    let n_stations = 24usize;
    let fine_tol = station_tol_mm.min(0.02 * info.gap_mm).clamp(1e-14, 1e-10);
    let mut pts: Vec<[f64; 4]> = Vec::with_capacity(n_stations);
    for m in 0..n_stations {
        let theta = 2.0 * std::f64::consts::PI * (m as f64) / (n_stations as f64);
        let (s, c) = theta.sin_cos();
        let guess_native: [f64; 4] = std::array::from_fn(|i| p_star[i] + c * dq1[i] + s * dq2[i]);
        let rad_norm = unit4(std::array::from_fn(|i| c * v1_norm[i] + s * v2_norm[i]))?;
        // Hyperplane through `center_norm` orthogonal to tangential direction `(-s)*eu + c*ev`:
        let normal_norm = unit4(std::array::from_fn(|i| -s * eu[i] + c * ev[i]))?;
        let solved = correct_transverse_hyperplane(
            a,
            b,
            domains,
            cell_bounds,
            guess_native,
            center_norm,
            normal_norm,
            None,
            fine_tol,
        )?;
        let solved_norm = to_norm(solved);
        let delta: [f64; 4] = std::array::from_fn(|i| solved_norm[i] - center_norm[i]);
        if dot4(delta, rad_norm) <= 0.0 {
            return None;
        }
        pts.push(solved);
    }

    let mut tangents: Vec<[f64; 4]> = Vec::with_capacity(n_stations);
    let mut min_ang = 90.0_f64;
    for m in 0..n_stations {
        let prev = to_norm(pts[(m + n_stations - 1) % n_stations]);
        let next = to_norm(pts[(m + 1) % n_stations]);
        let prefer = std::array::from_fn(|i| next[i] - prev[i]);
        let (tm, _, ang) = transverse_tangent_norm4(a, b, domains, pts[m], prefer)?;
        min_ang = min_ang.min(ang);
        tangents.push(tm);
    }

    let mut segments = Vec::with_capacity(n_stations);
    let mut cursor = 0.0_f64;
    for m in 0..n_stations {
        let next_m = (m + 1) % n_stations;
        build_certified_hermite_span(
            a,
            b,
            domains,
            cell_bounds,
            (pts[m], tangents[m]),
            (pts[next_m], tangents[next_m]),
            &mut cursor,
            curve_tol_mm,
            fine_tol,
            0,
            &mut segments,
        )
        .ok()?;
    }
    if segments.is_empty() || segments.len() > 256 {
        return None;
    }
    Some(RawTracedSupportBranch {
        segments,
        closed: true,
        knot_events: Vec::new(),
        cells: vec![cell_pair],
        min_crossing_angle_deg: min_ang,
        branch_point_ends: [None, None],
    })
}

/// Trace one outgoing ray from a saddle `BranchPoint` `p_star` along normalized
/// 4D unit ray `ray_norm` across any multi-span interior knots to an outer
/// domain boundary (or another branch point), certifying every `PairedPcurveSegment`
/// on `(a, b)` via `validate_paired_pcurves` right into `p_star`!
#[allow(clippy::too_many_arguments)]
pub(super) fn trace_branch_point_ray(
    a: &Surface,
    b: &Surface,
    sing_index: usize,
    p_star: [f64; 4],
    ray_norm: [f64; 4],
    max_step: f64,
    min_step: f64,
    station_tol_mm: f64,
    curve_tol_mm: f64,
    max_legs: usize,
) -> Option<RawTracedSupportBranch> {
    let axes = [a.axes().0, a.axes().1, b.axes().0, b.axes().1];
    let domains = axes.map(Axis::domain);
    let widths = domains.map(|r| r[1] - r[0]);
    let all_spans = axes.map(spans_of);
    let to_norm =
        |p: [f64; 4]| -> [f64; 4] { std::array::from_fn(|i| (p[i] - domains[i][0]) / widths[i]) };
    let ray_native: [f64; 4] = std::array::from_fn(|i| ray_norm[i] * widths[i]);

    let (mut cur_cells, mut cell_bounds) = locate_owning_cell(p_star, ray_native, &all_spans)?;
    let mut cur_p = p_star;
    let mut cur_t = ray_norm;
    let mut cur_xyz_t: Option<Point> = None;

    let mut segments: Vec<PairedPcurveSegment> = Vec::new();
    let mut knot_events = Vec::new();
    let mut visited_cells = vec![cur_cells];
    let mut cursor = 0.0_f64;
    let mut min_angle = f64::INFINITY;
    let mut first_step = true;

    for _leg in 0..max_legs {
        let mut h = if first_step {
            (max_step * 0.25).clamp(5e-4, 0.01)
        } else {
            max_step
        };
        let mut stations: Vec<([f64; 4], [f64; 4], Point)> = Vec::new();
        let exit_axes: Vec<usize> = loop {
            if stations.len() > 1024 {
                return None;
            }
            // Check if predicted step reaches a cell boundary `[lo, hi]`:
            let mut hit_boundary: Option<(usize, f64, f64)> = None;
            for k in 0..4 {
                let vel = cur_t[k] * widths[k];
                if vel.abs() <= 1e-10 {
                    continue;
                }
                let wall = if vel > 0.0 {
                    cell_bounds[k][1]
                } else {
                    cell_bounds[k][0]
                };
                let dist_step = (wall - cur_p[k]) / vel;
                if dist_step > 1e-13
                    && dist_step <= 1.25 * h
                    && hit_boundary.is_none_or(|(_, _, best_d)| dist_step < best_d)
                {
                    hit_boundary = Some((k, wall, dist_step));
                }
            }
            if let Some((ax, wall, dist_step)) = hit_boundary {
                let mut guess: [f64; 4] = std::array::from_fn(|k| {
                    (cur_p[k] + dist_step * cur_t[k] * widths[k])
                        .clamp(cell_bounds[k][0], cell_bounds[k][1])
                });
                guess[ax] = wall;
                if let Some(end_p) = correct_transverse_hyperplane(
                    a,
                    b,
                    domains,
                    cell_bounds,
                    guess,
                    to_norm(guess),
                    cur_t,
                    Some((ax, wall)),
                    station_tol_mm,
                ) {
                    if let Some((end_t, end_xyz_t, ang)) =
                        transverse_tangent_norm4(a, b, domains, end_p, cur_t)
                    {
                        min_angle = min_angle.min(ang);
                        let mut touched = vec![ax];
                        for other in 0..4 {
                            if other != ax
                                && (end_p[other] == cell_bounds[other][0]
                                    || end_p[other] == cell_bounds[other][1])
                            {
                                touched.push(other);
                            }
                        }
                        stations.push((end_p, end_t, end_xyz_t));
                        break touched;
                    }
                }
            }

            // Interior pseudo-arclength step:
            let mut step_ok = None;
            loop {
                let pred: [f64; 4] = std::array::from_fn(|k| cur_p[k] + h * cur_t[k] * widths[k]);
                let inside =
                    (0..4).all(|k| cell_bounds[k][0] < pred[k] && pred[k] < cell_bounds[k][1]);
                if inside {
                    let pred_n = to_norm(pred);
                    if let Some(next_p) = correct_transverse_hyperplane(
                        a,
                        b,
                        domains,
                        cell_bounds,
                        pred,
                        pred_n,
                        cur_t,
                        None,
                        station_tol_mm,
                    ) {
                        if (0..4)
                            .all(|k| cell_bounds[k][0] < next_p[k] && next_p[k] < cell_bounds[k][1])
                        {
                            if let Some((next_t, next_xyz_t, ang)) =
                                transverse_tangent_norm4(a, b, domains, next_p, cur_t)
                            {
                                let align: f64 =
                                    cur_t.into_iter().zip(next_t).map(|(x, y)| x * y).sum();
                                if align >= 0.8 {
                                    min_angle = min_angle.min(ang);
                                    step_ok = Some((next_p, next_t, next_xyz_t));
                                    break;
                                }
                            }
                        }
                    }
                }
                if h <= min_step {
                    break;
                }
                h = (0.5 * h).max(min_step);
            }
            let (next_p, next_t, next_xyz_t) = step_ok?;
            stations.push((next_p, next_t, next_xyz_t));
            cur_p = next_p;
            cur_t = next_t;
            cur_xyz_t = Some(next_xyz_t);
            h = (1.25 * h).min(max_step);
        };

        // Build certified Hermite spans for this cell leg!
        let leg_start = if segments.is_empty() {
            (p_star, ray_norm)
        } else {
            let last_seg = segments.last()?;
            let dom_end = last_seg.a.axis().domain()[1];
            let p0 = [
                last_seg.a.poles()[3][0],
                last_seg.a.poles()[3][1],
                last_seg.b.poles()[3][0],
                last_seg.b.poles()[3][1],
            ];
            let da = last_seg.a.jet(dom_end).ok()?[1];
            let db = last_seg.b.jet(dom_end).ok()?[1];
            let raw_t = [
                da[0] / widths[0],
                da[1] / widths[1],
                db[0] / widths[2],
                db[1] / widths[3],
            ];
            let len = (raw_t[0] * raw_t[0]
                + raw_t[1] * raw_t[1]
                + raw_t[2] * raw_t[2]
                + raw_t[3] * raw_t[3])
                .sqrt();
            (p0, raw_t.map(|x| x / len.max(1e-15)))
        };
        let mut prev = leg_start;
        for &(sp, st, sxyz) in &stations {
            build_certified_hermite_span(
                a,
                b,
                domains,
                cell_bounds,
                prev,
                (sp, st),
                &mut cursor,
                curve_tol_mm,
                station_tol_mm,
                0,
                &mut segments,
            )
            .ok()?;
            prev = (sp, st);
            cur_p = sp;
            cur_t = st;
            cur_xyz_t = Some(sxyz);
        }

        // Check if any `exit_axes` hit an outer domain boundary -> ray complete!
        if exit_axes
            .iter()
            .any(|&ax| cur_p[ax] == domains[ax][0] || cur_p[ax] == domains[ax][1])
        {
            return Some(RawTracedSupportBranch {
                segments,
                closed: false,
                knot_events,
                cells: visited_cells,
                min_crossing_angle_deg: if min_angle.is_finite() {
                    min_angle
                } else {
                    0.0
                },
                branch_point_ends: [Some(sing_index), None],
            });
        }

        // Otherwise advance into adjacent knot cell across interior knot(s):
        let prev_xyz_t = cur_xyz_t?;
        let mut cell_idx = [
            cur_cells[0].u,
            cur_cells[0].v,
            cur_cells[1].u,
            cur_cells[1].v,
        ];
        let mut crossed = [false; 4];
        for &ax in &exit_axes {
            crossed[ax] = true;
            if cur_p[ax] == cell_bounds[ax][1] {
                cell_idx[ax] += 1;
                if cell_idx[ax] >= all_spans[ax].len() {
                    return None;
                }
            } else {
                cell_idx[ax] = cell_idx[ax].checked_sub(1)?;
            }
            cell_bounds[ax] = all_spans[ax][cell_idx[ax]];
        }
        cur_cells = [
            KnotCellId {
                u: cell_idx[0],
                v: cell_idx[1],
            },
            KnotCellId {
                u: cell_idx[2],
                v: cell_idx[3],
            },
        ];
        let (next_t, next_xyz_t, _) = transverse_tangent_norm4(a, b, domains, cur_p, cur_t)?;
        let diff_t: [f64; 4] = std::array::from_fn(|k| next_t[k] - cur_t[k]);
        let rel_gap = (diff_t[0] * diff_t[0]
            + diff_t[1] * diff_t[1]
            + diff_t[2] * diff_t[2]
            + diff_t[3] * diff_t[3])
            .sqrt();
        let may_crease = (0..4).any(|i| {
            crossed[i]
                && axes[i].knots().iter().filter(|&&t| t == cur_p[i]).count() >= axes[i].degree()
        });
        let joint = if rel_gap <= 1e-7 {
            KnotJoint::Smooth
        } else if may_crease {
            KnotJoint::Crease
        } else {
            return None;
        };
        let pa = a.jet_ordered(cur_p[0], cur_p[1], 0).ok()?[0][0];
        let pb = b.jet_ordered(cur_p[2], cur_p[3], 0).ok()?[0][0];
        let turn_deg = norm(cross(prev_xyz_t, next_xyz_t))
            .atan2(dot(prev_xyz_t, next_xyz_t))
            .to_degrees();
        knot_events.push(KnotEvent {
            native: cur_p,
            crossed,
            joint,
            relative_derivative_gap: rel_gap,
            world_turn_deg: turn_deg,
            world_gap_mm: distance(pa, pb),
            normalized_restart_gap: 0.0,
        });
        cur_t = next_t;
        cur_xyz_t = Some(next_xyz_t);
        visited_cells.push(cur_cells);
        first_step = false;
    }
    None
}

/// Compute normalized 4D unit tangent along a rank-1 tangential curve
/// (`|k_parallel| << |k_perp|`) from the kernel eigenvector of `H_rel`.
pub(super) fn tangential_curve_direction(
    info: &RelativeHessianInfo,
    domains: [[f64; 2]; 4],
    prefer_norm: Option<[f64; 4]>,
    char_len: f64,
) -> Option<([f64; 4], Point, [f64; 2], f64)> {
    let [k1, k2] = info.eigenvalues;
    let (k_par, k_perp, w_tan, w_perp) = if k1.abs() <= k2.abs() {
        (k1, k2, info.eigenvectors_2d[0], info.eigenvectors_2d[1])
    } else {
        (k2, k1, info.eigenvectors_2d[1], info.eigenvectors_2d[0])
    };
    if k_perp.abs() * char_len <= 1e-3 || k_par.abs() > 1e-4 * k_perp.abs() {
        return None;
    }
    let widths = domains.map(|r| r[1] - r[0]);
    let raw = [
        (info.ja_inv[0][0] * w_tan[0] + info.ja_inv[0][1] * w_tan[1]) / widths[0],
        (info.ja_inv[1][0] * w_tan[0] + info.ja_inv[1][1] * w_tan[1]) / widths[1],
        (info.jb_inv[0][0] * w_tan[0] + info.jb_inv[0][1] * w_tan[1]) / widths[2],
        (info.jb_inv[1][0] * w_tan[0] + info.jb_inv[1][1] * w_tan[1]) / widths[3],
    ];
    let len = (raw[0] * raw[0] + raw[1] * raw[1] + raw[2] * raw[2] + raw[3] * raw[3]).sqrt();
    if !len.is_finite() || len <= 1e-15 {
        return None;
    }
    let mut v = raw.map(|x| x / len);
    let mut t_xyz = unit([
        w_tan[0] * info.e1[0] + w_tan[1] * info.e2[0],
        w_tan[0] * info.e1[1] + w_tan[1] * info.e2[1],
        w_tan[0] * info.e1[2] + w_tan[1] * info.e2[2],
    ])?;
    if let Some(pref) = prefer_norm {
        let align: f64 = v.into_iter().zip(pref).map(|(x, y)| x * y).sum();
        if align < 0.0 {
            v = v.map(|x| -x);
            t_xyz = scale(t_xyz, -1.0);
        }
    }
    let beta_b = [
        info.jb_inv[0][0] * w_perp[0] + info.jb_inv[0][1] * w_perp[1],
        info.jb_inv[1][0] * w_perp[0] + info.jb_inv[1][1] * w_perp[1],
    ];
    Some((v, t_xyz, beta_b, k_perp.abs()))
}

/// Nonsingular 4x4 tangential-ridge pseudo-arclength corrector `\tilde{\Phi}(p) = 0`:
/// 0: e1 . (S_A - S_B) = 0
/// 1: e2 . (S_A - S_B) = 0
/// 2: N_A . (beta_u S_{B,u} + beta_v S_{B,v}) = 0  (transverse normal alignment!)
/// 3: (p_norm - center_norm) . v_tan = 0           (or pinned coordinate `p[ax] = val`)
/// Verified after convergence to satisfy `||S_A(p_A) - S_B(p_B)||_2 <= station_tol_mm`!
#[allow(clippy::too_many_arguments)]
fn correct_tangential_ridge_station(
    a: &Surface,
    b: &Surface,
    domains: [[f64; 2]; 4],
    cell_bounds: [[f64; 2]; 4],
    guess_native: [f64; 4],
    e1: Point,
    e2: Point,
    beta_b: [f64; 2],
    center_norm: [f64; 4],
    v_tan_norm: [f64; 4],
    pinned_axis: Option<(usize, f64)>,
    char_len: f64,
    station_tol_mm: f64,
) -> Option<([f64; 4], RelativeHessianInfo)> {
    let widths = domains.map(|r| r[1] - r[0]);
    let to_norm =
        |p: [f64; 4]| -> [f64; 4] { std::array::from_fn(|i| (p[i] - domains[i][0]) / widths[i]) };
    let mut p =
        std::array::from_fn(|i| guess_native[i].clamp(cell_bounds[i][0], cell_bounds[i][1]));
    if let Some((ax, val)) = pinned_axis {
        p[ax] = val;
    }

    let ja0 = a.jet_ordered(p[0], p[1], 1).ok()?;
    let jb0 = b.jet_ordered(p[2], p[3], 1).ok()?;
    let area0 = norm(cross(ja0[1][0], ja0[0][1]));
    let tb0 = norm([
        beta_b[0] * jb0[1][0][0] + beta_b[1] * jb0[0][1][0],
        beta_b[0] * jb0[1][0][1] + beta_b[1] * jb0[0][1][1],
        beta_b[0] * jb0[1][0][2] + beta_b[1] * jb0[0][1][2],
    ]);
    if area0 <= 1e-15 || tb0 <= 1e-15 {
        return None;
    }
    let s0 = 1.0 / char_len.max(1e-6);
    let s2 = 1.0 / (area0 * tb0);

    let eval_sys = |q: [f64; 4]| -> Option<([f64; 4], [[f64; 4]; 4])> {
        for k in 0..4 {
            if !q[k].is_finite() || q[k] < cell_bounds[k][0] || q[k] > cell_bounds[k][1] {
                return None;
            }
        }
        let ja = a.jet_ordered(q[0], q[1], 2).ok()?;
        let jb = b.jet_ordered(q[2], q[3], 2).ok()?;
        let d = sub(ja[0][0], jb[0][0]);
        let na = cross(ja[1][0], ja[0][1]);
        let dna_du = [
            cross(ja[2][0], ja[0][1])[0] + cross(ja[1][0], ja[1][1])[0],
            cross(ja[2][0], ja[0][1])[1] + cross(ja[1][0], ja[1][1])[1],
            cross(ja[2][0], ja[0][1])[2] + cross(ja[1][0], ja[1][1])[2],
        ];
        let dna_dv = [
            cross(ja[1][1], ja[0][1])[0] + cross(ja[1][0], ja[0][2])[0],
            cross(ja[1][1], ja[0][1])[1] + cross(ja[1][0], ja[0][2])[1],
            cross(ja[1][1], ja[0][1])[2] + cross(ja[1][0], ja[0][2])[2],
        ];
        let sb_perp = [
            beta_b[0] * jb[1][0][0] + beta_b[1] * jb[0][1][0],
            beta_b[0] * jb[1][0][1] + beta_b[1] * jb[0][1][1],
            beta_b[0] * jb[1][0][2] + beta_b[1] * jb[0][1][2],
        ];
        let sb_perp_u = [
            beta_b[0] * jb[2][0][0] + beta_b[1] * jb[1][1][0],
            beta_b[0] * jb[2][0][1] + beta_b[1] * jb[1][1][1],
            beta_b[0] * jb[2][0][2] + beta_b[1] * jb[1][1][2],
        ];
        let sb_perp_v = [
            beta_b[0] * jb[1][1][0] + beta_b[1] * jb[0][2][0],
            beta_b[0] * jb[1][1][1] + beta_b[1] * jb[0][2][1],
            beta_b[0] * jb[1][1][2] + beta_b[1] * jb[0][2][2],
        ];
        let qn = to_norm(q);
        let (f3, row3) = if let Some((ax, val)) = pinned_axis {
            let mut r = [0.0; 4];
            r[ax] = 1.0 / widths[ax];
            ((q[ax] - val) / widths[ax], r)
        } else {
            let res: f64 = (0..4)
                .map(|i| (qn[i] - center_norm[i]) * v_tan_norm[i])
                .sum();
            (res, std::array::from_fn(|i| v_tan_norm[i] / widths[i]))
        };
        let f = [s0 * dot(e1, d), s0 * dot(e2, d), s2 * dot(na, sb_perp), f3];
        let jac = [
            [
                s0 * dot(e1, ja[1][0]),
                s0 * dot(e1, ja[0][1]),
                -s0 * dot(e1, jb[1][0]),
                -s0 * dot(e1, jb[0][1]),
            ],
            [
                s0 * dot(e2, ja[1][0]),
                s0 * dot(e2, ja[0][1]),
                -s0 * dot(e2, jb[1][0]),
                -s0 * dot(e2, jb[0][1]),
            ],
            [
                s2 * dot(dna_du, sb_perp),
                s2 * dot(dna_dv, sb_perp),
                s2 * dot(na, sb_perp_u),
                s2 * dot(na, sb_perp_v),
            ],
            row3,
        ];
        Some((f, jac))
    };

    let norm4 = |f: [f64; 4]| (f[0] * f[0] + f[1] * f[1] + f[2] * f[2] + f[3] * f[3]).sqrt();
    for _ in 0..24 {
        let (f, jac) = eval_sys(p)?;
        let res = norm4(f);
        if res <= 1e-13 {
            break;
        }
        let mut aug = [[0.0; 5]; 4];
        for r in 0..4 {
            for c in 0..4 {
                aug[r][c] = jac[r][c];
            }
            aug[r][4] = -f[r];
        }
        let step = solve_4x4(aug)?;
        let mut accepted = None;
        for j in 0..12 {
            let fac = 0.5_f64.powi(j);
            let mut trial: [f64; 4] = std::array::from_fn(|i| {
                (p[i] + fac * step[i]).clamp(cell_bounds[i][0], cell_bounds[i][1])
            });
            if let Some((ax, val)) = pinned_axis {
                trial[ax] = val;
            }
            if let Some((fnx, _)) = eval_sys(trial) {
                if norm4(fnx) < res {
                    accepted = Some(trial);
                    break;
                }
            }
        }
        p = accepted?;
    }
    let (f, _) = eval_sys(p)?;
    if norm4(f) > 1e-11 {
        return None;
    }
    let info = analyze_relative_hessian(a, b, p)?;
    // CRITICAL: verify actual world coincidence & normal tangency on original supports!
    // A non-zero ridge gap means a near-miss ridge, NOT a tangential intersection curve!
    if info.gap_mm > station_tol_mm || info.normal_angle_deg > 1e-4 {
        return None;
    }
    Some((p, info))
}

#[allow(clippy::too_many_arguments)]
fn build_tangential_hermite_span(
    a: &Surface,
    b: &Surface,
    domains: [[f64; 2]; 4],
    cell_bounds: [[f64; 2]; 4],
    left: ([f64; 4], [f64; 4], RelativeHessianInfo),
    right: ([f64; 4], [f64; 4], RelativeHessianInfo),
    cursor: &mut f64,
    char_len: f64,
    curve_tol_mm: f64,
    station_tol_mm: f64,
    depth: usize,
    out: &mut Vec<PairedPcurveSegment>,
) -> Result<(), Error> {
    let widths = domains.map(|r| r[1] - r[0]);
    let d_norm: [f64; 4] = std::array::from_fn(|k| (right.0[k] - left.0[k]) / widths[k]);
    let chord = (d_norm[0] * d_norm[0]
        + d_norm[1] * d_norm[1]
        + d_norm[2] * d_norm[2]
        + d_norm[3] * d_norm[3])
        .sqrt();
    if !chord.is_finite() || chord <= 1e-12 {
        return Err(Error::ConstraintViolation);
    }
    let t0 = *cursor;
    let t1 = t0 + chord;
    let poles4: [[f64; 4]; 4] = [
        left.0,
        std::array::from_fn(|k| left.0[k] + (chord / 3.0) * left.1[k] * widths[k]),
        std::array::from_fn(|k| right.0[k] - (chord / 3.0) * right.1[k] * widths[k]),
        right.0,
    ];
    let inside_cell = poles4
        .iter()
        .all(|q| (0..4).all(|k| cell_bounds[k][0] <= q[k] && q[k] <= cell_bounds[k][1]));
    if inside_cell {
        let ax = Axis::new(3, vec![t0, t0, t0, t0, t1, t1, t1, t1])?;
        let ca = UvCurve::new(
            ax.clone(),
            poles4.iter().map(|q| [q[0], q[1]]).collect(),
            vec![1.0; 4],
        )?;
        let cb = UvCurve::new(
            ax,
            poles4.iter().map(|q| [q[2], q[3]]).collect(),
            vec![1.0; 4],
        )?;
        if let Ok(evidence) = validate_paired_pcurves(a, b, &ca, &cb, curve_tol_mm) {
            *cursor = t1;
            out.push(PairedPcurveSegment {
                a: ca,
                b: cb,
                evidence,
            });
            return Ok(());
        }
    }
    if depth >= 8 {
        return Err(Error::ConstraintViolation);
    }
    let (_, _, beta_b, _) = tangential_curve_direction(&left.2, domains, Some(left.1), char_len)
        .ok_or(Error::ConstraintViolation)?;
    let mid_guess: [f64; 4] = std::array::from_fn(|k| 0.5 * (left.0[k] + right.0[k]));
    let mid_norm: [f64; 4] = std::array::from_fn(|k| (mid_guess[k] - domains[k][0]) / widths[k]);
    let sec_unit = d_norm.map(|x| x / chord);
    let (mid_p, mid_info) = correct_tangential_ridge_station(
        a,
        b,
        domains,
        cell_bounds,
        mid_guess,
        left.2.e1,
        left.2.e2,
        beta_b,
        mid_norm,
        sec_unit,
        None,
        char_len,
        station_tol_mm,
    )
    .ok_or(Error::ConstraintViolation)?;
    let (mid_t, _, _, _) = tangential_curve_direction(&mid_info, domains, Some(left.1), char_len)
        .ok_or(Error::ConstraintViolation)?;
    build_tangential_hermite_span(
        a,
        b,
        domains,
        cell_bounds,
        left,
        (mid_p, mid_t, mid_info),
        cursor,
        char_len,
        curve_tol_mm,
        station_tol_mm,
        depth + 1,
        out,
    )?;
    build_tangential_hermite_span(
        a,
        b,
        domains,
        cell_bounds,
        (mid_p, mid_t, mid_info),
        right,
        cursor,
        char_len,
        curve_tol_mm,
        station_tol_mm,
        depth + 1,
        out,
    )
}

#[derive(Clone)]
struct TangentialStation {
    p: [f64; 4],
    t_norm: [f64; 4],
    t_xyz: Point,
    info: RelativeHessianInfo,
    cells: [KnotCellId; 2],
    cell_bounds: [[f64; 2]; 4],
    knot_event_after: Option<KnotEvent>,
}

/// Trace a rank-1 tangential intersection curve from a verified tangential seed
/// `p_seed` in both forward and backward directions across multi-span knots
/// (or around a closed tangential loop), certifying every output `PairedPcurveSegment`
/// on `(a, b)` via `validate_paired_pcurves`.
#[allow(clippy::too_many_arguments)]
pub(super) fn trace_tangential_curve_branch(
    a: &Surface,
    b: &Surface,
    p_seed: [f64; 4],
    seed_info: &RelativeHessianInfo,
    char_len: f64,
    max_step: f64,
    min_step: f64,
    station_tol_mm: f64,
    curve_tol_mm: f64,
    max_legs: usize,
) -> Option<(RawTracedSupportBranch, f64)> {
    let axes = [a.axes().0, a.axes().1, b.axes().0, b.axes().1];
    let domains = axes.map(Axis::domain);
    let widths = domains.map(|r| r[1] - r[0]);
    let all_spans = axes.map(spans_of);
    let to_norm =
        |p: [f64; 4]| -> [f64; 4] { std::array::from_fn(|i| (p[i] - domains[i][0]) / widths[i]) };

    let (v0, t_xyz0, _, mut max_k_perp) =
        tangential_curve_direction(seed_info, domains, None, char_len)?;
    let (seed_cells, seed_bounds) = locate_owning_cell(
        p_seed,
        std::array::from_fn(|i| v0[i] * widths[i]),
        &all_spans,
    )?;

    let march_one_way = |dir_sign: f64| -> Option<(Vec<TangentialStation>, bool)> {
        let mut cur_t = v0.map(|x| x * dir_sign);
        let init_xyz_t = scale(t_xyz0, dir_sign);
        let mut cur_p = p_seed;
        let mut cur_info = *seed_info;
        let (mut cur_cells, mut cell_bounds) = locate_owning_cell(
            p_seed,
            std::array::from_fn(|i| cur_t[i] * widths[i]),
            &all_spans,
        )?;
        let start_norm = to_norm(p_seed);
        let start_t = cur_t;
        let mut out = vec![TangentialStation {
            p: cur_p,
            t_norm: cur_t,
            t_xyz: init_xyz_t,
            info: cur_info,
            cells: cur_cells,
            cell_bounds,
            knot_event_after: None,
        }];
        let mut total_len = 0.0_f64;

        for _leg in 0..max_legs {
            let mut h = max_step;
            let exit_axes: Vec<usize> = loop {
                if out.len() > 2048 {
                    return None;
                }
                let (_, _, beta_b, kp) =
                    tangential_curve_direction(&cur_info, domains, Some(cur_t), char_len)?;
                // Check cell boundary exit:
                let mut hit_wall: Option<(usize, f64, f64)> = None;
                for k in 0..4 {
                    let vel = cur_t[k] * widths[k];
                    if vel.abs() <= 1e-10 {
                        continue;
                    }
                    let wall = if vel > 0.0 {
                        cell_bounds[k][1]
                    } else {
                        cell_bounds[k][0]
                    };
                    let d_step = (wall - cur_p[k]) / vel;
                    if d_step > 1e-13
                        && d_step <= 1.25 * h
                        && hit_wall.is_none_or(|(_, _, best_d)| d_step < best_d)
                    {
                        hit_wall = Some((k, wall, d_step));
                    }
                }
                if let Some((ax, wall, d_step)) = hit_wall {
                    let mut guess: [f64; 4] = std::array::from_fn(|k| {
                        (cur_p[k] + d_step * cur_t[k] * widths[k])
                            .clamp(cell_bounds[k][0], cell_bounds[k][1])
                    });
                    guess[ax] = wall;
                    if let Some((end_p, end_info)) = correct_tangential_ridge_station(
                        a,
                        b,
                        domains,
                        cell_bounds,
                        guess,
                        cur_info.e1,
                        cur_info.e2,
                        beta_b,
                        to_norm(guess),
                        cur_t,
                        Some((ax, wall)),
                        char_len,
                        station_tol_mm,
                    ) {
                        let (end_t, end_xyz, _, end_kp) =
                            tangential_curve_direction(&end_info, domains, Some(cur_t), char_len)?;
                        let _ = kp.max(end_kp);
                        let mut touched = vec![ax];
                        for other in 0..4 {
                            if other != ax
                                && (end_p[other] == cell_bounds[other][0]
                                    || end_p[other] == cell_bounds[other][1])
                            {
                                touched.push(other);
                            }
                        }
                        out.push(TangentialStation {
                            p: end_p,
                            t_norm: end_t,
                            t_xyz: end_xyz,
                            info: end_info,
                            cells: cur_cells,
                            cell_bounds,
                            knot_event_after: None,
                        });
                        cur_p = end_p;
                        cur_t = end_t;
                        break touched;
                    }
                }

                // Interior ridge step:
                let mut step_ok = None;
                loop {
                    let pred: [f64; 4] =
                        std::array::from_fn(|k| cur_p[k] + h * cur_t[k] * widths[k]);
                    let inside =
                        (0..4).all(|k| cell_bounds[k][0] < pred[k] && pred[k] < cell_bounds[k][1]);
                    if inside {
                        if let Some((next_p, next_info)) = correct_tangential_ridge_station(
                            a,
                            b,
                            domains,
                            cell_bounds,
                            pred,
                            cur_info.e1,
                            cur_info.e2,
                            beta_b,
                            to_norm(pred),
                            cur_t,
                            None,
                            char_len,
                            station_tol_mm,
                        ) {
                            if (0..4).all(|k| {
                                cell_bounds[k][0] < next_p[k] && next_p[k] < cell_bounds[k][1]
                            }) {
                                if let Some((next_t, next_xyz, _, _)) = tangential_curve_direction(
                                    &next_info,
                                    domains,
                                    Some(cur_t),
                                    char_len,
                                ) {
                                    let align: f64 =
                                        cur_t.into_iter().zip(next_t).map(|(x, y)| x * y).sum();
                                    if align >= 0.8 {
                                        step_ok = Some((next_p, next_t, next_xyz, next_info));
                                        break;
                                    }
                                }
                            }
                        }
                    }
                    if h <= min_step {
                        break;
                    }
                    h = (0.5 * h).max(min_step);
                }
                let (next_p, next_t, next_xyz, next_info) = step_ok?;

                // Check closed-loop return on forward march (`dir_sign > 0`):
                let prev_n = to_norm(cur_p);
                let next_n = to_norm(next_p);
                let side_prev: f64 = (0..4)
                    .map(|k| (prev_n[k] - start_norm[k]) * start_t[k])
                    .sum();
                let side_next: f64 = (0..4)
                    .map(|k| (next_n[k] - start_norm[k]) * start_t[k])
                    .sum();
                let dist_start = (0..4)
                    .map(|k| (next_n[k] - start_norm[k]).powi(2))
                    .sum::<f64>()
                    .sqrt();
                if dir_sign > 0.0
                    && out.len() >= 8
                    && total_len > 4.0 * h
                    && side_prev < 0.0
                    && side_next >= 0.0
                    && dist_start < 2.5 * h
                {
                    let frac = (-side_prev / (side_next - side_prev)).clamp(0.0, 1.0);
                    let close_guess: [f64; 4] =
                        std::array::from_fn(|k| cur_p[k] + frac * (next_p[k] - cur_p[k]));
                    if let Some((close_p, close_info)) = correct_tangential_ridge_station(
                        a,
                        b,
                        domains,
                        cell_bounds,
                        close_guess,
                        cur_info.e1,
                        cur_info.e2,
                        beta_b,
                        start_norm,
                        start_t,
                        None,
                        char_len,
                        station_tol_mm,
                    ) {
                        let cn = to_norm(close_p);
                        let uv_gap = (0..4)
                            .map(|k| (cn[k] - start_norm[k]).powi(2))
                            .sum::<f64>()
                            .sqrt();
                        if uv_gap <= 1e-7 {
                            out.push(TangentialStation {
                                p: p_seed,
                                t_norm: v0,
                                t_xyz: t_xyz0,
                                info: close_info,
                                cells: cur_cells,
                                cell_bounds,
                                knot_event_after: None,
                            });
                            return Some((out, true));
                        }
                    }
                }

                total_len += (0..4)
                    .map(|k| (next_n[k] - prev_n[k]).powi(2))
                    .sum::<f64>()
                    .sqrt();
                out.push(TangentialStation {
                    p: next_p,
                    t_norm: next_t,
                    t_xyz: next_xyz,
                    info: next_info,
                    cells: cur_cells,
                    cell_bounds,
                    knot_event_after: None,
                });
                cur_p = next_p;
                cur_t = next_t;
                cur_info = next_info;
                h = (1.25 * h).min(max_step);
            };

            // Outer boundary reached?
            if exit_axes
                .iter()
                .any(|&ax| cur_p[ax] == domains[ax][0] || cur_p[ax] == domains[ax][1])
            {
                return Some((out, false));
            }
            // Cross interior knot into adjacent cell:
            let prev_xyz_t = out.last()?.t_xyz;
            let mut cell_idx = [
                cur_cells[0].u,
                cur_cells[0].v,
                cur_cells[1].u,
                cur_cells[1].v,
            ];
            let mut crossed = [false; 4];
            for &ax in &exit_axes {
                crossed[ax] = true;
                if cur_p[ax] == cell_bounds[ax][1] {
                    cell_idx[ax] += 1;
                    if cell_idx[ax] >= all_spans[ax].len() {
                        return None;
                    }
                } else {
                    cell_idx[ax] = cell_idx[ax].checked_sub(1)?;
                }
                cell_bounds[ax] = all_spans[ax][cell_idx[ax]];
            }
            cur_cells = [
                KnotCellId {
                    u: cell_idx[0],
                    v: cell_idx[1],
                },
                KnotCellId {
                    u: cell_idx[2],
                    v: cell_idx[3],
                },
            ];
            let next_info = analyze_relative_hessian(a, b, cur_p)?;
            let (next_t, next_xyz_t, _, _) =
                tangential_curve_direction(&next_info, domains, Some(cur_t), char_len)?;
            let diff_t: [f64; 4] = std::array::from_fn(|k| next_t[k] - cur_t[k]);
            let rel_gap = (diff_t[0] * diff_t[0]
                + diff_t[1] * diff_t[1]
                + diff_t[2] * diff_t[2]
                + diff_t[3] * diff_t[3])
                .sqrt();
            let may_crease = (0..4).any(|i| {
                crossed[i]
                    && axes[i].knots().iter().filter(|&&t| t == cur_p[i]).count()
                        >= axes[i].degree()
            });
            let joint = if rel_gap <= 1e-7 {
                KnotJoint::Smooth
            } else if may_crease {
                KnotJoint::Crease
            } else {
                return None;
            };
            let turn_deg = norm(cross(prev_xyz_t, next_xyz_t))
                .atan2(dot(prev_xyz_t, next_xyz_t))
                .to_degrees();
            if let Some(last_st) = out.last_mut() {
                last_st.knot_event_after = Some(KnotEvent {
                    native: cur_p,
                    crossed,
                    joint,
                    relative_derivative_gap: rel_gap,
                    world_turn_deg: turn_deg,
                    world_gap_mm: next_info.gap_mm,
                    normalized_restart_gap: 0.0,
                });
            }
            // Start new cell with updated cell bounds:
            out.push(TangentialStation {
                p: cur_p,
                t_norm: next_t,
                t_xyz: next_xyz_t,
                info: next_info,
                cells: cur_cells,
                cell_bounds,
                knot_event_after: None,
            });
            cur_t = next_t;
            cur_info = next_info;
        }
        None
    };

    let (fwd, closed) = march_one_way(1.0)?;
    let ordered: Vec<TangentialStation> = if closed {
        fwd
    } else {
        let (bwd, _) = march_one_way(-1.0)?;
        let mut chain = Vec::with_capacity(bwd.len() + fwd.len());
        // Reverse backward chain: negate tangents, shift knot events to join boundary!
        for idx in (1..bwd.len()).rev() {
            let mut st = bwd[idx].clone();
            st.t_norm = st.t_norm.map(|x| -x);
            st.t_xyz = scale(st.t_xyz, -1.0);
            st.knot_event_after = bwd[idx - 1].knot_event_after;
            chain.push(st);
        }
        // Seed station at center:
        chain.push(TangentialStation {
            p: p_seed,
            t_norm: v0,
            t_xyz: t_xyz0,
            info: *seed_info,
            cells: seed_cells,
            cell_bounds: seed_bounds,
            knot_event_after: fwd[0].knot_event_after,
        });
        chain.extend(fwd.into_iter().skip(1));
        chain
    };

    let mut segments = Vec::new();
    let mut knot_events = Vec::new();
    let mut cells = Vec::new();
    let mut cursor = 0.0_f64;

    for w in ordered.windows(2) {
        let (l, r) = (&w[0], &w[1]);
        for st in [l, r] {
            let kp = st.info.eigenvalues[0]
                .abs()
                .max(st.info.eigenvalues[1].abs());
            max_k_perp = max_k_perp.max(kp);
        }
        if cells.last() != Some(&l.cells) {
            cells.push(l.cells);
        }
        if let Some(ev) = l.knot_event_after {
            knot_events.push(ev);
            continue;
        }
        build_tangential_hermite_span(
            a,
            b,
            domains,
            l.cell_bounds,
            (l.p, l.t_norm, l.info),
            (r.p, r.t_norm, r.info),
            &mut cursor,
            char_len,
            curve_tol_mm,
            station_tol_mm,
            0,
            &mut segments,
        )
        .ok()?;
    }
    if segments.is_empty() {
        return None;
    }
    Some((
        RawTracedSupportBranch {
            segments,
            closed,
            knot_events,
            cells,
            min_crossing_angle_deg: 0.0,
            branch_point_ends: [None, None],
        },
        max_k_perp,
    ))
}

/// Certify a 4D box `work` along a traced `TangentialCurve` `(segments, closed)`:
/// 1. Every in-cell segment near `work` is proven to have identically zero world gap
///    and identically aligned surface normals (`h == 0` everywhere along the ridge),
/// 2. Both surfaces are verified surjective Monge charts over `(e1, e2)` on `hat_ext`
///    inside `cell_bounds`, with strict transverse Monge convexity `0 notin H_22`, AND
/// 3. Parameterized 3D Interval Krawczyk with STRICT parameter-wise inclusion
///    `Y_hat[r].lo < K_ridge[r].lo <= K_ridge[r].hi < Y_hat[r].hi` on the exact
///    Monge-aligned ridge system `((S_A - S_B).e1, (S_A - S_B).e2, n_A . w_B) = 0`
///    proves the zero-height curve is the unique stationary ridge across `I_g`.
#[allow(clippy::too_many_arguments)]
pub(super) fn certified_tangential_tube_explains_box(
    a: &Surface,
    span_a: [usize; 2],
    b: &Surface,
    span_b: [usize; 2],
    cell_bounds: [[f64; 2]; 4],
    work: &RefinedCandidate,
    segments: &[PairedPcurveSegment],
    closed: bool,
    char_len: f64,
    segments_already_certified_exact_zero_q: bool,
) -> IvR<bool> {
    let ranges = [work.a_uv[0], work.a_uv[1], work.b_uv[0], work.b_uv[1]];
    let full_domains = [
        a.axes().0.domain(),
        a.axes().1.domain(),
        b.axes().0.domain(),
        b.axes().1.domain(),
    ];
    let pad: [f64; 4] = std::array::from_fn(|k| {
        let sc = full_domains[k][1]
            .abs()
            .max(full_domains[k][0].abs())
            .max(full_domains[k][1] - full_domains[k][0]);
        (128.0 * f64::EPSILON * sc).next_up()
    });
    let cell_w = cell_bounds.map(|r| r[1] - r[0]);
    let near: [f64; 4] = std::array::from_fn(|k| {
        (2.5 * (ranges[k][1] - ranges[k][0])).max(0.08 * cell_w[k]) + pad[k]
    });

    let mut any_near = false;
    for seg in segments {
        let h = super::interval::exact_pole_4d_box(seg);
        let in_cell = (0..4).all(|k| cell_bounds[k][0] <= h[k][0] && h[k][1] <= cell_bounds[k][1]);
        if !in_cell {
            continue;
        }
        if (0..4).all(|k| h[k][1] + near[k] >= ranges[k][0] && ranges[k][1] + near[k] >= h[k][0]) {
            if !segments_already_certified_exact_zero_q
                && !super::exact_rat::segment_certified_exact_zero_tangential_q(
                    a,
                    span_a,
                    b,
                    span_b,
                    cell_bounds,
                    seg,
                )?
            {
                return Ok(false);
            }
            any_near = true;
        }
    }
    if !any_near {
        return Ok(false);
    }

    for g in 0..4 {
        let free_vec: Vec<usize> = (0..4).filter(|&i| i != g).collect();
        let free = [free_vec[0], free_vec[1], free_vec[2]];
        let free_ranges = free.map(|idx| ranges[idx]);
        let Some((yh, _, sample_p)) = super::interval::spanning_subarc_free_hull(
            segments,
            closed,
            cell_bounds,
            g,
            free,
            ranges[g],
            free_ranges,
            pad,
        )?
        else {
            continue;
        };

        let Some(info) = analyze_relative_hessian(a, b, sample_p) else {
            continue;
        };
        let Some((_, t_xyz, _, _)) =
            tangential_curve_direction(&info, full_domains, None, char_len)
        else {
            continue;
        };
        let n0 = info.normal_a;
        let e1 = t_xyz;
        let Some(e2) = unit(cross(n0, e1)) else {
            continue;
        };

        let mut h_hull = [[0.0; 2]; 3];
        let mut inside = true;
        for (m, &idx) in free.iter().enumerate() {
            let lo = ranges[idx][0].min(yh[m][0]);
            let hi = ranges[idx][1].max(yh[m][1]);
            if lo < cell_bounds[idx][0] || hi > cell_bounds[idx][1] {
                inside = false;
                break;
            }
            h_hull[m] = [lo, hi];
        }
        if !inside {
            continue;
        }

        let mut y0 = [0.0; 3];
        let mut y0_ok = true;
        for (m, &idx) in free.iter().enumerate() {
            let eps_wall = (16.0 * f64::EPSILON * cell_w[idx].max(1.0)).next_up();
            if cell_bounds[idx][0] + eps_wall >= cell_bounds[idx][1] - eps_wall {
                y0_ok = false;
                break;
            }
            y0[m] = (0.5 * (yh[m][0] + yh[m][1])).clamp(
                cell_bounds[idx][0] + eps_wall,
                cell_bounds[idx][1] - eps_wall,
            );
        }
        if !y0_ok {
            continue;
        }

        let e1v = [Iv::point(e1[0])?, Iv::point(e1[1])?, Iv::point(e1[2])?];
        let e2v = [Iv::point(e2[0])?, Iv::point(e2[1])?, Iv::point(e2[2])?];
        let neg = |v: Iv| Iv {
            lo: -v.hi,
            hi: -v.lo,
        };

        let t_mid =
            (ranges[g][0] + 0.5 * (ranges[g][1] - ranges[g][0])).clamp(ranges[g][0], ranges[g][1]);
        let dt_iv = Iv::checked(ranges[g][0], ranges[g][1])?.sub(Iv::point(t_mid)?)?;
        let mut pt_mid = ranges;
        let mut pt_ext = ranges;
        pt_mid[g] = [t_mid, t_mid];
        for (m, &idx) in free.iter().enumerate() {
            pt_mid[idx] = [y0[m], y0[m]];
            pt_ext[idx] = [y0[m], y0[m]];
        }
        let ja_mid0 = eval_surface_box_jets(a, span_a, [pt_mid[0], pt_mid[1]], 1)?;
        let jb_mid0 = eval_surface_box_jets(b, span_b, [pt_mid[2], pt_mid[3]], 1)?;
        let d_mid0 = sub3(ja_mid0.point, jb_mid0.point)?;
        let na_mid0 = cross3(ja_mid0.du, ja_mid0.dv)?;
        let wb_mid0 = sub3(
            scale3(jb_mid0.du, dot3(e1v, jb_mid0.dv)?)?,
            scale3(jb_mid0.dv, dot3(e1v, jb_mid0.du)?)?,
        )?;
        let phi_mid0 = [
            dot3(e1v, d_mid0)?,
            dot3(e2v, d_mid0)?,
            dot3(na_mid0, wb_mid0)?,
        ];

        let ja_y0 = eval_surface_box_jets(a, span_a, [pt_ext[0], pt_ext[1]], 2)?;
        let jb_y0 = eval_surface_box_jets(b, span_b, [pt_ext[2], pt_ext[3]], 2)?;
        let d_y0 = sub3(ja_y0.point, jb_y0.point)?;
        let na_y0 = cross3(ja_y0.du, ja_y0.dv)?;
        let sbu_e1_0 = dot3(e1v, jb_y0.du)?;
        let sbv_e1_0 = dot3(e1v, jb_y0.dv)?;
        let wb_y0 = sub3(scale3(jb_y0.du, sbv_e1_0)?, scale3(jb_y0.dv, sbu_e1_0)?)?;
        let phi_y0 = [dot3(e1v, d_y0)?, dot3(e2v, d_y0)?, dot3(na_y0, wb_y0)?];
        let dg_phi_y0: [Iv; 3] = match g {
            0 => {
                let dna = add3(cross3(ja_y0.duu, ja_y0.dv)?, cross3(ja_y0.du, ja_y0.duv)?)?;
                [
                    dot3(e1v, ja_y0.du)?,
                    dot3(e2v, ja_y0.du)?,
                    dot3(dna, wb_y0)?,
                ]
            }
            1 => {
                let dna = add3(cross3(ja_y0.duv, ja_y0.dv)?, cross3(ja_y0.du, ja_y0.dvv)?)?;
                [
                    dot3(e1v, ja_y0.dv)?,
                    dot3(e2v, ja_y0.dv)?,
                    dot3(dna, wb_y0)?,
                ]
            }
            2 => {
                let dwb = sub3(
                    add3(
                        scale3(jb_y0.du, dot3(e1v, jb_y0.duv)?)?,
                        scale3(jb_y0.duu, sbv_e1_0)?,
                    )?,
                    add3(
                        scale3(jb_y0.dv, dot3(e1v, jb_y0.duu)?)?,
                        scale3(jb_y0.duv, sbu_e1_0)?,
                    )?,
                )?;
                [
                    neg(dot3(e1v, jb_y0.du)?),
                    neg(dot3(e2v, jb_y0.du)?),
                    dot3(na_y0, dwb)?,
                ]
            }
            _ => {
                let dwb = sub3(
                    add3(
                        scale3(jb_y0.du, dot3(e1v, jb_y0.dvv)?)?,
                        scale3(jb_y0.duv, sbv_e1_0)?,
                    )?,
                    add3(
                        scale3(jb_y0.dv, dot3(e1v, jb_y0.duv)?)?,
                        scale3(jb_y0.dvv, sbu_e1_0)?,
                    )?,
                )?;
                [
                    neg(dot3(e1v, jb_y0.dv)?),
                    neg(dot3(e2v, jb_y0.dv)?),
                    dot3(na_y0, dwb)?,
                ]
            }
        };

        for infl in [1.4_f64, 2.0_f64] {
            let mut y_hat = [[0.0; 2]; 3];
            let mut ext = ranges;
            let mut box_ok = true;
            for (m, &idx) in free.iter().enumerate() {
                let min_margin = (128.0 * f64::EPSILON * cell_w[idx].max(1.0)).next_up();
                let req_lo = (y0[m] - h_hull[m][0]).max(1e-8 * cell_w[idx]);
                let req_hi = (h_hull[m][1] - y0[m]).max(1e-8 * cell_w[idx]);
                let lo = (y0[m] - infl * req_lo - min_margin)
                    .next_down()
                    .max(cell_bounds[idx][0]);
                let hi = (y0[m] + infl * req_hi + min_margin)
                    .next_up()
                    .min(cell_bounds[idx][1]);
                if !(lo <= h_hull[m][0] && h_hull[m][1] <= hi && lo < y0[m] && y0[m] < hi) {
                    box_ok = false;
                    break;
                }
                y_hat[m] = [lo, hi];
                ext[idx] = [lo, hi];
            }
            if !box_ok {
                continue;
            }

            let x_target = monge_xy_hull_of_box4(
                a,
                span_a,
                [ext[0], ext[1]],
                b,
                span_b,
                [ext[2], ext[3]],
                info.xyz_a,
                e1,
                e2,
            )?;
            let ca_mid = [0.5 * (ext[0][0] + ext[0][1]), 0.5 * (ext[1][0] + ext[1][1])];
            let cb_mid = [0.5 * (ext[2][0] + ext[2][1]), 0.5 * (ext[3][0] + ext[3][1])];
            let Some(hat_a) = build_monge_hat_uv(
                a,
                span_a,
                [cell_bounds[0], cell_bounds[1]],
                [ext[0], ext[1]],
                ca_mid,
                info.xyz_a,
                x_target,
                e1,
                e2,
            )?
            else {
                continue;
            };
            let Some(hat_b) = build_monge_hat_uv(
                b,
                span_b,
                [cell_bounds[2], cell_bounds[3]],
                [ext[2], ext[3]],
                cb_mid,
                info.xyz_a,
                x_target,
                e1,
                e2,
            )?
            else {
                continue;
            };
            let hat_ext = [hat_a[0], hat_a[1], hat_b[0], hat_b[1]];
            if verify_monge_preimage_and_slope(
                a,
                span_a,
                [hat_ext[0], hat_ext[1]],
                ca_mid,
                info.xyz_a,
                x_target,
                e1,
                e2,
                n0,
            )?
            .is_none()
                || verify_monge_preimage_and_slope(
                    b,
                    span_b,
                    [hat_ext[2], hat_ext[3]],
                    cb_mid,
                    info.xyz_a,
                    x_target,
                    e1,
                    e2,
                    n0,
                )?
                .is_none()
            {
                continue;
            }

            let Some((ha_m, _)) =
                interval_monge_hessian(a, span_a, [hat_ext[0], hat_ext[1]], e1, e2, n0)?
            else {
                continue;
            };
            let Some((hb_m, _)) =
                interval_monge_hessian(b, span_b, [hat_ext[2], hat_ext[3]], e1, e2, n0)?
            else {
                continue;
            };
            let h22 = ha_m[1][1].sub(hb_m[1][1])?;
            if h22.lo <= 0.0 && h22.hi >= 0.0 {
                continue;
            }

            let ja = eval_surface_box_jets(a, span_a, [ext[0], ext[1]], 2)?;
            let jb = eval_surface_box_jets(b, span_b, [ext[2], ext[3]], 2)?;
            let na = cross3(ja.du, ja.dv)?;
            let dna_du = add3(cross3(ja.duu, ja.dv)?, cross3(ja.du, ja.duv)?)?;
            let dna_dv = add3(cross3(ja.duv, ja.dv)?, cross3(ja.du, ja.dvv)?)?;

            let sbu_e1 = dot3(e1v, jb.du)?;
            let sbv_e1 = dot3(e1v, jb.dv)?;
            let sbuu_e1 = dot3(e1v, jb.duu)?;
            let sbuv_e1 = dot3(e1v, jb.duv)?;
            let sbvv_e1 = dot3(e1v, jb.dvv)?;

            let wb = sub3(scale3(jb.du, sbv_e1)?, scale3(jb.dv, sbu_e1)?)?;
            let dwb_du = sub3(
                add3(scale3(jb.du, sbuv_e1)?, scale3(jb.duu, sbv_e1)?)?,
                add3(scale3(jb.dv, sbuu_e1)?, scale3(jb.duv, sbu_e1)?)?,
            )?;
            let dwb_dv = sub3(
                add3(scale3(jb.du, sbvv_e1)?, scale3(jb.duv, sbv_e1)?)?,
                add3(scale3(jb.dv, sbuv_e1)?, scale3(jb.dvv, sbu_e1)?)?,
            )?;

            let full_j: [[Iv; 4]; 3] = [
                [
                    dot3(e1v, ja.du)?,
                    dot3(e1v, ja.dv)?,
                    neg(dot3(e1v, jb.du)?),
                    neg(dot3(e1v, jb.dv)?),
                ],
                [
                    dot3(e2v, ja.du)?,
                    dot3(e2v, ja.dv)?,
                    neg(dot3(e2v, jb.du)?),
                    neg(dot3(e2v, jb.dv)?),
                ],
                [
                    dot3(dna_du, wb)?,
                    dot3(dna_dv, wb)?,
                    dot3(na, dwb_du)?,
                    dot3(na, dwb_dv)?,
                ],
            ];
            let j_cols: [[Iv; 3]; 3] =
                free.map(|idx| [full_j[0][idx], full_j[1][idx], full_j[2][idx]]);
            let j_mid: [[f64; 3]; 3] =
                std::array::from_fn(|r| std::array::from_fn(|c| j_cols[c][r].mid()));
            let Some(a_inv) = invert_3x3(j_mid) else {
                continue;
            };
            let dy_iv: [Iv; 3] = [
                Iv::checked(y_hat[0][0], y_hat[0][1])?.sub(Iv::point(y0[0])?)?,
                Iv::checked(y_hat[1][0], y_hat[1][1])?.sub(Iv::point(y0[1])?)?,
                Iv::checked(y_hat[2][0], y_hat[2][1])?.sub(Iv::point(y0[2])?)?,
            ];

            let mut rho = 0.0_f64;
            let mut strict_included = true;
            for (r, a_row) in a_inv.iter().enumerate() {
                let mut row_sum = 0.0_f64;
                let mut af_direct = Iv::ZERO;
                let mut af_mid = Iv::ZERO;
                let mut af_slope = Iv::ZERO;
                for (k, &a_rk) in a_row.iter().enumerate() {
                    let av = Iv::point(a_rk)?;
                    af_direct = af_direct.add(av.mul(phi_y0[k])?)?;
                    af_mid = af_mid.add(av.mul(phi_mid0[k])?)?;
                    af_slope = af_slope.add(av.mul(dg_phi_y0[k])?)?;
                }
                let af_mvt = af_mid.add(af_slope.mul(dt_iv)?)?;
                let af_r = af_mvt.intersect(af_direct).unwrap_or(af_mvt);
                let mut r_dy = Iv::ZERO;
                for (c, j_col) in j_cols.iter().enumerate() {
                    let mut prod = Iv::ZERO;
                    for (&a_rk, &j_kc) in a_row.iter().zip(j_col) {
                        prod = prod.add(Iv::point(a_rk)?.mul(j_kc)?)?;
                    }
                    let entry = if r == c {
                        Iv::ONE.sub(prod)?
                    } else {
                        Iv::ZERO.sub(prod)?
                    };
                    row_sum = (row_sum + entry.abs_max()).next_up();
                    r_dy = r_dy.add(entry.mul(dy_iv[c])?)?;
                }
                let k_r = Iv::point(y0[r])?.sub(af_r)?.add(r_dy)?;
                if !k_r.lo.is_finite()
                    || !k_r.hi.is_finite()
                    || !(y_hat[r][0] < k_r.lo && k_r.hi < y_hat[r][1])
                {
                    strict_included = false;
                    break;
                }
                rho = rho.max(row_sum);
            }
            if strict_included && rho.is_finite() && rho < 0.90 {
                return Ok(true);
            }
        }
    }
    Ok(false)
}
