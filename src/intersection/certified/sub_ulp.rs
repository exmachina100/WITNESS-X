//! Exact stored-control-net 192-bit (`Bf` / `BfIv` / `Taylor8Bf`) certification and
//! continuation for sub-ULP non-zero stationary/ridge offsets on general non-affine
//! one-span and multi-span rational NURBS surface pairs:
//!
//! 1. `certify_sub_ulp_morse_box_bf`: proves the exact signed stationary normal height
//!    `h_chart(p_true*) = (S_A - S_B)(p_true*) . (e1 x e2)` via strict 192-bit 4D
//!    Krawczyk inclusion inside a macro-certified Morse neighborhood, certifying
//!    sub-ULP positive near-misses (`NearMissSeparated`), opposite-signed penetration
//!    micro-ellipses (`SubUlpPenetrationMicroLoop`), and non-zero saddle offsets
//!    (`SubUlpSaddleHyperbolas`) without ever snapping non-zero heights to zero.
//! 2. `trace_and_certify_sub_ulp_micro_ellipse_bf`: traces a 24-segment `C^1` closed
//!    cubic Hermite loop in 192-bit arithmetic (validated on original `f64` supports
//!    via `validate_paired_pcurves`) and proves global completeness on an enclosing
//!    convex Monge bowl box via the 2-Barrier Concentric Annulus + Ray-Convexity Theorem.
//! 3. `trace_and_certify_sub_ulp_saddle_bf`: traces both disjoint hyperbola branches
//!    through their sub-ULP neck vertices using `sinh/cosh`-graded 192-bit stations
//!    plus multi-cell continuation, and proves completeness across the neck box via
//!    the Symmetric `Taylor8Bf` 4-Barrier Monge Strict-Convexity Twin-Root Theorem.
//! 4. `analyze_and_trace_sub_ulp_ridge_bf`, `certified_twin_ridge_strip_explains_box_bf`,
//!    and `certified_near_miss_ridge_strip_separates_box_bf`: classifies non-exact-zero
//!    rank-1 near-tangential ridges into certified near-misses, certified twin parallel
//!    transverse branches, or honestly refused sign-changing / sub-representable ridges.
#![allow(clippy::type_complexity)]

use std::cmp::Ordering;

use super::{
    big_float::{
        add3_bf, add3_bf_iv, cross3_bf, cross3_bf_iv, dot3_bf, dot3_bf_iv,
        eval_surface_box_jets_bf, eval_surface_curve_taylor8_bf, eval_surface_point_jets_bf,
        exact_chart_normal_bf, invert_3x3_bf, invert_4x4_bf, norm3_sq_bf, point_to_bf3, scale3_bf,
        solve_4x4_bf, sub3_bf, sub3_bf_iv, Bf, BfIv, BfR, PointJetsBf, RoundDir, SymRadiusPowers,
        Taylor8Bf,
    },
    interval::{
        cross3, dot3, eval_paired_coord_iv, eval_surface_box_jets, exact_endpoint_coord,
        exact_pole_4d_box, scale3, segment_in_cell, sub3, sub_segment_4d_hull_iv, Iv, IvR,
    },
    singularity::{
        analyze_relative_hessian, build_monge_hat_uv, find_owning_span, interval_invert_2x2,
        locate_owning_cell, monge_xy_box_iv, monge_xy_hull_of_box4, spans_of, tangent_frame,
        tangential_curve_direction, MorseBoxCertificate, RawTracedSupportBranch,
        RelativeHessianInfo,
    },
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

fn dot_f64(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn unit_f64(v: Point) -> Option<Point> {
    let n = norm(v);
    (n.is_finite() && n > 1e-15).then(|| [v[0] / n, v[1] / n, v[2] / n])
}

fn f64_distinct_poles_4d(a: [f64; 4], b: [f64; 4], domains: [[f64; 2]; 4]) -> bool {
    (0..4).any(|k| {
        let scale = domains[k][1]
            .abs()
            .max(domains[k][0].abs())
            .max(domains[k][1] - domains[k][0])
            .max(1.0);
        (a[k] - b[k]).abs() >= 64.0 * f64::EPSILON * scale
    })
}

#[derive(Clone, Copy, Debug)]
struct ExactMongeChartStats {
    hess: [[Iv; 2]; 2],
    slope: f64,
    m_vec_max: f64,
    jb_inv_norm: f64,
}

/// Verify global Monge diffeomorphism `q -> ((S(q) - origin).e1, (S(q) - origin).e2)`
/// on `hat_uv` covering `target_x`, and compute the exact Monge Hessian, Lipschitz
/// slope `sup ||grad_x z_S||_2`, Cauchy-Schwarz normal factor `sup ||M_S||_2`, and
/// `sup ||J_S^{-1}||_F` for the exact chart height `z_S(x) = (S(q(x)) - origin) . (e1 x e2)`.
#[allow(clippy::too_many_arguments)]
fn verify_exact_chart_monge_stats_iv(
    surface: &Surface,
    span: [usize; 2],
    hat_uv: [[f64; 2]; 2],
    center_uv: [f64; 2],
    origin: Point,
    target_x: [Iv; 2],
    e1: Point,
    e2: Point,
) -> IvR<Option<ExactMongeChartStats>> {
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
    let n_chart_iv = cross3(e1v, e2v)?;

    let pc = eval_surface_box_jets(
        surface,
        span,
        [[center_uv[0], center_uv[0]], [center_uv[1], center_uv[1]]],
        0,
    )?
    .point;
    let dc = sub3(pc, orig)?;
    let xc = [dot3(e1v, dc)?, dot3(e2v, dc)?];

    let j = eval_surface_box_jets(surface, span, hat_uv, 2)?;
    let ns = cross3(j.du, j.dv)?;
    let ns_nc = dot3(ns, n_chart_iv)?;
    if ns_nc.lo <= 0.0 && ns_nc.hi >= 0.0 {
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

    let frob_j = (js[0][0].abs_max().hypot(js[0][1].abs_max()))
        .hypot(js[1][0].abs_max().hypot(js[1][1].abs_max()));
    let frob_inv = (js_inv[0][0].abs_max().hypot(js_inv[0][1].abs_max()))
        .hypot(js_inv[1][0].abs_max().hypot(js_inv[1][1].abs_max()))
        .next_up();
    let cond = (frob_j * frob_inv).next_up();
    if !cond.is_finite() || cond > 1e6 {
        return Ok(None);
    }

    let zu = dot3(n_chart_iv, j.du)?;
    let zv = dot3(n_chart_iv, j.dv)?;
    let g1 = zu.mul(js_inv[0][0])?.add(zv.mul(js_inv[1][0])?)?;
    let g2 = zu.mul(js_inv[0][1])?.add(zv.mul(js_inv[1][1])?)?;
    let slope = g1.abs_max().hypot(g2.abs_max()).next_up();
    if !slope.is_finite() {
        return Ok(None);
    }

    // Exact chart normal functional `M_S = N_chart - g1 * e1 - g2 * e2` (`S_u . M_S == S_v . M_S == 0`):
    let m_vec = sub3(sub3(n_chart_iv, scale3(e1v, g1)?)?, scale3(e2v, g2)?)?;
    let m_vec_max = m_vec[0]
        .abs_max()
        .hypot(m_vec[1].abs_max())
        .hypot(m_vec[2].abs_max())
        .next_up();
    if !m_vec_max.is_finite() || m_vec_max <= 0.0 {
        return Ok(None);
    }

    let l_mat = [
        [dot3(m_vec, j.duu)?, dot3(m_vec, j.duv)?],
        [dot3(m_vec, j.duv)?, dot3(m_vec, j.dvv)?],
    ];
    let mut hess = [[Iv::ZERO; 2]; 2];
    for r in 0..2 {
        for c in 0..2 {
            let mut sum = Iv::ZERO;
            for p in 0..2 {
                for q in 0..2 {
                    sum = sum.add(js_inv[p][r].mul(l_mat[p][q])?.mul(js_inv[q][c])?)?;
                }
            }
            hess[r][c] = sum;
        }
    }
    Ok(Some(ExactMongeChartStats {
        hess,
        slope,
        m_vec_max,
        jb_inv_norm: frob_inv,
    }))
}

/// Build an outward-padded UV box `hat_uv` inside `cell_uv` covering `base_uv` and the
/// Monge preimage of `target_x`, adapting the point-Jacobian inflation factor across
/// `[1.20, 1.48, 1.80, 2.20]` so interval Jacobian inverse bloat on degree-4+ rational
/// spans passes `verify_exact_chart_monge_stats_iv` cleanly while staying as tight as possible.
#[allow(clippy::too_many_arguments)]
fn build_verified_exact_monge_chart_iv(
    surface: &Surface,
    span: [usize; 2],
    cell_uv: [[f64; 2]; 2],
    base_uv: [[f64; 2]; 2],
    center_uv: [f64; 2],
    origin: Point,
    target_x: [Iv; 2],
    e1: Point,
    e2: Point,
) -> IvR<Option<([[f64; 2]; 2], ExactMongeChartStats)>> {
    if !(cell_uv[0][0] < center_uv[0]
        && center_uv[0] < cell_uv[0][1]
        && cell_uv[1][0] < center_uv[1]
        && center_uv[1] < cell_uv[1][1])
    {
        return Ok(None);
    }
    if let Some(hat) = build_monge_hat_uv(
        surface, span, cell_uv, base_uv, center_uv, origin, target_x, e1, e2,
    )? {
        if let Some(st) = verify_exact_chart_monge_stats_iv(
            surface, span, hat, center_uv, origin, target_x, e1, e2,
        )? {
            return Ok(Some((hat, st)));
        }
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
    let m00 = dot3(e1v, jc.du)?.mid();
    let m01 = dot3(e1v, jc.dv)?.mid();
    let m10 = dot3(e2v, jc.du)?.mid();
    let m11 = dot3(e2v, jc.dv)?.mid();
    let det = m00 * m11 - m01 * m10;
    if !det.is_finite() || det.abs() <= 1e-15 {
        return Ok(None);
    }
    let inv = [[m11 / det, -m01 / det], [-m10 / det, m00 / det]];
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
    let eps_u = (64.0 * f64::EPSILON * cell_w_u.max(1.0)).next_up();
    let eps_v = (64.0 * f64::EPSILON * cell_w_v.max(1.0)).next_up();

    for &infl in &[1.48_f64, 1.80, 2.20] {
        let half_u = (infl * pre_u.max(box_u) + eps_u).next_up();
        let half_v = (infl * pre_v.max(box_v) + eps_v).next_up();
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
            continue;
        }
        if let Some(st) = verify_exact_chart_monge_stats_iv(
            surface, span, hat, center_uv, origin, target_x, e1, e2,
        )? {
            return Ok(Some((hat, st)));
        }
    }
    Ok(None)
}

/// Refine a 4D stationary candidate `p_seed` in 192-bit `Bf` on
/// `Phi(q) = ((S_A - S_B).e1, (S_A - S_B).e2, N_A . S_{B,u}, N_A . S_{B,v}) = 0`
/// inside `bounds`, and prove strict 192-bit 4D Krawczyk inclusion `K_192(B_192) subset int(B_192)`
/// inside `bounds`, returning `(p_star_bf, B_192, h_chart_iv)`.
#[allow(clippy::too_many_arguments)]
fn refine_and_certify_stationary_height_192(
    a: &Surface,
    span_a: [usize; 2],
    b: &Surface,
    span_b: [usize; 2],
    bounds: [[f64; 2]; 4],
    p_seed: [f64; 4],
    e1: Point,
    e2: Point,
    char_len: f64,
) -> BfR<Option<([Bf; 4], [BfIv; 4], BfIv)>> {
    let (e1_b, e2_b, n_chart_b) = exact_chart_normal_bf(e1, e2)?;
    let bounds_bf: [[Bf; 2]; 4] = [
        [Bf::from_f64(bounds[0][0])?, Bf::from_f64(bounds[0][1])?],
        [Bf::from_f64(bounds[1][0])?, Bf::from_f64(bounds[1][1])?],
        [Bf::from_f64(bounds[2][0])?, Bf::from_f64(bounds[2][1])?],
        [Bf::from_f64(bounds[3][0])?, Bf::from_f64(bounds[3][1])?],
    ];
    let mut p = [
        Bf::from_f64(p_seed[0])?,
        Bf::from_f64(p_seed[1])?,
        Bf::from_f64(p_seed[2])?,
        Bf::from_f64(p_seed[3])?,
    ];

    let s0 = Bf::ONE.div_nearest(Bf::from_f64(char_len.max(1e-6))?)?;
    let ja0 = eval_surface_point_jets_bf(a, span_a, [p[0], p[1]], 1)?;
    let jb0 = eval_surface_point_jets_bf(b, span_b, [p[2], p[3]], 1)?;
    let area0 = norm3_sq_bf(cross3_bf(ja0.du, ja0.dv)).sqrt_nearest()?;
    let sbu0 = norm3_sq_bf(jb0.du).sqrt_nearest()?;
    let sbv0 = norm3_sq_bf(jb0.dv).sqrt_nearest()?;
    if area0.is_zero() || sbu0.is_zero() || sbv0.is_zero() {
        return Ok(None);
    }
    let s2 = Bf::ONE.div_nearest(area0.mul_nearest(sbu0))?;
    let s3 = Bf::ONE.div_nearest(area0.mul_nearest(sbv0))?;

    let eval_phi_pt = |q: [Bf; 4]| -> Option<([Bf; 4], [[Bf; 4]; 4])> {
        for k in 0..4 {
            if q[k].cmp_val(&bounds_bf[k][0]) != Ordering::Greater
                || q[k].cmp_val(&bounds_bf[k][1]) != Ordering::Less
            {
                return None;
            }
        }
        let ja = eval_surface_point_jets_bf(a, span_a, [q[0], q[1]], 2).ok()?;
        let jb = eval_surface_point_jets_bf(b, span_b, [q[2], q[3]], 2).ok()?;
        let d = sub3_bf(ja.point, jb.point);
        let na = cross3_bf(ja.du, ja.dv);
        let dna_du = add3_bf(cross3_bf(ja.duu, ja.dv), cross3_bf(ja.du, ja.duv));
        let dna_dv = add3_bf(cross3_bf(ja.duv, ja.dv), cross3_bf(ja.du, ja.dvv));
        let phi = [
            s0.mul_nearest(dot3_bf(e1_b, d)),
            s0.mul_nearest(dot3_bf(e2_b, d)),
            s2.mul_nearest(dot3_bf(na, jb.du)),
            s3.mul_nearest(dot3_bf(na, jb.dv)),
        ];
        let jac = [
            [
                s0.mul_nearest(dot3_bf(e1_b, ja.du)),
                s0.mul_nearest(dot3_bf(e1_b, ja.dv)),
                s0.mul_nearest(dot3_bf(e1_b, jb.du)).neg(),
                s0.mul_nearest(dot3_bf(e1_b, jb.dv)).neg(),
            ],
            [
                s0.mul_nearest(dot3_bf(e2_b, ja.du)),
                s0.mul_nearest(dot3_bf(e2_b, ja.dv)),
                s0.mul_nearest(dot3_bf(e2_b, jb.du)).neg(),
                s0.mul_nearest(dot3_bf(e2_b, jb.dv)).neg(),
            ],
            [
                s2.mul_nearest(dot3_bf(dna_du, jb.du)),
                s2.mul_nearest(dot3_bf(dna_dv, jb.du)),
                s2.mul_nearest(dot3_bf(na, jb.duu)),
                s2.mul_nearest(dot3_bf(na, jb.duv)),
            ],
            [
                s3.mul_nearest(dot3_bf(dna_du, jb.dv)),
                s3.mul_nearest(dot3_bf(dna_dv, jb.dv)),
                s3.mul_nearest(dot3_bf(na, jb.duv)),
                s3.mul_nearest(dot3_bf(na, jb.dvv)),
            ],
        ];
        Some((phi, jac))
    };

    let max_norm4 = |v: [Bf; 4]| -> Bf {
        v.into_iter()
            .map(Bf::abs)
            .reduce(Bf::max_val)
            .unwrap_or(Bf::ZERO)
    };
    let tol_bf = Bf::ONE.scale_pow2(-165);
    for _ in 0..10 {
        let Some((phi, jac)) = eval_phi_pt(p) else {
            return Ok(None);
        };
        let res = max_norm4(phi);
        if res.cmp_val(&tol_bf) != Ordering::Greater {
            break;
        }
        let mut aug = [[Bf::ZERO; 5]; 4];
        for r in 0..4 {
            aug[r][..4].copy_from_slice(&jac[r]);
            aug[r][4] = phi[r].neg();
        }
        let Some(step) = solve_4x4_bf(aug) else {
            return Ok(None);
        };
        let mut accepted = None;
        for j in 0..10 {
            let trial: [Bf; 4] = std::array::from_fn(|k| p[k].add_nearest(step[k].scale_pow2(-j)));
            if let Some((phi_n, _)) = eval_phi_pt(trial) {
                if max_norm4(phi_n).cmp_val(&res) == Ordering::Less {
                    accepted = Some(trial);
                    break;
                }
            }
        }
        let Some(next_p) = accepted else {
            break;
        };
        p = next_p;
    }

    // Strict 192-bit 4D Krawczyk inclusion inside `bounds`:
    let e1_iv = e1_b.map(BfIv::point);
    let e2_iv = e2_b.map(BfIv::point);
    let n_chart_iv = n_chart_b.map(BfIv::point);
    let s0_iv = BfIv::point(s0);
    let s2_iv = BfIv::point(s2);
    let s3_iv = BfIv::point(s3);

    let ja_p = eval_surface_box_jets_bf(a, span_a, [BfIv::point(p[0]), BfIv::point(p[1])], 1)?;
    let jb_p = eval_surface_box_jets_bf(b, span_b, [BfIv::point(p[2]), BfIv::point(p[3])], 1)?;
    let d_p = sub3_bf_iv(ja_p.point, jb_p.point);
    let na_p = cross3_bf_iv(ja_p.du, ja_p.dv);
    let phi_p = [
        s0_iv.mul(dot3_bf_iv(e1_iv, d_p)),
        s0_iv.mul(dot3_bf_iv(e2_iv, d_p)),
        s2_iv.mul(dot3_bf_iv(na_p, jb_p.du)),
        s3_iv.mul(dot3_bf_iv(na_p, jb_p.dv)),
    ];

    let rho_limit = Bf::from_f64(0.90)?;
    for &rad_exp2 in &[-120i32, -96, -72] {
        let rad = Bf::ONE.scale_pow2(rad_exp2);
        let mut b192 = [BfIv::ZERO; 4];
        let mut inside_bounds = true;
        for k in 0..4 {
            let lo = p[k].sub_dir(rad, RoundDir::Down);
            let hi = p[k].add_dir(rad, RoundDir::Up);
            if lo.cmp_val(&bounds_bf[k][0]) != Ordering::Greater
                || hi.cmp_val(&bounds_bf[k][1]) != Ordering::Less
            {
                inside_bounds = false;
                break;
            }
            b192[k] = BfIv { lo, hi };
        }
        if !inside_bounds {
            continue;
        }

        let ja = eval_surface_box_jets_bf(a, span_a, [b192[0], b192[1]], 2)?;
        let jb = eval_surface_box_jets_bf(b, span_b, [b192[2], b192[3]], 2)?;
        let na = cross3_bf_iv(ja.du, ja.dv);
        let dna_du = add3_bf_iv(cross3_bf_iv(ja.duu, ja.dv), cross3_bf_iv(ja.du, ja.duv));
        let dna_dv = add3_bf_iv(cross3_bf_iv(ja.duv, ja.dv), cross3_bf_iv(ja.du, ja.dvv));
        let dphi = [
            [
                s0_iv.mul(dot3_bf_iv(e1_iv, ja.du)),
                s0_iv.mul(dot3_bf_iv(e1_iv, ja.dv)),
                s0_iv.mul(dot3_bf_iv(e1_iv, jb.du)).neg(),
                s0_iv.mul(dot3_bf_iv(e1_iv, jb.dv)).neg(),
            ],
            [
                s0_iv.mul(dot3_bf_iv(e2_iv, ja.du)),
                s0_iv.mul(dot3_bf_iv(e2_iv, ja.dv)),
                s0_iv.mul(dot3_bf_iv(e2_iv, jb.du)).neg(),
                s0_iv.mul(dot3_bf_iv(e2_iv, jb.dv)).neg(),
            ],
            [
                s2_iv.mul(dot3_bf_iv(dna_du, jb.du)),
                s2_iv.mul(dot3_bf_iv(dna_dv, jb.du)),
                s2_iv.mul(dot3_bf_iv(na, jb.duu)),
                s2_iv.mul(dot3_bf_iv(na, jb.duv)),
            ],
            [
                s3_iv.mul(dot3_bf_iv(dna_du, jb.dv)),
                s3_iv.mul(dot3_bf_iv(dna_dv, jb.dv)),
                s3_iv.mul(dot3_bf_iv(na, jb.duv)),
                s3_iv.mul(dot3_bf_iv(na, jb.dvv)),
            ],
        ];
        let dphi_mid: [[Bf; 4]; 4] =
            std::array::from_fn(|r| std::array::from_fn(|c| dphi[r][c].mid()));
        let Some(y_inv) = invert_4x4_bf(dphi_mid) else {
            continue;
        };
        let dx: [BfIv; 4] = std::array::from_fn(|k| b192[k].sub(BfIv::point(p[k])));
        let mut rho = Bf::ZERO;
        let mut strict_ok = true;
        for r in 0..4 {
            let mut y_phi = BfIv::ZERO;
            let mut r_dx = BfIv::ZERO;
            let mut row_sum = Bf::ZERO;
            for c in 0..4 {
                let y_rc = BfIv::point(y_inv[r][c]);
                y_phi = y_phi.add(y_rc.mul(phi_p[c]));
                let mut prod = BfIv::ZERO;
                for m in 0..4 {
                    prod = prod.add(BfIv::point(y_inv[r][m]).mul(dphi[m][c]));
                }
                let entry = if r == c {
                    BfIv::ONE.sub(prod)
                } else {
                    prod.neg()
                };
                row_sum = row_sum.add_dir(entry.abs_max(), RoundDir::Up);
                r_dx = r_dx.add(entry.mul(dx[c]));
            }
            let kr = BfIv::point(p[r]).sub(y_phi).add(r_dx);
            if !(b192[r].lo.cmp_val(&kr.lo) == Ordering::Less
                && kr.hi.cmp_val(&b192[r].hi) == Ordering::Less)
            {
                strict_ok = false;
                break;
            }
            rho = rho.max_val(row_sum);
        }
        if !strict_ok || rho.cmp_val(&rho_limit) != Ordering::Less {
            continue;
        }
        let h_chart = dot3_bf_iv(n_chart_iv, sub3_bf_iv(ja.point, jb.point));
        return Ok(Some((p, b192, h_chart)));
    }
    Ok(None)
}

/// Certify a non-exact-zero sub-ULP stationary neighborhood `box4` (`hat_box` already
/// built around `box4`) using 192-bit exact stored-control-net Krawczyk root isolation
/// and exact `N_chart = e1 x e2` Monge Hessian / Cauchy-Schwarz bounds.
#[allow(clippy::too_many_arguments)]
pub(super) fn certify_sub_ulp_morse_box_bf(
    a: &Surface,
    span_a: [usize; 2],
    b: &Surface,
    span_b: [usize; 2],
    box4: [[f64; 2]; 4],
    hat_box: [[f64; 2]; 4],
    p_star: [f64; 4],
    e1: Point,
    e2: Point,
    char_len: f64,
    expect_saddle: bool,
) -> IvR<Option<MorseBoxCertificate>> {
    let origin = a
        .jet_ordered(p_star[0], p_star[1], 0)
        .ok()
        .map(|j| j[0][0])
        .filter(|pt| pt.iter().all(|x| x.is_finite()))
        .unwrap_or([0.0; 3]);
    let x_target = monge_xy_hull_of_box4(
        a,
        span_a,
        [box4[0], box4[1]],
        b,
        span_b,
        [box4[2], box4[3]],
        origin,
        e1,
        e2,
    )?;
    let Some(stats_a) = verify_exact_chart_monge_stats_iv(
        a,
        span_a,
        [hat_box[0], hat_box[1]],
        [p_star[0], p_star[1]],
        origin,
        x_target,
        e1,
        e2,
    )?
    else {
        return Ok(None);
    };
    let Some(stats_b) = verify_exact_chart_monge_stats_iv(
        b,
        span_b,
        [hat_box[2], hat_box[3]],
        [p_star[2], p_star[3]],
        origin,
        x_target,
        e1,
        e2,
    )?
    else {
        return Ok(None);
    };

    let h11 = stats_a.hess[0][0].sub(stats_b.hess[0][0])?;
    let h22 = stats_a.hess[1][1].sub(stats_b.hess[1][1])?;
    let h12 = stats_a.hess[0][1]
        .sub(stats_b.hess[0][1])?
        .hull(stats_a.hess[1][0].sub(stats_b.hess[1][0])?);
    let det_hat = h11.mul(h22)?.sub(h12.square()?)?;

    let Some((p_star_bf, _b192, h_chart)) = refine_and_certify_stationary_height_192(
        a, span_a, b, span_b, box4, p_star, e1, e2, char_len,
    )?
    else {
        return Ok(None);
    };
    if h_chart.contains_zero() {
        return Ok(None);
    }

    if expect_saddle {
        if det_hat.hi < 0.0 {
            return Ok(Some(MorseBoxCertificate::SubUlpSaddleHyperbolas {
                p_star_bf,
                signed_height_bf: h_chart.mid(),
            }));
        }
        return Ok(None);
    }

    if det_hat.lo <= 0.0 {
        return Ok(None);
    }
    let pos_def = h11.lo > 0.0 && h22.lo > 0.0;
    let neg_def = h11.hi < 0.0 && h22.hi < 0.0;
    if (pos_def && h_chart.lo.sign > 0) || (neg_def && h_chart.hi.sign < 0) {
        let abs_h_lo = h_chart.abs_min().to_f64_down();
        let gap_lower_mm = (abs_h_lo / stats_b.m_vec_max).next_down();
        if gap_lower_mm.is_finite() && gap_lower_mm > 0.0 {
            return Ok(Some(MorseBoxCertificate::NearMissSeparated {
                gap_lower_mm,
            }));
        }
        return Ok(None);
    }
    if (pos_def && h_chart.hi.sign < 0) || (neg_def && h_chart.lo.sign > 0) {
        return Ok(Some(MorseBoxCertificate::SubUlpPenetrationMicroLoop {
            p_star_bf,
            signed_height_bf: h_chart.mid(),
        }));
    }
    Ok(None)
}

/// 192-bit `Bf` transverse hyperplane Newton corrector (`S_A(q_A) - S_B(q_B) = 0` plus
/// hyperplane `(q_norm - center_norm) . normal_norm = 0` or pinned coordinate `q[ax] = val`).
#[allow(clippy::too_many_arguments)]
fn correct_transverse_hyperplane_bf(
    a: &Surface,
    span_a: [usize; 2],
    b: &Surface,
    span_b: [usize; 2],
    domains_bf: [[Bf; 2]; 4],
    widths_bf: [Bf; 4],
    cell_bounds_bf: [[Bf; 2]; 4],
    guess_bf: [Bf; 4],
    center_norm: [Bf; 4],
    normal_norm: [Bf; 4],
    pinned_axis: Option<(usize, Bf)>,
    axis_plane_xyz: Option<([Bf; 3], [Bf; 3], Bf)>, // `(origin_bf, e_axis_bf, target_s)`
) -> Option<[Bf; 4]> {
    let to_norm = |q: [Bf; 4]| -> Option<[Bf; 4]> {
        Some([
            q[0].sub_nearest(domains_bf[0][0])
                .div_nearest(widths_bf[0])
                .ok()?,
            q[1].sub_nearest(domains_bf[1][0])
                .div_nearest(widths_bf[1])
                .ok()?,
            q[2].sub_nearest(domains_bf[2][0])
                .div_nearest(widths_bf[2])
                .ok()?,
            q[3].sub_nearest(domains_bf[3][0])
                .div_nearest(widths_bf[3])
                .ok()?,
        ])
    };
    let clamp_cell = |q: [Bf; 4]| -> [Bf; 4] {
        std::array::from_fn(|k| {
            q[k].max_val(cell_bounds_bf[k][0])
                .min_val(cell_bounds_bf[k][1])
        })
    };
    let mut p = clamp_cell(guess_bf);
    if let Some((ax, val)) = pinned_axis {
        p[ax] = val;
    }
    let gap_tol = Bf::ONE.scale_pow2(-150); // ~7e-46 mm
    let plane_tol = Bf::ONE.scale_pow2(-155);

    let eval_res = |q: [Bf; 4]| -> Option<([Bf; 3], Bf, PointJetsBf, PointJetsBf)> {
        for k in 0..4 {
            if q[k].cmp_val(&cell_bounds_bf[k][0]) == Ordering::Less
                || q[k].cmp_val(&cell_bounds_bf[k][1]) == Ordering::Greater
            {
                return None;
            }
        }
        let ja = eval_surface_point_jets_bf(a, span_a, [q[0], q[1]], 1).ok()?;
        let jb = eval_surface_point_jets_bf(b, span_b, [q[2], q[3]], 1).ok()?;
        let rhs = sub3_bf(jb.point, ja.point);
        let plane_res = if let Some((ax, val)) = pinned_axis {
            q[ax].sub_nearest(val).div_nearest(widths_bf[ax]).ok()?
        } else if let Some((orig, e_ax, s_val)) = axis_plane_xyz {
            dot3_bf(e_ax, sub3_bf(ja.point, orig)).sub_nearest(s_val)
        } else {
            let qn = to_norm(q)?;
            (0..4).fold(Bf::ZERO, |acc, i| {
                acc.add_nearest(
                    qn[i]
                        .sub_nearest(center_norm[i])
                        .mul_nearest(normal_norm[i]),
                )
            })
        };
        Some((rhs, plane_res, ja, jb))
    };

    for _ in 0..28 {
        let (rhs, plane_res, ja, jb) = eval_res(p)?;
        let gap_max = rhs[0].abs().max_val(rhs[1].abs()).max_val(rhs[2].abs());
        if gap_max.cmp_val(&gap_tol) != Ordering::Greater
            && plane_res.abs().cmp_val(&plane_tol) != Ordering::Greater
        {
            return Some(p);
        }
        let cols = [
            scale3_bf(ja.du, widths_bf[0]),
            scale3_bf(ja.dv, widths_bf[1]),
            scale3_bf(jb.du, widths_bf[2].neg()),
            scale3_bf(jb.dv, widths_bf[3].neg()),
        ];
        let mut mat = [[Bf::ZERO; 5]; 4];
        for r in 0..3 {
            for c in 0..4 {
                mat[r][c] = cols[c][r];
            }
            mat[r][4] = rhs[r];
        }
        if let Some((ax, _)) = pinned_axis {
            mat[3][ax] = Bf::ONE;
            mat[3][4] = plane_res.neg();
        } else if let Some((_, e_ax, _)) = axis_plane_xyz {
            mat[3] = [
                dot3_bf(e_ax, cols[0]),
                dot3_bf(e_ax, cols[1]),
                Bf::ZERO,
                Bf::ZERO,
                plane_res.neg(),
            ];
        } else {
            mat[3] = [
                normal_norm[0],
                normal_norm[1],
                normal_norm[2],
                normal_norm[3],
                plane_res.neg(),
            ];
        }
        let d_norm = solve_4x4_bf(mat)?;
        let cur_merit = gap_max.add_nearest(plane_res.abs());
        let mut accepted = None;
        for j in 0..12 {
            let mut trial: [Bf; 4] = std::array::from_fn(|i| {
                p[i].add_nearest(d_norm[i].mul_nearest(widths_bf[i]).scale_pow2(-j))
            });
            trial = clamp_cell(trial);
            if let Some((ax, val)) = pinned_axis {
                trial[ax] = val;
            }
            if let Some((nrhs, npr, _, _)) = eval_res(trial) {
                let ng = nrhs[0].abs().max_val(nrhs[1].abs()).max_val(nrhs[2].abs());
                if ng.add_nearest(npr.abs()).cmp_val(&cur_merit) == Ordering::Less {
                    accepted = Some(trial);
                    break;
                }
            }
        }
        p = accepted?;
    }
    let (rhs, plane_res, _, _) = eval_res(p)?;
    let gap_max = rhs[0].abs().max_val(rhs[1].abs()).max_val(rhs[2].abs());
    let loose_gap = Bf::ONE.scale_pow2(-130);
    if gap_max.cmp_val(&loose_gap) != Ordering::Greater
        && plane_res.abs().cmp_val(&loose_gap) != Ordering::Greater
    {
        Some(p)
    } else {
        None
    }
}

/// Compute exact 192-bit normalized 4D unit tangent (rounded to `f64` unit 4-vector),
/// world unit tangent, and acute normal crossing angle (deg) at a 192-bit intersection
/// station `p_bf` even when crossing angle is `1e-9 deg`!
fn transverse_tangent_norm4_bf(
    a: &Surface,
    span_a: [usize; 2],
    b: &Surface,
    span_b: [usize; 2],
    widths_bf: [Bf; 4],
    p_bf: [Bf; 4],
    prefer_norm: [f64; 4],
) -> Option<([f64; 4], Point, f64)> {
    let ja = eval_surface_point_jets_bf(a, span_a, [p_bf[0], p_bf[1]], 1).ok()?;
    let jb = eval_surface_point_jets_bf(b, span_b, [p_bf[2], p_bf[3]], 1).ok()?;
    let cols = [
        scale3_bf(ja.du, widths_bf[0]),
        scale3_bf(ja.dv, widths_bf[1]),
        scale3_bf(jb.du, widths_bf[2].neg()),
        scale3_bf(jb.dv, widths_bf[3].neg()),
    ];
    let na_b = cross3_bf(ja.du, ja.dv);
    let nb_b = cross3_bf(jb.du, jb.dv);
    let la = norm3_sq_bf(na_b).sqrt_nearest().ok()?;
    let lb = norm3_sq_bf(nb_b).sqrt_nearest().ok()?;
    if la.is_zero() || lb.is_zero() {
        return None;
    }
    let cross_n = cross3_bf(na_b, nb_b);
    let sin_num = norm3_sq_bf(cross_n).sqrt_nearest().ok()?;
    let cos_num = dot3_bf(na_b, nb_b).abs();
    // Scale both `sin_num` and `cos_num` by `-cos_num.exp2` so `atan2` in `f64` never underflows!
    let shift = -cos_num.exp2 - 128;
    let sin_f = sin_num.scale_pow2(shift).to_f64_nearest();
    let cos_f = cos_num.scale_pow2(shift).to_f64_nearest();
    let angle_deg = sin_f.atan2(cos_f).to_degrees();
    if !angle_deg.is_finite() || sin_num.is_zero() {
        return None;
    }

    let t_xyz_raw = [
        cross_n[0].div_nearest(sin_num).ok()?.to_f64_nearest(),
        cross_n[1].div_nearest(sin_num).ok()?.to_f64_nearest(),
        cross_n[2].div_nearest(sin_num).ok()?.to_f64_nearest(),
    ];
    let t_xyz0 = unit_f64(t_xyz_raw)?;

    let mut best: Option<([Bf; 4], Bf)> = None;
    for fixed in 0..4 {
        let free: Vec<usize> = (0..4).filter(|&i| i != fixed).collect();
        let m = [
            [cols[free[0]][0], cols[free[1]][0], cols[free[2]][0]],
            [cols[free[0]][1], cols[free[1]][1], cols[free[2]][1]],
            [cols[free[0]][2], cols[free[1]][2], cols[free[2]][2]],
        ];
        let det_abs = dot3_bf(cols[free[0]], cross3_bf(cols[free[1]], cols[free[2]])).abs();
        if det_abs.is_zero() {
            continue;
        }
        let Some(inv) = invert_3x3_bf(m) else {
            continue;
        };
        let rhs = [
            cols[fixed][0].neg(),
            cols[fixed][1].neg(),
            cols[fixed][2].neg(),
        ];
        let mut t_b = [Bf::ZERO; 4];
        t_b[fixed] = Bf::ONE;
        for r in 0..3 {
            t_b[free[r]] = inv[r][0]
                .mul_nearest(rhs[0])
                .add_nearest(inv[r][1].mul_nearest(rhs[1]))
                .add_nearest(inv[r][2].mul_nearest(rhs[2]));
        }
        if best
            .as_ref()
            .is_none_or(|(_, best_d)| det_abs.cmp_val(best_d) == Ordering::Greater)
        {
            best = Some((t_b, det_abs));
        }
    }
    let (t_b, _) = best?;
    let len_sq = (0..4).fold(Bf::ZERO, |acc, k| {
        acc.add_nearest(t_b[k].mul_nearest(t_b[k]))
    });
    let len = len_sq.sqrt_nearest().ok()?;
    if len.is_zero() {
        return None;
    }
    let mut t_f: [f64; 4] =
        std::array::from_fn(|k| t_b[k].div_nearest(len).unwrap_or(Bf::ZERO).to_f64_nearest());
    let l_f = (t_f[0] * t_f[0] + t_f[1] * t_f[1] + t_f[2] * t_f[2] + t_f[3] * t_f[3]).sqrt();
    if !l_f.is_finite() || l_f <= 0.0 {
        return None;
    }
    t_f = t_f.map(|x| x / l_f);
    let align: f64 = t_f.into_iter().zip(prefer_norm).map(|(x, y)| x * y).sum();
    if align < 0.0 {
        t_f = t_f.map(|x| -x);
    }
    let cols_f: [Point; 2] = [
        cols[0].map(|c| c.to_f64_nearest()),
        cols[1].map(|c| c.to_f64_nearest()),
    ];
    let world_dir = [
        cols_f[0][0] * t_f[0] + cols_f[1][0] * t_f[1],
        cols_f[0][1] * t_f[0] + cols_f[1][1] * t_f[1],
        cols_f[0][2] * t_f[0] + cols_f[1][2] * t_f[1],
    ];
    let t_xyz = if dot_f64(world_dir, t_xyz0) < 0.0 {
        [-t_xyz0[0], -t_xyz0[1], -t_xyz0[2]]
    } else {
        t_xyz0
    };
    Some((t_f, t_xyz, angle_deg))
}

#[allow(clippy::too_many_arguments)]
fn build_certified_hermite_span_bf(
    a: &Surface,
    span_a: [usize; 2],
    b: &Surface,
    span_b: [usize; 2],
    domains: [[f64; 2]; 4],
    domains_bf: [[Bf; 2]; 4],
    widths_bf: [Bf; 4],
    cell_bounds: [[f64; 2]; 4],
    cell_bounds_bf: [[Bf; 2]; 4],
    left: ([Bf; 4], [f64; 4]),
    right: ([Bf; 4], [f64; 4]),
    cursor: &mut f64,
    curve_tol_mm: f64,
    depth: usize,
    out: &mut Vec<PairedPcurveSegment>,
) -> Result<(), Error> {
    let widths = domains.map(|r| r[1] - r[0]);
    let left_f = left.0.map(Bf::to_f64_nearest);
    let right_f = right.0.map(Bf::to_f64_nearest);
    if !f64_distinct_poles_4d(left_f, right_f, domains) {
        return Err(Error::ConstraintViolation);
    }
    let d_norm: [f64; 4] = std::array::from_fn(|k| (right_f[k] - left_f[k]) / widths[k]);
    let chord = (d_norm[0] * d_norm[0]
        + d_norm[1] * d_norm[1]
        + d_norm[2] * d_norm[2]
        + d_norm[3] * d_norm[3])
        .sqrt();
    if !chord.is_finite() || chord <= 1e-14 {
        return Err(Error::ConstraintViolation);
    }
    let t0 = *cursor;
    let t1 = t0 + chord;
    if t1 <= t0 {
        return Err(Error::ConstraintViolation);
    }
    let poles4: [[f64; 4]; 4] = [
        left_f,
        std::array::from_fn(|k| left_f[k] + (chord / 3.0) * left.1[k] * widths[k]),
        std::array::from_fn(|k| right_f[k] - (chord / 3.0) * right.1[k] * widths[k]),
        right_f,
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
    if depth >= 7 {
        return Err(Error::ConstraintViolation);
    }
    let mid_guess: [Bf; 4] =
        std::array::from_fn(|k| left.0[k].add_nearest(right.0[k]).scale_pow2(-1));
    let mid_norm: [Bf; 4] = [
        mid_guess[0]
            .sub_nearest(domains_bf[0][0])
            .div_nearest(widths_bf[0])?,
        mid_guess[1]
            .sub_nearest(domains_bf[1][0])
            .div_nearest(widths_bf[1])?,
        mid_guess[2]
            .sub_nearest(domains_bf[2][0])
            .div_nearest(widths_bf[2])?,
        mid_guess[3]
            .sub_nearest(domains_bf[3][0])
            .div_nearest(widths_bf[3])?,
    ];
    let sec_unit = [
        Bf::from_f64(d_norm[0] / chord)?,
        Bf::from_f64(d_norm[1] / chord)?,
        Bf::from_f64(d_norm[2] / chord)?,
        Bf::from_f64(d_norm[3] / chord)?,
    ];
    let mid_p = correct_transverse_hyperplane_bf(
        a,
        span_a,
        b,
        span_b,
        domains_bf,
        widths_bf,
        cell_bounds_bf,
        mid_guess,
        mid_norm,
        sec_unit,
        None,
        None,
    )
    .ok_or(Error::ConstraintViolation)?;
    let (mid_t, _, _) = transverse_tangent_norm4_bf(a, span_a, b, span_b, widths_bf, mid_p, left.1)
        .ok_or(Error::ConstraintViolation)?;
    build_certified_hermite_span_bf(
        a,
        span_a,
        b,
        span_b,
        domains,
        domains_bf,
        widths_bf,
        cell_bounds,
        cell_bounds_bf,
        left,
        (mid_p, mid_t),
        cursor,
        curve_tol_mm,
        depth + 1,
        out,
    )?;
    build_certified_hermite_span_bf(
        a,
        span_a,
        b,
        span_b,
        domains,
        domains_bf,
        widths_bf,
        cell_bounds,
        cell_bounds_bf,
        (mid_p, mid_t),
        right,
        cursor,
        curve_tol_mm,
        depth + 1,
        out,
    )
}

/// Lift a target degree-3 Monge curve `X(s) = (X1(s), X2(s))` (`s in [-h, +h]`) onto a
/// degree-7 preimage polynomial `(u(s), v(s))` on `surface` inside `hat_uv` via 5 point-Newton
/// and 3 truncated degree-7 power-series Newton iterations, then evaluate `S(u(s), v(s))`
/// rigorously in `Taylor8Bf` over `s in [-h, +h]`!
#[allow(clippy::too_many_arguments)]
fn lift_monge_curve_to_surface_taylor8_bf(
    surface: &Surface,
    span: [usize; 2],
    hat_uv: [[f64; 2]; 2],
    seed_uv: [Bf; 2],
    origin_bf: [Bf; 3],
    e1_bf: [Bf; 3],
    e2_bf: [Bf; 3],
    n_chart_bf: Option<[Bf; 3]>,
    x1_poly: &[Bf; 8],
    x2_poly: &[Bf; 8],
    x_target: [Iv; 2],
    rp: &SymRadiusPowers,
) -> BfR<Option<([Taylor8Bf; 3], Option<Taylor8Bf>, Bf)>> {
    let hat_bf = [
        [Bf::from_f64(hat_uv[0][0])?, Bf::from_f64(hat_uv[0][1])?],
        [Bf::from_f64(hat_uv[1][0])?, Bf::from_f64(hat_uv[1][1])?],
    ];
    let mut q0 = [
        seed_uv[0].max_val(hat_bf[0][0]).min_val(hat_bf[0][1]),
        seed_uv[1].max_val(hat_bf[1][0]).min_val(hat_bf[1][1]),
    ];
    // 1. Point Newton at `s = 0` so `pi(S(q0)) == (x1_poly[0], x2_poly[0])` to ~1e-55:
    for _ in 0..6 {
        let j = eval_surface_point_jets_bf(surface, span, q0, 1)?;
        let d = sub3_bf(j.point, origin_bf);
        let r0 = x1_poly[0].sub_nearest(dot3_bf(e1_bf, d));
        let r1 = x2_poly[0].sub_nearest(dot3_bf(e2_bf, d));
        if r0
            .abs()
            .max_val(r1.abs())
            .cmp_val(&Bf::ONE.scale_pow2(-165))
            != Ordering::Greater
        {
            break;
        }
        let j00 = dot3_bf(e1_bf, j.du);
        let j01 = dot3_bf(e1_bf, j.dv);
        let j10 = dot3_bf(e2_bf, j.du);
        let j11 = dot3_bf(e2_bf, j.dv);
        let det = j00.mul_nearest(j11).sub_nearest(j01.mul_nearest(j10));
        if det.is_zero() {
            return Ok(None);
        }
        let du = j11
            .mul_nearest(r0)
            .sub_nearest(j01.mul_nearest(r1))
            .div_nearest(det)?;
        let dv = j00
            .mul_nearest(r1)
            .sub_nearest(j10.mul_nearest(r0))
            .div_nearest(det)?;
        q0 = [
            q0[0]
                .add_nearest(du)
                .max_val(hat_bf[0][0])
                .min_val(hat_bf[0][1]),
            q0[1]
                .add_nearest(dv)
                .max_val(hat_bf[1][0])
                .min_val(hat_bf[1][1]),
        ];
    }

    // 2. Truncated degree-7 power-series Newton (`h = 0`):
    let rp_zero = SymRadiusPowers::new(Bf::ZERO)?;
    let x1_tm0 = Taylor8Bf::from_poly_bf(x1_poly);
    let x2_tm0 = Taylor8Bf::from_poly_bf(x2_poly);
    let orig_tm = origin_bf.map(|c| Taylor8Bf::constant(BfIv::point(c)));
    let e1_iv = e1_bf.map(BfIv::point);
    let e2_iv = e2_bf.map(BfIv::point);
    let dot_tm = |v: [BfIv; 3], p: &[Taylor8Bf; 3]| -> Taylor8Bf {
        p[0].scale_iv(v[0])
            .add(p[1].scale_iv(v[1]))
            .add(p[2].scale_iv(v[2]))
    };

    let mut u_poly = [Bf::ZERO; 8];
    let mut v_poly = [Bf::ZERO; 8];
    u_poly[0] = q0[0];
    v_poly[0] = q0[1];
    for _ in 0..3 {
        let u_tm = Taylor8Bf::from_poly_bf(&u_poly);
        let v_tm = Taylor8Bf::from_poly_bf(&v_poly);
        let Ok((pt, Some((du_s, dv_s)), _)) =
            eval_surface_curve_taylor8_bf(surface, span, u_tm, v_tm, &rp_zero, true)
        else {
            return Ok(None);
        };
        let rel = [
            pt[0].sub(orig_tm[0]),
            pt[1].sub(orig_tm[1]),
            pt[2].sub(orig_tm[2]),
        ];
        let r0 = x1_tm0.sub(dot_tm(e1_iv, &rel));
        let r1 = x2_tm0.sub(dot_tm(e2_iv, &rel));
        let j00 = dot_tm(e1_iv, &du_s);
        let j01 = dot_tm(e1_iv, &dv_s);
        let j10 = dot_tm(e2_iv, &du_s);
        let j11 = dot_tm(e2_iv, &dv_s);
        let det = j00.mul(j11, &rp_zero).sub(j01.mul(j10, &rp_zero));
        let num_u = j11.mul(r0, &rp_zero).sub(j01.mul(r1, &rp_zero));
        let num_v = j00.mul(r1, &rp_zero).sub(j10.mul(r0, &rp_zero));
        let det_sign = det.coeffs[0].mid().sign;
        if det_sign == 0 {
            return Ok(None);
        }
        let (du_tm, dv_tm) = if det_sign > 0 {
            let (Ok(du), Ok(dv)) = (num_u.div_pos(det, &rp_zero), num_v.div_pos(det, &rp_zero))
            else {
                return Ok(None);
            };
            (du, dv)
        } else {
            let neg_one = BfIv::ONE.neg();
            let p_det = det.scale_iv(neg_one);
            let (Ok(du), Ok(dv)) = (
                num_u.scale_iv(neg_one).div_pos(p_det, &rp_zero),
                num_v.scale_iv(neg_one).div_pos(p_det, &rp_zero),
            ) else {
                return Ok(None);
            };
            (du, dv)
        };
        for m in 0..8 {
            u_poly[m] = u_poly[m].add_nearest(du_tm.coeffs[m].mid());
            v_poly[m] = v_poly[m].add_nearest(dv_tm.coeffs[m].mid());
        }
    }

    // 3. Rigorous `Taylor8Bf` evaluation over `s in [-h, +h]`:
    let u_tm = Taylor8Bf::from_poly_bf(&u_poly);
    let v_tm = Taylor8Bf::from_poly_bf(&v_poly);
    let Ok((pt_tm, derivs_opt, [u_rng, v_rng])) =
        eval_surface_curve_taylor8_bf(surface, span, u_tm, v_tm, rp, n_chart_bf.is_some())
    else {
        return Ok(None);
    };
    if !(hat_bf[0][0].cmp_val(&u_rng.lo) != Ordering::Greater
        && u_rng.hi.cmp_val(&hat_bf[0][1]) != Ordering::Greater
        && hat_bf[1][0].cmp_val(&v_rng.lo) != Ordering::Greater
        && v_rng.hi.cmp_val(&hat_bf[1][1]) != Ordering::Greater)
    {
        return Ok(None);
    }

    let rel = [
        pt_tm[0].sub(orig_tm[0]),
        pt_tm[1].sub(orig_tm[1]),
        pt_tm[2].sub(orig_tm[2]),
    ];
    let sx1 = dot_tm(e1_iv, &rel);
    let sx2 = dot_tm(e2_iv, &rel);
    let sx1_rng = sx1.tight_range(rp);
    let sx2_rng = sx2.tight_range(rp);
    let xt0_lo = Bf::from_f64(x_target[0].lo)?;
    let xt0_hi = Bf::from_f64(x_target[0].hi)?;
    let xt1_lo = Bf::from_f64(x_target[1].lo)?;
    let xt1_hi = Bf::from_f64(x_target[1].hi)?;
    if sx1_rng.lo.cmp_val(&xt0_lo) == Ordering::Less
        || sx1_rng.hi.cmp_val(&xt0_hi) == Ordering::Greater
        || sx2_rng.lo.cmp_val(&xt1_lo) == Ordering::Less
        || sx2_rng.hi.cmp_val(&xt1_hi) == Ordering::Greater
    {
        return Ok(None);
    }
    let dx1 = Taylor8Bf::from_poly_bf(x1_poly).sub(sx1).tight_range(rp);
    let dx2 = Taylor8Bf::from_poly_bf(x2_poly).sub(sx2).tight_range(rp);
    let eps_xy = dx1.abs_max().add_dir(dx2.abs_max(), RoundDir::Up);

    let g2_tm_opt = if let (Some(nc_bf), Some((du_s, dv_s))) = (n_chart_bf, derivs_opt) {
        let nc_iv = nc_bf.map(BfIv::point);
        let au = dot_tm(e1_iv, &du_s);
        let av = dot_tm(e1_iv, &dv_s);
        let bu = dot_tm(e2_iv, &du_s);
        let bv = dot_tm(e2_iv, &dv_s);
        let zu = dot_tm(nc_iv, &du_s);
        let zv = dot_tm(nc_iv, &dv_s);
        let det_j = au.mul(bv, rp).sub(av.mul(bu, rp));
        let num_g = au.mul(zv, rp).sub(av.mul(zu, rp));
        let det_rng = det_j.range(rp);
        let g2 = if det_rng.lo.sign > 0 {
            let Ok(q) = num_g.div_pos(det_j, rp) else {
                return Ok(None);
            };
            q
        } else if det_rng.hi.sign < 0 {
            let neg_one = BfIv::ONE.neg();
            let Ok(q) = num_g.scale_iv(neg_one).div_pos(det_j.scale_iv(neg_one), rp) else {
                return Ok(None);
            };
            q
        } else {
            return Ok(None);
        };
        Some(g2)
    } else {
        None
    };
    Ok(Some((pt_tm, g2_tm_opt, eps_xy)))
}

/// Lift an exact Monge polynomial curve `X(s) = (x1_poly(s), x2_poly(s))` onto `S_A` and `S_B`
/// over `s in [-h, +h]` inside `x_target`, returning the unreduced 192-bit `Taylor8Bf` normal
/// height polynomial `(S_A(u_A(s)) - S_B(u_B(s))) . n_chart` together with the outward-rounded
/// Lipschitz MVT lateral lift bound `lip >= 0`!
#[allow(clippy::too_many_arguments)]
fn eval_exact_monge_height_tm_on_xy_curve_bf(
    a: &Surface,
    span_a: [usize; 2],
    hat_uv_a: [[f64; 2]; 2],
    seed_a: [Bf; 2],
    slope_a: f64,
    b: &Surface,
    span_b: [usize; 2],
    hat_uv_b: [[f64; 2]; 2],
    seed_b: [Bf; 2],
    slope_b: f64,
    origin_bf: [Bf; 3],
    e1_bf: [Bf; 3],
    e2_bf: [Bf; 3],
    n_chart_bf: [Bf; 3],
    x1_poly: &[Bf; 8],
    x2_poly: &[Bf; 8],
    x_target: [Iv; 2],
    rp: &SymRadiusPowers,
) -> BfR<Option<(Taylor8Bf, Bf)>> {
    let x1_rng = Taylor8Bf::from_poly_bf(x1_poly).tight_range(rp);
    let x2_rng = Taylor8Bf::from_poly_bf(x2_poly).tight_range(rp);
    let xt0_lo = Bf::from_f64(x_target[0].lo)?;
    let xt0_hi = Bf::from_f64(x_target[0].hi)?;
    let xt1_lo = Bf::from_f64(x_target[1].lo)?;
    let xt1_hi = Bf::from_f64(x_target[1].hi)?;
    if x1_rng.lo.cmp_val(&xt0_lo) == Ordering::Less
        || x1_rng.hi.cmp_val(&xt0_hi) == Ordering::Greater
        || x2_rng.lo.cmp_val(&xt1_lo) == Ordering::Less
        || x2_rng.hi.cmp_val(&xt1_hi) == Ordering::Greater
    {
        return Ok(None);
    }

    let Some((pa_tm, _, eps_a)) = lift_monge_curve_to_surface_taylor8_bf(
        a, span_a, hat_uv_a, seed_a, origin_bf, e1_bf, e2_bf, None, x1_poly, x2_poly, x_target, rp,
    )?
    else {
        return Ok(None);
    };
    let Some((pb_tm, _, eps_b)) = lift_monge_curve_to_surface_taylor8_bf(
        b, span_b, hat_uv_b, seed_b, origin_bf, e1_bf, e2_bf, None, x1_poly, x2_poly, x_target, rp,
    )?
    else {
        return Ok(None);
    };

    let n_iv = n_chart_bf.map(BfIv::point);
    let diff = [
        pa_tm[0].sub(pb_tm[0]),
        pa_tm[1].sub(pb_tm[1]),
        pa_tm[2].sub(pb_tm[2]),
    ];
    let raw_tm = diff[0]
        .scale_iv(n_iv[0])
        .add(diff[1].scale_iv(n_iv[1]))
        .add(diff[2].scale_iv(n_iv[2]));
    let lip_a = Bf::from_f64(slope_a)?.mul_dir(eps_a, RoundDir::Up);
    let lip_b = Bf::from_f64(slope_b)?.mul_dir(eps_b, RoundDir::Up);
    let lip = lip_a.add_dir(lip_b, RoundDir::Up);
    Ok(Some((raw_tm, lip)))
}

/// Single-pass evaluation of BOTH exact Monge normal height `h_chart(X(s))` AND transverse
/// Monge slope `\partial_{x2} h_chart(X(s))` over `s in [-h, +h]` inside `x_target`, including
/// outward-rounded 1st- and 2nd-order MVT lateral lift bounds!
#[allow(clippy::too_many_arguments)]
fn eval_exact_monge_height_and_x2_slope_on_xy_curve_bf(
    a: &Surface,
    span_a: [usize; 2],
    hat_uv_a: [[f64; 2]; 2],
    seed_a: [Bf; 2],
    stats_a: &ExactMongeChartStats,
    b: &Surface,
    span_b: [usize; 2],
    hat_uv_b: [[f64; 2]; 2],
    seed_b: [Bf; 2],
    stats_b: &ExactMongeChartStats,
    origin_bf: [Bf; 3],
    e1_bf: [Bf; 3],
    e2_bf: [Bf; 3],
    n_chart_bf: [Bf; 3],
    x1_poly: &[Bf; 8],
    x2_poly: &[Bf; 8],
    x_target: [Iv; 2],
    rp: &SymRadiusPowers,
) -> BfR<Option<(BfIv, Bf)>> {
    let x1_rng = Taylor8Bf::from_poly_bf(x1_poly).tight_range(rp);
    let x2_rng = Taylor8Bf::from_poly_bf(x2_poly).tight_range(rp);
    let xt0_lo = Bf::from_f64(x_target[0].lo)?;
    let xt0_hi = Bf::from_f64(x_target[0].hi)?;
    let xt1_lo = Bf::from_f64(x_target[1].lo)?;
    let xt1_hi = Bf::from_f64(x_target[1].hi)?;
    if x1_rng.lo.cmp_val(&xt0_lo) == Ordering::Less
        || x1_rng.hi.cmp_val(&xt0_hi) == Ordering::Greater
        || x2_rng.lo.cmp_val(&xt1_lo) == Ordering::Less
        || x2_rng.hi.cmp_val(&xt1_hi) == Ordering::Greater
    {
        return Ok(None);
    }

    let Some((pa_tm, Some(ga2_tm), eps_a)) = lift_monge_curve_to_surface_taylor8_bf(
        a,
        span_a,
        hat_uv_a,
        seed_a,
        origin_bf,
        e1_bf,
        e2_bf,
        Some(n_chart_bf),
        x1_poly,
        x2_poly,
        x_target,
        rp,
    )?
    else {
        return Ok(None);
    };
    let Some((pb_tm, Some(gb2_tm), eps_b)) = lift_monge_curve_to_surface_taylor8_bf(
        b,
        span_b,
        hat_uv_b,
        seed_b,
        origin_bf,
        e1_bf,
        e2_bf,
        Some(n_chart_bf),
        x1_poly,
        x2_poly,
        x_target,
        rp,
    )?
    else {
        return Ok(None);
    };

    let n_iv = n_chart_bf.map(BfIv::point);
    let diff = [
        pa_tm[0].sub(pb_tm[0]),
        pa_tm[1].sub(pb_tm[1]),
        pa_tm[2].sub(pb_tm[2]),
    ];
    let raw_tm = diff[0]
        .scale_iv(n_iv[0])
        .add(diff[1].scale_iv(n_iv[1]))
        .add(diff[2].scale_iv(n_iv[2]));
    let lip_a = Bf::from_f64(stats_a.slope)?.mul_dir(eps_a, RoundDir::Up);
    let lip_b = Bf::from_f64(stats_b.slope)?.mul_dir(eps_b, RoundDir::Up);
    let lip = lip_a.add_dir(lip_b, RoundDir::Up);
    let h_iv = raw_tm.tight_range(rp).add(BfIv {
        lo: lip.neg(),
        hi: lip,
    });

    let curv_a = stats_a.hess[0][1]
        .abs_max()
        .max(stats_a.hess[1][0].abs_max())
        .max(stats_a.hess[1][1].abs_max())
        .next_up();
    let curv_b = stats_b.hess[0][1]
        .abs_max()
        .max(stats_b.hess[1][0].abs_max())
        .max(stats_b.hess[1][1].abs_max())
        .next_up();
    if !curv_a.is_finite() || !curv_b.is_finite() {
        return Ok(None);
    }
    let lip_ga = Bf::from_f64(curv_a)?.mul_dir(eps_a, RoundDir::Up);
    let lip_gb = Bf::from_f64(curv_b)?.mul_dir(eps_b, RoundDir::Up);
    let lip_g = lip_ga.add_dir(lip_gb, RoundDir::Up);
    let g2_abs_max = ga2_tm
        .sub(gb2_tm)
        .tight_range(rp)
        .abs_max()
        .add_dir(lip_g, RoundDir::Up);
    Ok(Some((h_iv, g2_abs_max)))
}

/// Evaluate exact Monge height `h(X(s)) = z_A(X(s)) - z_B(X(s))` over `s in [-h, +h]`
/// for any exact Monge polynomial curve `X(s) = (x1_poly(s), x2_poly(s))` inside `x_target`,
/// using symmetric degree-7 `Taylor8Bf` lifting onto `S_A` and `S_B` + Lipschitz MVT bounds!
#[allow(clippy::too_many_arguments)]
fn eval_exact_monge_height_on_xy_curve_bf(
    a: &Surface,
    span_a: [usize; 2],
    hat_uv_a: [[f64; 2]; 2],
    seed_a: [Bf; 2],
    slope_a: f64,
    b: &Surface,
    span_b: [usize; 2],
    hat_uv_b: [[f64; 2]; 2],
    seed_b: [Bf; 2],
    slope_b: f64,
    origin_bf: [Bf; 3],
    e1_bf: [Bf; 3],
    e2_bf: [Bf; 3],
    n_chart_bf: [Bf; 3],
    x1_poly: &[Bf; 8],
    x2_poly: &[Bf; 8],
    x_target: [Iv; 2],
    rp: &SymRadiusPowers,
) -> BfR<Option<BfIv>> {
    let Some((raw_tm, lip)) = eval_exact_monge_height_tm_on_xy_curve_bf(
        a, span_a, hat_uv_a, seed_a, slope_a, b, span_b, hat_uv_b, seed_b, slope_b, origin_bf,
        e1_bf, e2_bf, n_chart_bf, x1_poly, x2_poly, x_target, rp,
    )?
    else {
        return Ok(None);
    };
    Ok(Some(raw_tm.tight_range(rp).add(BfIv {
        lo: lip.neg(),
        hi: lip,
    })))
}

fn open_half_plane_bf(du: BfIv, dv: BfIv) -> Option<i32> {
    if du.lo.sign > 0 {
        Some(0)
    } else if dv.lo.sign > 0 {
        Some(1)
    } else if du.hi.sign < 0 {
        Some(2)
    } else if dv.hi.sign < 0 {
        Some(3)
    } else {
        None
    }
}

/// Trace a sub-ULP closed penetration micro-ellipse in 192-bit `Bf` around `(p_star_bf, signed_height_bf)`
/// and certify global single-loop completeness on an enclosing convex Monge bowl box `bowl_box`!
#[allow(clippy::too_many_arguments)]
pub(super) fn trace_and_certify_sub_ulp_micro_ellipse_bf(
    a: &Surface,
    b: &Surface,
    cell_pair: [KnotCellId; 2],
    cell_bounds: [[f64; 2]; 4],
    p_star_bf: [Bf; 4],
    signed_height_bf: Bf,
    info: &RelativeHessianInfo,
    char_len: f64,
    curve_tol_mm: f64,
) -> IvR<Option<(RawTracedSupportBranch, [[f64; 2]; 4], f64)>> {
    let Some(span_a) = find_owning_span(a.axes().0, cell_bounds[0])
        .zip(find_owning_span(a.axes().1, cell_bounds[1]))
        .map(|(u, v)| [u, v])
    else {
        return Ok(None);
    };
    let Some(span_b) = find_owning_span(b.axes().0, cell_bounds[2])
        .zip(find_owning_span(b.axes().1, cell_bounds[3]))
        .map(|(u, v)| [u, v])
    else {
        return Ok(None);
    };

    let [k1, k2] = info.eigenvalues;
    let dn = signed_height_bf.to_f64_nearest();
    if !dn.is_finite() || dn == 0.0 || k1 * k2 <= 0.0 || dn * k1 >= 0.0 {
        return Ok(None);
    }
    let r1 = (-2.0 * dn / k1).sqrt();
    let r2 = (-2.0 * dn / k2).sqrt();
    if !r1.is_finite() || !r2.is_finite() || r1 <= 0.0 || r2 <= 0.0 {
        return Ok(None);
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
    let p_star_f = p_star_bf.map(Bf::to_f64_nearest);
    for k in 0..4 {
        let reach = 2.0 * (dq1[k].abs() + dq2[k].abs());
        if reach <= 0.0
            || p_star_f[k] - reach <= cell_bounds[k][0]
            || p_star_f[k] + reach >= cell_bounds[k][1]
        {
            return Ok(None);
        }
    }

    let domains = [
        a.axes().0.domain(),
        a.axes().1.domain(),
        b.axes().0.domain(),
        b.axes().1.domain(),
    ];
    let widths = domains.map(|r| r[1] - r[0]);
    let domains_bf: [[Bf; 2]; 4] = [
        [Bf::from_f64(domains[0][0])?, Bf::from_f64(domains[0][1])?],
        [Bf::from_f64(domains[1][0])?, Bf::from_f64(domains[1][1])?],
        [Bf::from_f64(domains[2][0])?, Bf::from_f64(domains[2][1])?],
        [Bf::from_f64(domains[3][0])?, Bf::from_f64(domains[3][1])?],
    ];
    let widths_bf: [Bf; 4] = [
        Bf::from_f64(widths[0])?,
        Bf::from_f64(widths[1])?,
        Bf::from_f64(widths[2])?,
        Bf::from_f64(widths[3])?,
    ];
    let cell_bounds_bf: [[Bf; 2]; 4] = [
        [
            Bf::from_f64(cell_bounds[0][0])?,
            Bf::from_f64(cell_bounds[0][1])?,
        ],
        [
            Bf::from_f64(cell_bounds[1][0])?,
            Bf::from_f64(cell_bounds[1][1])?,
        ],
        [
            Bf::from_f64(cell_bounds[2][0])?,
            Bf::from_f64(cell_bounds[2][1])?,
        ],
        [
            Bf::from_f64(cell_bounds[3][0])?,
            Bf::from_f64(cell_bounds[3][1])?,
        ],
    ];
    let center_norm_bf: [Bf; 4] = [
        p_star_bf[0]
            .sub_nearest(domains_bf[0][0])
            .div_nearest(widths_bf[0])?,
        p_star_bf[1]
            .sub_nearest(domains_bf[1][0])
            .div_nearest(widths_bf[1])?,
        p_star_bf[2]
            .sub_nearest(domains_bf[2][0])
            .div_nearest(widths_bf[2])?,
        p_star_bf[3]
            .sub_nearest(domains_bf[3][0])
            .div_nearest(widths_bf[3])?,
    ];

    let dot4 =
        |u: [f64; 4], v: [f64; 4]| -> f64 { u[0] * v[0] + u[1] * v[1] + u[2] * v[2] + u[3] * v[3] };
    let unit4 = |u: [f64; 4]| -> Option<[f64; 4]> {
        let l = dot4(u, u).sqrt();
        (l.is_finite() && l > 0.0).then(|| u.map(|x| x / l))
    };
    let v1_norm: [f64; 4] = std::array::from_fn(|i| dq1[i] / widths[i]);
    let v2_norm: [f64; 4] = std::array::from_fn(|i| dq2[i] / widths[i]);
    let Some(eu) = unit4(v1_norm) else {
        return Ok(None);
    };
    let proj = dot4(v2_norm, eu);
    let Some(ev) = unit4(std::array::from_fn(|i| v2_norm[i] - proj * eu[i])) else {
        return Ok(None);
    };

    let n_stations = 24usize;
    let mut pts_bf: Vec<[Bf; 4]> = Vec::with_capacity(n_stations);
    for m in 0..n_stations {
        let theta = 2.0 * std::f64::consts::PI * (m as f64) / (n_stations as f64);
        let (s, c) = theta.sin_cos();
        let mut guess_bf = [Bf::ZERO; 4];
        for i in 0..4 {
            let off = Bf::from_f64(c * dq1[i] + s * dq2[i])?;
            guess_bf[i] = p_star_bf[i].add_nearest(off);
        }
        let Some(rad_norm) = unit4(std::array::from_fn(|i| c * v1_norm[i] + s * v2_norm[i])) else {
            return Ok(None);
        };
        let Some(normal_f) = unit4(std::array::from_fn(|i| -s * eu[i] + c * ev[i])) else {
            return Ok(None);
        };
        let normal_bf = [
            Bf::from_f64(normal_f[0])?,
            Bf::from_f64(normal_f[1])?,
            Bf::from_f64(normal_f[2])?,
            Bf::from_f64(normal_f[3])?,
        ];
        let Some(solved_bf) = correct_transverse_hyperplane_bf(
            a,
            span_a,
            b,
            span_b,
            domains_bf,
            widths_bf,
            cell_bounds_bf,
            guess_bf,
            center_norm_bf,
            normal_bf,
            None,
            None,
        ) else {
            return Ok(None);
        };
        let delta_f: [f64; 4] = std::array::from_fn(|i| {
            solved_bf[i]
                .sub_nearest(p_star_bf[i])
                .div_nearest(widths_bf[i])
                .unwrap_or(Bf::ZERO)
                .to_f64_nearest()
        });
        if dot4(delta_f, rad_norm) <= 0.0 {
            return Ok(None);
        }
        pts_bf.push(solved_bf);
    }

    let mut tangents: Vec<[f64; 4]> = Vec::with_capacity(n_stations);
    let mut min_ang = 90.0_f64;
    for m in 0..n_stations {
        let prev = pts_bf[(m + n_stations - 1) % n_stations];
        let next = pts_bf[(m + 1) % n_stations];
        let prefer: [f64; 4] = std::array::from_fn(|i| {
            next[i]
                .sub_nearest(prev[i])
                .div_nearest(widths_bf[i])
                .unwrap_or(Bf::ZERO)
                .to_f64_nearest()
        });
        let Some((tm, _, ang)) =
            transverse_tangent_norm4_bf(a, span_a, b, span_b, widths_bf, pts_bf[m], prefer)
        else {
            return Ok(None);
        };
        min_ang = min_ang.min(ang);
        tangents.push(tm);
    }

    let mut segments = Vec::with_capacity(n_stations);
    let mut cursor = 0.0_f64;
    for m in 0..n_stations {
        let next_m = (m + 1) % n_stations;
        if build_certified_hermite_span_bf(
            a,
            span_a,
            b,
            span_b,
            domains,
            domains_bf,
            widths_bf,
            cell_bounds,
            cell_bounds_bf,
            (pts_bf[m], tangents[m]),
            (pts_bf[next_m], tangents[next_m]),
            &mut cursor,
            curve_tol_mm,
            0,
            &mut segments,
        )
        .is_err()
        {
            return Ok(None);
        }
    }
    if segments.is_empty() || segments.len() > 256 {
        return Ok(None);
    }

    // Certify global single-loop completeness on an enclosing convex Monge bowl box `bowl_box`!
    let mut loop_hull = [[f64::INFINITY, f64::NEG_INFINITY]; 4];
    let mut max_lift_mm = 0.0_f64;
    for seg in &segments {
        let h = exact_pole_4d_box(seg);
        for k in 0..4 {
            loop_hull[k][0] = loop_hull[k][0].min(h[k][0]);
            loop_hull[k][1] = loop_hull[k][1].max(h[k][1]);
        }
        max_lift_mm = max_lift_mm.max(seg.evidence.lift_gap_bound_mm);
    }

    let v0 = info.eigenvectors_2d[0];
    let n0 = info.normal_a;
    let Some(e1) = unit_f64([
        v0[0] * info.e1[0] + v0[1] * info.e2[0],
        v0[0] * info.e1[1] + v0[1] * info.e2[1],
        v0[0] * info.e1[2] + v0[1] * info.e2[2],
    ]) else {
        return Ok(None);
    };
    let Some(e2) = unit_f64(cross(n0, e1)) else {
        return Ok(None);
    };
    let (e1_bf, e2_bf, n_chart_bf) = exact_chart_normal_bf(e1, e2)?;
    let origin = info.xyz_a;
    let origin_bf = point_to_bf3(origin)?;
    let cell_scale = cell_bounds.map(|r| r[1] - r[0]);

    for &r_frac in &[0.012, 0.006, 0.003, 0.0015, 7e-4, 3e-4] {
        let bowl_box: [[f64; 2]; 4] = std::array::from_fn(|k| {
            let need = (p_star_f[k] - loop_hull[k][0]).max(loop_hull[k][1] - p_star_f[k]);
            let hw = (r_frac * cell_scale[k]).max(2.5 * need);
            [
                (p_star_f[k] - hw).max(cell_bounds[k][0]),
                (p_star_f[k] + hw).min(cell_bounds[k][1]),
            ]
        });
        if (0..4).any(|k| !(bowl_box[k][0] < loop_hull[k][0] && loop_hull[k][1] < bowl_box[k][1])) {
            continue;
        }

        let x_target = monge_xy_hull_of_box4(
            a,
            span_a,
            [bowl_box[0], bowl_box[1]],
            b,
            span_b,
            [bowl_box[2], bowl_box[3]],
            origin,
            e1,
            e2,
        )?;
        let Some(hat_a) = build_monge_hat_uv(
            a,
            span_a,
            [cell_bounds[0], cell_bounds[1]],
            [bowl_box[0], bowl_box[1]],
            [p_star_f[0], p_star_f[1]],
            origin,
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
            [bowl_box[2], bowl_box[3]],
            [p_star_f[2], p_star_f[3]],
            origin,
            x_target,
            e1,
            e2,
        )?
        else {
            continue;
        };
        let Some(stats_a) = verify_exact_chart_monge_stats_iv(
            a,
            span_a,
            hat_a,
            [p_star_f[0], p_star_f[1]],
            origin,
            x_target,
            e1,
            e2,
        )?
        else {
            continue;
        };
        let Some(stats_b) = verify_exact_chart_monge_stats_iv(
            b,
            span_b,
            hat_b,
            [p_star_f[2], p_star_f[3]],
            origin,
            x_target,
            e1,
            e2,
        )?
        else {
            continue;
        };

        let h11 = stats_a.hess[0][0].sub(stats_b.hess[0][0])?;
        let h22 = stats_a.hess[1][1].sub(stats_b.hess[1][1])?;
        let h12 = stats_a.hess[0][1]
            .sub(stats_b.hess[0][1])?
            .hull(stats_a.hess[1][0].sub(stats_b.hess[1][0])?);
        let det_hat = h11.mul(h22)?.sub(h12.square()?)?;
        if det_hat.lo <= 0.0 {
            continue;
        }
        let sigma: i8 = if h11.lo > 0.0 && h22.lo > 0.0 {
            1
        } else if h11.hi < 0.0 && h22.hi < 0.0 {
            -1
        } else {
            continue;
        };

        let Some((p_ref_bf, b192, h_star_192)) = refine_and_certify_stationary_height_192(
            a, span_a, b, span_b, bowl_box, p_star_f, e1, e2, char_len,
        )?
        else {
            continue;
        };
        let trough_ok = if sigma > 0 {
            h_star_192.hi.sign < 0
        } else {
            h_star_192.lo.sign > 0
        };
        if !trough_ok {
            continue;
        }

        // Enclose `x* = pi(S_A(B_{192,A}))` in 192-bit `BfIv`:
        let ja_b192 = eval_surface_box_jets_bf(a, span_a, [b192[0], b192[1]], 0)?;
        let da_star = sub3_bf_iv(ja_b192.point, origin_bf.map(BfIv::point));
        let x_star = [
            dot3_bf_iv(e1_bf.map(BfIv::point), da_star),
            dot3_bf_iv(e2_bf.map(BfIv::point), da_star),
        ];

        // Verify 2-Barrier Concentric Annulus in Monge `(x1, x2)` space around `x_star.mid()`:
        // For every segment of `segments` (`u in [0, 1]` split into 2 halves `[0, 0.5]` and `[0.5, 1]`):
        // Construct continuous closed Monge curve `X_gamma` from exact cubic polynomial approximation
        // of `pi(S_A(gamma_A))`, scale radially around `x_c = x_star.mid()` by `1 - delta` (inner)
        // and `1 + delta` (outer), verify continuous half-plane winding `|W| == 1` around ALL of `x_star`
        // AND `sigma * h(X_in) < 0` and `sigma * h(X_out) > 0`!
        let x_c = [x_star[0].mid(), x_star[1].mid()];
        let x_star_rad = [
            x_star[0].sub(BfIv::point(x_c[0])),
            x_star[1].sub(BfIv::point(x_c[1])),
        ];

        // Map each `seg.a` endpoint and tangent into exact Monge `(x1, x2)` cubic Hermite loop
        // so `X_in` and `X_out` are bit-identically closed continuous piecewise-cubic loops in `R^2`!
        let mut monge_nodes: Vec<([Bf; 2], [Bf; 2])> = Vec::with_capacity(segments.len());
        let mut nodes_ok = true;
        for seg in &segments {
            let pa = seg.a.poles();
            let u0 = Bf::from_f64(pa[0][0])?;
            let v0_p = Bf::from_f64(pa[0][1])?;
            let du_b = Bf::from_i64(3).mul_nearest(Bf::from_f64(pa[1][0])?.sub_nearest(u0));
            let dv_b = Bf::from_i64(3).mul_nearest(Bf::from_f64(pa[1][1])?.sub_nearest(v0_p));
            let Ok(ja_n) = eval_surface_point_jets_bf(a, span_a, [u0, v0_p], 1) else {
                nodes_ok = false;
                break;
            };
            let rel = sub3_bf(ja_n.point, origin_bf);
            let xy = [dot3_bf(e1_bf, rel), dot3_bf(e2_bf, rel)];
            let d_xyz = add3_bf(scale3_bf(ja_n.du, du_b), scale3_bf(ja_n.dv, dv_b));
            let dxy = [dot3_bf(e1_bf, d_xyz), dot3_bf(e2_bf, d_xyz)];
            monge_nodes.push((xy, dxy));
        }
        if !nodes_ok || monge_nodes.len() != segments.len() {
            continue;
        }

        let delta_f = 0.08_f64;
        let fac_in = Bf::from_f64(1.0 - delta_f)?;
        let fac_out = Bf::from_f64(1.0 + delta_f)?;
        let three = Bf::from_i64(3);
        let rp_half = SymRadiusPowers::new(Bf::from_f64(0.25)?)?;
        let mut hp_in: Vec<i32> = Vec::with_capacity(segments.len() * 2);
        let mut hp_out: Vec<i32> = Vec::with_capacity(segments.len() * 2);
        let mut annulus_ok = true;
        let mut max_xy_rad = 0.0_f64;

        for (idx, seg) in segments.iter().enumerate() {
            let next_idx = (idx + 1) % segments.len();
            let (p_l, d_l) = monge_nodes[idx];
            let (p_r, d_r) = monge_nodes[next_idx];
            let bez_x1: [Bf; 4] = [
                p_l[0],
                p_l[0].add_nearest(d_l[0].div_nearest(three)?),
                p_r[0].sub_nearest(d_r[0].div_nearest(three)?),
                p_r[0],
            ];
            let bez_x2: [Bf; 4] = [
                p_l[1],
                p_l[1].add_nearest(d_l[1].div_nearest(three)?),
                p_r[1].sub_nearest(d_r[1].div_nearest(three)?),
                p_r[1],
            ];
            for k in 0..4 {
                let rx = bez_x1[k].sub_nearest(x_c[0]).abs().to_f64_up();
                let ry = bez_x2[k].sub_nearest(x_c[1]).abs().to_f64_up();
                max_xy_rad = max_xy_rad.max(rx.hypot(ry));
            }
            // Power basis of `X_base(tau) - x_c` for `tau in [0, 1]`:
            let to_pow_rel = |bz: [Bf; 4], c: Bf| -> [Bf; 4] {
                let q0 = bz[0].sub_nearest(c);
                let q1 = bz[1].sub_nearest(c);
                let q2 = bz[2].sub_nearest(c);
                let q3 = bz[3].sub_nearest(c);
                [
                    q0,
                    three.mul_nearest(q1.sub_nearest(q0)),
                    three.mul_nearest(q2.sub_nearest(q1.scale_pow2(1)).add_nearest(q0)),
                    q3.sub_nearest(three.mul_nearest(q2))
                        .add_nearest(three.mul_nearest(q1))
                        .sub_nearest(q0),
                ]
            };
            let rel1 = to_pow_rel(bez_x1, x_c[0]);
            let rel2 = to_pow_rel(bez_x2, x_c[1]);

            let pa = seg.a.poles();
            let pb = seg.b.poles();
            for &u_mid_f in &[0.25_f64, 0.75_f64] {
                let u_mid = Bf::from_f64(u_mid_f)?;
                let um2 = u_mid.mul_nearest(u_mid);
                let um3 = um2.mul_nearest(u_mid);
                let recenter = |a_p: [Bf; 4]| -> [Bf; 4] {
                    [
                        a_p[0]
                            .add_nearest(a_p[1].mul_nearest(u_mid))
                            .add_nearest(a_p[2].mul_nearest(um2))
                            .add_nearest(a_p[3].mul_nearest(um3)),
                        a_p[1]
                            .add_nearest(a_p[2].scale_pow2(1).mul_nearest(u_mid))
                            .add_nearest(three.mul_nearest(a_p[3]).mul_nearest(um2)),
                        a_p[2].add_nearest(three.mul_nearest(a_p[3]).mul_nearest(u_mid)),
                        a_p[3],
                    ]
                };
                let r1_c = recenter(rel1);
                let r2_c = recenter(rel2);

                let seed_a = [
                    Bf::from_f64(0.5 * (pa[0][0] + pa[3][0]))?,
                    Bf::from_f64(0.5 * (pa[0][1] + pa[3][1]))?,
                ];
                let seed_b = [
                    Bf::from_f64(0.5 * (pb[0][0] + pb[3][0]))?,
                    Bf::from_f64(0.5 * (pb[0][1] + pb[3][1]))?,
                ];

                for (is_outer, fac) in [(false, fac_in), (true, fac_out)] {
                    let mut x1_p = [Bf::ZERO; 8];
                    let mut x2_p = [Bf::ZERO; 8];
                    x1_p[0] = x_c[0].add_nearest(fac.mul_nearest(r1_c[0]));
                    x2_p[0] = x_c[1].add_nearest(fac.mul_nearest(r2_c[0]));
                    for m in 1..4 {
                        x1_p[m] = fac.mul_nearest(r1_c[m]);
                        x2_p[m] = fac.mul_nearest(r2_c[m]);
                    }
                    let Some(h_iv) = eval_exact_monge_height_on_xy_curve_bf(
                        a,
                        span_a,
                        hat_a,
                        seed_a,
                        stats_a.slope,
                        b,
                        span_b,
                        hat_b,
                        seed_b,
                        stats_b.slope,
                        origin_bf,
                        e1_bf,
                        e2_bf,
                        n_chart_bf,
                        &x1_p,
                        &x2_p,
                        x_target,
                        &rp_half,
                    )?
                    else {
                        annulus_ok = false;
                        break;
                    };
                    let sign_ok = if !is_outer {
                        if sigma > 0 {
                            h_iv.hi.sign < 0
                        } else {
                            h_iv.lo.sign > 0
                        }
                    } else if sigma > 0 {
                        h_iv.lo.sign > 0
                    } else {
                        h_iv.hi.sign < 0
                    };
                    if !sign_ok {
                        annulus_ok = false;
                        break;
                    }
                    // Open half-plane enclosure around the ENTIRE `x_star` box:
                    let dx_iv = Taylor8Bf::from_poly_bf(&x1_p)
                        .tight_range(&rp_half)
                        .sub(x_star[0]);
                    let dy_iv = Taylor8Bf::from_poly_bf(&x2_p)
                        .tight_range(&rp_half)
                        .sub(x_star[1]);
                    let _ = x_star_rad;
                    let Some(hp) = open_half_plane_bf(dx_iv, dy_iv) else {
                        annulus_ok = false;
                        break;
                    };
                    if is_outer {
                        hp_out.push(hp);
                    } else {
                        hp_in.push(hp);
                    }
                }
                if !annulus_ok {
                    break;
                }
            }
            if !annulus_ok {
                break;
            }
        }
        if !annulus_ok {
            continue;
        }

        let winding_4 = |hps: &[i32]| -> Option<i32> {
            if hps.is_empty() {
                return None;
            }
            let mut sum = 0i32;
            for i in 0..hps.len() {
                let d = (hps[(i + 1) % hps.len()] - hps[i]).rem_euclid(4);
                let step = match d {
                    0 => 0,
                    1 => 1,
                    3 => -1,
                    _ => return None, // Antipodal jump -> indeterminate
                };
                sum += step;
            }
            Some(sum)
        };
        if winding_4(&hp_in).map(i32::abs) != Some(4) || winding_4(&hp_out).map(i32::abs) != Some(4)
        {
            continue;
        }

        let _ = p_ref_bf;
        let xy_tube = (2.5 * delta_f * max_xy_rad + 2.0 * max_lift_mm).next_up();
        let uv_tube = (xy_tube * stats_a.jb_inv_norm.max(stats_b.jb_inv_norm)).next_up();
        let min_dom_w = widths.into_iter().fold(f64::INFINITY, f64::min).max(1e-12);
        let eta_norm = (uv_tube / min_dom_w).next_up();
        if !eta_norm.is_finite() {
            continue;
        }

        return Ok(Some((
            RawTracedSupportBranch {
                segments,
                closed: true,
                knot_events: Vec::new(),
                cells: vec![cell_pair],
                min_crossing_angle_deg: min_ang,
                branch_point_ends: [None, None],
            },
            bowl_box,
            eta_norm,
        )));
    }
    Ok(None)
}

#[derive(Clone)]
struct SubUlpStation {
    p_bf: [Bf; 4],
    t_norm: [f64; 4],
    t_xyz: Point,
    ang_deg: f64,
    cells: [KnotCellId; 2],
    cell_bounds: [[f64; 2]; 4],
    span_a: [usize; 2],
    span_b: [usize; 2],
    knot_event_after: Option<KnotEvent>,
}

/// Continue one end of a 192-bit transverse intersection curve outward across multi-span
/// interior knots to an outer domain boundary, starting from `(start_p_bf, start_t_norm)`.
#[allow(clippy::too_many_arguments)]
fn march_transverse_end_bf(
    a: &Surface,
    b: &Surface,
    domains: [[f64; 2]; 4],
    domains_bf: [[Bf; 2]; 4],
    widths_bf: [Bf; 4],
    all_spans: &[Vec<[f64; 2]>; 4],
    u_spans_a: &[usize],
    v_spans_a: &[usize],
    u_spans_b: &[usize],
    v_spans_b: &[usize],
    start_p_bf: [Bf; 4],
    start_t_norm: [f64; 4],
    max_step: f64,
    min_step: f64,
    max_legs: usize,
    close_target: Option<&SubUlpStation>,
) -> Option<(Vec<SubUlpStation>, bool)> {
    let axes = [a.axes().0, a.axes().1, b.axes().0, b.axes().1];
    let widths = domains.map(|r| r[1] - r[0]);
    let start_f = start_p_bf.map(Bf::to_f64_nearest);
    let dir_native: [f64; 4] = std::array::from_fn(|i| start_t_norm[i] * widths[i]);
    let (mut cur_cells, mut cell_bounds) = locate_owning_cell(start_f, dir_native, all_spans)?;
    let mut span_a = [u_spans_a[cur_cells[0].u], v_spans_a[cur_cells[0].v]];
    let mut span_b = [u_spans_b[cur_cells[1].u], v_spans_b[cur_cells[1].v]];

    let mut cur_p = start_p_bf;
    let mut cur_t = start_t_norm;
    let (_, init_xyz_t, init_ang) =
        transverse_tangent_norm4_bf(a, span_a, b, span_b, widths_bf, cur_p, cur_t)?;

    let mut out = vec![SubUlpStation {
        p_bf: cur_p,
        t_norm: cur_t,
        t_xyz: init_xyz_t,
        ang_deg: init_ang,
        cells: cur_cells,
        cell_bounds,
        span_a,
        span_b,
        knot_event_after: None,
    }];

    for _leg in 0..max_legs {
        let cell_bounds_bf: [[Bf; 2]; 4] = [
            [
                Bf::from_f64(cell_bounds[0][0]).ok()?,
                Bf::from_f64(cell_bounds[0][1]).ok()?,
            ],
            [
                Bf::from_f64(cell_bounds[1][0]).ok()?,
                Bf::from_f64(cell_bounds[1][1]).ok()?,
            ],
            [
                Bf::from_f64(cell_bounds[2][0]).ok()?,
                Bf::from_f64(cell_bounds[2][1]).ok()?,
            ],
            [
                Bf::from_f64(cell_bounds[3][0]).ok()?,
                Bf::from_f64(cell_bounds[3][1]).ok()?,
            ],
        ];
        let mut h = max_step;
        let (exit_axes, prev_xyz_t): (Vec<usize>, Point) = loop {
            if out.len() > 1024 {
                return None;
            }
            let cur_p_f = cur_p.map(Bf::to_f64_nearest);
            if let Some(target) = close_target {
                if out.len() >= 3 && cur_cells == target.cells {
                    let tgt_f = target.p_bf.map(Bf::to_f64_nearest);
                    let dv: [f64; 4] = std::array::from_fn(|k| (tgt_f[k] - cur_p_f[k]) / widths[k]);
                    let dist =
                        (dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2] + dv[3] * dv[3]).sqrt();
                    let forward: f64 = dv.into_iter().zip(cur_t).map(|(x, y)| x * y).sum();
                    let align: f64 = cur_t
                        .into_iter()
                        .zip(target.t_norm)
                        .map(|(x, y)| x * y)
                        .sum();
                    if dist <= 1.35 * h && forward > 0.0 && align >= 0.7 {
                        out.push(target.clone());
                        return Some((out, true));
                    }
                }
            }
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
                let d_step = (wall - cur_p_f[k]) / vel;
                if d_step > 1e-13
                    && d_step <= 1.25 * h
                    && hit_wall.is_none_or(|(_, _, best_d)| d_step < best_d)
                {
                    hit_wall = Some((k, wall, d_step));
                }
            }
            if let Some((ax, wall, d_step)) = hit_wall {
                let wall_bf = Bf::from_f64(wall).ok()?;
                let mut guess: [Bf; 4] = std::array::from_fn(|k| {
                    let step_k = Bf::from_f64(d_step * cur_t[k] * widths[k]).unwrap_or(Bf::ZERO);
                    cur_p[k]
                        .add_nearest(step_k)
                        .max_val(cell_bounds_bf[k][0])
                        .min_val(cell_bounds_bf[k][1])
                });
                guess[ax] = wall_bf;
                let cur_t_bf = [
                    Bf::from_f64(cur_t[0]).ok()?,
                    Bf::from_f64(cur_t[1]).ok()?,
                    Bf::from_f64(cur_t[2]).ok()?,
                    Bf::from_f64(cur_t[3]).ok()?,
                ];
                if let Some(end_p) = correct_transverse_hyperplane_bf(
                    a,
                    span_a,
                    b,
                    span_b,
                    domains_bf,
                    widths_bf,
                    cell_bounds_bf,
                    guess,
                    [Bf::ZERO; 4],
                    cur_t_bf,
                    Some((ax, wall_bf)),
                    None,
                ) {
                    if let Some((end_t, end_xyz, ang)) =
                        transverse_tangent_norm4_bf(a, span_a, b, span_b, widths_bf, end_p, cur_t)
                    {
                        let mut touched = vec![ax];
                        for other in 0..4 {
                            if other != ax
                                && (end_p[other] == cell_bounds_bf[other][0]
                                    || end_p[other] == cell_bounds_bf[other][1])
                            {
                                touched.push(other);
                            }
                        }
                        out.push(SubUlpStation {
                            p_bf: end_p,
                            t_norm: end_t,
                            t_xyz: end_xyz,
                            ang_deg: ang,
                            cells: cur_cells,
                            cell_bounds,
                            span_a,
                            span_b,
                            knot_event_after: None,
                        });
                        cur_p = end_p;
                        cur_t = end_t;
                        break (touched, end_xyz);
                    }
                }
            }

            let mut step_ok = None;
            loop {
                let pred: [Bf; 4] = std::array::from_fn(|k| {
                    cur_p[k].add_nearest(Bf::from_f64(h * cur_t[k] * widths[k]).unwrap_or(Bf::ZERO))
                });
                let inside = (0..4).all(|k| {
                    pred[k].cmp_val(&cell_bounds_bf[k][0]) == Ordering::Greater
                        && pred[k].cmp_val(&cell_bounds_bf[k][1]) == Ordering::Less
                });
                if inside {
                    let pred_norm: [Bf; 4] = [
                        pred[0]
                            .sub_nearest(domains_bf[0][0])
                            .div_nearest(widths_bf[0])
                            .ok()?,
                        pred[1]
                            .sub_nearest(domains_bf[1][0])
                            .div_nearest(widths_bf[1])
                            .ok()?,
                        pred[2]
                            .sub_nearest(domains_bf[2][0])
                            .div_nearest(widths_bf[2])
                            .ok()?,
                        pred[3]
                            .sub_nearest(domains_bf[3][0])
                            .div_nearest(widths_bf[3])
                            .ok()?,
                    ];
                    let cur_t_bf = [
                        Bf::from_f64(cur_t[0]).ok()?,
                        Bf::from_f64(cur_t[1]).ok()?,
                        Bf::from_f64(cur_t[2]).ok()?,
                        Bf::from_f64(cur_t[3]).ok()?,
                    ];
                    if let Some(next_p) = correct_transverse_hyperplane_bf(
                        a,
                        span_a,
                        b,
                        span_b,
                        domains_bf,
                        widths_bf,
                        cell_bounds_bf,
                        pred,
                        pred_norm,
                        cur_t_bf,
                        None,
                        None,
                    ) {
                        let strict_in = (0..4).all(|k| {
                            next_p[k].cmp_val(&cell_bounds_bf[k][0]) == Ordering::Greater
                                && next_p[k].cmp_val(&cell_bounds_bf[k][1]) == Ordering::Less
                        });
                        if strict_in {
                            if let Some((next_t, next_xyz, ang)) = transverse_tangent_norm4_bf(
                                a, span_a, b, span_b, widths_bf, next_p, cur_t,
                            ) {
                                let align: f64 =
                                    cur_t.into_iter().zip(next_t).map(|(x, y)| x * y).sum();
                                if align >= 0.8 {
                                    step_ok = Some((next_p, next_t, next_xyz, ang));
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
            let (next_p, next_t, next_xyz, ang) = step_ok?;
            out.push(SubUlpStation {
                p_bf: next_p,
                t_norm: next_t,
                t_xyz: next_xyz,
                ang_deg: ang,
                cells: cur_cells,
                cell_bounds,
                span_a,
                span_b,
                knot_event_after: None,
            });
            cur_p = next_p;
            cur_t = next_t;
            h = (1.25 * h).min(max_step);
        };

        if exit_axes
            .iter()
            .any(|&ax| cur_p[ax] == domains_bf[ax][0] || cur_p[ax] == domains_bf[ax][1])
        {
            return Some((out, false));
        }

        let mut cell_idx = [
            cur_cells[0].u,
            cur_cells[0].v,
            cur_cells[1].u,
            cur_cells[1].v,
        ];
        let mut crossed = [false; 4];
        for &ax in &exit_axes {
            crossed[ax] = true;
            let hi_bf = Bf::from_f64(cell_bounds[ax][1]).ok()?;
            if cur_p[ax] == hi_bf {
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
        span_a = [u_spans_a[cur_cells[0].u], v_spans_a[cur_cells[0].v]];
        span_b = [u_spans_b[cur_cells[1].u], v_spans_b[cur_cells[1].v]];
        let (next_t, next_xyz_t, next_ang) =
            transverse_tangent_norm4_bf(a, span_a, b, span_b, widths_bf, cur_p, cur_t)?;
        let diff_t: [f64; 4] = std::array::from_fn(|k| next_t[k] - cur_t[k]);
        let rel_gap = (diff_t[0] * diff_t[0]
            + diff_t[1] * diff_t[1]
            + diff_t[2] * diff_t[2]
            + diff_t[3] * diff_t[3])
            .sqrt();
        let cur_p_f = cur_p.map(Bf::to_f64_nearest);
        let may_crease = (0..4).any(|i| {
            crossed[i]
                && axes[i].knots().iter().filter(|&&t| t == cur_p_f[i]).count() >= axes[i].degree()
        });
        let joint = if rel_gap <= 1e-7 {
            KnotJoint::Smooth
        } else if may_crease {
            KnotJoint::Crease
        } else {
            return None;
        };
        let pa = a.jet_ordered(cur_p_f[0], cur_p_f[1], 0).ok()?[0][0];
        let pb = b.jet_ordered(cur_p_f[2], cur_p_f[3], 0).ok()?[0][0];
        let turn_deg = norm(cross(prev_xyz_t, next_xyz_t))
            .atan2(dot_f64(prev_xyz_t, next_xyz_t))
            .to_degrees();
        if let Some(last_st) = out.last_mut() {
            last_st.knot_event_after = Some(KnotEvent {
                native: cur_p_f,
                crossed,
                joint,
                relative_derivative_gap: rel_gap,
                world_turn_deg: turn_deg,
                world_gap_mm: distance(pa, pb),
                normalized_restart_gap: 0.0,
            });
        }
        out.push(SubUlpStation {
            p_bf: cur_p,
            t_norm: next_t,
            t_xyz: next_xyz_t,
            ang_deg: next_ang,
            cells: cur_cells,
            cell_bounds,
            span_a,
            span_b,
            knot_event_after: None,
        });
        cur_t = next_t;
    }
    None
}

#[allow(clippy::too_many_arguments)]
fn assemble_branch_from_stations_bf(
    a: &Surface,
    b: &Surface,
    domains: [[f64; 2]; 4],
    domains_bf: [[Bf; 2]; 4],
    widths_bf: [Bf; 4],
    ordered: &[SubUlpStation],
    closed: bool,
    curve_tol_mm: f64,
) -> Option<RawTracedSupportBranch> {
    let mut segments = Vec::new();
    let mut knot_events = Vec::new();
    let mut cells = Vec::new();
    let mut cursor = 0.0_f64;
    let mut min_ang = 90.0_f64;

    for w in ordered.windows(2) {
        let (l, r) = (&w[0], &w[1]);
        min_ang = min_ang.min(l.ang_deg).min(r.ang_deg);
        if cells.last() != Some(&l.cells) {
            cells.push(l.cells);
        }
        if let Some(ev) = l.knot_event_after {
            knot_events.push(ev);
            continue;
        }
        let cb_bf: [[Bf; 2]; 4] = [
            [
                Bf::from_f64(l.cell_bounds[0][0]).ok()?,
                Bf::from_f64(l.cell_bounds[0][1]).ok()?,
            ],
            [
                Bf::from_f64(l.cell_bounds[1][0]).ok()?,
                Bf::from_f64(l.cell_bounds[1][1]).ok()?,
            ],
            [
                Bf::from_f64(l.cell_bounds[2][0]).ok()?,
                Bf::from_f64(l.cell_bounds[2][1]).ok()?,
            ],
            [
                Bf::from_f64(l.cell_bounds[3][0]).ok()?,
                Bf::from_f64(l.cell_bounds[3][1]).ok()?,
            ],
        ];
        build_certified_hermite_span_bf(
            a,
            l.span_a,
            b,
            l.span_b,
            domains,
            domains_bf,
            widths_bf,
            l.cell_bounds,
            cb_bf,
            (l.p_bf, l.t_norm),
            (r.p_bf, r.t_norm),
            &mut cursor,
            curve_tol_mm,
            0,
            &mut segments,
        )
        .ok()?;
    }
    (!segments.is_empty()).then_some(RawTracedSupportBranch {
        segments,
        closed,
        knot_events,
        cells,
        min_crossing_angle_deg: min_ang,
        branch_point_ends: [None, None],
    })
}

/// Outward interval enclosure of `x1(s) = (S_A(seg.a(s)) - origin) . e1` at exact `s`.
fn eval_seg_monge_x1_iv(
    a: &Surface,
    span_a: [usize; 2],
    seg: &PairedPcurveSegment,
    s: f64,
    origin: Point,
    e1: Point,
) -> IvR<Iv> {
    let u_iv = eval_paired_coord_iv(seg, s, 0)?;
    let v_iv = eval_paired_coord_iv(seg, s, 1)?;
    let pa = eval_surface_box_jets(a, span_a, [[u_iv.lo, u_iv.hi], [v_iv.lo, v_iv.hi]], 0)?.point;
    let orig = [
        Iv::point(origin[0])?,
        Iv::point(origin[1])?,
        Iv::point(origin[2])?,
    ];
    let e1v = [Iv::point(e1[0])?, Iv::point(e1[1])?, Iv::point(e1[2])?];
    dot3(e1v, sub3(pa, orig)?)
}

fn interpolate_4node_cubic_bf(y_vals: [Bf; 4], h_bf: Bf) -> BfR<Option<[Bf; 4]>> {
    if h_bf.is_zero() {
        return Ok(None);
    }
    let nine_eighths = Bf::from_i64(9).scale_pow2(-3);
    let three_bf = Bf::from_i64(3);
    let e_1 = y_vals[3].add_nearest(y_vals[0]).scale_pow2(-1);
    let e_t = y_vals[2].add_nearest(y_vals[1]).scale_pow2(-1);
    let c2_hat = nine_eighths.mul_nearest(e_1.sub_nearest(e_t));
    let c0_hat = e_1.sub_nearest(c2_hat);

    let o_1 = y_vals[3].sub_nearest(y_vals[0]).scale_pow2(-1);
    let o_t = y_vals[2].sub_nearest(y_vals[1]).scale_pow2(-1);
    let c3_hat = nine_eighths.mul_nearest(o_1.sub_nearest(three_bf.mul_nearest(o_t)));
    let c1_hat = o_1.sub_nearest(c3_hat);

    let h2 = h_bf.mul_nearest(h_bf);
    let h3 = h2.mul_nearest(h_bf);
    if h2.is_zero() || h3.is_zero() {
        return Ok(None);
    }
    Ok(Some([
        c0_hat,
        c1_hat.div_nearest(h_bf)?,
        c2_hat.div_nearest(h2)?,
        c3_hat.div_nearest(h3)?,
    ]))
}

/// Verify that `(segments, closed)` has a contiguous `C^0`-joined in-cell sub-arc spanning
/// `[x1_lo, x1_hi]` and sample its `x2` values at `s_nodes = [-h, -h/3, +h/3, +h]` in 192-bit `Bf`.
#[allow(clippy::too_many_arguments)]
fn span_branch_on_x1_slab_bf(
    a: &Surface,
    span_a: [usize; 2],
    cell_bounds: [[f64; 2]; 4],
    segments: &[PairedPcurveSegment],
    closed: bool,
    pad: [f64; 4],
    origin: Point,
    e1: Point,
    origin_bf: [Bf; 3],
    e1_bf: [Bf; 3],
    e2_bf: [Bf; 3],
    [x1_lo, x1_hi]: [f64; 2],
) -> IvR<Option<([Bf; 4], [Bf; 4], f64, [[f64; 2]; 4])>> {
    let n = segments.len();
    if n == 0 || x1_hi <= x1_lo {
        return Ok(None);
    }
    let mut best_choice: Option<(usize, usize, bool)> = None;
    for start in 0..n {
        if !segment_in_cell(&segments[start], cell_bounds, pad) {
            continue;
        }
        let [d0, _] = segments[start].a.axis().domain();
        let x_start = eval_seg_monge_x1_iv(a, span_a, &segments[start], d0, origin, e1)?;
        let can_inc = x_start.hi <= x1_lo;
        let can_dec = x_start.lo >= x1_hi;
        if !can_inc && !can_dec {
            continue;
        }
        let max_win = if closed { n } else { n - start };
        for win in 1..=max_win {
            if let Some((_, best_win, _)) = best_choice {
                if win >= best_win {
                    break;
                }
            }
            let end = (start + win - 1) % n;
            if !segment_in_cell(&segments[end], cell_bounds, pad) {
                break;
            }
            if win >= 2 {
                let prev = (start + win - 2) % n;
                let joined = (0..4).all(|k| {
                    exact_endpoint_coord(&segments[prev], 1, k)
                        == exact_endpoint_coord(&segments[end], 0, k)
                });
                if !joined {
                    break;
                }
                if win == 2 {
                    // If the second segment's start STILL precedes `[x1_lo, x1_hi]`, then `start`
                    // is redundant (`start + 1` will span `[x1_lo, x1_hi]` with a strictly smaller window)!
                    let [d2_0, _] = segments[end].a.axis().domain();
                    let x_sec = eval_seg_monge_x1_iv(a, span_a, &segments[end], d2_0, origin, e1)?;
                    if (can_inc && x_sec.hi <= x1_lo) && (!can_dec || x_sec.lo >= x1_hi) {
                        break;
                    }
                    if (can_dec && x_sec.lo >= x1_hi) && (!can_inc || x_sec.hi <= x1_lo) {
                        break;
                    }
                }
            }
            let [_, e1_dom] = segments[end].a.axis().domain();
            let x_end = eval_seg_monge_x1_iv(a, span_a, &segments[end], e1_dom, origin, e1)?;
            if can_inc && x_end.lo >= x1_hi {
                best_choice = Some((start, win, true));
                break;
            } else if can_dec && x_end.hi <= x1_lo {
                best_choice = Some((start, win, false));
                break;
            }
        }
    }
    let Some((start_idx, win, inc)) = best_choice else {
        return Ok(None);
    };

    let s_first = &segments[start_idx];
    let [a0, a1] = s_first.a.axis().domain();
    let mut s_lo = a0;
    let mut hi_b = a1;
    for _ in 0..22 {
        let mid = s_lo + 0.5 * (hi_b - s_lo);
        if mid <= s_lo || mid >= hi_b {
            break;
        }
        let xv = eval_seg_monge_x1_iv(a, span_a, s_first, mid, origin, e1)?;
        if (inc && xv.hi <= x1_lo) || (!inc && xv.lo >= x1_hi) {
            s_lo = mid;
        } else {
            hi_b = mid;
        }
    }
    let end_idx = (start_idx + win - 1) % n;
    let s_last = &segments[end_idx];
    let [b0, b1] = s_last.a.axis().domain();
    let mut s_hi = b1;
    let mut lo_b = if win == 1 { s_lo } else { b0 };
    for _ in 0..22 {
        let mid = lo_b + 0.5 * (s_hi - lo_b);
        if mid <= lo_b || mid >= s_hi {
            break;
        }
        let xv = eval_seg_monge_x1_iv(a, span_a, s_last, mid, origin, e1)?;
        if (inc && xv.lo >= x1_hi) || (!inc && xv.hi <= x1_lo) {
            s_hi = mid;
        } else {
            lo_b = mid;
        }
    }

    let mut hull4 = [[f64::INFINITY, f64::NEG_INFINITY]; 4];
    let mut max_lift = 0.0_f64;
    for step in 0..win {
        let idx = (start_idx + step) % n;
        let seg = &segments[idx];
        let [d0, d1] = seg.a.axis().domain();
        let l = if step == 0 { s_lo } else { d0 };
        let r = if step + 1 == win { s_hi } else { d1 };
        let h = sub_segment_4d_hull_iv(seg, l, r)?;
        if (0..4)
            .any(|k| h[k][0] < cell_bounds[k][0] - pad[k] || h[k][1] > cell_bounds[k][1] + pad[k])
        {
            return Ok(None);
        }
        for k in 0..4 {
            hull4[k][0] = hull4[k][0].min(h[k][0].max(cell_bounds[k][0]));
            hull4[k][1] = hull4[k][1].max(h[k][1].min(cell_bounds[k][1]));
        }
        max_lift = max_lift.max(seg.evidence.lift_gap_bound_mm);
    }

    let x1_mid_bf = Bf::from_f64(x1_lo)?
        .add_nearest(Bf::from_f64(x1_hi)?)
        .scale_pow2(-1);
    let h_bf = Bf::from_f64(x1_hi)?
        .sub_nearest(Bf::from_f64(x1_lo)?)
        .scale_pow2(-1);
    let third = Bf::ONE.div_nearest(Bf::from_i64(3))?;
    let s_nodes = [
        h_bf.neg(),
        h_bf.mul_nearest(third).neg(),
        h_bf.mul_nearest(third),
        h_bf,
    ];

    let sample_x2_at_x1 = |target_x1: Bf| -> Option<(Bf, [Bf; 4])> {
        let tf = target_x1.to_f64_nearest();
        let mut pick = (start_idx, s_lo, if win == 1 { s_hi } else { a1 });
        for step in 0..win {
            let idx = (start_idx + step) % n;
            let seg = &segments[idx];
            let [d0, d1] = seg.a.axis().domain();
            let l = if step == 0 { s_lo } else { d0 };
            let r = if step + 1 == win { s_hi } else { d1 };
            let xl = eval_seg_monge_x1_iv(a, span_a, seg, l, origin, e1)
                .ok()?
                .mid();
            let xr = eval_seg_monge_x1_iv(a, span_a, seg, r, origin, e1)
                .ok()?
                .mid();
            if (xl <= tf && tf <= xr) || (xr <= tf && tf <= xl) {
                pick = (idx, l, r);
                break;
            }
        }
        let seg = &segments[pick.0];
        let [d0, d1] = seg.a.axis().domain();
        let pa = seg.a.poles();
        let pb = seg.b.poles();
        let mut tau = ((0.5 * (pick.1 + pick.2) - d0) / (d1 - d0)).clamp(0.0, 1.0);
        for _ in 0..8 {
            let s = d0 + tau * (d1 - d0);
            let uv = seg.a.bezier_point(s).ok()?;
            let duv = seg.a.jet(s).ok()?[1];
            let ja = a.jet_ordered(uv[0], uv[1], 1).ok()?;
            let rel = [
                ja[0][0][0] - origin[0],
                ja[0][0][1] - origin[1],
                ja[0][0][2] - origin[2],
            ];
            let fx = dot_f64(e1, rel) - tf;
            let dfx = (dot_f64(e1, ja[1][0]) * duv[0] + dot_f64(e1, ja[0][1]) * duv[1]) * (d1 - d0);
            if dfx.abs() <= 1e-18 {
                break;
            }
            tau = (tau - fx / dfx).clamp(0.0, 1.0);
        }
        let mut tau_bf = Bf::from_f64(tau).ok()?;
        let eval_bez_bf = |poles: &[[f64; 2]], t_b: Bf| -> Option<([Bf; 2], [Bf; 2])> {
            let one_m = Bf::ONE.sub_nearest(t_b);
            let mut out_uv = [Bf::ZERO; 2];
            let mut out_duv = [Bf::ZERO; 2];
            let three_b = Bf::from_i64(3);
            for c in 0..2 {
                let p0 = Bf::from_f64(poles[0][c]).ok()?;
                let p1 = Bf::from_f64(poles[1][c]).ok()?;
                let p2 = Bf::from_f64(poles[2][c]).ok()?;
                let p3 = Bf::from_f64(poles[3][c]).ok()?;
                let q0 = one_m.mul_nearest(p0).add_nearest(t_b.mul_nearest(p1));
                let q1 = one_m.mul_nearest(p1).add_nearest(t_b.mul_nearest(p2));
                let q2 = one_m.mul_nearest(p2).add_nearest(t_b.mul_nearest(p3));
                let r0 = one_m.mul_nearest(q0).add_nearest(t_b.mul_nearest(q1));
                let r1 = one_m.mul_nearest(q1).add_nearest(t_b.mul_nearest(q2));
                out_uv[c] = one_m.mul_nearest(r0).add_nearest(t_b.mul_nearest(r1));
                out_duv[c] = three_b.mul_nearest(r1.sub_nearest(r0));
            }
            Some((out_uv, out_duv))
        };
        for _ in 0..5 {
            let (uva, duva) = eval_bez_bf(pa, tau_bf)?;
            let ja = eval_surface_point_jets_bf(a, span_a, uva, 1).ok()?;
            let rel = sub3_bf(ja.point, origin_bf);
            let fx = dot3_bf(e1_bf, rel).sub_nearest(target_x1);
            let dfx = dot3_bf(e1_bf, ja.du)
                .mul_nearest(duva[0])
                .add_nearest(dot3_bf(e1_bf, ja.dv).mul_nearest(duva[1]));
            if dfx.is_zero() {
                break;
            }
            tau_bf = tau_bf
                .sub_nearest(fx.div_nearest(dfx).ok()?)
                .max_val(Bf::ZERO)
                .min_val(Bf::ONE);
        }
        let (uva, _) = eval_bez_bf(pa, tau_bf)?;
        let (uvb, _) = eval_bez_bf(pb, tau_bf)?;
        let ja = eval_surface_point_jets_bf(a, span_a, uva, 0).ok()?;
        let x2 = dot3_bf(e2_bf, sub3_bf(ja.point, origin_bf));
        Some((x2, [uva[0], uva[1], uvb[0], uvb[1]]))
    };

    let mut y_vals = [Bf::ZERO; 4];
    let mut mid_q = [Bf::ZERO; 4];
    for (i, &sn) in s_nodes.iter().enumerate() {
        let Some((x2, q4)) = sample_x2_at_x1(x1_mid_bf.add_nearest(sn)) else {
            return Ok(None);
        };
        y_vals[i] = x2;
        if i == 1 {
            mid_q = q4;
        }
    }
    Ok(Some((y_vals, mid_q, max_lift, hull4)))
}

/// Solve in 192-bit `Bf` for the exact 1D Monge trough point `q = [u_A, v_A, u_B, v_B]`
/// at fixed `x1 = target_x1`:
///   `((S_A - origin).e1 - x1, (S_B - origin).e1 - x1, (S_A - S_B).e2, \partial_{x2}(z_A - z_B)) = 0`.
#[allow(clippy::too_many_arguments)]
fn solve_monge_trough_at_x1_bf(
    a: &Surface,
    span_a: [usize; 2],
    b: &Surface,
    span_b: [usize; 2],
    cell_bounds_bf: [[Bf; 2]; 4],
    origin_bf: [Bf; 3],
    e1_bf: [Bf; 3],
    e2_bf: [Bf; 3],
    n_chart_bf: [Bf; 3],
    target_x1: Bf,
    seed_q: [Bf; 4],
) -> Option<(Bf, [Bf; 4])> {
    let mut q: [Bf; 4] = std::array::from_fn(|k| {
        seed_q[k]
            .max_val(cell_bounds_bf[k][0])
            .min_val(cell_bounds_bf[k][1])
    });
    let slope_x2_jet = |j: &PointJetsBf| -> Option<(Bf, Bf, Bf, Bf, Bf, Bf, Bf)> {
        let au = dot3_bf(e1_bf, j.du);
        let av = dot3_bf(e1_bf, j.dv);
        let bu = dot3_bf(e2_bf, j.du);
        let bv = dot3_bf(e2_bf, j.dv);
        let det = au.mul_nearest(bv).sub_nearest(av.mul_nearest(bu));
        if det.is_zero() {
            return None;
        }
        let zu = dot3_bf(n_chart_bf, j.du);
        let zv = dot3_bf(n_chart_bf, j.dv);
        let num = au.mul_nearest(zv).sub_nearest(av.mul_nearest(zu));
        let g = num.div_nearest(det).ok()?;

        let auu = dot3_bf(e1_bf, j.duu);
        let auv = dot3_bf(e1_bf, j.duv);
        let avv = dot3_bf(e1_bf, j.dvv);
        let buu = dot3_bf(e2_bf, j.duu);
        let buv = dot3_bf(e2_bf, j.duv);
        let bvv = dot3_bf(e2_bf, j.dvv);
        let zuu = dot3_bf(n_chart_bf, j.duu);
        let zuv = dot3_bf(n_chart_bf, j.duv);
        let zvv = dot3_bf(n_chart_bf, j.dvv);

        let num_u = auu
            .mul_nearest(zv)
            .add_nearest(au.mul_nearest(zuv))
            .sub_nearest(auv.mul_nearest(zu))
            .sub_nearest(av.mul_nearest(zuu));
        let det_u = auu
            .mul_nearest(bv)
            .add_nearest(au.mul_nearest(buv))
            .sub_nearest(auv.mul_nearest(bu))
            .sub_nearest(av.mul_nearest(buu));
        let gu = num_u
            .sub_nearest(g.mul_nearest(det_u))
            .div_nearest(det)
            .ok()?;

        let num_v = auv
            .mul_nearest(zv)
            .add_nearest(au.mul_nearest(zvv))
            .sub_nearest(avv.mul_nearest(zu))
            .sub_nearest(av.mul_nearest(zuv));
        let det_v = auv
            .mul_nearest(bv)
            .add_nearest(au.mul_nearest(bvv))
            .sub_nearest(avv.mul_nearest(bu))
            .sub_nearest(av.mul_nearest(buv));
        let gv = num_v
            .sub_nearest(g.mul_nearest(det_v))
            .div_nearest(det)
            .ok()?;

        Some((au, av, bu, bv, g, gu, gv))
    };

    let tol = Bf::ONE.scale_pow2(-160);
    for _ in 0..8 {
        let ja = eval_surface_point_jets_bf(a, span_a, [q[0], q[1]], 2).ok()?;
        let jb = eval_surface_point_jets_bf(b, span_b, [q[2], q[3]], 2).ok()?;
        let (a_au, a_av, a_bu, a_bv, ga, ga_u, ga_v) = slope_x2_jet(&ja)?;
        let (b_au, b_av, b_bu, b_bv, gb, gb_u, gb_v) = slope_x2_jet(&jb)?;
        let da = sub3_bf(ja.point, origin_bf);
        let db = sub3_bf(jb.point, origin_bf);
        let f0 = dot3_bf(e1_bf, da).sub_nearest(target_x1);
        let f1 = dot3_bf(e1_bf, db).sub_nearest(target_x1);
        let f2 = dot3_bf(e2_bf, sub3_bf(ja.point, jb.point));
        let f3 = ga.sub_nearest(gb);
        let res = f0
            .abs()
            .max_val(f1.abs())
            .max_val(f2.abs())
            .max_val(f3.abs());
        if res.cmp_val(&tol) != Ordering::Greater {
            break;
        }
        let mat = [
            [a_au, a_av, Bf::ZERO, Bf::ZERO, f0.neg()],
            [Bf::ZERO, Bf::ZERO, b_au, b_av, f1.neg()],
            [a_bu, a_bv, b_bu.neg(), b_bv.neg(), f2.neg()],
            [ga_u, ga_v, gb_u.neg(), gb_v.neg(), f3.neg()],
        ];
        let step = solve_4x4_bf(mat)?;
        for k in 0..4 {
            q[k] = q[k]
                .add_nearest(step[k])
                .max_val(cell_bounds_bf[k][0])
                .min_val(cell_bounds_bf[k][1]);
        }
    }
    let ja = eval_surface_point_jets_bf(a, span_a, [q[0], q[1]], 0).ok()?;
    let x2 = dot3_bf(e2_bf, sub3_bf(ja.point, origin_bf));
    Some((x2, q))
}

/// Fit a 192-bit cubic trough curve `c_mid(s)` (`s = x1 - x1_mid in [-h, +h]`) solving
/// `\partial_{x2}(z_A - z_B) = 0` at 4 nodes across `[x1_lo, x1_hi]`.
#[allow(clippy::too_many_arguments)]
fn fit_monge_trough_cubic_on_slab_bf(
    a: &Surface,
    span_a: [usize; 2],
    b: &Surface,
    span_b: [usize; 2],
    cell_bounds_bf: [[Bf; 2]; 4],
    origin_bf: [Bf; 3],
    e1_bf: [Bf; 3],
    e2_bf: [Bf; 3],
    n_chart_bf: [Bf; 3],
    [x1_lo, x1_hi]: [f64; 2],
    seed_q: [Bf; 4],
) -> BfR<Option<([Bf; 4], [Bf; 4], [Bf; 2], [Bf; 2])>> {
    let x1_mid_bf = Bf::from_f64(x1_lo)?
        .add_nearest(Bf::from_f64(x1_hi)?)
        .scale_pow2(-1);
    let h_bf = Bf::from_f64(x1_hi)?
        .sub_nearest(Bf::from_f64(x1_lo)?)
        .scale_pow2(-1);
    if h_bf.is_zero() {
        return Ok(None);
    }
    let third = Bf::ONE.div_nearest(Bf::from_i64(3))?;
    let s_nodes = [
        h_bf.neg(),
        h_bf.mul_nearest(third).neg(),
        h_bf.mul_nearest(third),
        h_bf,
    ];
    let mut y_trough = [Bf::ZERO; 4];
    let mut cur_seed = seed_q;
    let mut seed_a = [seed_q[0], seed_q[1]];
    let mut seed_b = [seed_q[2], seed_q[3]];
    for (i, &sn) in s_nodes.iter().enumerate() {
        let Some((x2, q_sol)) = solve_monge_trough_at_x1_bf(
            a,
            span_a,
            b,
            span_b,
            cell_bounds_bf,
            origin_bf,
            e1_bf,
            e2_bf,
            n_chart_bf,
            x1_mid_bf.add_nearest(sn),
            cur_seed,
        ) else {
            return Ok(None);
        };
        y_trough[i] = x2;
        cur_seed = q_sol;
        if i == 1 {
            seed_a = [q_sol[0], q_sol[1]];
            seed_b = [q_sol[2], q_sol[3]];
        }
    }
    let Some(c_mid) = interpolate_4node_cubic_bf(y_trough, h_bf)? else {
        return Ok(None);
    };
    Ok(Some((c_mid, y_trough, seed_a, seed_b)))
}

#[derive(Clone, Copy, Debug)]
pub(super) struct PreCertifiedMongeRidgeChart {
    pub cells: [KnotCellId; 2],
    pub span_a: [usize; 2],
    pub span_b: [usize; 2],
    pub hat_a: [[f64; 2]; 2],
    pub hat_b: [[f64; 2]; 2],
    pub origin: Point,
    pub e1: Point,
    pub e2: Point,
    pub x1_range: [f64; 2],
    pub x2_range: [f64; 2],
    pub metric_value: f64,
}

/// Core **Symmetric `Taylor8Bf` 3-Barrier Monge Strict-Convexity Twin-Root Theorem**:
/// Proves that inside `target_box4` (contained in `cell_bounds`), the two certified
/// transverse branches `(br_minus, br_plus)` account for ALL roots of `S_A = S_B`!
#[allow(clippy::too_many_arguments)]
pub(super) fn certify_principal_monge_twin_strip_bf(
    a: &Surface,
    span_a: [usize; 2],
    b: &Surface,
    span_b: [usize; 2],
    cell_bounds: [[f64; 2]; 4],
    target_box4: [[f64; 2]; 4],
    br_minus: &RawTracedSupportBranch,
    br_plus: &RawTracedSupportBranch,
    origin: Point,
    e1: Point,
    e2: Point,
    max_sub_slabs: usize,
) -> IvR<Option<f64>> {
    Ok(certify_principal_monge_twin_strip_bf_chart(
        a,
        span_a,
        b,
        span_b,
        [KnotCellId { u: 0, v: 0 }; 2],
        cell_bounds,
        target_box4,
        br_minus,
        br_plus,
        origin,
        e1,
        e2,
        0.0,
        max_sub_slabs,
    )?
    .map(|c| c.metric_value))
}

#[allow(clippy::too_many_arguments)]
fn certify_principal_monge_twin_strip_bf_chart(
    a: &Surface,
    span_a: [usize; 2],
    b: &Surface,
    span_b: [usize; 2],
    cells: [KnotCellId; 2],
    cell_bounds: [[f64; 2]; 4],
    target_box4: [[f64; 2]; 4],
    br_minus: &RawTracedSupportBranch,
    br_plus: &RawTracedSupportBranch,
    origin: Point,
    e1: Point,
    e2: Point,
    extra_x2_pad: f64,
    max_sub_slabs: usize,
) -> IvR<Option<PreCertifiedMongeRidgeChart>> {
    let full_domains = [
        a.axes().0.domain(),
        a.axes().1.domain(),
        b.axes().0.domain(),
        b.axes().1.domain(),
    ];
    let widths = full_domains.map(|r| r[1] - r[0]);
    let pad: [f64; 4] = std::array::from_fn(|k| {
        let sc = full_domains[k][1]
            .abs()
            .max(full_domains[k][0].abs())
            .max(widths[k]);
        (128.0 * f64::EPSILON * sc).next_up()
    });

    // 1. 2D `(e1, e2)` overlap `x_int = x_A(target_a) \cap x_B(target_b)`:
    let xa_box = monge_xy_box_iv(a, span_a, [target_box4[0], target_box4[1]], origin, e1, e2)?;
    let xb_box = monge_xy_box_iv(b, span_b, [target_box4[2], target_box4[3]], origin, e1, e2)?;
    if xa_box[0].hi < xb_box[0].lo
        || xb_box[0].hi < xa_box[0].lo
        || xa_box[1].hi < xb_box[1].lo
        || xb_box[1].hi < xa_box[1].lo
    {
        return Ok(None);
    }
    let mut x1_lo = xa_box[0].lo.max(xb_box[0].lo);
    let mut x1_hi = xa_box[0].hi.min(xb_box[0].hi);
    if !br_minus.closed {
        if let Some((br_m_lo, br_m_hi)) =
            cell_branch_x1_inner_span(a, span_a, cell_bounds, &br_minus.segments, pad, origin, e1)?
        {
            x1_lo = x1_lo.max(br_m_lo);
            x1_hi = x1_hi.min(br_m_hi);
        }
    }
    if !br_plus.closed {
        if let Some((br_p_lo, br_p_hi)) =
            cell_branch_x1_inner_span(a, span_a, cell_bounds, &br_plus.segments, pad, origin, e1)?
        {
            x1_lo = x1_lo.max(br_p_lo);
            x1_hi = x1_hi.min(br_p_hi);
        }
    }
    if !x1_lo.is_finite() || !x1_hi.is_finite() || x1_lo >= x1_hi {
        return Ok(None);
    }

    // Fast `f64` Monge pre-check on `target_box4` before any 192-bit cubic/Taylor8Bf fitting:
    let x_pre = [xa_box[0].hull(xb_box[0]), xa_box[1].hull(xb_box[1])];
    let ca_pre = [
        0.5 * (target_box4[0][0] + target_box4[0][1]),
        0.5 * (target_box4[1][0] + target_box4[1][1]),
    ];
    let cb_pre = [
        0.5 * (target_box4[2][0] + target_box4[2][1]),
        0.5 * (target_box4[3][0] + target_box4[3][1]),
    ];
    let Some((_, sa_pre)) = build_verified_exact_monge_chart_iv(
        a,
        span_a,
        [cell_bounds[0], cell_bounds[1]],
        [target_box4[0], target_box4[1]],
        ca_pre,
        origin,
        x_pre,
        e1,
        e2,
    )?
    else {
        return Ok(None);
    };
    let Some((_, sb_pre)) = build_verified_exact_monge_chart_iv(
        b,
        span_b,
        [cell_bounds[2], cell_bounds[3]],
        [target_box4[2], target_box4[3]],
        cb_pre,
        origin,
        x_pre,
        e1,
        e2,
    )?
    else {
        return Ok(None);
    };
    let h22_pre = sa_pre.hess[1][1].sub(sb_pre.hess[1][1])?;
    if !(h22_pre.lo > 0.0 || h22_pre.hi < 0.0) {
        return Ok(None);
    }

    let (e1_bf, e2_bf, n_chart_bf) = exact_chart_normal_bf(e1, e2)?;
    let origin_bf = point_to_bf3(origin)?;
    let cell_bounds_bf: [[Bf; 2]; 4] = [
        [
            Bf::from_f64(cell_bounds[0][0])?,
            Bf::from_f64(cell_bounds[0][1])?,
        ],
        [
            Bf::from_f64(cell_bounds[1][0])?,
            Bf::from_f64(cell_bounds[1][1])?,
        ],
        [
            Bf::from_f64(cell_bounds[2][0])?,
            Bf::from_f64(cell_bounds[2][1])?,
        ],
        [
            Bf::from_f64(cell_bounds[3][0])?,
            Bf::from_f64(cell_bounds[3][1])?,
        ],
    ];

    // Uniform non-sliver partition of `[x1_lo, x1_hi]` into sub-slabs of width `<= 0.005 mm`:
    let parts = (((x1_hi - x1_lo) / 0.005).ceil() as usize).clamp(1, max_sub_slabs);
    if (((x1_hi - x1_lo) / 0.005).ceil() as usize) > max_sub_slabs {
        return Ok(None);
    }

    struct TroughSlabFit {
        range: [f64; 2],
        c_mid: [Bf; 4],
        seed_a: [Bf; 2],
        seed_b: [Bf; 2],
        radius: Bf,
        lift_mm: f64,
    }

    let mut ext = target_box4;
    let mut fits: Vec<TroughSlabFit> = Vec::with_capacity(parts);
    let mut max_x2_pad = 0.0_f64;
    let radius_mult = Bf::from_f64(1.85)?;
    for p in 0..parts {
        let sl = if p == 0 {
            x1_lo
        } else {
            x1_lo + (x1_hi - x1_lo) * (p as f64) / (parts as f64)
        };
        let sr = if p + 1 == parts {
            x1_hi
        } else {
            x1_lo + (x1_hi - x1_lo) * ((p + 1) as f64) / (parts as f64)
        };
        if !sl.is_finite() || !sr.is_finite() || sl >= sr {
            continue;
        }
        let Some((ym, qm, lm, hm)) = span_branch_on_x1_slab_bf(
            a,
            span_a,
            cell_bounds,
            &br_minus.segments,
            br_minus.closed,
            pad,
            origin,
            e1,
            origin_bf,
            e1_bf,
            e2_bf,
            [sl, sr],
        )?
        else {
            return Ok(None);
        };
        let Some((yp, qp, lp, hp)) = span_branch_on_x1_slab_bf(
            a,
            span_a,
            cell_bounds,
            &br_plus.segments,
            br_plus.closed,
            pad,
            origin,
            e1,
            origin_bf,
            e1_bf,
            e2_bf,
            [sl, sr],
        )?
        else {
            return Ok(None);
        };
        for k in 0..4 {
            ext[k][0] = ext[k][0].min(hm[k][0]).min(hp[k][0]);
            ext[k][1] = ext[k][1].max(hm[k][1]).max(hp[k][1]);
        }

        let seed_q: [Bf; 4] = std::array::from_fn(|k| qm[k].add_nearest(qp[k]).scale_pow2(-1));
        let Some((c_mid, yt, seed_a, seed_b)) = fit_monge_trough_cubic_on_slab_bf(
            a,
            span_a,
            b,
            span_b,
            cell_bounds_bf,
            origin_bf,
            e1_bf,
            e2_bf,
            n_chart_bf,
            [sl, sr],
            seed_q,
        )?
        else {
            return Ok(None);
        };

        // Verify `br_minus` and `br_plus` sit on STRICTLY OPPOSITE sides of `yt` across all 4 nodes!
        let m_below = (0..4).all(|i| {
            ym[i].cmp_val(&yt[i]) == Ordering::Less && yt[i].cmp_val(&yp[i]) == Ordering::Less
        });
        let p_below = (0..4).all(|i| {
            yp[i].cmp_val(&yt[i]) == Ordering::Less && yt[i].cmp_val(&ym[i]) == Ordering::Less
        });
        if !(m_below || p_below) {
            return Ok(None);
        }
        let mut max_off = Bf::ZERO;
        for i in 0..4 {
            max_off = max_off
                .max_val(ym[i].sub_nearest(yt[i]).abs())
                .max_val(yp[i].sub_nearest(yt[i]).abs());
        }
        let radius = max_off.mul_nearest(radius_mult);
        if radius.sign <= 0 {
            return Ok(None);
        }
        max_x2_pad = max_x2_pad.max(2.0 * radius.to_f64_up());
        fits.push(TroughSlabFit {
            range: [sl, sr],
            c_mid,
            seed_a,
            seed_b,
            radius,
            lift_mm: lm.max(lp),
        });
    }
    if fits.is_empty() {
        return Ok(None);
    }

    // Build global `hat_a, hat_b` inside `cell_bounds` covering `ext` + barrier/transverse margins!
    let base_x_target = monge_xy_hull_of_box4(
        a,
        span_a,
        [ext[0], ext[1]],
        b,
        span_b,
        [ext[2], ext[3]],
        origin,
        e1,
        e2,
    )?;
    let ca_mid = [0.5 * (ext[0][0] + ext[0][1]), 0.5 * (ext[1][0] + ext[1][1])];
    let cb_mid = [0.5 * (ext[2][0] + ext[2][1]), 0.5 * (ext[3][0] + ext[3][1])];
    let x2_trials: &[f64] = if extra_x2_pad > 0.0 {
        &[extra_x2_pad, 0.7 * extra_x2_pad, 0.45 * extra_x2_pad, 0.0]
    } else {
        &[0.0]
    };
    let mut chart_stats = None;
    for &extra in x2_trials {
        let pad2 = 2.0 * max_x2_pad + extra;
        let xt = [
            Iv::checked(
                base_x_target[0].lo.next_down().next_down(),
                base_x_target[0].hi.next_up().next_up(),
            )?,
            Iv::checked(
                (base_x_target[1].lo - pad2).next_down().next_down(),
                (base_x_target[1].hi + pad2).next_up().next_up(),
            )?,
        ];
        let Some((ha, sa_st)) = build_verified_exact_monge_chart_iv(
            a,
            span_a,
            [cell_bounds[0], cell_bounds[1]],
            [ext[0], ext[1]],
            ca_mid,
            origin,
            xt,
            e1,
            e2,
        )?
        else {
            continue;
        };
        let Some((hb, sb_st)) = build_verified_exact_monge_chart_iv(
            b,
            span_b,
            [cell_bounds[2], cell_bounds[3]],
            [ext[2], ext[3]],
            cb_mid,
            origin,
            xt,
            e1,
            e2,
        )?
        else {
            continue;
        };
        let h22_try = sa_st.hess[1][1].sub(sb_st.hess[1][1])?;
        if h22_try.lo > 0.0 || h22_try.hi < 0.0 {
            chart_stats = Some((xt, ha, hb, sa_st, sb_st, h22_try));
            break;
        }
    }
    let Some((x_target, hat_a, hat_b, stats_a, stats_b, h22)) = chart_stats else {
        return Ok(None);
    };

    let sigma: i8 = if h22.lo > 0.0 {
        1
    } else if h22.hi < 0.0 {
        -1
    } else {
        return Ok(None);
    };

    // Verify all 3 barriers (`B_low < B_mid < B_high` -> `(+ , - , +)`) on every sub-slab `[sl, sr]`!
    let mut max_bracket_mm = 0.0_f64;
    for fit in &fits {
        let [sl, sr] = fit.range;
        let sl_bf = Bf::from_f64(sl)?;
        let sr_bf = Bf::from_f64(sr)?;
        let x1_mid = sl_bf.add_nearest(sr_bf).scale_pow2(-1);
        let h_slab = x1_mid
            .sub_dir(sl_bf, RoundDir::Up)
            .max_val(sr_bf.sub_dir(x1_mid, RoundDir::Up));
        let rp = SymRadiusPowers::new(h_slab)?;

        let mut x1_poly = [Bf::ZERO; 8];
        x1_poly[0] = x1_mid;
        x1_poly[1] = Bf::ONE;

        for (off, want_pos) in [
            (fit.radius.neg(), true),
            (Bf::ZERO, false),
            (fit.radius, true),
        ] {
            let mut x2_poly = [Bf::ZERO; 8];
            x2_poly[0] = fit.c_mid[0].add_nearest(off);
            x2_poly[1] = fit.c_mid[1];
            x2_poly[2] = fit.c_mid[2];
            x2_poly[3] = fit.c_mid[3];
            let Some(h_iv) = eval_exact_monge_height_on_xy_curve_bf(
                a,
                span_a,
                hat_a,
                fit.seed_a,
                stats_a.slope,
                b,
                span_b,
                hat_b,
                fit.seed_b,
                stats_b.slope,
                origin_bf,
                e1_bf,
                e2_bf,
                n_chart_bf,
                &x1_poly,
                &x2_poly,
                x_target,
                &rp,
            )?
            else {
                return Ok(None);
            };
            let ok = if want_pos {
                if sigma > 0 {
                    h_iv.lo.sign > 0
                } else {
                    h_iv.hi.sign < 0
                }
            } else if sigma > 0 {
                h_iv.hi.sign < 0
            } else {
                h_iv.lo.sign > 0
            };
            if !ok {
                return Ok(None);
            }
        }
        let width_mm = (2.0 * fit.radius.to_f64_up() + 2.0 * fit.lift_mm).next_up();
        max_bracket_mm = max_bracket_mm.max(width_mm);
    }

    let uv_tube = (max_bracket_mm * stats_a.jb_inv_norm.max(stats_b.jb_inv_norm)).next_up();
    let min_dom_w = widths.into_iter().fold(f64::INFINITY, f64::min).max(1e-12);
    let eta_norm = (uv_tube / min_dom_w).next_up();
    if !eta_norm.is_finite() {
        return Ok(None);
    }
    Ok(Some(PreCertifiedMongeRidgeChart {
        cells,
        span_a,
        span_b,
        hat_a,
        hat_b,
        origin,
        e1,
        e2,
        x1_range: [x1_lo, x1_hi],
        x2_range: [x_target[1].lo, x_target[1].hi],
        metric_value: eta_norm,
    }))
}

/// Trace both disjoint smooth hyperbola branches across a non-zero sub-ULP saddle neck
/// `(p_star_bf, signed_height_bf)` using `sinh/cosh`-graded 192-bit stations + multi-cell
/// continuation, and certify completeness of an enclosing `neck_box`!
#[allow(clippy::too_many_arguments)]
pub(super) fn trace_and_certify_sub_ulp_saddle_bf(
    a: &Surface,
    b: &Surface,
    cell_pair: [KnotCellId; 2],
    cell_bounds: [[f64; 2]; 4],
    u_spans_a: &[usize],
    v_spans_a: &[usize],
    u_spans_b: &[usize],
    v_spans_b: &[usize],
    p_star_bf: [Bf; 4],
    signed_height_bf: Bf,
    info: &RelativeHessianInfo,
    char_len: f64,
    max_step: f64,
    min_step: f64,
    curve_tol_mm: f64,
    max_legs: usize,
) -> IvR<Option<([RawTracedSupportBranch; 2], [[f64; 2]; 4], f64)>> {
    let axes = [a.axes().0, a.axes().1, b.axes().0, b.axes().1];
    let domains = axes.map(Axis::domain);
    let widths = domains.map(|r| r[1] - r[0]);
    let all_spans = axes.map(spans_of);
    let domains_bf: [[Bf; 2]; 4] = [
        [Bf::from_f64(domains[0][0])?, Bf::from_f64(domains[0][1])?],
        [Bf::from_f64(domains[1][0])?, Bf::from_f64(domains[1][1])?],
        [Bf::from_f64(domains[2][0])?, Bf::from_f64(domains[2][1])?],
        [Bf::from_f64(domains[3][0])?, Bf::from_f64(domains[3][1])?],
    ];
    let widths_bf: [Bf; 4] = [
        Bf::from_f64(widths[0])?,
        Bf::from_f64(widths[1])?,
        Bf::from_f64(widths[2])?,
        Bf::from_f64(widths[3])?,
    ];
    let cell_bounds_bf: [[Bf; 2]; 4] = [
        [
            Bf::from_f64(cell_bounds[0][0])?,
            Bf::from_f64(cell_bounds[0][1])?,
        ],
        [
            Bf::from_f64(cell_bounds[1][0])?,
            Bf::from_f64(cell_bounds[1][1])?,
        ],
        [
            Bf::from_f64(cell_bounds[2][0])?,
            Bf::from_f64(cell_bounds[2][1])?,
        ],
        [
            Bf::from_f64(cell_bounds[3][0])?,
            Bf::from_f64(cell_bounds[3][1])?,
        ],
    ];
    let span_a = [u_spans_a[cell_pair[0].u], v_spans_a[cell_pair[0].v]];
    let span_b = [u_spans_b[cell_pair[1].u], v_spans_b[cell_pair[1].v]];

    let [k1, k2] = info.eigenvalues;
    let dn = signed_height_bf.to_f64_nearest();
    if !k1.is_finite() || !k2.is_finite() || k1 * k2 >= 0.0 || !dn.is_finite() || dn == 0.0 {
        return Ok(None);
    }
    // `e_open` is the principal axis where `-2 * dn / k_open > 0`; `e_axis` is the other!
    let (w_axis, k_axis, w_open, k_open) = if -2.0 * dn / k1 > 0.0 {
        (info.eigenvectors_2d[1], k2, info.eigenvectors_2d[0], k1)
    } else {
        (info.eigenvectors_2d[0], k1, info.eigenvectors_2d[1], k2)
    };
    let r_v = (-2.0 * dn / k_open).sqrt();
    let r_axis_scale = r_v * (k_open.abs() / k_axis.abs()).sqrt();
    if !r_v.is_finite() || !r_axis_scale.is_finite() || r_v <= 0.0 || r_axis_scale <= 0.0 {
        return Ok(None);
    }

    let Some(e_axis) = unit_f64([
        w_axis[0] * info.e1[0] + w_axis[1] * info.e2[0],
        w_axis[0] * info.e1[1] + w_axis[1] * info.e2[1],
        w_axis[0] * info.e1[2] + w_axis[1] * info.e2[2],
    ]) else {
        return Ok(None);
    };
    let mut e_open_raw = [
        w_open[0] * info.e1[0] + w_open[1] * info.e2[0],
        w_open[0] * info.e1[1] + w_open[1] * info.e2[1],
        w_open[0] * info.e1[2] + w_open[1] * info.e2[2],
    ];
    if dot_f64(cross(e_axis, e_open_raw), info.normal_a) < 0.0 {
        e_open_raw = e_open_raw.map(|x| -x);
    }
    let Some(e_open) = unit_f64(cross(info.normal_a, e_axis)) else {
        return Ok(None);
    };
    let _ = e_open_raw;

    let ja_star = eval_surface_point_jets_bf(a, span_a, [p_star_bf[0], p_star_bf[1]], 0)?;
    let origin_bf = ja_star.point;
    let origin_f = origin_bf.map(Bf::to_f64_nearest);
    let e_axis_bf = point_to_bf3(e_axis)?;
    let e_open_bf = point_to_bf3(e_open)?;

    let p_star_f = p_star_bf.map(Bf::to_f64_nearest);
    let cell_scale = cell_bounds.map(|r| r[1] - r[0]);
    let min_wall_frac = (0..4)
        .map(|k| {
            ((p_star_f[k] - cell_bounds[k][0]).min(cell_bounds[k][1] - p_star_f[k])) / cell_scale[k]
        })
        .fold(f64::INFINITY, f64::min);
    if min_wall_frac <= 1e-3 {
        return Ok(None);
    }
    let r_neck_mm = (0.025 * char_len)
        .min(0.18 * min_wall_frac * char_len)
        .max(64.0 * r_axis_scale);
    let tau_max = (r_neck_mm / r_axis_scale).asinh();
    if !tau_max.is_finite() || tau_max <= 0.5 {
        return Ok(None);
    }
    let half_steps = ((tau_max / 0.75).ceil() as usize).clamp(6, 28);

    let map_axis_open = |s_ax: f64, s_op: f64| -> [f64; 4] {
        // `dx_2d` in `(info.e1, info.e2)`:
        let d_e1 = s_ax * dot_f64(e_axis, info.e1) + s_op * dot_f64(e_open, info.e1);
        let d_e2 = s_ax * dot_f64(e_axis, info.e2) + s_op * dot_f64(e_open, info.e2);
        [
            info.ja_inv[0][0] * d_e1 + info.ja_inv[0][1] * d_e2,
            info.ja_inv[1][0] * d_e1 + info.ja_inv[1][1] * d_e2,
            info.jb_inv[0][0] * d_e1 + info.jb_inv[0][1] * d_e2,
            info.jb_inv[1][0] * d_e1 + info.jb_inv[1][1] * d_e2,
        ]
    };

    let mut branches_vec: Vec<RawTracedSupportBranch> = Vec::with_capacity(2);
    let mut vertex_pts_f: Vec<[f64; 4]> = Vec::with_capacity(2);

    for &branch_sign in &[-1.0_f64, 1.0_f64] {
        let n_neck = 2 * half_steps + 1;
        let mut neck_pts: Vec<[Bf; 4]> = Vec::with_capacity(n_neck);
        for idx in 0..n_neck {
            let tau = -tau_max + (2.0 * tau_max) * (idx as f64) / ((n_neck - 1) as f64);
            let s_ax = r_axis_scale * tau.sinh();
            let s_op = branch_sign * r_v * tau.cosh();
            let dq = map_axis_open(s_ax, s_op);
            let mut guess_bf = [Bf::ZERO; 4];
            for k in 0..4 {
                guess_bf[k] = p_star_bf[k].add_nearest(Bf::from_f64(dq[k])?);
            }
            let s_ax_bf = if idx == half_steps {
                Bf::ZERO
            } else {
                Bf::from_f64(s_ax)?
            };
            let Some(solved) = correct_transverse_hyperplane_bf(
                a,
                span_a,
                b,
                span_b,
                domains_bf,
                widths_bf,
                cell_bounds_bf,
                guess_bf,
                [Bf::ZERO; 4],
                [Bf::ZERO; 4],
                None,
                Some((origin_bf, e_axis_bf, s_ax_bf)),
            ) else {
                return Ok(None);
            };
            // Strict side guard: `sign((S_A(solved) - origin_bf) . e_open_bf) == branch_sign`!
            let ja_s = eval_surface_point_jets_bf(a, span_a, [solved[0], solved[1]], 0)?;
            let op_coord = dot3_bf(e_open_bf, sub3_bf(ja_s.point, origin_bf));
            if (branch_sign > 0.0 && op_coord.sign <= 0)
                || (branch_sign < 0.0 && op_coord.sign >= 0)
            {
                return Ok(None);
            }
            if idx == half_steps {
                vertex_pts_f.push(solved.map(Bf::to_f64_nearest));
            }
            neck_pts.push(solved);
        }

        let mut neck_stations: Vec<SubUlpStation> = Vec::with_capacity(n_neck);
        for idx in 0..n_neck {
            let prev = if idx == 0 {
                neck_pts[0]
            } else {
                neck_pts[idx - 1]
            };
            let next = if idx + 1 == n_neck {
                neck_pts[n_neck - 1]
            } else {
                neck_pts[idx + 1]
            };
            let prefer: [f64; 4] = std::array::from_fn(|k| {
                next[k]
                    .sub_nearest(prev[k])
                    .div_nearest(widths_bf[k])
                    .unwrap_or(Bf::ZERO)
                    .to_f64_nearest()
            });
            let Some((tm, t_xyz, ang)) =
                transverse_tangent_norm4_bf(a, span_a, b, span_b, widths_bf, neck_pts[idx], prefer)
            else {
                return Ok(None);
            };
            neck_stations.push(SubUlpStation {
                p_bf: neck_pts[idx],
                t_norm: tm,
                t_xyz,
                ang_deg: ang,
                cells: cell_pair,
                cell_bounds,
                span_a,
                span_b,
                knot_event_after: None,
            });
        }

        // Continue forward from `neck_stations[n_neck - 1]` (detecting multi-cell loop closure
        // back onto `neck_stations[0]`) and, if open, backward from `neck_stations[0]`:
        let fwd_start = neck_stations[n_neck - 1].clone();
        let Some((fwd_chain, closed_loop)) = march_transverse_end_bf(
            a,
            b,
            domains,
            domains_bf,
            widths_bf,
            &all_spans,
            u_spans_a,
            v_spans_a,
            u_spans_b,
            v_spans_b,
            fwd_start.p_bf,
            fwd_start.t_norm,
            max_step,
            min_step,
            max_legs,
            Some(&neck_stations[0]),
        ) else {
            return Ok(None);
        };

        let full_chain: Vec<SubUlpStation> = if closed_loop {
            let last_idx = neck_stations.len() - 1;
            neck_stations[last_idx].knot_event_after = fwd_chain[0].knot_event_after;
            let mut ch = neck_stations;
            ch.extend(fwd_chain.into_iter().skip(1));
            ch
        } else {
            let bwd_start = &neck_stations[0];
            let Some((bwd_chain, _)) = march_transverse_end_bf(
                a,
                b,
                domains,
                domains_bf,
                widths_bf,
                &all_spans,
                u_spans_a,
                v_spans_a,
                u_spans_b,
                v_spans_b,
                bwd_start.p_bf,
                bwd_start.t_norm.map(|x| -x),
                max_step,
                min_step,
                max_legs,
                None,
            ) else {
                return Ok(None);
            };
            let mut ch =
                Vec::with_capacity(bwd_chain.len() + neck_stations.len() + fwd_chain.len());
            for idx in (1..bwd_chain.len()).rev() {
                let mut st = bwd_chain[idx].clone();
                st.t_norm = st.t_norm.map(|x| -x);
                st.t_xyz = st.t_xyz.map(|x| -x);
                st.knot_event_after = bwd_chain[idx - 1].knot_event_after;
                ch.push(st);
            }
            if let Some(ev0) = bwd_chain[0].knot_event_after {
                if let Some(last) = ch.last_mut() {
                    last.knot_event_after = Some(ev0);
                }
            }
            let last_idx = neck_stations.len() - 1;
            neck_stations[last_idx].knot_event_after = fwd_chain[0].knot_event_after;
            ch.extend(neck_stations);
            ch.extend(fwd_chain.into_iter().skip(1));
            ch
        };

        let Some(br) = assemble_branch_from_stations_bf(
            a,
            b,
            domains,
            domains_bf,
            widths_bf,
            &full_chain,
            closed_loop,
            curve_tol_mm,
        ) else {
            return Ok(None);
        };
        branches_vec.push(br);
    }

    if vertex_pts_f.len() != 2 || !f64_distinct_poles_4d(vertex_pts_f[0], vertex_pts_f[1], domains)
    {
        return Ok(None);
    }
    let [br_minus, br_plus]: [RawTracedSupportBranch; 2] =
        branches_vec.try_into().map_err(|_| Error::Singular)?;

    // Certify completeness of an enclosing macroscopic `neck_box` around `p_star_f`:
    for &r_frac in &[0.006, 0.004, 0.0025, 0.0015, 8e-4] {
        let neck_box: [[f64; 2]; 4] = std::array::from_fn(|k| {
            let hw = r_frac * cell_scale[k];
            [
                (p_star_f[k] - hw).max(cell_bounds[k][0]),
                (p_star_f[k] + hw).min(cell_bounds[k][1]),
            ]
        });
        if (0..4).any(|k| {
            !(neck_box[k][0] < vertex_pts_f[0][k]
                && vertex_pts_f[0][k] < neck_box[k][1]
                && neck_box[k][0] < vertex_pts_f[1][k]
                && vertex_pts_f[1][k] < neck_box[k][1])
        }) {
            continue;
        }
        if let Some(eta) = certify_principal_monge_twin_strip_bf(
            a,
            span_a,
            b,
            span_b,
            cell_bounds,
            neck_box,
            &br_minus,
            &br_plus,
            origin_f,
            e_axis,
            e_open,
            256,
        )? {
            return Ok(Some(([br_minus, br_plus], neck_box, eta)));
        }
    }
    Ok(None)
}

pub(super) enum SubUlpRidgeClassification {
    /// Ridge normal height and transverse curvature have strictly the SAME sign everywhere
    /// along the ridge (`h_r * k_perp > 0`): true level set is empty near the ridge!
    NearMissSameSign(RawTracedSupportBranch),
    /// Ridge normal height and transverse curvature have strictly OPPOSITE signs everywhere
    /// (`h_r * k_perp < 0`), splitting into two distinct certified transverse branches!
    TwinTransverse([RawTracedSupportBranch; 2]),
    /// Ridge height changes sign (pinch / tangential bifurcation) or lies below 64 `f64`
    /// UV ULPs so distinct `f64` pcurve representations cannot be certified -> refuse!
    PinchedOrUnresolvable(RawTracedSupportBranch),
}

/// Refine a `f64` ridge station `q_seed` onto the exact 192-bit Monge ridge
/// `((S_A - S_B).e1 = 0, (S_A - S_B).e2 = 0, N_A . (beta_u S_{B,u} + beta_v S_{B,v}) = 0)`
/// with hyperplane/pinned constraint, returning `(q_ridge_bf, h_ridge_bf, k_perp_f64, w_perp_2d, info)`.
#[allow(clippy::too_many_arguments)]
fn refine_ridge_station_bf(
    a: &Surface,
    span_a: [usize; 2],
    b: &Surface,
    span_b: [usize; 2],
    domains: [[f64; 2]; 4],
    domains_bf: [[Bf; 2]; 4],
    widths_bf: [Bf; 4],
    cell_bounds_bf: [[Bf; 2]; 4],
    q_seed: [f64; 4],
    pinned_axis: Option<(usize, Bf)>,
    v_tan_norm: [f64; 4],
    char_len: f64,
) -> Option<([Bf; 4], Bf, f64, [f64; 2], RelativeHessianInfo)> {
    let info = analyze_relative_hessian(a, b, q_seed)?;
    let [k1, k2] = info.eigenvalues;
    let (k_perp, w_perp) = if k1.abs() <= k2.abs() {
        (k2, info.eigenvectors_2d[1])
    } else {
        (k1, info.eigenvectors_2d[0])
    };
    if k_perp.abs() * char_len <= 1e-3 {
        return None;
    }
    let (_, _, beta_b, _) = tangential_curve_direction(&info, domains, Some(v_tan_norm), char_len)?;
    let (e1_b, e2_b, n_chart_b) = exact_chart_normal_bf(info.e1, info.e2).ok()?;
    let beta0 = Bf::from_f64(beta_b[0]).ok()?;
    let beta1 = Bf::from_f64(beta_b[1]).ok()?;

    let mut q = [
        Bf::from_f64(q_seed[0]).ok()?,
        Bf::from_f64(q_seed[1]).ok()?,
        Bf::from_f64(q_seed[2]).ok()?,
        Bf::from_f64(q_seed[3]).ok()?,
    ];
    if let Some((ax, val)) = pinned_axis {
        q[ax] = val;
    }
    let center_norm: [Bf; 4] = [
        q[0].sub_nearest(domains_bf[0][0])
            .div_nearest(widths_bf[0])
            .ok()?,
        q[1].sub_nearest(domains_bf[1][0])
            .div_nearest(widths_bf[1])
            .ok()?,
        q[2].sub_nearest(domains_bf[2][0])
            .div_nearest(widths_bf[2])
            .ok()?,
        q[3].sub_nearest(domains_bf[3][0])
            .div_nearest(widths_bf[3])
            .ok()?,
    ];
    let v_tan_bf = [
        Bf::from_f64(v_tan_norm[0]).ok()?,
        Bf::from_f64(v_tan_norm[1]).ok()?,
        Bf::from_f64(v_tan_norm[2]).ok()?,
        Bf::from_f64(v_tan_norm[3]).ok()?,
    ];
    let s0 = Bf::ONE
        .div_nearest(Bf::from_f64(char_len.max(1e-6)).ok()?)
        .ok()?;

    for _ in 0..14 {
        let ja = eval_surface_point_jets_bf(a, span_a, [q[0], q[1]], 2).ok()?;
        let jb = eval_surface_point_jets_bf(b, span_b, [q[2], q[3]], 2).ok()?;
        let d = sub3_bf(ja.point, jb.point);
        let na = cross3_bf(ja.du, ja.dv);
        let dna_du = add3_bf(cross3_bf(ja.duu, ja.dv), cross3_bf(ja.du, ja.duv));
        let dna_dv = add3_bf(cross3_bf(ja.duv, ja.dv), cross3_bf(ja.du, ja.dvv));
        let sb_p = add3_bf(scale3_bf(jb.du, beta0), scale3_bf(jb.dv, beta1));
        let sb_pu = add3_bf(scale3_bf(jb.duu, beta0), scale3_bf(jb.duv, beta1));
        let sb_pv = add3_bf(scale3_bf(jb.duv, beta0), scale3_bf(jb.dvv, beta1));
        let (f3, row3) = if let Some((ax, val)) = pinned_axis {
            let mut r = [Bf::ZERO; 4];
            r[ax] = Bf::ONE.div_nearest(widths_bf[ax]).ok()?;
            (q[ax].sub_nearest(val).div_nearest(widths_bf[ax]).ok()?, r)
        } else {
            let mut res = Bf::ZERO;
            let mut r = [Bf::ZERO; 4];
            for i in 0..4 {
                let qni = q[i]
                    .sub_nearest(domains_bf[i][0])
                    .div_nearest(widths_bf[i])
                    .ok()?;
                res = res.add_nearest(qni.sub_nearest(center_norm[i]).mul_nearest(v_tan_bf[i]));
                r[i] = v_tan_bf[i].div_nearest(widths_bf[i]).ok()?;
            }
            (res, r)
        };
        let f = [
            s0.mul_nearest(dot3_bf(e1_b, d)),
            s0.mul_nearest(dot3_bf(e2_b, d)),
            dot3_bf(na, sb_p),
            f3,
        ];
        let res_max = f[0]
            .abs()
            .max_val(f[1].abs())
            .max_val(f[2].abs())
            .max_val(f[3].abs());
        if res_max.cmp_val(&Bf::ONE.scale_pow2(-155)) != Ordering::Greater {
            break;
        }
        let mut aug = [
            [
                s0.mul_nearest(dot3_bf(e1_b, ja.du)),
                s0.mul_nearest(dot3_bf(e1_b, ja.dv)),
                s0.mul_nearest(dot3_bf(e1_b, jb.du)).neg(),
                s0.mul_nearest(dot3_bf(e1_b, jb.dv)).neg(),
                f[0].neg(),
            ],
            [
                s0.mul_nearest(dot3_bf(e2_b, ja.du)),
                s0.mul_nearest(dot3_bf(e2_b, ja.dv)),
                s0.mul_nearest(dot3_bf(e2_b, jb.du)).neg(),
                s0.mul_nearest(dot3_bf(e2_b, jb.dv)).neg(),
                f[1].neg(),
            ],
            [
                dot3_bf(dna_du, sb_p),
                dot3_bf(dna_dv, sb_p),
                dot3_bf(na, sb_pu),
                dot3_bf(na, sb_pv),
                f[2].neg(),
            ],
            [row3[0], row3[1], row3[2], row3[3], f[3].neg()],
        ];
        let step = solve_4x4_bf(aug)?;
        let _ = &mut aug;
        for i in 0..4 {
            q[i] = q[i]
                .add_nearest(step[i])
                .max_val(cell_bounds_bf[i][0])
                .min_val(cell_bounds_bf[i][1]);
        }
        if let Some((ax, val)) = pinned_axis {
            q[ax] = val;
        }
    }
    let ja = eval_surface_point_jets_bf(a, span_a, [q[0], q[1]], 0).ok()?;
    let jb = eval_surface_point_jets_bf(b, span_b, [q[2], q[3]], 0).ok()?;
    let h_ridge = dot3_bf(n_chart_b, sub3_bf(ja.point, jb.point));
    Some((q, h_ridge, k_perp, w_perp, info))
}

/// Analyze a non-exact-zero rank-1 candidate ridge `ridge_br` in 192-bit arithmetic,
/// classifying it into `NearMissSameSign`, `TwinTransverse` (with both smooth transverse
/// branches traced via ridge-guided 192-bit predictors + strict side guards and certified
/// by `validate_paired_pcurves`), or `PinchedOrUnresolvable`.
#[allow(clippy::too_many_arguments)]
pub(super) fn analyze_and_trace_sub_ulp_ridge_bf(
    a: &Surface,
    b: &Surface,
    u_spans_a: &[usize],
    v_spans_a: &[usize],
    u_spans_b: &[usize],
    v_spans_b: &[usize],
    ridge_br: RawTracedSupportBranch,
    char_len: f64,
    curve_tol_mm: f64,
) -> BfR<SubUlpRidgeClassification> {
    let axes = [a.axes().0, a.axes().1, b.axes().0, b.axes().1];
    let domains = axes.map(Axis::domain);
    let widths = domains.map(|r| r[1] - r[0]);
    let all_spans = axes.map(spans_of);
    let domains_bf: [[Bf; 2]; 4] = [
        [Bf::from_f64(domains[0][0])?, Bf::from_f64(domains[0][1])?],
        [Bf::from_f64(domains[1][0])?, Bf::from_f64(domains[1][1])?],
        [Bf::from_f64(domains[2][0])?, Bf::from_f64(domains[2][1])?],
        [Bf::from_f64(domains[3][0])?, Bf::from_f64(domains[3][1])?],
    ];
    let widths_bf: [Bf; 4] = [
        Bf::from_f64(widths[0])?,
        Bf::from_f64(widths[1])?,
        Bf::from_f64(widths[2])?,
        Bf::from_f64(widths[3])?,
    ];

    // Sample & refine ridge stations along every segment of `ridge_br`:
    #[derive(Clone)]
    struct RidgeSample {
        q_bf: [Bf; 4],
        h_bf: Bf,
        k_perp: f64,
        w_perp: [f64; 2],
        info: RelativeHessianInfo,
        tan_norm: [f64; 4],
        pinned: Option<(usize, Bf)>,
        cells: [KnotCellId; 2],
        cell_bounds: [[f64; 2]; 4],
        span_a: [usize; 2],
        span_b: [usize; 2],
    }

    let mut samples: Vec<RidgeSample> = Vec::with_capacity(ridge_br.segments.len() + 1);
    let mut all_same_sign = true;
    let mut all_opp_sign = true;

    let n_segs = ridge_br.segments.len();
    for (s_idx, seg) in ridge_br.segments.iter().enumerate() {
        let h_box = exact_pole_4d_box(seg);
        let mid_p = h_box.map(|r| 0.5 * (r[0] + r[1]));
        let dir_seg: [f64; 4] = std::array::from_fn(|k| {
            exact_endpoint_coord(seg, 1, k) - exact_endpoint_coord(seg, 0, k)
        });
        let Some((cells, cell_bounds)) = locate_owning_cell(mid_p, dir_seg, &all_spans) else {
            return Ok(SubUlpRidgeClassification::PinchedOrUnresolvable(ridge_br));
        };
        let span_a = [u_spans_a[cells[0].u], v_spans_a[cells[0].v]];
        let span_b = [u_spans_b[cells[1].u], v_spans_b[cells[1].v]];
        let cb_bf: [[Bf; 2]; 4] = [
            [
                Bf::from_f64(cell_bounds[0][0])?,
                Bf::from_f64(cell_bounds[0][1])?,
            ],
            [
                Bf::from_f64(cell_bounds[1][0])?,
                Bf::from_f64(cell_bounds[1][1])?,
            ],
            [
                Bf::from_f64(cell_bounds[2][0])?,
                Bf::from_f64(cell_bounds[2][1])?,
            ],
            [
                Bf::from_f64(cell_bounds[3][0])?,
                Bf::from_f64(cell_bounds[3][1])?,
            ],
        ];

        const SUB_STEPS: usize = 4;
        let max_sub = if s_idx + 1 == n_segs && !ridge_br.closed {
            SUB_STEPS
        } else {
            SUB_STEPS - 1
        };
        let [d0, d1] = seg.a.axis().domain();
        for sub_k in 0..=max_sub {
            let s_val = if sub_k == 0 {
                d0
            } else if sub_k == SUB_STEPS {
                d1
            } else {
                d0 + (d1 - d0) * (sub_k as f64) / (SUB_STEPS as f64)
            };
            let (Ok(ja_c), Ok(jb_c)) = (seg.a.jet(s_val), seg.b.jet(s_val)) else {
                return Ok(SubUlpRidgeClassification::PinchedOrUnresolvable(ridge_br));
            };
            let q_seed: [f64; 4] = if sub_k == 0 {
                std::array::from_fn(|k| exact_endpoint_coord(seg, 0, k))
            } else if sub_k == SUB_STEPS {
                std::array::from_fn(|k| exact_endpoint_coord(seg, 1, k))
            } else {
                [ja_c[0][0], ja_c[0][1], jb_c[0][0], jb_c[0][1]]
            };
            let raw_t = [
                ja_c[1][0] / widths[0],
                ja_c[1][1] / widths[1],
                jb_c[1][0] / widths[2],
                jb_c[1][1] / widths[3],
            ];
            let len = (raw_t[0] * raw_t[0]
                + raw_t[1] * raw_t[1]
                + raw_t[2] * raw_t[2]
                + raw_t[3] * raw_t[3])
                .sqrt();
            if !len.is_finite() || len <= 1e-15 {
                return Ok(SubUlpRidgeClassification::PinchedOrUnresolvable(ridge_br));
            }
            let tan_norm = raw_t.map(|x| x / len);
            let pinned = if sub_k == 0 || sub_k == SUB_STEPS {
                (0..4).find_map(|k| {
                    if q_seed[k] == cell_bounds[k][0] || q_seed[k] == cell_bounds[k][1] {
                        Bf::from_f64(q_seed[k]).ok().map(|v| (k, v))
                    } else {
                        None
                    }
                })
            } else {
                None
            };
            let Some((q_bf, h_bf, k_perp, w_perp, info)) = refine_ridge_station_bf(
                a, span_a, b, span_b, domains, domains_bf, widths_bf, cb_bf, q_seed, pinned,
                tan_norm, char_len,
            ) else {
                return Ok(SubUlpRidgeClassification::PinchedOrUnresolvable(ridge_br));
            };
            let prod = (h_bf.sign as f64) * k_perp;
            all_same_sign &= prod > 0.0;
            all_opp_sign &= prod < 0.0;
            samples.push(RidgeSample {
                q_bf,
                h_bf,
                k_perp,
                w_perp,
                info,
                tan_norm,
                pinned,
                cells,
                cell_bounds,
                span_a,
                span_b,
            });
        }
    }

    if all_same_sign && !samples.is_empty() {
        return Ok(SubUlpRidgeClassification::NearMissSameSign(ridge_br));
    }
    if !all_opp_sign || samples.len() < 2 {
        return Ok(SubUlpRidgeClassification::PinchedOrUnresolvable(ridge_br));
    }
    if ridge_br.closed {
        let first = samples[0].clone();
        samples.push(RidgeSample {
            q_bf: first.q_bf,
            h_bf: first.h_bf,
            k_perp: first.k_perp,
            w_perp: first.w_perp,
            info: first.info,
            tan_norm: first.tan_norm,
            pinned: first.pinned,
            cells: first.cells,
            cell_bounds: first.cell_bounds,
            span_a: first.span_a,
            span_b: first.span_b,
        });
    }

    // Orient `w_perp` continuously across `samples` so `side = -1` and `side = +1` never swap!
    let mut oriented_perp_xyz: Vec<Point> = Vec::with_capacity(samples.len());
    for (idx, sm) in samples.iter().enumerate() {
        let mut dir = [
            sm.w_perp[0] * sm.info.e1[0] + sm.w_perp[1] * sm.info.e2[0],
            sm.w_perp[0] * sm.info.e1[1] + sm.w_perp[1] * sm.info.e2[1],
            sm.w_perp[0] * sm.info.e1[2] + sm.w_perp[1] * sm.info.e2[2],
        ];
        if idx > 0 && dot_f64(dir, oriented_perp_xyz[idx - 1]) < 0.0 {
            dir = dir.map(|x| -x);
        }
        let Some(u_dir) = unit_f64(dir) else {
            return Ok(SubUlpRidgeClassification::PinchedOrUnresolvable(ridge_br));
        };
        oriented_perp_xyz.push(u_dir);
    }
    if ridge_br.closed && dot_f64(oriented_perp_xyz[0], *oriented_perp_xyz.last().unwrap()) < 0.5 {
        return Ok(SubUlpRidgeClassification::PinchedOrUnresolvable(ridge_br));
    }

    // Trace BOTH twin transverse branches (`side_sign = -1.0` and `side_sign = +1.0`)
    // via Ridge-Guided 192-bit Predictors + Strict Transverse-Offset Side Guards!
    let mut twin_branches: Vec<RawTracedSupportBranch> = Vec::with_capacity(2);
    let mut side_first_pts: Vec<[f64; 4]> = Vec::with_capacity(2);

    for &side_sign in &[-1.0_f64, 1.0_f64] {
        let mut chain: Vec<SubUlpStation> = Vec::with_capacity(samples.len());
        for (idx, sm) in samples.iter().enumerate() {
            if ridge_br.closed && idx + 1 == samples.len() && !chain.is_empty() {
                chain.push(chain[0].clone());
                break;
            }
            let p_dir = oriented_perp_xyz[idx];
            let w2 = [dot_f64(p_dir, sm.info.e1), dot_f64(p_dir, sm.info.e2)];
            let hr = sm.h_bf.to_f64_nearest();
            let r_off = (-2.0 * hr / sm.k_perp).sqrt();
            if !r_off.is_finite() || r_off <= 0.0 {
                return Ok(SubUlpRidgeClassification::PinchedOrUnresolvable(ridge_br));
            }
            let dx = [side_sign * r_off * w2[0], side_sign * r_off * w2[1]];
            let dq = [
                sm.info.ja_inv[0][0] * dx[0] + sm.info.ja_inv[0][1] * dx[1],
                sm.info.ja_inv[1][0] * dx[0] + sm.info.ja_inv[1][1] * dx[1],
                sm.info.jb_inv[0][0] * dx[0] + sm.info.jb_inv[0][1] * dx[1],
                sm.info.jb_inv[1][0] * dx[0] + sm.info.jb_inv[1][1] * dx[1],
            ];
            let cb_bf: [[Bf; 2]; 4] = [
                [
                    Bf::from_f64(sm.cell_bounds[0][0])?,
                    Bf::from_f64(sm.cell_bounds[0][1])?,
                ],
                [
                    Bf::from_f64(sm.cell_bounds[1][0])?,
                    Bf::from_f64(sm.cell_bounds[1][1])?,
                ],
                [
                    Bf::from_f64(sm.cell_bounds[2][0])?,
                    Bf::from_f64(sm.cell_bounds[2][1])?,
                ],
                [
                    Bf::from_f64(sm.cell_bounds[3][0])?,
                    Bf::from_f64(sm.cell_bounds[3][1])?,
                ],
            ];
            let mut guess_bf = [Bf::ZERO; 4];
            for k in 0..4 {
                guess_bf[k] = sm.q_bf[k].add_nearest(Bf::from_f64(dq[k])?);
            }
            let center_norm: [Bf; 4] = [
                sm.q_bf[0]
                    .sub_nearest(domains_bf[0][0])
                    .div_nearest(widths_bf[0])?,
                sm.q_bf[1]
                    .sub_nearest(domains_bf[1][0])
                    .div_nearest(widths_bf[1])?,
                sm.q_bf[2]
                    .sub_nearest(domains_bf[2][0])
                    .div_nearest(widths_bf[2])?,
                sm.q_bf[3]
                    .sub_nearest(domains_bf[3][0])
                    .div_nearest(widths_bf[3])?,
            ];
            let normal_bf = [
                Bf::from_f64(sm.tan_norm[0])?,
                Bf::from_f64(sm.tan_norm[1])?,
                Bf::from_f64(sm.tan_norm[2])?,
                Bf::from_f64(sm.tan_norm[3])?,
            ];
            let Some(solved) = correct_transverse_hyperplane_bf(
                a,
                sm.span_a,
                b,
                sm.span_b,
                domains_bf,
                widths_bf,
                cb_bf,
                guess_bf,
                center_norm,
                normal_bf,
                sm.pinned,
                None,
            ) else {
                return Ok(SubUlpRidgeClassification::PinchedOrUnresolvable(ridge_br));
            };

            // Strict Side Guard in 192-bit `Bf`: `(S_A(solved) - S_A(q_ridge)) . p_dir` must
            // have strict `side_sign` so Newton never jumped across the ridge!
            let ja_ridge = eval_surface_point_jets_bf(a, sm.span_a, [sm.q_bf[0], sm.q_bf[1]], 0)?;
            let ja_sol = eval_surface_point_jets_bf(a, sm.span_a, [solved[0], solved[1]], 0)?;
            let p_dir_bf = point_to_bf3(p_dir)?;
            let side_val = dot3_bf(p_dir_bf, sub3_bf(ja_sol.point, ja_ridge.point));
            if (side_sign > 0.0 && side_val.sign <= 0) || (side_sign < 0.0 && side_val.sign >= 0) {
                return Ok(SubUlpRidgeClassification::PinchedOrUnresolvable(ridge_br));
            }
            if idx == samples.len() / 2 {
                side_first_pts.push(solved.map(Bf::to_f64_nearest));
            }

            let Some((tm, t_xyz, ang)) = transverse_tangent_norm4_bf(
                a,
                sm.span_a,
                b,
                sm.span_b,
                widths_bf,
                solved,
                sm.tan_norm,
            ) else {
                return Ok(SubUlpRidgeClassification::PinchedOrUnresolvable(ridge_br));
            };

            // Record knot transition when adjacent ridge samples belong to different knot cells:
            if let Some(prev_st) = chain.last_mut() {
                if prev_st.cells != sm.cells {
                    let prev_f = prev_st.p_bf.map(Bf::to_f64_nearest);
                    let crossed: [bool; 4] =
                        std::array::from_fn(|k| prev_st.cell_bounds[k] != sm.cell_bounds[k]);
                    let diff_t: [f64; 4] = std::array::from_fn(|k| tm[k] - prev_st.t_norm[k]);
                    let rel_gap = (diff_t[0] * diff_t[0]
                        + diff_t[1] * diff_t[1]
                        + diff_t[2] * diff_t[2]
                        + diff_t[3] * diff_t[3])
                        .sqrt();
                    let may_crease = (0..4).any(|i| {
                        crossed[i]
                            && axes[i].knots().iter().filter(|&&t| t == prev_f[i]).count()
                                >= axes[i].degree()
                    });
                    let joint = if rel_gap <= 1e-6 {
                        KnotJoint::Smooth
                    } else if may_crease {
                        KnotJoint::Crease
                    } else {
                        return Ok(SubUlpRidgeClassification::PinchedOrUnresolvable(ridge_br));
                    };
                    let pa = a.jet_ordered(prev_f[0], prev_f[1], 0)?[0][0];
                    let pb = b.jet_ordered(prev_f[2], prev_f[3], 0)?[0][0];
                    let turn_deg = norm(cross(prev_st.t_xyz, t_xyz))
                        .atan2(dot_f64(prev_st.t_xyz, t_xyz))
                        .to_degrees();
                    prev_st.knot_event_after = Some(KnotEvent {
                        native: prev_f,
                        crossed,
                        joint,
                        relative_derivative_gap: rel_gap,
                        world_turn_deg: turn_deg,
                        world_gap_mm: distance(pa, pb),
                        normalized_restart_gap: 0.0,
                    });
                }
            }

            chain.push(SubUlpStation {
                p_bf: solved,
                t_norm: tm,
                t_xyz,
                ang_deg: ang,
                cells: sm.cells,
                cell_bounds: sm.cell_bounds,
                span_a: sm.span_a,
                span_b: sm.span_b,
                knot_event_after: None,
            });
        }

        let Some(br) = assemble_branch_from_stations_bf(
            a,
            b,
            domains,
            domains_bf,
            widths_bf,
            &chain,
            ridge_br.closed,
            curve_tol_mm,
        ) else {
            return Ok(SubUlpRidgeClassification::PinchedOrUnresolvable(ridge_br));
        };
        twin_branches.push(br);
    }

    if side_first_pts.len() != 2
        || !f64_distinct_poles_4d(side_first_pts[0], side_first_pts[1], domains)
    {
        return Ok(SubUlpRidgeClassification::PinchedOrUnresolvable(ridge_br));
    }
    let Ok(pair) = twin_branches.try_into() else {
        return Ok(SubUlpRidgeClassification::PinchedOrUnresolvable(ridge_br));
    };
    Ok(SubUlpRidgeClassification::TwinTransverse(pair))
}

/// Find the closest in-cell curve segment to `ranges` (within `1.5` box-widths) and extract
/// a right-handed orthonormal tangent frame `(origin, e1, e2)` of `S_A` directly ON the curve
/// at `seg.a`'s midpoint (avoiding off-curve bounding-box chord drift on curved ridges!).
fn closest_ridge_segment_tangent_frame(
    a: &Surface,
    cell_bounds: [[f64; 2]; 4],
    ranges: [[f64; 2]; 4],
    segments: &[PairedPcurveSegment],
    full_domains: [[f64; 2]; 4],
) -> Option<(Point, Point, Point)> {
    let widths = full_domains.map(|r| (r[1] - r[0]).max(1e-12));
    let pad: [f64; 4] = std::array::from_fn(|k| {
        let sc = full_domains[k][1]
            .abs()
            .max(full_domains[k][0].abs())
            .max(widths[k]);
        (128.0 * f64::EPSILON * sc).next_up()
    });
    let near: [f64; 4] = std::array::from_fn(|k| 1.5 * (ranges[k][1] - ranges[k][0]) + pad[k]);
    let center: [f64; 4] = ranges.map(|r| 0.5 * (r[0] + r[1]));

    let mut best: Option<((f64, f64), &PairedPcurveSegment)> = None;
    for seg in segments {
        if !segment_in_cell(seg, cell_bounds, pad) {
            continue;
        }
        let h = exact_pole_4d_box(seg);
        if !(0..4).all(|k| h[k][1] + near[k] >= ranges[k][0] && ranges[k][1] + near[k] >= h[k][0]) {
            continue;
        }
        let mut d2 = 0.0_f64;
        let mut c2 = 0.0_f64;
        for k in 0..4 {
            let gap = if ranges[k][1] < h[k][0] {
                h[k][0] - ranges[k][1]
            } else if h[k][1] < ranges[k][0] {
                ranges[k][0] - h[k][1]
            } else {
                0.0
            };
            let gn = gap / widths[k];
            d2 += gn * gn;
            let cn = (0.5 * (h[k][0] + h[k][1]) - center[k]) / widths[k];
            c2 += cn * cn;
        }
        let score = (d2, c2);
        if best.as_ref().is_none_or(|&(b_sc, _)| score < b_sc) {
            best = Some((score, seg));
        }
    }
    let (_, seg) = best?;
    let [lo, hi] = seg.a.axis().domain();
    let mut best_s = 0.5 * (lo + hi);
    let mut best_ds2 = f64::INFINITY;
    for k_s in 0..=4 {
        let s_try = lo + (hi - lo) * (k_s as f64) / 4.0;
        if let (Ok(pa), Ok(pb)) = (seg.a.bezier_point(s_try), seg.b.bezier_point(s_try)) {
            let q = [pa[0], pa[1], pb[0], pb[1]];
            let ds2: f64 = (0..4)
                .map(|k| {
                    let d = (q[k] - center[k]) / widths[k];
                    d * d
                })
                .sum();
            if ds2 < best_ds2 {
                best_ds2 = ds2;
                best_s = s_try;
            }
        }
    }
    let ja_c = seg.a.jet(best_s).ok()?;
    let js = a.jet_ordered(ja_c[0][0], ja_c[0][1], 1).ok()?;
    let n_unit = unit_f64(cross(js[1][0], js[0][1]))?;
    let raw_t = [
        js[1][0][0] * ja_c[1][0] + js[0][1][0] * ja_c[1][1],
        js[1][0][1] * ja_c[1][0] + js[0][1][1] * ja_c[1][1],
        js[1][0][2] * ja_c[1][0] + js[0][1][2] * ja_c[1][1],
    ];
    let e2 = unit_f64(cross(n_unit, raw_t))?;
    let e1 = unit_f64(cross(e2, n_unit))?;
    Some((js[0][0], e1, e2))
}

/// Inner certified `x1` span `(x1_min_inner, x1_max_inner)` of a single connected open chain
/// of `segments` inside `cell_bounds`, ensuring end-of-cell `margin` overhang never pushes
/// `[x1_lo, x1_hi]` past the cell boundary endpoint of the traced ridge/branch.
fn cell_branch_x1_inner_span(
    a: &Surface,
    span_a: [usize; 2],
    cell_bounds: [[f64; 2]; 4],
    segments: &[PairedPcurveSegment],
    pad: [f64; 4],
    origin: Point,
    e1: Point,
) -> IvR<Option<(f64, f64)>> {
    let in_cell: Vec<&PairedPcurveSegment> = segments
        .iter()
        .filter(|seg| segment_in_cell(seg, cell_bounds, pad))
        .collect();
    if in_cell.is_empty() {
        return Ok(None);
    }
    for w in in_cell.windows(2) {
        let joined =
            (0..4).all(|k| exact_endpoint_coord(w[0], 1, k) == exact_endpoint_coord(w[1], 0, k));
        if !joined {
            return Ok(None);
        }
    }
    let first = in_cell[0];
    let last = *in_cell.last().unwrap();
    let [d0, _] = first.a.axis().domain();
    let [_, d1] = last.a.axis().domain();
    let x_first = eval_seg_monge_x1_iv(a, span_a, first, d0, origin, e1)?;
    let x_last = eval_seg_monge_x1_iv(a, span_a, last, d1, origin, e1)?;
    if x_first.hi < x_last.lo {
        Ok(Some((x_first.hi, x_last.lo)))
    } else if x_last.hi < x_first.lo {
        Ok(Some((x_last.hi, x_first.lo)))
    } else {
        Ok(None)
    }
}

/// Slice each connected in-cell chain of `segments` into 28 uniform ~55%-overlapping
/// sub-arc 4D boxes (`~0.10 * cell_scale` wide with `~0.063 * cell_scale` seam overlap,
/// independent of whether `segments` has 1, 16, or 64 Bézier spans) so every `depth >= 17..19`
/// 4D box near the ridge fits strictly inside a single pre-certified 2D Monge chart!
pub(super) fn ridge_precert_boxes(
    segments: &[PairedPcurveSegment],
    cell_bounds: [[f64; 2]; 4],
    full_domains: [[f64; 2]; 4],
) -> IvR<Vec<[[f64; 2]; 4]>> {
    let pad: [f64; 4] = std::array::from_fn(|k| {
        let sc = full_domains[k][1]
            .abs()
            .max(full_domains[k][0].abs())
            .max(full_domains[k][1] - full_domains[k][0]);
        (128.0 * f64::EPSILON * sc).next_up()
    });
    let cell_scale = cell_bounds.map(|r| r[1] - r[0]);
    let margin = cell_scale.map(|w| 0.010 * w);

    let in_cell: Vec<&PairedPcurveSegment> = segments
        .iter()
        .filter(|seg| segment_in_cell(seg, cell_bounds, pad))
        .collect();
    if in_cell.is_empty() {
        return Ok(Vec::new());
    }

    let union_hull = |a: [[f64; 2]; 4], b: [[f64; 2]; 4]| -> [[f64; 2]; 4] {
        std::array::from_fn(|k| [a[k][0].min(b[k][0]), a[k][1].max(b[k][1])])
    };

    // Partition `in_cell` into contiguous joined chains:
    let mut chains: Vec<&[&PairedPcurveSegment]> = Vec::new();
    let mut start = 0usize;
    for i in 1..in_cell.len() {
        let joined = (0..4).all(|k| {
            exact_endpoint_coord(in_cell[i - 1], 1, k) == exact_endpoint_coord(in_cell[i], 0, k)
        });
        if !joined {
            chains.push(&in_cell[start..i]);
            start = i;
        }
    }
    chains.push(&in_cell[start..]);

    let mut raw_hulls: Vec<[[f64; 2]; 4]> = Vec::new();
    for chain in chains {
        let m_f = chain.len() as f64;
        let n_win = 28usize;
        let win_u = (2.2 * m_f / (n_win as f64)).min(m_f);
        let steps = if win_u >= m_f { 1 } else { n_win };
        for w_idx in 0..steps {
            let u0 = if steps == 1 {
                0.0
            } else {
                (m_f - win_u) * (w_idx as f64) / ((steps - 1) as f64)
            };
            let u1 = (u0 + win_u).min(m_f);
            let i_start = (u0.floor() as usize).min(chain.len() - 1);
            let i_end = ((u1.ceil() as usize).max(i_start + 1)).min(chain.len());
            let mut hull_opt: Option<[[f64; 2]; 4]> = None;
            for (offset, seg) in chain[i_start..i_end].iter().enumerate() {
                let idx = i_start + offset;
                let f_lo = (u0 - (idx as f64)).clamp(0.0, 1.0);
                let f_hi = (u1 - (idx as f64)).clamp(0.0, 1.0);
                if f_hi <= f_lo + 1e-12 {
                    continue;
                }
                let [d0, d1] = seg.a.axis().domain();
                let s_lo = if f_lo <= 1e-12 {
                    d0
                } else {
                    d0 + f_lo * (d1 - d0)
                };
                let s_hi = if f_hi >= 1.0 - 1e-12 {
                    d1
                } else {
                    d0 + f_hi * (d1 - d0)
                };
                let sh = if s_lo == d0 && s_hi == d1 {
                    exact_pole_4d_box(seg)
                } else {
                    sub_segment_4d_hull_iv(seg, s_lo, s_hi)?
                };
                hull_opt = Some(hull_opt.map_or(sh, |acc| union_hull(acc, sh)));
            }
            if let Some(h) = hull_opt {
                raw_hulls.push(h);
            }
        }
    }

    Ok(raw_hulls
        .into_iter()
        .map(|h| {
            std::array::from_fn(|k| {
                [
                    (h[k][0] - margin[k]).max(cell_bounds[k][0]),
                    (h[k][1] + margin[k]).min(cell_bounds[k][1]),
                ]
            })
        })
        .collect())
}

/// Fast pure-`f64` Phase 2/3 query against pre-certified 2D Monge ridge charts!
/// - When `require_both_inside_r == true` (`NearMissSameSign`), verifies `B_A \subseteq hat_a`,
///   `B_B \subseteq hat_b`, AND both `\pi_A(B_A) \subseteq R_c` and `\pi_B(B_B) \subseteq R_c`,
///   guaranteeing `||S_A(q_A) - S_B(q_B)||_2 >= chart.metric_value` for ALL `(q_A, q_B) \in B_A \times B_B`
///   by convexity of `R_c`, 2D MVT on `z_B`, and Cauchy-Schwarz on `M_B`!
/// - When `require_both_inside_r == false` (`TwinTransverse`), verifies `B_A \subseteq hat_a`,
///   `B_B \subseteq hat_b`, and non-empty `\pi_A(B_A) \cap \pi_B(B_B) \subseteq R_c`, guaranteeing
///   any root of `S_A(q_A) = S_B(q_B)` in `B_A \times B_B` lies on `(br_minus, br_plus)`!
pub(super) fn precertified_ridge_chart_covers_box(
    a: &Surface,
    b: &Surface,
    pair_id: [KnotCellId; 2],
    work: &RefinedCandidate,
    charts: &[PreCertifiedMongeRidgeChart],
    require_both_inside_r: bool,
) -> IvR<Option<f64>> {
    for ch in charts {
        if ch.cells != pair_id {
            continue;
        }
        if work.a_uv[0][0] < ch.hat_a[0][0]
            || work.a_uv[0][1] > ch.hat_a[0][1]
            || work.a_uv[1][0] < ch.hat_a[1][0]
            || work.a_uv[1][1] > ch.hat_a[1][1]
            || work.b_uv[0][0] < ch.hat_b[0][0]
            || work.b_uv[0][1] > ch.hat_b[0][1]
            || work.b_uv[1][0] < ch.hat_b[1][0]
            || work.b_uv[1][1] > ch.hat_b[1][1]
        {
            continue;
        }
        let xa = monge_xy_box_iv(a, ch.span_a, work.a_uv, ch.origin, ch.e1, ch.e2)?;
        let xb = monge_xy_box_iv(b, ch.span_b, work.b_uv, ch.origin, ch.e1, ch.e2)?;
        if require_both_inside_r {
            let e1_norm_up =
                (ch.e1[0].hypot(ch.e1[1]).hypot(ch.e1[2]) * (1.0 + 8.0 * f64::EPSILON)).next_up();
            let e2_norm_up =
                (ch.e2[0].hypot(ch.e2[1]).hypot(ch.e2[2]) * (1.0 + 8.0 * f64::EPSILON)).next_up();
            let e_norm_up = e1_norm_up.max(e2_norm_up).max(1.0);
            let delta_star = (ch.metric_value * e_norm_up).next_up();
            if !delta_star.is_finite() {
                continue;
            }
            if (xa[0].hi + delta_star).next_up() < xb[0].lo
                || (xb[0].hi + delta_star).next_up() < xa[0].lo
                || (xa[1].hi + delta_star).next_up() < xb[1].lo
                || (xb[1].hi + delta_star).next_up() < xa[1].lo
            {
                return Ok(Some(ch.metric_value));
            }
            let i1_lo = (xa[0].lo.max(xb[0].lo) - delta_star).next_down();
            let i1_hi = (xa[0].hi.min(xb[0].hi) + delta_star).next_up();
            let i2_lo = (xa[1].lo.max(xb[1].lo) - delta_star).next_down();
            let i2_hi = (xa[1].hi.min(xb[1].hi) + delta_star).next_up();
            if i1_lo <= i1_hi
                && i2_lo <= i2_hi
                && ch.x1_range[0] <= i1_lo
                && i1_hi <= ch.x1_range[1]
                && ch.x2_range[0] <= i2_lo
                && i2_hi <= ch.x2_range[1]
            {
                return Ok(Some(ch.metric_value));
            }
        } else {
            let x1_lo = xa[0].lo.max(xb[0].lo);
            let x1_hi = xa[0].hi.min(xb[0].hi);
            let x2_lo = xa[1].lo.max(xb[1].lo);
            let x2_hi = xa[1].hi.min(xb[1].hi);
            if x1_lo <= x1_hi
                && x2_lo <= x2_hi
                && ch.x1_range[0] <= x1_lo
                && x1_hi <= ch.x1_range[1]
                && ch.x2_range[0] <= x2_lo
                && x2_hi <= ch.x2_range[1]
            {
                return Ok(Some(ch.metric_value));
            }
        }
    }
    Ok(None)
}

#[allow(clippy::too_many_arguments)]
pub(super) fn certify_twin_ridge_strip_chart_bf(
    a: &Surface,
    span_a: [usize; 2],
    b: &Surface,
    span_b: [usize; 2],
    cells: [KnotCellId; 2],
    cell_bounds: [[f64; 2]; 4],
    work: &RefinedCandidate,
    br_minus: &RawTracedSupportBranch,
    br_plus: &RawTracedSupportBranch,
    extra_x2_pad: f64,
) -> IvR<Option<PreCertifiedMongeRidgeChart>> {
    let ranges = [work.a_uv[0], work.a_uv[1], work.b_uv[0], work.b_uv[1]];
    let full_domains = [
        a.axes().0.domain(),
        a.axes().1.domain(),
        b.axes().0.domain(),
        b.axes().1.domain(),
    ];
    let Some((origin, e1, e2)) = closest_ridge_segment_tangent_frame(
        a,
        cell_bounds,
        ranges,
        &br_minus.segments,
        full_domains,
    ) else {
        return Ok(None);
    };
    certify_principal_monge_twin_strip_bf_chart(
        a,
        span_a,
        b,
        span_b,
        cells,
        cell_bounds,
        ranges,
        br_minus,
        br_plus,
        origin,
        e1,
        e2,
        extra_x2_pad,
        64,
    )
}

/// Certify a 4D box `work` straddling a sub-ULP twin-branch ridge `(br_minus, br_plus)`
/// via `certify_principal_monge_twin_strip_bf`!
#[allow(clippy::too_many_arguments)]
pub(super) fn certified_twin_ridge_strip_explains_box_bf(
    a: &Surface,
    span_a: [usize; 2],
    b: &Surface,
    span_b: [usize; 2],
    cell_bounds: [[f64; 2]; 4],
    work: &RefinedCandidate,
    br_minus: &RawTracedSupportBranch,
    br_plus: &RawTracedSupportBranch,
    _char_len: f64,
) -> IvR<Option<f64>> {
    Ok(certify_twin_ridge_strip_chart_bf(
        a,
        span_a,
        b,
        span_b,
        [KnotCellId { u: 0, v: 0 }; 2],
        cell_bounds,
        work,
        br_minus,
        br_plus,
        0.0,
    )?
    .map(|c| c.metric_value))
}

#[allow(clippy::too_many_arguments)]
pub(super) fn certify_near_miss_ridge_strip_chart_bf(
    a: &Surface,
    span_a: [usize; 2],
    b: &Surface,
    span_b: [usize; 2],
    cells: [KnotCellId; 2],
    cell_bounds: [[f64; 2]; 4],
    work: &RefinedCandidate,
    ridge_br: &RawTracedSupportBranch,
    char_len: f64,
    extra_x2_pad: f64,
) -> IvR<Option<PreCertifiedMongeRidgeChart>> {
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
    let Some((origin, e1, e2)) = closest_ridge_segment_tangent_frame(
        a,
        cell_bounds,
        ranges,
        &ridge_br.segments,
        full_domains,
    ) else {
        return Ok(None);
    };

    let xa_box = monge_xy_box_iv(a, span_a, [ranges[0], ranges[1]], origin, e1, e2)?;
    let xb_box = monge_xy_box_iv(b, span_b, [ranges[2], ranges[3]], origin, e1, e2)?;
    if xa_box[0].hi < xb_box[0].lo
        || xb_box[0].hi < xa_box[0].lo
        || xa_box[1].hi < xb_box[1].lo
        || xb_box[1].hi < xa_box[1].lo
    {
        return Ok(None);
    }
    let mut x1_lo = xa_box[0].lo.max(xb_box[0].lo);
    let mut x1_hi = xa_box[0].hi.min(xb_box[0].hi);
    if !ridge_br.closed {
        if let Some((br_lo, br_hi)) =
            cell_branch_x1_inner_span(a, span_a, cell_bounds, &ridge_br.segments, pad, origin, e1)?
        {
            x1_lo = x1_lo.max(br_lo);
            x1_hi = x1_hi.min(br_hi);
        }
    }
    if !x1_lo.is_finite()
        || !x1_hi.is_finite()
        || x1_lo >= x1_hi
        || (x1_hi - x1_lo) > 0.32 * char_len
    {
        return Ok(None);
    }

    // Fast `f64` Monge pre-check on `ranges` before running any 192-bit trough solves!
    let x_pre = [xa_box[0].hull(xb_box[0]), xa_box[1].hull(xb_box[1])];
    let ca_pre = [
        0.5 * (ranges[0][0] + ranges[0][1]),
        0.5 * (ranges[1][0] + ranges[1][1]),
    ];
    let cb_pre = [
        0.5 * (ranges[2][0] + ranges[2][1]),
        0.5 * (ranges[3][0] + ranges[3][1]),
    ];
    let Some((_, sa_pre)) = build_verified_exact_monge_chart_iv(
        a,
        span_a,
        [cell_bounds[0], cell_bounds[1]],
        [ranges[0], ranges[1]],
        ca_pre,
        origin,
        x_pre,
        e1,
        e2,
    )?
    else {
        return Ok(None);
    };
    let Some((_, sb_pre)) = build_verified_exact_monge_chart_iv(
        b,
        span_b,
        [cell_bounds[2], cell_bounds[3]],
        [ranges[2], ranges[3]],
        cb_pre,
        origin,
        x_pre,
        e1,
        e2,
    )?
    else {
        return Ok(None);
    };
    let h22_pre = sa_pre.hess[1][1].sub(sb_pre.hess[1][1])?;
    if !(h22_pre.lo > 0.0 || h22_pre.hi < 0.0) {
        return Ok(None);
    }

    let (e1_bf, e2_bf, n_chart_bf) = exact_chart_normal_bf(e1, e2)?;
    let origin_bf = point_to_bf3(origin)?;
    let cell_bounds_bf: [[Bf; 2]; 4] = [
        [
            Bf::from_f64(cell_bounds[0][0])?,
            Bf::from_f64(cell_bounds[0][1])?,
        ],
        [
            Bf::from_f64(cell_bounds[1][0])?,
            Bf::from_f64(cell_bounds[1][1])?,
        ],
        [
            Bf::from_f64(cell_bounds[2][0])?,
            Bf::from_f64(cell_bounds[2][1])?,
        ],
        [
            Bf::from_f64(cell_bounds[3][0])?,
            Bf::from_f64(cell_bounds[3][1])?,
        ],
    ];
    let _ = tangent_frame;

    let parts = (((x1_hi - x1_lo) / 0.005).ceil() as usize).clamp(1, 64);
    if (((x1_hi - x1_lo) / 0.005).ceil() as usize) > 64 {
        return Ok(None);
    }
    let mut ext = ranges;
    let mut fits = Vec::with_capacity(parts);
    for p in 0..parts {
        let sl = if p == 0 {
            x1_lo
        } else {
            x1_lo + (x1_hi - x1_lo) * (p as f64) / (parts as f64)
        };
        let sr = if p + 1 == parts {
            x1_hi
        } else {
            x1_lo + (x1_hi - x1_lo) * ((p + 1) as f64) / (parts as f64)
        };
        let Some((_, q_seed, _, hr)) = span_branch_on_x1_slab_bf(
            a,
            span_a,
            cell_bounds,
            &ridge_br.segments,
            ridge_br.closed,
            pad,
            origin,
            e1,
            origin_bf,
            e1_bf,
            e2_bf,
            [sl, sr],
        )?
        else {
            return Ok(None);
        };
        let Some((c_r, _, sa, sb)) = fit_monge_trough_cubic_on_slab_bf(
            a,
            span_a,
            b,
            span_b,
            cell_bounds_bf,
            origin_bf,
            e1_bf,
            e2_bf,
            n_chart_bf,
            [sl, sr],
            q_seed,
        )?
        else {
            return Ok(None);
        };
        for k in 0..4 {
            ext[k][0] = ext[k][0].min(hr[k][0]);
            ext[k][1] = ext[k][1].max(hr[k][1]);
        }
        fits.push(([sl, sr], c_r, sa, sb));
    }

    let base_x_target = monge_xy_hull_of_box4(
        a,
        span_a,
        [ext[0], ext[1]],
        b,
        span_b,
        [ext[2], ext[3]],
        origin,
        e1,
        e2,
    )?;
    let min_x2_pad = (1e-4 * char_len).max(1e-6);
    let ca_mid = [0.5 * (ext[0][0] + ext[0][1]), 0.5 * (ext[1][0] + ext[1][1])];
    let cb_mid = [0.5 * (ext[2][0] + ext[2][1]), 0.5 * (ext[3][0] + ext[3][1])];
    let x2_trials: [f64; 4] = [
        extra_x2_pad.max(min_x2_pad),
        (0.7 * extra_x2_pad).max(min_x2_pad),
        (0.45 * extra_x2_pad).max(min_x2_pad),
        min_x2_pad,
    ];
    let mut chart_stats = None;
    for pad2 in x2_trials {
        let xt = [
            Iv::checked(
                base_x_target[0].lo.next_down().next_down(),
                base_x_target[0].hi.next_up().next_up(),
            )?,
            Iv::checked(
                (base_x_target[1].lo - pad2).next_down().next_down(),
                (base_x_target[1].hi + pad2).next_up().next_up(),
            )?,
        ];
        let Some((ha, sa_st)) = build_verified_exact_monge_chart_iv(
            a,
            span_a,
            [cell_bounds[0], cell_bounds[1]],
            [ext[0], ext[1]],
            ca_mid,
            origin,
            xt,
            e1,
            e2,
        )?
        else {
            continue;
        };
        let Some((hb, sb_st)) = build_verified_exact_monge_chart_iv(
            b,
            span_b,
            [cell_bounds[2], cell_bounds[3]],
            [ext[2], ext[3]],
            cb_mid,
            origin,
            xt,
            e1,
            e2,
        )?
        else {
            continue;
        };
        let h22_try = sa_st.hess[1][1].sub(sb_st.hess[1][1])?;
        if h22_try.lo > 0.0 || h22_try.hi < 0.0 {
            chart_stats = Some((xt, ha, hb, sa_st, sb_st, h22_try));
            break;
        }
    }
    let Some((x_target, hat_a, hat_b, stats_a, stats_b, h22)) = chart_stats else {
        return Ok(None);
    };

    let (sigma, c2_f): (i8, f64) = if h22.lo > 0.0 {
        (1, h22.lo)
    } else if h22.hi < 0.0 {
        (-1, -h22.hi)
    } else {
        return Ok(None);
    };
    let two_c2_min = (2.0 * c2_f).next_down();
    if !two_c2_min.is_finite() || two_c2_min <= 0.0 {
        return Ok(None);
    }
    let two_c2_min_bf = Bf::from_f64(two_c2_min)?;

    let mut min_abs_h_bf: Option<Bf> = None;
    for ([sl, sr], c_r, sa, sb) in fits {
        let sl_bf = Bf::from_f64(sl)?;
        let sr_bf = Bf::from_f64(sr)?;
        let x1_mid = sl_bf.add_nearest(sr_bf).scale_pow2(-1);
        let h_slab = x1_mid
            .sub_dir(sl_bf, RoundDir::Up)
            .max_val(sr_bf.sub_dir(x1_mid, RoundDir::Up));
        let rp = SymRadiusPowers::new(h_slab)?;

        let mut x1_poly = [Bf::ZERO; 8];
        x1_poly[0] = x1_mid;
        x1_poly[1] = Bf::ONE;
        let mut x2_mid = [Bf::ZERO; 8];
        x2_mid[..4].copy_from_slice(&c_r);

        let Some((h0_iv, g2_abs_max)) = eval_exact_monge_height_and_x2_slope_on_xy_curve_bf(
            a, span_a, hat_a, sa, &stats_a, b, span_b, hat_b, sb, &stats_b, origin_bf, e1_bf,
            e2_bf, n_chart_bf, &x1_poly, &x2_mid, x_target, &rp,
        )?
        else {
            return Ok(None);
        };
        let f_mid = if sigma > 0 { h0_iv } else { h0_iv.neg() };
        if f_mid.lo.sign <= 0 {
            return Ok(None);
        }

        // Exact 1D Lagrange Convexity Minimum Theorem on `x2 in [x_target[1].lo, x_target[1].hi]`:
        // Since `\sigma \partial_{x2}^2 h_chart >= c2_f > 0` everywhere on `x_target`,
        // `\sigma h_chart(x1(s), x2) >= f_mid.lo - G_max^2 / (2 * c2_f)` for all `s, x2`!
        let g_sq_up = g2_abs_max.mul_dir(g2_abs_max, RoundDir::Up);
        let drop_up = g_sq_up.div_dir(two_c2_min_bf, RoundDir::Up)?;
        let slab_lb = f_mid.lo.sub_dir(drop_up, RoundDir::Down);
        if slab_lb.sign <= 0 {
            return Ok(None);
        }
        min_abs_h_bf = Some(min_abs_h_bf.map_or(slab_lb, |m| m.min_val(slab_lb)));
    }

    let Some(best_bf) = min_abs_h_bf else {
        return Ok(None);
    };
    let euclid_lower = (best_bf.to_f64_down() / stats_b.m_vec_max).next_down();
    if euclid_lower.is_finite() && euclid_lower > 0.0 {
        Ok(Some(PreCertifiedMongeRidgeChart {
            cells,
            span_a,
            span_b,
            hat_a,
            hat_b,
            origin,
            e1,
            e2,
            x1_range: [x1_lo, x1_hi],
            x2_range: [x_target[1].lo, x_target[1].hi],
            metric_value: euclid_lower,
        }))
    } else {
        Ok(None)
    }
}

/// Fast outward-padded 4D Bézier pole-box overlap check so `depth >= 24` 192-bit ridge
/// fallbacks only run on 4D boxes that actually touch the traced ridge / twin branch
/// (never on off-ridge flanking boxes separated by standard `f64` enclosures).
pub(super) fn box4_touches_branch_segments(
    box4: [[f64; 2]; 4],
    segments: &[PairedPcurveSegment],
    full_domains: [[f64; 2]; 4],
) -> bool {
    let pad: [f64; 4] = std::array::from_fn(|k| {
        let w = (full_domains[k][1] - full_domains[k][0]).max(1.0);
        (2e-4 * w).next_up()
    });
    segments.iter().any(|seg| {
        let h = exact_pole_4d_box(seg);
        (0..4).all(|k| h[k][1] + pad[k] >= box4[k][0] && box4[k][1] + pad[k] >= h[k][0])
    })
}

/// Certify separation (`S_A != S_B`, returning positive 3D Euclidean `gap_lower_mm`)
/// of a 4D box `work` near a sub-ULP same-signed curved near-miss ridge `ridge_br`
/// using the 1D Convex Ridge Minimum Theorem in `Taylor8Bf`!
#[allow(clippy::too_many_arguments)]
pub(super) fn certified_near_miss_ridge_strip_separates_box_bf(
    a: &Surface,
    span_a: [usize; 2],
    b: &Surface,
    span_b: [usize; 2],
    cell_bounds: [[f64; 2]; 4],
    work: &RefinedCandidate,
    ridge_br: &RawTracedSupportBranch,
    char_len: f64,
) -> IvR<Option<f64>> {
    Ok(certify_near_miss_ridge_strip_chart_bf(
        a,
        span_a,
        b,
        span_b,
        [KnotCellId { u: 0, v: 0 }; 2],
        cell_bounds,
        work,
        ridge_br,
        char_len,
        0.0,
    )?
    .map(|c| c.metric_value))
}
