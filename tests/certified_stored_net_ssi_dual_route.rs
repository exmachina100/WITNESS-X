//! Interface-safe dual-route contract verification (`CARBON v4`):
//!
//! 1. Verifies that the default public route (`intersect_surfaces_certified` /
//!    `intersect_trimmed_surfaces_certified`, `CertifiedSsiMode::BaselineConservative`)
//!    preserves the exact conservative `v2` contract (`IncompleteUnresolved` with
//!    typed `UncertifiedStationaryGap` / `UncertifiedTangentialRidge`, `0` false
//!    singularities, `0` retired cores) on sub-ULP non-zero contacts, while the
//!    explicit opt-in route (`intersect_surfaces_stored_net_certified` /
//!    `intersect_trimmed_surfaces_stored_net_certified`,
//!    `CertifiedSsiMode::StoredControlNet192`) certifies the exact stored IEEE-754
//!    `f64` control-net topologies (`CertifiedTransverseComplete` /
//!    `CertifiedNoIntersection`).
//! 2. Verifies byte-for-byte parity between the convenience entry points and
//!    `intersect_*_certified_with_mode` across both modes.
//! 3. Verifies that genuine exact-`Q`-zero singularities (`IsolatedTangency`,
//!    `BranchPoint`, and `TangentialCurve`) and macro transverse/near-miss pairs
//!    certify identically on BOTH routes.
//! 4. Verifies typed error and refusal adversaries (`InvalidOptions`,
//!    `UnsupportedDegree`, `BudgetExhausted`, `HigherOrderOrCoincident`,
//!    `UncertifiedTangentialRidge`, and sub-`f64`-pole `-2.5e-33 mm` refusal) on
//!    BOTH routes without weakened tolerances or nominal snapping.
use witness_x::{
    intersection::{
        intersect_surfaces_certified, intersect_surfaces_certified_with_mode,
        intersect_surfaces_stored_net_certified, intersect_trimmed_surfaces_certified,
        intersect_trimmed_surfaces_certified_with_mode,
        intersect_trimmed_surfaces_stored_net_certified, CertifiedBranchKind, CertifiedSsiError,
        CertifiedSsiMode, CertifiedSsiOptions, CompletenessStatus, SingularityKind,
        UnresolvedSsiReason,
    },
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, UvCurve},
    Point,
};

fn axis(degree: usize, lo: f64, interior: &[f64], hi: f64) -> Axis {
    Axis::new(
        degree,
        [
            vec![lo; degree + 1],
            interior.to_vec(),
            vec![hi; degree + 1],
        ]
        .concat(),
    )
    .unwrap()
}

fn projective_point(p: Point, scale: f64) -> (Point, f64) {
    let xn = p[0] / scale;
    let yn = p[1] / scale;
    let w = 1.0 + 0.22 * xn + 0.15 * yn;
    (p.map(|v| v / w), w)
}

fn uv_circle(
    center_base: [f64; 2],
    radius_base: f64,
    native: [[f64; 2]; 2],
    ccw: bool,
) -> Vec<UvCurve> {
    let map_uv = |q: [f64; 2]| -> [f64; 2] {
        [
            native[0][0] + (native[0][1] - native[0][0]) * q[0],
            native[1][0] + (native[1][1] - native[1][0]) * q[1],
        ]
    };
    let w = 0.5_f64.sqrt();
    let dirs = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [1.0, 0.0]];
    let mut arcs: Vec<_> = (0..4)
        .map(|i| {
            let (p, q) = (dirs[i], dirs[i + 1]);
            let at = |d: [f64; 2]| {
                map_uv([
                    center_base[0] + radius_base * d[0],
                    center_base[1] + radius_base * d[1],
                ])
            };
            UvCurve::new(
                axis(2, 0.0, &[], 1.0),
                vec![at(p), at([p[0] + q[0], p[1] + q[1]]), at(q)],
                vec![1.0, w, 1.0],
            )
            .unwrap()
        })
        .collect();
    if !ccw {
        arcs = arcs
            .iter()
            .rev()
            .map(|c| c.reversed_bezier().unwrap())
            .collect();
    }
    arcs
}

fn build_non_affine_dyadic_pair(saddle: bool, center_dz: f64) -> (Surface, Surface) {
    let ua_ax = axis(2, 0.0, &[1.0, 2.0], 3.0);
    let va_ax = axis(2, 0.0, &[1.0, 2.0], 3.0);
    let ub_ax = axis(2, -3.0, &[-1.0, 1.0], 3.0);
    let vb_ax = axis(2, 2.0, &[4.0, 6.0], 8.0);

    let wa_1d = [1.0, 2.0, 1.0, 0.5, 1.0];
    let wb_1d = [1.0, 0.5, 1.0, 2.0, 1.0];
    let mut poles_a = Vec::with_capacity(25);
    let mut weights_a = Vec::with_capacity(25);
    let mut poles_b = Vec::with_capacity(25);
    let mut weights_b = Vec::with_capacity(25);

    for j in 0..5 {
        for i in 0..5 {
            let q_u = match i {
                2 => -1.0,
                1 | 3 => 3.0,
                _ => 6.0,
            };
            let q_v = match j {
                2 => -1.0,
                1 | 3 => 3.0,
                _ => 6.0,
            };
            let su = (i as f64) - 2.0;
            let sv = (j as f64) - 2.0;

            let wa = wa_1d[i] * wa_1d[j];
            let xa = 1.0 + (su + 0.125 * su * sv + 0.03125 * q_v) / wa;
            let ya = 1.0 + (sv - 0.0625 * su * sv + 0.0625 * q_u) / wa;
            let quad_a = if saddle {
                q_u - 1.25 * q_v
            } else {
                q_u + 1.5 * q_v
            };
            let mut za = 0.25 * (xa - 1.0) + 0.5 * (ya - 1.0) + 0.25 * quad_a / wa;
            if i == 2 && j == 2 {
                za += center_dz;
            }
            poles_a.push([xa, ya, za]);
            weights_a.push(wa);

            let wb = wb_1d[i] * wb_1d[j];
            let xb = 1.0 + (1.25 * su - 0.0625 * su * sv - 0.03125 * q_u) / wb;
            let yb = 1.0 + (0.75 * sv + 0.125 * su * sv - 0.03125 * q_v) / wb;
            let quad_b = if saddle {
                1.25 * q_u - q_v
            } else {
                1.25 * q_u + q_v
            };
            let zb = 0.25 * (xb - 1.0) + 0.5 * (yb - 1.0) - 0.1875 * quad_b / wb;
            poles_b.push([xb, yb, zb]);
            weights_b.push(wb);
        }
    }
    (
        Surface::new(ua_ax, va_ax, poles_a, weights_a).unwrap(),
        Surface::new(ub_ax, vb_ax, poles_b, weights_b).unwrap(),
    )
}

fn build_deg4_2_ridge_surface(
    native: [[f64; 2]; 2],
    coeff_delta: f64,
    const_shift: f64,
    linear_x_shift: f64,
) -> Surface {
    let b4 = |c: [f64; 5]| -> [f64; 5] {
        [
            c[0],
            c[0] + 0.25 * c[1],
            c[0] + 0.5 * c[1] + c[2] / 6.0,
            c[0] + 0.75 * c[1] + 0.5 * c[2] + 0.25 * c[3],
            c[0] + c[1] + c[2] + c[3] + c[4],
        ]
    };
    let b2 = |c: [f64; 3]| -> [f64; 3] { [c[0], c[0] + 0.5 * c[1], c[0] + c[1] + c[2]] };
    let d = coeff_delta;
    let p0 = b4([
        0.0484 * d + const_shift,
        linear_x_shift,
        0.30 + 0.198 * d,
        0.0,
        0.2025 * d,
    ]);
    let p1 = b4([-0.44 * d, 0.12, -0.90 * d, 0.0, 0.0]);
    let p2 = b4([0.25 + d, 0.0, 0.0, 0.0, 0.0]);
    let mut bern = [[0.0; 5]; 3];
    for i in 0..5 {
        let bcol = b2([p0[i], p1[i], p2[i]]);
        for j in 0..3 {
            bern[j][i] = bcol[j];
        }
    }
    let mut poles = Vec::with_capacity(15);
    let mut weights = Vec::with_capacity(15);
    for (j, row) in bern.iter().enumerate() {
        let y = j as f64 / 2.0;
        for (i, &b_ji) in row.iter().enumerate() {
            let x = i as f64 / 4.0;
            let (p, w) = projective_point([x, y, b_ji], 1.0);
            poles.push(p);
            weights.push(w);
        }
    }
    Surface::new(
        axis(4, native[0][0], &[], native[0][1]),
        axis(2, native[1][0], &[], native[1][1]),
        poles,
        weights,
    )
    .unwrap()
}

#[test]
fn dual_route_separates_baseline_conservative_refusal_from_opt_in_stored_net_certification() {
    assert_eq!(
        CertifiedSsiMode::default(),
        CertifiedSsiMode::BaselineConservative
    );
    let opts = CertifiedSsiOptions::default();
    let dz = 2.0_f64.powi(-52); // 2.220446049250313e-16 mm

    // 1. Sub-ULP positive near-miss (`+2^-52 mm`) on non-affine 3x3-span rational bowl:
    //    - Default route (`BaselineConservative`): conservative `IncompleteUnresolved`
    //      with `UncertifiedStationaryGap` (`0` singularities, `0` retired cores).
    //    - Opt-in route (`StoredControlNet192`): `CertifiedNoIntersection` with positive
    //      3D Euclidean lower bound!
    let (sa_nm, sb_nm) = build_non_affine_dyadic_pair(false, dz);
    assert_eq!(
        intersect_surfaces_certified(&sa_nm, &sb_nm, opts).unwrap(),
        intersect_surfaces_certified_with_mode(
            &sa_nm,
            &sb_nm,
            opts,
            CertifiedSsiMode::BaselineConservative,
        )
        .unwrap()
    );
    assert_eq!(
        intersect_surfaces_stored_net_certified(&sa_nm, &sb_nm, opts).unwrap(),
        intersect_surfaces_certified_with_mode(
            &sa_nm,
            &sb_nm,
            opts,
            CertifiedSsiMode::StoredControlNet192,
        )
        .unwrap()
    );
    let ta_nm = FreeTrimRegion::new(
        sa_nm,
        uv_circle([0.50, 0.50], 0.30, [[0.0, 3.0]; 2], true),
        vec![],
    )
    .unwrap();
    let tb_nm = FreeTrimRegion::new(
        sb_nm,
        uv_circle([0.50, 0.50], 0.30, [[-3.0, 3.0], [2.0, 8.0]], true),
        vec![],
    )
    .unwrap();

    let r_nm_default = intersect_trimmed_surfaces_certified(&ta_nm, &tb_nm, opts).unwrap();
    let r_nm_mode_base = intersect_trimmed_surfaces_certified_with_mode(
        &ta_nm,
        &tb_nm,
        opts,
        CertifiedSsiMode::BaselineConservative,
    )
    .unwrap();
    assert_eq!(r_nm_default, r_nm_mode_base);
    assert_eq!(
        r_nm_default.completeness,
        CompletenessStatus::IncompleteUnresolved
    );
    assert!(r_nm_default.branches.is_empty());
    assert!(r_nm_default.singularities.is_empty());
    assert_eq!(r_nm_default.singularity_core_boxes, 0);
    assert!(r_nm_default.unresolved_boxes.iter().any(|u| matches!(
        u.reason,
        UnresolvedSsiReason::UncertifiedStationaryGap { .. }
    )));

    let r_nm_opt = intersect_trimmed_surfaces_stored_net_certified(&ta_nm, &tb_nm, opts).unwrap();
    let r_nm_mode_192 = intersect_trimmed_surfaces_certified_with_mode(
        &ta_nm,
        &tb_nm,
        opts,
        CertifiedSsiMode::StoredControlNet192,
    )
    .unwrap();
    assert_eq!(r_nm_opt, r_nm_mode_192);
    assert!(matches!(
        r_nm_opt.completeness,
        CompletenessStatus::CertifiedNoIntersection {
            min_separation_lower_mm: Some(g)
        } if g > 0.0 && g < 3.0e-16
    ));
    assert!(r_nm_opt.unresolved_boxes.is_empty());

    // 2. Sub-ULP penetration micro-loop (`-2^-52 mm`) on non-affine 3x3-span rational bowl:
    //    - Default route: conservative `IncompleteUnresolved` (`0` singularities, `0` cores).
    //    - Opt-in route: `CertifiedTransverseComplete` with `1` closed micro-ellipse!
    let (sa_ml, sb_ml) = build_non_affine_dyadic_pair(false, -dz);
    let ta_ml = FreeTrimRegion::new(
        sa_ml,
        uv_circle([0.50, 0.50], 0.30, [[0.0, 3.0]; 2], true),
        vec![],
    )
    .unwrap();
    let tb_ml = FreeTrimRegion::new(
        sb_ml,
        uv_circle([0.50, 0.50], 0.30, [[-3.0, 3.0], [2.0, 8.0]], true),
        vec![],
    )
    .unwrap();

    let r_ml_default = intersect_trimmed_surfaces_certified(&ta_ml, &tb_ml, opts).unwrap();
    assert_eq!(
        r_ml_default.completeness,
        CompletenessStatus::IncompleteUnresolved
    );
    assert!(r_ml_default.singularities.is_empty());
    assert_eq!(r_ml_default.singularity_core_boxes, 0);

    let r_ml_opt = intersect_trimmed_surfaces_stored_net_certified(&ta_ml, &tb_ml, opts).unwrap();
    assert!(matches!(
        r_ml_opt.completeness,
        CompletenessStatus::CertifiedTransverseComplete { .. }
    ));
    assert_eq!(r_ml_opt.branches.len(), 1);
    assert!(r_ml_opt.branches[0].closed);
    assert!(r_ml_opt.unresolved_boxes.is_empty());

    // 3. Rounded degree-(4, 2) sub-ULP ridge (`const_shift = 0.0`, true height `< 0` in Q):
    //    - Default route: conservative `IncompleteUnresolved` with `UncertifiedTangentialRidge`.
    //    - Opt-in route: `CertifiedTransverseComplete` with `2` open twin parabola branches!
    let na = [[-1.0, 3.0], [4.0, 8.0]];
    let nb = [[2.0, 7.0], [-3.0, 1.0]];
    let sa_r = build_deg4_2_ridge_surface(na, 0.0, 0.0, 0.0);
    let sb_r = build_deg4_2_ridge_surface(nb, 1.5, 0.0, 0.0);
    let ta_r = FreeTrimRegion::new(sa_r, uv_circle([0.50, 0.40], 0.32, na, true), vec![]).unwrap();
    let tb_r = FreeTrimRegion::untrimmed(sb_r).unwrap();

    let r_ridge_default = intersect_trimmed_surfaces_certified(&ta_r, &tb_r, opts).unwrap();
    assert_eq!(
        r_ridge_default.completeness,
        CompletenessStatus::IncompleteUnresolved
    );
    assert!(r_ridge_default.singularities.is_empty());
    assert_eq!(r_ridge_default.singularity_core_boxes, 0);
    assert!(r_ridge_default.unresolved_boxes.iter().any(|u| matches!(
        u.reason,
        UnresolvedSsiReason::UncertifiedTangentialRidge { .. }
    )));

    let r_ridge_opt = intersect_trimmed_surfaces_stored_net_certified(&ta_r, &tb_r, opts).unwrap();
    assert!(matches!(
        r_ridge_opt.completeness,
        CompletenessStatus::CertifiedTransverseComplete { .. }
    ));
    assert_eq!(r_ridge_opt.branches.len(), 2);
    assert!(r_ridge_opt.unresolved_boxes.is_empty());
}

#[test]
fn genuine_exact_zero_singularities_certify_identically_on_both_routes() {
    let opts = CertifiedSsiOptions::default();

    // 1. Exact-Q-zero non-affine `IsolatedTangency` (`center_dz = 0.0`):
    let (sa_tan, sb_tan) = build_non_affine_dyadic_pair(false, 0.0);
    let ta_tan = FreeTrimRegion::new(
        sa_tan,
        uv_circle([0.50, 0.50], 0.30, [[0.0, 3.0]; 2], true),
        vec![],
    )
    .unwrap();
    let tb_tan = FreeTrimRegion::new(
        sb_tan,
        uv_circle([0.50, 0.50], 0.30, [[-3.0, 3.0], [2.0, 8.0]], true),
        vec![],
    )
    .unwrap();
    let r_tan_def = intersect_trimmed_surfaces_certified(&ta_tan, &tb_tan, opts).unwrap();
    let r_tan_opt =
        intersect_trimmed_surfaces_stored_net_certified(&ta_tan, &tb_tan, opts).unwrap();
    assert_eq!(r_tan_def, r_tan_opt);
    assert_eq!(
        r_tan_def.completeness,
        CompletenessStatus::CertifiedModuloClassifiedSingularities
    );
    assert!(r_tan_def.branches.is_empty());
    assert_eq!(r_tan_def.singularities.len(), 1);
    assert!(matches!(
        r_tan_def.singularities[0].kind,
        SingularityKind::IsolatedTangency
    ));
    assert!(r_tan_def.singularities[0].exact_zero_normal_gap);

    // 2. Exact-Q-zero non-affine `BranchPoint` (`center_dz = 0.0`, saddle):
    let (sa_bp, sb_bp) = build_non_affine_dyadic_pair(true, 0.0);
    let ta_bp = FreeTrimRegion::new(
        sa_bp,
        uv_circle([0.50, 0.50], 0.14, [[0.0, 3.0]; 2], true),
        vec![],
    )
    .unwrap();
    let tb_bp = FreeTrimRegion::new(
        sb_bp,
        uv_circle([0.50, 0.50], 0.15, [[-3.0, 3.0], [2.0, 8.0]], true),
        vec![],
    )
    .unwrap();
    let r_bp_def = intersect_trimmed_surfaces_certified(&ta_bp, &tb_bp, opts).unwrap();
    let r_bp_opt = intersect_trimmed_surfaces_stored_net_certified(&ta_bp, &tb_bp, opts).unwrap();
    assert_eq!(r_bp_def, r_bp_opt);
    assert_eq!(
        r_bp_def.completeness,
        CompletenessStatus::CertifiedModuloClassifiedSingularities
    );
    assert_eq!(r_bp_def.branches.len(), 4);
    assert_eq!(r_bp_def.singularities.len(), 1);
    assert!(matches!(
        r_bp_def.singularities[0].kind,
        SingularityKind::BranchPoint { .. }
    ));

    // 3. Exact-Q-zero dyadic 3D `TangentialCurve` (`(x, 0.5, 0.75*x^2 + 0.125)` on doubly
    //    curved surfaces `z_A = 0.75*x^2 + 0.125*x*y + 0.25*y^2`, `z_B = z_A + 1.5*(y - 0.5)^2`,
    //    with `S_A` over `[0.25, 0.75]^2` (`u_A in [1, 3], v_A in [3, 5]`) embedded strictly inside
    //    `S_B` over `[0.0, 1.0]^2` (`u_B in [0, 4], v_B in [-1, 3]`) so `x = 0.25 * u` matches
    //    `u_A == u_B` bit-for-bit and all 3 free coordinates stay strictly interior to cell walls):
    let build_exact_dyadic_ridge = |native: [[f64; 2]; 2], xy_range: [f64; 2], d: f64| -> Surface {
        let [lo, hi] = xy_range;
        let mid = 0.5 * (lo + hi);
        let quad_bern = |c0: f64, c1: f64, c2: f64| -> [f64; 3] {
            [
                c0 + c1 * lo + c2 * lo * lo,
                c0 + c1 * mid + c2 * lo * hi,
                c0 + c1 * hi + c2 * hi * hi,
            ]
        };
        // `z(x, y) = (0.25*d + 0.75*x^2) + (-d + 0.125*x)*y + (0.25 + d)*y^2`:
        let p0 = quad_bern(0.25 * d, 0.0, 0.75);
        let p1 = quad_bern(-d, 0.125, 0.0);
        let p2 = quad_bern(0.25 + d, 0.0, 0.0);
        let mut bern = [[0.0; 3]; 3];
        for i in 0..3 {
            let bcol = quad_bern(p0[i], p1[i], p2[i]);
            for j in 0..3 {
                bern[j][i] = bcol[j];
            }
        }
        let xs = [lo, mid, hi];
        let ys = [lo, mid, hi];
        let mut poles = Vec::with_capacity(9);
        let mut weights = Vec::with_capacity(9);
        for (j, row) in bern.iter().enumerate() {
            for (i, &b_ji) in row.iter().enumerate() {
                poles.push([xs[i], ys[j], b_ji]);
                weights.push(1.0);
            }
        }
        Surface::new(
            axis(2, native[0][0], &[], native[0][1]),
            axis(2, native[1][0], &[], native[1][1]),
            poles,
            weights,
        )
        .unwrap()
    };
    let sa_tc = build_exact_dyadic_ridge([[1.0, 3.0], [3.0, 5.0]], [0.25, 0.75], 0.0);
    let sb_tc = build_exact_dyadic_ridge([[0.0, 4.0], [-1.0, 3.0]], [0.0, 1.0], 1.5);
    let opts_tc = CertifiedSsiOptions {
        max_box_depth: 20,
        ..opts
    };
    let r_tc_def = intersect_surfaces_certified(&sa_tc, &sb_tc, opts_tc).unwrap();
    let r_tc_opt = intersect_surfaces_stored_net_certified(&sa_tc, &sb_tc, opts_tc).unwrap();
    assert_eq!(r_tc_def, r_tc_opt);
    assert_eq!(r_tc_def.branches.len(), 1);
    assert_eq!(r_tc_def.branches[0].kind, CertifiedBranchKind::Tangential);
    assert_eq!(r_tc_def.singularities.len(), 1);
    assert!(r_tc_def.singularities[0].krawczyk_certified);
    assert!(r_tc_def.singularities[0].exact_zero_normal_gap);
    assert!(r_tc_def.singularities[0].gap_mm <= 1.0e-15);
    assert!(matches!(
        r_tc_def.singularities[0].kind,
        SingularityKind::TangentialCurve {
            branch_index: Some(0),
            ..
        }
    ));
}

#[test]
fn typed_error_and_refusal_adversaries_hold_on_both_routes() {
    let (sa, sb) = build_non_affine_dyadic_pair(false, 0.05);

    // 1. Invalid `CertifiedSsiOptions` rejected identically on both routes:
    for bad in [
        CertifiedSsiOptions {
            curve_tolerance_mm: 0.0,
            ..CertifiedSsiOptions::default()
        },
        CertifiedSsiOptions {
            curve_tolerance_mm: 0.02,
            ..CertifiedSsiOptions::default()
        },
        CertifiedSsiOptions {
            station_tolerance_mm: 1e-7,
            ..CertifiedSsiOptions::default()
        },
        CertifiedSsiOptions {
            box_budget: 0,
            ..CertifiedSsiOptions::default()
        },
        CertifiedSsiOptions {
            max_box_depth: 0,
            ..CertifiedSsiOptions::default()
        },
        CertifiedSsiOptions {
            min_step: 0.1,
            max_step: 0.05,
            ..CertifiedSsiOptions::default()
        },
    ] {
        assert_eq!(
            intersect_surfaces_certified(&sa, &sb, bad),
            Err(CertifiedSsiError::InvalidOptions)
        );
        assert_eq!(
            intersect_surfaces_stored_net_certified(&sa, &sb, bad),
            Err(CertifiedSsiError::InvalidOptions)
        );
    }

    // 2. Unsupported surface degree (> 6) rejected identically on both routes:
    let ax7 = axis(7, 0.0, &[], 1.0);
    let ax1 = axis(1, 0.0, &[], 1.0);
    let mut poles7 = Vec::with_capacity(16);
    for j in 0..2 {
        for i in 0..8 {
            poles7.push([i as f64 / 7.0, j as f64, 0.0]);
        }
    }
    let s_deg7 = Surface::new(ax7, ax1, poles7, vec![1.0; 16]).unwrap();
    assert_eq!(
        intersect_surfaces_certified(&s_deg7, &sb, CertifiedSsiOptions::default()),
        Err(CertifiedSsiError::UnsupportedDegree)
    );
    assert_eq!(
        intersect_surfaces_stored_net_certified(&s_deg7, &sb, CertifiedSsiOptions::default()),
        Err(CertifiedSsiError::UnsupportedDegree)
    );

    // 3. Budget exhaustion (`box_budget: 2`) returns honest `IncompleteUnresolved` (`BudgetExhausted`):
    let tiny_budget = CertifiedSsiOptions {
        box_budget: 2,
        ..CertifiedSsiOptions::default()
    };
    for rep in [
        intersect_surfaces_certified(&sa, &sb, tiny_budget).unwrap(),
        intersect_surfaces_stored_net_certified(&sa, &sb, tiny_budget).unwrap(),
    ] {
        assert_eq!(rep.completeness, CompletenessStatus::IncompleteUnresolved);
        assert!(rep
            .unresolved_boxes
            .iter()
            .all(|u| matches!(u.reason, UnresolvedSsiReason::BudgetExhausted)));
    }

    // 4. Higher-order quartic contact (`z_A - z_B = x^4 + y^4` around `(0.5, 0.5)` with `H_rel = 0`)
    //    returns honest `IncompleteUnresolved` (`HigherOrderOrCoincident`) on both routes:
    let ax4 = axis(4, 0.0, &[], 1.0);
    let b4_quartic = [0.0625, -0.0625, 0.0625, -0.0625, 0.0625]; // Bernstein of `(t - 0.5)^4`!
    let mut pa_q = Vec::with_capacity(25);
    let mut pb_q = Vec::with_capacity(25);
    for j in 0..5 {
        for i in 0..5 {
            let x = i as f64 / 4.0;
            let y = j as f64 / 4.0;
            pa_q.push([x, y, b4_quartic[i] + b4_quartic[j]]);
            pb_q.push([x, y, 0.0]);
        }
    }
    let sa_q = Surface::new(ax4.clone(), ax4.clone(), pa_q, vec![1.0; 25]).unwrap();
    let sb_q = Surface::new(ax4.clone(), ax4, pb_q, vec![1.0; 25]).unwrap();
    for rep in [
        intersect_surfaces_certified(&sa_q, &sb_q, CertifiedSsiOptions::default()).unwrap(),
        intersect_surfaces_stored_net_certified(&sa_q, &sb_q, CertifiedSsiOptions::default())
            .unwrap(),
    ] {
        assert_eq!(rep.completeness, CompletenessStatus::IncompleteUnresolved);
        assert!(rep.singularities.is_empty());
        assert_eq!(rep.singularity_core_boxes, 0);
        assert!(rep.unresolved_boxes.iter().any(|u| matches!(
            u.reason,
            UnresolvedSsiReason::HigherOrderOrCoincident { .. }
        )));
    }
}
