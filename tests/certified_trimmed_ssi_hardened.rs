//! Adversarial proof-hardening suite for certified trimmed rational NURBS SSI:
//! - Reproduces and guards against the `-1e-10` false `IsolatedTangency` / false
//!   completeness bug on tiny closed penetration ellipses;
//! - Verifies `+1e-10` positive near-miss separation and honest `IncompleteUnresolved`
//!   refusal on sub-ULP non-zero rounded stationary/ridge gaps (`singularity_core_boxes == 0`);
//! - Verifies hidden micro-loops on genuinely non-affine (nonlinearly sheared UV)
//!   multi-span rational surfaces with curved `FreeTrimRegion` loops;
//! - Verifies saddle and tangential-ridge signed offsets never fuse disjoint branches
//!   into false singularities, and verifies exact-zero non-affine rational tangency
//!   only when strict Krawczyk + `[0, 0]` root inclusion holds.
use witness_x::{
    intersection::certified::{
        intersect_surfaces_certified, intersect_trimmed_surfaces_certified, CertifiedBranchKind,
        CertifiedSsiOptions, CertifiedSsiReport, CompletenessStatus, SingularityKind,
    },
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, TrimLocation, UvCurve},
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

fn unproject_point(p: Point, scale: f64) -> Point {
    let w = 1.0 / (1.0 - 0.22 * (p[0] / scale) - 0.15 * (p[1] / scale));
    p.map(|v| v * w)
}

fn dist(a: Point, b: Point) -> f64 {
    a.into_iter()
        .zip(b)
        .fold(0.0_f64, |acc, (x, y)| acc.hypot(x - y))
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

fn quad_two_span_coeffs(k: f64, f: impl Fn(f64) -> f64) -> ([f64; 4], [f64; 4]) {
    let f0 = f(0.0);
    let fm = f(0.5);
    let f1 = f(1.0);
    let c0 = f0;
    let c2 = 2.0 * (f0 - 2.0 * fm + f1);
    let c1 = f1 - f0 - c2;
    let blossom = |u1: f64, u2: f64| c0 + 0.5 * c1 * (u1 + u2) + c2 * u1 * u2;
    let g = [0.0, 0.5 * k, 0.5 * (k + 1.0), 1.0];
    let vals = [
        blossom(0.0, 0.0),
        blossom(0.0, k),
        blossom(k, 1.0),
        blossom(1.0, 1.0),
    ];
    (g, vals)
}

fn rational_quad_multispan(
    knots_frac: [f64; 2],
    native: [[f64; 2]; 2],
    scale: f64,
    zx: impl Fn(f64) -> f64,
    zy: impl Fn(f64) -> f64,
    c_xy: f64,
) -> Surface {
    let (gx, fx) = quad_two_span_coeffs(knots_frac[0], zx);
    let (gy, fy) = quad_two_span_coeffs(knots_frac[1], zy);
    let make_axis = |r: [f64; 2], kf: f64| axis(2, r[0], &[r[0] + (r[1] - r[0]) * kf], r[1]);
    let mut poles = Vec::with_capacity(16);
    let mut weights = Vec::with_capacity(16);
    for (j, &gy_j) in gy.iter().enumerate() {
        for (i, &gx_i) in gx.iter().enumerate() {
            let raw = [
                scale * gx_i,
                scale * gy_j,
                scale * (fx[i] + fy[j] + c_xy * gx_i * gy_j),
            ];
            let (p, w) = projective_point(raw, scale);
            poles.push(p);
            weights.push(w);
        }
    }
    Surface::new(
        make_axis(native[0], knots_frac[0]),
        make_axis(native[1], knots_frac[1]),
        poles,
        weights,
    )
    .unwrap()
}

fn verify_certified_transverse_lifts(
    a: &FreeTrimRegion,
    b: &FreeTrimRegion,
    report: &CertifiedSsiReport,
) -> (usize, f64) {
    let mut stations = 0usize;
    let mut max_gap = 0.0_f64;
    for br in &report.branches {
        assert_eq!(br.kind, CertifiedBranchKind::Transverse);
        assert!(!br.segments.is_empty());
        for seg in &br.segments {
            let [lo, hi] = seg.a.axis().domain();
            for k in 0..11 {
                let t = lo + (hi - lo) * (k as f64 + 0.37) / 11.0;
                let uva = seg.a.jet(t).unwrap()[0];
                let uvb = seg.b.jet(t).unwrap()[0];
                assert_ne!(a.classify(uva).unwrap(), TrimLocation::Outside);
                assert_ne!(b.classify(uvb).unwrap(), TrimLocation::Outside);
                let pa = a.surface().jet_ordered(uva[0], uva[1], 0).unwrap()[0][0];
                let pb = b.surface().jet_ordered(uvb[0], uvb[1], 0).unwrap()[0][0];
                let g = dist(pa, pb);
                assert!(g <= seg.evidence.lift_gap_bound_mm);
                max_gap = max_gap.max(g);
                stations += 1;
            }
        }
    }
    (stations, max_gap)
}

#[test]
fn adversarial_tiny_signed_elliptic_offsets_never_falsely_certify_tangency() {
    // Exact audit fixture: base difference 1.20*(x - 0.42)^2 + 1.60*(y - 0.56)^2 + delta
    // under non-unit projective rational weights on mismatched multi-span knot vectors.
    let native_a = [[-3.0, 2.0], [1.0, 5.0]];
    let native_b = [[4.0, 9.0], [-2.0, 3.0]];
    let build_pair = |delta: f64| -> (Surface, Surface) {
        let a = rational_quad_multispan(
            [0.65, 0.35],
            native_a,
            1.0,
            |x| 0.20 * x * x + 0.80 * (x - 0.42).powi(2),
            |y| 0.15 * y * y + 1.10 * (y - 0.56).powi(2),
            0.0,
        );
        let b = rational_quad_multispan(
            [0.25, 0.75],
            native_b,
            1.0,
            |x| 0.20 * x * x - 0.40 * (x - 0.42).powi(2) - delta,
            |y| 0.15 * y * y - 0.50 * (y - 0.56).powi(2),
            0.0,
        );
        (a, b)
    };

    // 1. Audit regression case: delta = -1e-10 mm has a TRUE tiny closed ellipse
    //    (semi-axes sqrt(1e-10 / 1.2) ≈ 9.1287e-6 and sqrt(1e-10 / 1.6) ≈ 7.9057e-6).
    //    Must NEVER classify as IsolatedTangency or retire any singularity core!
    let (sa_neg, sb_neg) = build_pair(-1e-10);
    let r_neg =
        intersect_surfaces_certified(&sa_neg, &sb_neg, CertifiedSsiOptions::default()).unwrap();
    assert!(
        r_neg.singularities.is_empty() && r_neg.singularity_core_boxes == 0,
        "delta=-1e-10 must never retire false tangency cores: sings={:?}, cores={}",
        r_neg.singularities,
        r_neg.singularity_core_boxes
    );
    assert!(
        matches!(
            r_neg.completeness,
            CompletenessStatus::CertifiedTransverseComplete { .. }
        ),
        "expected CertifiedTransverseComplete on delta=-1e-10 tiny ellipse, got {:?} (branches={}, unres={:?})",
        r_neg.completeness,
        r_neg.branches.len(),
        r_neg.unresolved_boxes.first()
    );
    assert!(r_neg.unresolved_boxes.is_empty());
    assert_eq!(r_neg.branches.len(), 1);
    assert!(r_neg.branches[0].closed);
    let ta_neg = FreeTrimRegion::untrimmed(sa_neg.clone()).unwrap();
    let tb_neg = FreeTrimRegion::untrimmed(sb_neg).unwrap();
    let (stations, max_gap) = verify_certified_transverse_lifts(&ta_neg, &tb_neg, &r_neg);
    assert!(stations >= 40 && max_gap <= 1e-10, "max_gap={max_gap:e}");
    // Verify sampled world points unproject onto the analytic 1e-10 ellipse!
    let mut max_rx = 0.0_f64;
    for seg in &r_neg.branches[0].segments {
        let [lo, hi] = seg.a.axis().domain();
        let uva = seg.a.jet(0.5 * (lo + hi)).unwrap()[0];
        let pa = sa_neg.jet_ordered(uva[0], uva[1], 0).unwrap()[0][0];
        let base = unproject_point(pa, 1.0);
        max_rx = max_rx.max((base[0] - 0.42).abs());
        let res = (1.20 * (base[0] - 0.42).powi(2) + 1.60 * (base[1] - 0.56).powi(2) - 1e-10).abs();
        assert!(res <= 5e-12, "ellipse residual {res:e}");
    }
    assert!(
        (max_rx - (1e-10_f64 / 1.20).sqrt()).abs() <= 1e-6,
        "measured semi-major {max_rx:e}"
    );

    // 2. Adversarial positive near-miss: delta = +1e-10 mm -> CertifiedNoIntersection!
    let (sa_pos, sb_pos) = build_pair(1e-10);
    let r_pos =
        intersect_surfaces_certified(&sa_pos, &sb_pos, CertifiedSsiOptions::default()).unwrap();
    assert!(r_pos.branches.is_empty());
    assert!(r_pos.singularities.is_empty());
    assert_eq!(r_pos.singularity_core_boxes, 0);
    assert!(r_pos.unresolved_boxes.is_empty());
    match r_pos.completeness {
        CompletenessStatus::CertifiedNoIntersection {
            min_separation_lower_mm: Some(gap),
        } => {
            assert!(
                gap > 0.0 && gap <= 2e-10,
                "certified +1e-10 near-miss lower bound {gap:e}"
            );
        }
        other => panic!("expected CertifiedNoIntersection on +1e-10, got {other:?}"),
    }

    // 3. Sub-ULP rounded non-zero stationary gap (delta = 0.0 on rounded non-dyadic poles
    //    has true exact stationary height h(p*) ≈ -9.93e-17 mm != 0):
    //    Must refuse false IsolatedTangency and return IncompleteUnresolved!
    let (sa_zero, sb_zero) = build_pair(0.0);
    let r_zero =
        intersect_surfaces_certified(&sa_zero, &sb_zero, CertifiedSsiOptions::default()).unwrap();
    assert!(r_zero.singularities.is_empty());
    assert_eq!(r_zero.singularity_core_boxes, 0);
    assert_eq!(
        r_zero.completeness,
        CompletenessStatus::IncompleteUnresolved
    );
    assert!(!r_zero.unresolved_boxes.is_empty());
}

#[test]
fn adversarial_hidden_micro_loop_on_non_affine_sheared_rational_trimmed_surfaces() {
    // Genuinely NON-AFFINE UV parameterization (nonlinear XY shear + cross-terms +
    // non-unit rational weights + multi-span interior knots + curved circular hole/outer trim):
    // Surface A has 4x3 spans (6x5 poles) with disjoint negative wells:
    // - A hidden tiny micro-loop well (-4e-7 mm) inside cell (0, 0) near pole (1, 1);
    // - A large multi-cell depression near pole (2, 3) crossing interior knots;
    // - A third depression near pole (4, 2) completely excised by a curved circular hole on trim_a!
    let native_a = [[-2.0, 4.0], [1.0, 7.0]];
    let native_b = [[3.0, 9.0], [-5.0, 1.0]];
    let u_knots_a = [
        native_a[0][0] + 6.0 * 0.30,
        native_a[0][0] + 6.0 * 0.54,
        native_a[0][0] + 6.0 * 0.74,
    ];
    let v_knots_a = [native_a[1][0] + 6.0 * 0.36, native_a[1][0] + 6.0 * 0.66];
    let u_axis_a = axis(2, native_a[0][0], &u_knots_a, native_a[0][1]);
    let v_axis_a = axis(2, native_a[1][0], &v_knots_a, native_a[1][1]);
    let gu_a = [0.0, 0.15, 0.42, 0.64, 0.87, 1.0];
    let gv_a = [0.0, 0.18, 0.51, 0.83, 1.0];

    let u_axis_b = axis(
        2,
        native_b[0][0],
        &[native_b[0][0] + 6.0 * 0.46],
        native_b[0][1],
    );
    let v_axis_b = axis(
        2,
        native_b[1][0],
        &[native_b[1][0] + 6.0 * 0.48],
        native_b[1][1],
    );
    let gu_b = [0.0, 0.23, 0.73, 1.0];
    let gv_b = [0.0, 0.24, 0.74, 1.0];

    let mut poles_b = Vec::with_capacity(16);
    let mut weights_b = Vec::with_capacity(16);
    for (j, &t) in gv_b.iter().enumerate() {
        for (i, &s) in gu_b.iter().enumerate() {
            let xb = s + 0.08 * s * t - 0.05 * (j as f64 / 3.0) * (1.0 - s);
            let yb = t - 0.06 * s * t + 0.04 * (i as f64 / 3.0) * (1.0 - t);
            let zb = 0.22 * s * s + 0.18 * t * t + 0.07 * s * t;
            let w = 1.0 + 0.24 * s + 0.19 * t + 0.08 * s * t;
            poles_b.push([xb, yb, zb]);
            weights_b.push(w);
        }
    }
    let surf_b = Surface::new(u_axis_b, v_axis_b, poles_b, weights_b).unwrap();

    let z_on_b = |target_xy: [f64; 2]| -> f64 {
        let mut uv = [
            native_b[0][0] + 6.0 * target_xy[0].clamp(0.02, 0.98),
            native_b[1][0] + 6.0 * target_xy[1].clamp(0.02, 0.98),
        ];
        for _ in 0..20 {
            let j = surf_b.jet_ordered(uv[0], uv[1], 1).unwrap();
            let rx = target_xy[0] - j[0][0][0];
            let ry = target_xy[1] - j[0][0][1];
            if rx.hypot(ry) <= 1e-14 {
                return j[0][0][2];
            }
            let det = j[1][0][0] * j[0][1][1] - j[1][0][1] * j[0][1][0];
            uv[0] = (uv[0] + (j[0][1][1] * rx - j[0][1][0] * ry) / det)
                .clamp(native_b[0][0], native_b[0][1]);
            uv[1] = (uv[1] + (-j[1][0][1] * rx + j[1][0][0] * ry) / det)
                .clamp(native_b[1][0], native_b[1][1]);
        }
        surf_b.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0][2]
    };

    let make_surf_a = |pole_11_z_offset: f64| -> Surface {
        let mut pa = Vec::with_capacity(30);
        let mut wa = Vec::with_capacity(30);
        for (j, &v) in gv_a.iter().enumerate() {
            for (i, &u) in gu_a.iter().enumerate() {
                let xa = u + 0.09 * u * v + 0.04 * (v * (1.0 - v));
                let ya = v - 0.07 * u * v + 0.05 * (u * (1.0 - u));
                let base_zb = z_on_b([xa, ya]);
                let offset = match (i, j) {
                    (1, 1) => pole_11_z_offset,
                    (2, 3) => -0.34,
                    (4, 2) => -0.18, // strictly inside hole_a -> must be excluded by trim!
                    _ => 0.20,
                };
                let w = 1.0 + 0.17 * u + 0.23 * v + 0.11 * (1.0 - u) * v;
                pa.push([xa, ya, base_zb + offset]);
                wa.push(w);
            }
        }
        Surface::new(u_axis_a.clone(), v_axis_a.clone(), pa, wa).unwrap()
    };

    // Calibrate pole (1, 1) offset so the stationary minimum of (Z_A - Z_B) inside
    // cell (0, 0) is -4e-7 mm (a genuinely hidden single-cell micro-loop):
    let mut lo_off = -0.55_f64;
    let mut hi_off = 0.05_f64;
    for _ in 0..42 {
        let mid_off = 0.5 * (lo_off + hi_off);
        let probe_a = make_surf_a(mid_off);
        let mut ua = native_a[0][0] + 6.0 * 0.14;
        let mut va = native_a[1][0] + 6.0 * 0.17;
        for _ in 0..12 {
            let h = 1e-6;
            let f = |u: f64, v: f64| -> f64 {
                let p = probe_a.jet_ordered(u, v, 0).unwrap()[0][0];
                p[2] - z_on_b([p[0], p[1]])
            };
            let f0 = f(ua, va);
            let fu = (f(ua + h, va) - f(ua - h, va)) / (2.0 * h);
            let fv = (f(ua, va + h) - f(ua, va - h)) / (2.0 * h);
            let fuu = (f(ua + h, va) - 2.0 * f0 + f(ua - h, va)) / (h * h);
            let fvv = (f(ua, va + h) - 2.0 * f0 + f(ua, va - h)) / (h * h);
            let fuv = (f(ua + h, va + h) - f(ua + h, va - h) - f(ua - h, va + h)
                + f(ua - h, va - h))
                / (4.0 * h * h);
            let det = fuu * fvv - fuv * fuv;
            if det.abs() <= 1e-12 {
                break;
            }
            ua = (ua - (fvv * fu - fuv * fv) / det)
                .clamp(native_a[0][0] + 0.05, u_knots_a[0] - 0.05);
            va = (va - (-fuv * fu + fuu * fv) / det)
                .clamp(native_a[1][0] + 0.05, v_knots_a[0] - 0.05);
        }
        let p = probe_a.jet_ordered(ua, va, 0).unwrap()[0][0];
        let min_dz = p[2] - z_on_b([p[0], p[1]]);
        if min_dz > -4e-7 {
            hi_off = mid_off;
        } else {
            lo_off = mid_off;
        }
    }
    let surf_a = make_surf_a(0.5 * (lo_off + hi_off));
    // hole_a centered at [0.80, 0.50] with radius 0.13 lies strictly inside outer_a ([0.50, 0.50], r=0.48):
    // 0.30 + 0.13 = 0.43 < 0.48, while completely excising the (4, 2) pocket around (0.81, 0.51).
    let hole_a = uv_circle([0.80, 0.50], 0.13, native_a, false);
    let outer_a = uv_circle([0.50, 0.50], 0.48, native_a, true);
    let trim_a = FreeTrimRegion::new(surf_a, outer_a, vec![hole_a]).unwrap();
    let trim_b = FreeTrimRegion::untrimmed(surf_b).unwrap();

    let rep =
        intersect_trimmed_surfaces_certified(&trim_a, &trim_b, CertifiedSsiOptions::default())
            .unwrap();
    assert!(rep.singularities.is_empty());
    assert_eq!(rep.singularity_core_boxes, 0);
    assert!(
        matches!(
            rep.completeness,
            CompletenessStatus::CertifiedTransverseComplete { .. }
        ),
        "expected CertifiedTransverseComplete on non-affine hidden micro-loop + multi-cell loop, got {:?} (branches={}, unres={:?})",
        rep.completeness,
        rep.branches.len(),
        rep.unresolved_boxes.first()
    );
    assert_eq!(
        rep.branches.len(),
        2,
        "must discover both the large multi-cell loop and the hidden -4e-7 mm single-cell micro-loop"
    );
    assert!(rep.branches.iter().all(|b| b.closed));
    assert!(rep.trim_excluded_boxes > 0);
    verify_certified_transverse_lifts(&trim_a, &trim_b, &rep);
}

#[test]
fn adversarial_saddle_and_ridge_offsets_never_retire_uncertified_cores() {
    // 1. Saddle signed offsets: z_A - z_B = 1.44*(x - 0.50)^2 - 0.64*(y - 0.45)^2 + delta
    let native_a = [[0.0, 4.0], [-1.0, 3.0]];
    let native_b = [[-5.0, -1.0], [2.0, 6.0]];
    let build_saddle = |delta: f64| -> (FreeTrimRegion, FreeTrimRegion) {
        let sa = rational_quad_multispan(
            [0.30, 0.70],
            native_a,
            1.0,
            |x| 0.25 * x * x + 1.44 * (x - 0.50).powi(2) + delta,
            |y| 0.20 * y * y - 0.30 * (y - 0.45).powi(2),
            0.0,
        );
        let sb = rational_quad_multispan(
            [0.72, 0.22],
            native_b,
            1.0,
            |x| 0.25 * x * x,
            |y| 0.20 * y * y + 0.34 * (y - 0.45).powi(2),
            0.0,
        );
        let ta =
            FreeTrimRegion::new(sa, uv_circle([0.50, 0.45], 0.34, native_a, true), vec![]).unwrap();
        let tb = FreeTrimRegion::untrimmed(sb).unwrap();
        (ta, tb)
    };

    // (a) delta = -1e-10 mm: true topology is 2 disjoint hyperbola branches, NOT a 4-way BranchPoint!
    let (ta_tiny, tb_tiny) = build_saddle(-1e-10);
    let r_saddle_tiny =
        intersect_trimmed_surfaces_certified(&ta_tiny, &tb_tiny, CertifiedSsiOptions::default())
            .unwrap();
    assert!(
        !r_saddle_tiny
            .singularities
            .iter()
            .any(|s| matches!(s.kind, SingularityKind::BranchPoint { .. })),
        "delta=-1e-10 saddle offset must never falsely certify a 4-way BranchPoint"
    );
    assert_eq!(r_saddle_tiny.singularity_core_boxes, 0);

    // (b) delta = +1e-5 mm: 2 disjoint smooth hyperbola branches certified TransverseComplete!
    let (ta_hyp, tb_hyp) = build_saddle(1e-5);
    let r_hyp =
        intersect_trimmed_surfaces_certified(&ta_hyp, &tb_hyp, CertifiedSsiOptions::default())
            .unwrap();
    assert!(r_hyp.singularities.is_empty());
    assert_eq!(r_hyp.singularity_core_boxes, 0);
    assert!(
        matches!(
            r_hyp.completeness,
            CompletenessStatus::CertifiedTransverseComplete { .. }
        ),
        "expected CertifiedTransverseComplete on 2 disjoint saddle hyperbolas, got {:?} (branches={}, unres={:?})",
        r_hyp.completeness,
        r_hyp.branches.len(),
        r_hyp.unresolved_boxes.first()
    );
    assert_eq!(r_hyp.branches.len(), 2);
    assert!(r_hyp.branches.iter().all(|b| !b.closed));
    verify_certified_transverse_lifts(&ta_hyp, &tb_hyp, &r_hyp);

    // 2. Curved parabolic tangential ridge signed offsets on rational degree-(4, 2) surfaces:
    //    z_B - z_A = 1.5 * (y - 0.22 - 0.45*x^2)^2 + ridge_delta
    let build_ridge_pair = |ridge_delta: f64| -> (FreeTrimRegion, FreeTrimRegion) {
        let na = [[-1.0, 3.0], [4.0, 8.0]];
        let nb = [[2.0, 7.0], [-3.0, 1.0]];
        let build_deg4_2 = |native: [[f64; 2]; 2], coeff_delta: f64, shift: f64| -> Surface {
            let to_b4 = |c: [f64; 5]| -> [f64; 5] {
                [
                    c[0],
                    c[0] + 0.25 * c[1],
                    c[0] + 0.5 * c[1] + c[2] / 6.0,
                    c[0] + 0.75 * c[1] + 0.5 * c[2] + 0.25 * c[3],
                    c[0] + c[1] + c[2] + c[3] + c[4],
                ]
            };
            let to_b2 = |c: [f64; 3]| -> [f64; 3] { [c[0], c[0] + 0.5 * c[1], c[0] + c[1] + c[2]] };
            let d = coeff_delta;
            let p0 = to_b4([0.0484 * d + shift, 0.0, 0.30 + 0.198 * d, 0.0, 0.2025 * d]);
            let p1 = to_b4([-0.44 * d, 0.12, -0.90 * d, 0.0, 0.0]);
            let p2 = to_b4([0.25 + d, 0.0, 0.0, 0.0, 0.0]);
            let mut bern = [[0.0; 5]; 3];
            for i in 0..5 {
                let bcol = to_b2([p0[i], p1[i], p2[i]]);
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
        };
        let sa = build_deg4_2(na, 0.0, 0.0);
        let sb = build_deg4_2(nb, 1.5, ridge_delta);
        let ta = FreeTrimRegion::new(sa, uv_circle([0.50, 0.40], 0.32, na, true), vec![]).unwrap();
        let tb = FreeTrimRegion::untrimmed(sb).unwrap();
        (ta, tb)
    };

    // (a) ridge_delta = +1e-6 mm (curved parabolic near-miss): CertifiedNoIntersection!
    let (rta_pos, rtb_pos) = build_ridge_pair(1e-6);
    let rep_rpos =
        intersect_trimmed_surfaces_certified(&rta_pos, &rtb_pos, CertifiedSsiOptions::default())
            .unwrap();
    assert!(rep_rpos.branches.is_empty());
    assert!(rep_rpos.singularities.is_empty());
    assert_eq!(rep_rpos.singularity_core_boxes, 0);
    assert!(
        matches!(
            rep_rpos.completeness,
            CompletenessStatus::CertifiedNoIntersection { .. }
        ),
        "expected CertifiedNoIntersection on +1e-6 curved parabolic ridge near-miss, got {:?} (unres={:?})",
        rep_rpos.completeness,
        rep_rpos.unresolved_boxes.first()
    );

    // (b) ridge_delta = 0.0 on rounded non-dyadic 1/6 poles (true ridge gap ~ -2e-17 mm != 0):
    //     Must NEVER claim CertifiedModuloClassifiedSingularities or retire uncertified cores!
    let (rta_zero, rtb_zero) = build_ridge_pair(0.0);
    let rep_rzero =
        intersect_trimmed_surfaces_certified(&rta_zero, &rtb_zero, CertifiedSsiOptions::default())
            .unwrap();
    assert_eq!(rep_rzero.singularity_core_boxes, 0);
    assert_eq!(
        rep_rzero.completeness,
        CompletenessStatus::IncompleteUnresolved
    );
    assert!(!rep_rzero.unresolved_boxes.is_empty());
    assert!(rep_rzero
        .branches
        .iter()
        .all(|b| b.kind == CertifiedBranchKind::DiagnosticUncertified));
}

#[test]
fn non_affine_sheared_multispan_rational_exact_zero_tangency_certified_when_truly_zero() {
    // Two genuinely NON-AFFINE (nonlinearly sheared XY), C1 multi-span (3x3 spans),
    // non-unit-weight rational NURBS surfaces with curved circular FreeTrimRegion that
    // meet at p* = (u_A*=1.5, v_A*=1.5, u_B*=0.0, v_B*=5.0) where outward-rounded interval
    // evaluation proves S_A(p*) - S_B(p*) == [0, 0]^3 AND Phi(p*) == [0, 0]^4 identically,
    // with tilted common tangent plane z = 0.25*(x - 1) + 0.5*(y - 1)!
    let ua_ax = axis(2, 0.0, &[1.0, 2.0], 3.0);
    let va_ax = axis(2, 0.0, &[1.0, 2.0], 3.0);
    let ub_ax = axis(2, -3.0, &[-1.0, 1.0], 3.0);
    let vb_ax = axis(2, 2.0, &[4.0, 6.0], 8.0);

    // Active weights on interior span [1..2] (poles {1, 2, 3}) are [2.0, 1.0, 0.5] on A
    // and [0.5, 1.0, 2.0] on B — all exact powers of two so division by wa and wb is
    // 100% bit-exact in IEEE-754 f64 with zero rounding error!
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
            let xa_exact = 1.0 + (su + 0.125 * su * sv + 0.03125 * q_v) / wa;
            let ya_exact = 1.0 + (sv - 0.0625 * su * sv + 0.0625 * q_u) / wa;
            let za_exact =
                0.25 * (xa_exact - 1.0) + 0.5 * (ya_exact - 1.0) + 0.25 * (q_u + 1.5 * q_v) / wa;
            poles_a.push([xa_exact, ya_exact, za_exact]);
            weights_a.push(wa);

            let wb = wb_1d[i] * wb_1d[j];
            let xb_exact = 1.0 + (1.25 * su - 0.0625 * su * sv - 0.03125 * q_u) / wb;
            let yb_exact = 1.0 + (0.75 * sv + 0.125 * su * sv - 0.03125 * q_v) / wb;
            let zb_exact =
                0.25 * (xb_exact - 1.0) + 0.5 * (yb_exact - 1.0) - 0.1875 * (1.25 * q_u + q_v) / wb;
            poles_b.push([xb_exact, yb_exact, zb_exact]);
            weights_b.push(wb);
        }
    }
    let sa = Surface::new(ua_ax, va_ax, poles_a, weights_a).unwrap();
    let sb = Surface::new(ub_ax, vb_ax, poles_b, weights_b).unwrap();
    let trim_a = FreeTrimRegion::new(
        sa,
        uv_circle([0.50, 0.50], 0.30, [[0.0, 3.0]; 2], true),
        vec![],
    )
    .unwrap();
    let trim_b = FreeTrimRegion::new(
        sb,
        uv_circle([0.50, 0.50], 0.30, [[-3.0, 3.0], [2.0, 8.0]], true),
        vec![],
    )
    .unwrap();

    let rep =
        intersect_trimmed_surfaces_certified(&trim_a, &trim_b, CertifiedSsiOptions::default())
            .unwrap();
    assert_eq!(
        rep.completeness,
        CompletenessStatus::CertifiedModuloClassifiedSingularities,
        "genuinely exact-zero non-affine rational tangency must certify: sings={:?}, unres={:?}",
        rep.singularities,
        rep.unresolved_boxes.first()
    );
    assert!(rep.branches.is_empty());
    assert!(rep.unresolved_boxes.is_empty());
    assert_eq!(rep.singularities.len(), 1);
    let s = &rep.singularities[0];
    assert_eq!(s.kind, SingularityKind::IsolatedTangency);
    assert!(s.krawczyk_certified);
    assert!(s.exact_zero_normal_gap);
    assert_eq!(s.gap_mm, 0.0);
}

#[test]
fn adversarial_grazing_curved_trim_loop_not_falsely_excluded() {
    // Small closed ellipse centered at (x=0.798, y=0.50) with semi-axes ~4e-4, lying just
    // inside a curved rational circular outer trim boundary of radius 0.300 around (0.50, 0.50)
    // (clearance to the curved rational arc < 1.6e-3 in base UV). Conservative outward-interval
    // Bézier hull + quadrant-chain winding exclusion must NEVER drop the grazing loop!
    let native_a = [[-1.0, 3.0], [2.0, 6.0]];
    let native_b = [[1.0, 5.0], [-2.0, 2.0]];
    let sa = rational_quad_multispan(
        [0.45, 0.55],
        native_a,
        1.0,
        |x| 0.15 * x * x + 0.90 * (x - 0.798).powi(2),
        |y| 0.10 * y * y + 1.10 * (y - 0.500).powi(2),
        0.0,
    );
    let sb = rational_quad_multispan(
        [0.52, 0.48],
        native_b,
        1.0,
        |x| 0.15 * x * x - 0.30 * (x - 0.798).powi(2) + 2.0e-7,
        |y| 0.10 * y * y - 0.50 * (y - 0.500).powi(2),
        0.0,
    );
    let trim_a =
        FreeTrimRegion::new(sa, uv_circle([0.50, 0.50], 0.300, native_a, true), vec![]).unwrap();
    let trim_b = FreeTrimRegion::untrimmed(sb).unwrap();

    let rep =
        intersect_trimmed_surfaces_certified(&trim_a, &trim_b, CertifiedSsiOptions::default())
            .unwrap();
    assert!(rep.singularities.is_empty());
    assert_eq!(rep.singularity_core_boxes, 0);
    assert!(
        matches!(
            rep.completeness,
            CompletenessStatus::CertifiedTransverseComplete { .. }
        ),
        "grazing curved-trim loop must certify complete without false exclusion, got {:?} (branches={}, unres={:?})",
        rep.completeness,
        rep.branches.len(),
        rep.unresolved_boxes.first()
    );
    assert_eq!(rep.branches.len(), 1);
    assert!(rep.branches[0].closed);
    verify_certified_transverse_lifts(&trim_a, &trim_b, &rep);
}

#[test]
fn non_affine_sheared_multispan_rational_exact_zero_saddle_branch_point_certified_when_truly_zero()
{
    // Genuinely NON-AFFINE (nonlinearly sheared XY), C1 multi-span (3x3 spans),
    // non-unit power-of-two rational weights with hyperbolic relative Hessian
    // meeting at exact Q root p* = (1.5, 1.5, 0.0, 5.0) on tilted tangent plane
    // z = 0.25*(x - 1) + 0.5*(y - 1), clipped by curved circular FreeTrimRegions!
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
            let xa_exact = 1.0 + (su + 0.125 * su * sv + 0.03125 * q_v) / wa;
            let ya_exact = 1.0 + (sv - 0.0625 * su * sv + 0.0625 * q_u) / wa;
            let za_exact =
                0.25 * (xa_exact - 1.0) + 0.5 * (ya_exact - 1.0) + 0.25 * (q_u - 1.25 * q_v) / wa;
            poles_a.push([xa_exact, ya_exact, za_exact]);
            weights_a.push(wa);

            let wb = wb_1d[i] * wb_1d[j];
            let xb_exact = 1.0 + (1.25 * su - 0.0625 * su * sv - 0.03125 * q_u) / wb;
            let yb_exact = 1.0 + (0.75 * sv + 0.125 * su * sv - 0.03125 * q_v) / wb;
            let zb_exact =
                0.25 * (xb_exact - 1.0) + 0.5 * (yb_exact - 1.0) - 0.1875 * (1.25 * q_u - q_v) / wb;
            poles_b.push([xb_exact, yb_exact, zb_exact]);
            weights_b.push(wb);
        }
    }
    let sa = Surface::new(ua_ax, va_ax, poles_a, weights_a).unwrap();
    let sb = Surface::new(ub_ax, vb_ax, poles_b, weights_b).unwrap();
    let trim_a = FreeTrimRegion::new(
        sa,
        uv_circle([0.50, 0.50], 0.14, [[0.0, 3.0]; 2], true),
        vec![],
    )
    .unwrap();
    let trim_b = FreeTrimRegion::new(
        sb,
        uv_circle([0.50, 0.50], 0.15, [[-3.0, 3.0], [2.0, 8.0]], true),
        vec![],
    )
    .unwrap();

    let rep =
        intersect_trimmed_surfaces_certified(&trim_a, &trim_b, CertifiedSsiOptions::default())
            .unwrap();
    assert_eq!(
        rep.completeness,
        CompletenessStatus::CertifiedModuloClassifiedSingularities,
        "genuinely exact-zero non-affine rational saddle BranchPoint must certify: branches={}, sings={:?}, unres={:?}",
        rep.branches.len(),
        rep.singularities,
        rep.unresolved_boxes.first()
    );
    assert!(rep.unresolved_boxes.is_empty());
    assert_eq!(rep.singularities.len(), 1);
    assert_eq!(rep.branches.len(), 4);
    let s = &rep.singularities[0];
    assert!(s.krawczyk_certified);
    assert!(s.exact_zero_normal_gap);
    assert_eq!(s.gap_mm, 0.0);
    match &s.kind {
        SingularityKind::BranchPoint {
            crossing_angle_deg,
            incident_branches,
            ..
        } => {
            assert!(*crossing_angle_deg > 10.0);
            assert_eq!(incident_branches.len(), 4);
        }
        other => panic!("expected BranchPoint, got {other:?}"),
    }
    verify_certified_transverse_lifts(&trim_a, &trim_b, &rep);
}
