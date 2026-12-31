//! Exact binary-float stored-control-net sign & sub-ULP non-affine topology
//! certification tests (`CARBON v3`):
//!
//! 1. Certifies the actual stored IEEE-754 `f64` control-net topologies of the
//!    three original rounded synthetic contacts from unmodified
//!    `tests/certified_trimmed_ssi.rs` (Tests 3, 4, 5) without nominal snapping:
//!    - Test 3 (`delta = 0.0`, exact `h(q*) ≈ -9.93e-17 mm < 0`): 1 closed
//!      penetration micro-ellipse (`CertifiedTransverseComplete`, semi-major
//!      `≈ 9.10e-9 mm`, `0` singularities, `0` unresolved);
//!    - Test 4 (rounded saddle, exact `h(q*) ≈ +1.84e-17 mm > 0`): 2 disjoint
//!      smooth open hyperbola branches clipped to `trim_a`'s curved circle
//!      (`CertifiedTransverseComplete`, `0` singularities, `0` unresolved);
//!    - Test 5 (rounded degree-`(4, 2)` parabolic ridge, exact ridge height
//!      `∈ [-7.92e-17, -8.57e-18] mm < 0`): 2 disjoint parallel open transverse
//!      parabola branches clipped to `trim_a`'s curved circle
//!      (`CertifiedTransverseComplete`, `0` singularities, `0` unresolved).
//! 2. Certifies sub-ULP positive near-misses (`~ +1.5e-16 mm`) on both doubly
//!    curved bowls and degree-`(4, 2)` curved parabolic ridges with curved
//!    circular `FreeTrimRegion`s (`CertifiedNoIntersection` with positive 3D
//!    Euclidean lower bounds).
//! 3. Certifies sub-ULP (`~ 1e-16 .. 2e-16 mm`) positive near-miss, closed
//!    micro-loop, and multi-span knot-crossing hyperbolic saddle branches on
//!    genuinely non-affine sheared `3x3`-span rational surfaces with tilted
//!    tangent planes and curved circular `FreeTrimRegion`s.
//! 4. Verifies honest refusal (`IncompleteUnresolved` with `0` retired
//!    singularity cores) when a proof genuinely cannot close:
//!    - sign-changing sub-ULP tangential ridge bifurcation (`-2e-16 -> +2e-16 mm`);
//!    - sub-`f64`-pole-resolution penetration offset (`-2.5e-33 mm`, true UV
//!      loop radius `~ 2e-17 < 1` `f64` ULP at `u* = 1.0`).
use witness_x::{
    intersection::{
        certified::{
            intersect_surfaces_stored_net_certified,
            intersect_trimmed_surfaces_stored_net_certified, BranchEndpointRef,
            CertifiedBranchKind, CertifiedSsiOptions, CertifiedSsiReport, CompletenessStatus,
        },
        KnotJoint,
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
    for j in 0..4 {
        for i in 0..4 {
            let raw = [
                scale * gx[i],
                scale * gy[j],
                scale * (fx[i] + fy[j] + c_xy * gx[i] * gy[j]),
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

fn build_deg4_2_ridge_surface(
    native: [[f64; 2]; 2],
    coeff_delta: f64,
    const_shift: f64,
    linear_x_shift: f64,
) -> Surface {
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
    let p0 = to_b4([
        0.0484 * d + const_shift,
        linear_x_shift,
        0.30 + 0.198 * d,
        0.0,
        0.2025 * d,
    ]);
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
}

fn verify_certified_transverse_lifts(
    a: &FreeTrimRegion,
    b: &FreeTrimRegion,
    report: &CertifiedSsiReport,
) -> (usize, f64) {
    let mut stations = 0usize;
    let mut max_gap = 0.0_f64;
    for branch in &report.branches {
        assert_eq!(branch.kind, CertifiedBranchKind::Transverse);
        assert!(!branch.segments.is_empty());
        for w in branch.segments.windows(2) {
            assert_eq!(w[0].a.poles().last(), w[1].a.poles().first());
            assert_eq!(w[0].b.poles().last(), w[1].b.poles().first());
            assert_eq!(w[0].a.axis().domain()[1], w[1].a.axis().domain()[0]);
        }
        if branch.closed {
            assert!(branch.endpoints.is_none());
            let first = &branch.segments[0];
            let last = branch.segments.last().unwrap();
            assert_eq!(first.a.poles().first(), last.a.poles().last());
            assert_eq!(first.b.poles().first(), last.b.poles().last());
        } else {
            assert!(branch.endpoints.is_some());
        }
        for seg in &branch.segments {
            let [lo, hi] = seg.a.axis().domain();
            assert_eq!(seg.b.axis().domain(), [lo, hi]);
            assert!(seg.evidence.lift_gap_bound_mm <= report.max_lift_gap_bound_mm);
            for k in 0..9 {
                let t = lo + (hi - lo) * (k as f64 + 0.37) / 9.0;
                let uva = seg.a.jet(t).unwrap()[0];
                let uvb = seg.b.jet(t).unwrap()[0];
                assert_ne!(a.classify(uva).unwrap(), TrimLocation::Outside);
                assert_ne!(b.classify(uvb).unwrap(), TrimLocation::Outside);
                let pa = a.surface().jet_ordered(uva[0], uva[1], 0).unwrap()[0][0];
                let pb = b.surface().jet_ordered(uvb[0], uvb[1], 0).unwrap()[0][0];
                let g = dist(pa, pb);
                assert!(
                    g <= seg.evidence.lift_gap_bound_mm,
                    "sample gap {g:e} exceeded segment bound {:e}",
                    seg.evidence.lift_gap_bound_mm
                );
                max_gap = max_gap.max(g);
                stations += 1;
            }
        }
    }
    (stations, max_gap)
}

#[test]
fn original_three_rounded_contacts_exact_stored_topologies_certified() {
    // =========================================================================
    // 1. Original Test 3 (`isolated_elliptic_tangency` with `delta = 0.0`):
    //    Exact stored IEEE-754 control-net stationary height is
    //    `h(q*) ≈ -9.928677131848182e-17 mm < 0` with positive-definite H_rel:
    //    True topology is ONE tiny closed penetration micro-ellipse!
    // =========================================================================
    let native_a3 = [[-3.0, 2.0], [1.0, 5.0]];
    let native_b3 = [[4.0, 9.0], [-2.0, 3.0]];
    let sa3 = rational_quad_multispan(
        [0.65, 0.35],
        native_a3,
        1.0,
        |x| 0.20 * x * x + 0.80 * (x - 0.42).powi(2),
        |y| 0.15 * y * y + 1.10 * (y - 0.56).powi(2),
        0.0,
    );
    let sb3 = rational_quad_multispan(
        [0.25, 0.75],
        native_b3,
        1.0,
        |x| 0.20 * x * x - 0.40 * (x - 0.42).powi(2),
        |y| 0.15 * y * y - 0.50 * (y - 0.56).powi(2),
        0.0,
    );
    let r3 = intersect_surfaces_stored_net_certified(&sa3, &sb3, CertifiedSsiOptions::default())
        .unwrap();
    assert!(
        matches!(
            r3.completeness,
            CompletenessStatus::CertifiedTransverseComplete { .. }
        ),
        "Original Test 3 exact stored topology must certify TransverseComplete, got {:?} (branches={}, unres={:?})",
        r3.completeness,
        r3.branches.len(),
        r3.unresolved_boxes.first()
    );
    assert!(r3.singularities.is_empty());
    assert_eq!(r3.singularity_core_boxes, 0);
    assert!(r3.unresolved_boxes.is_empty());
    assert_eq!(r3.branches.len(), 1);
    assert!(r3.branches[0].closed);

    let ta3 = FreeTrimRegion::untrimmed(sa3.clone()).unwrap();
    let tb3 = FreeTrimRegion::untrimmed(sb3).unwrap();
    let (stations3, max_gap3) = verify_certified_transverse_lifts(&ta3, &tb3, &r3);
    assert!(
        stations3 >= 100 && max_gap3 <= 1e-12,
        "max_gap3={max_gap3:e}"
    );

    let mut min_bx = f64::INFINITY;
    let mut max_bx = f64::NEG_INFINITY;
    let mut min_by = f64::INFINITY;
    let mut max_by = f64::NEG_INFINITY;
    for seg in &r3.branches[0].segments {
        for &s_end in &[seg.a.axis().domain()[0], seg.a.axis().domain()[1]] {
            let uv = seg.a.jet(s_end).unwrap()[0];
            let pt = sa3.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
            let base = unproject_point(pt, 1.0);
            min_bx = min_bx.min(base[0]);
            max_bx = max_bx.max(base[0]);
            min_by = min_by.min(base[1]);
            max_by = max_by.max(base[1]);
        }
    }
    let semi_x = 0.5 * (max_bx - min_bx);
    let semi_y = 0.5 * (max_by - min_by);
    assert!(
        (6.0e-9..=1.3e-8).contains(&semi_x) && (5.0e-9..=1.2e-8).contains(&semi_y),
        "expected ~9.1e-9 x 7.9e-9 micro-ellipse semi-axes, got ({semi_x:e}, {semi_y:e})"
    );

    // =========================================================================
    // 2. Original Test 4 (`saddle_branch_point` rounded synthetic contact):
    //    Exact stored IEEE-754 control-net stationary height is
    //    `h(q*) ≈ +1.839699848633180e-17 mm > 0` with indefinite H_rel:
    //    True topology is TWO disjoint open hyperbola branches clipped to trim_a!
    // =========================================================================
    let native_a4 = [[0.0, 4.0], [-1.0, 3.0]];
    let native_b4 = [[-5.0, -1.0], [2.0, 6.0]];
    let sa4 = rational_quad_multispan(
        [0.30, 0.70],
        native_a4,
        1.0,
        |x| 0.25 * x * x + 1.44 * (x - 0.50).powi(2),
        |y| 0.20 * y * y - 0.30 * (y - 0.45).powi(2),
        0.0,
    );
    let sb4 = rational_quad_multispan(
        [0.72, 0.22],
        native_b4,
        1.0,
        |x| 0.25 * x * x,
        |y| 0.20 * y * y + 0.34 * (y - 0.45).powi(2),
        0.0,
    );
    let trim_a4 = FreeTrimRegion::new(
        sa4.clone(),
        uv_circle([0.50, 0.45], 0.34, native_a4, true),
        vec![],
    )
    .unwrap();
    let trim_b4 = FreeTrimRegion::untrimmed(sb4).unwrap();
    let r4 = intersect_trimmed_surfaces_stored_net_certified(
        &trim_a4,
        &trim_b4,
        CertifiedSsiOptions::default(),
    )
    .unwrap();
    assert!(
        matches!(
            r4.completeness,
            CompletenessStatus::CertifiedTransverseComplete { .. }
        ),
        "Original Test 4 exact stored topology must certify TransverseComplete, got {:?} (branches={}, unres={:?})",
        r4.completeness,
        r4.branches.len(),
        r4.unresolved_boxes.first()
    );
    assert!(r4.singularities.is_empty());
    assert_eq!(r4.singularity_core_boxes, 0);
    assert!(r4.unresolved_boxes.is_empty());
    assert_eq!(r4.branches.len(), 2);
    for (idx, br) in r4.branches.iter().enumerate() {
        assert!(!br.closed);
        let ends = br.endpoints.as_ref().unwrap();
        assert!(
            ends.iter()
                .all(|e| matches!(e, BranchEndpointRef::TrimOutline([Some(_), None]))),
            "hyperbola branch {idx} must terminate cleanly on trim_a's circle, got {ends:?}"
        );
    }
    let (_, max_gap4) = verify_certified_transverse_lifts(&trim_a4, &trim_b4, &r4);
    assert!(max_gap4 <= 1e-7, "max_gap4={max_gap4:e}");
    let smooth_crossings_r4: usize = r4
        .branches
        .iter()
        .flat_map(|b| &b.knot_events)
        .filter(|e| e.joint == KnotJoint::Smooth)
        .count();
    assert!(
        smooth_crossings_r4 >= 2,
        "expected Original Test 4 multi-span sub-ULP saddle branches to record smooth knot crossings, got {smooth_crossings_r4}"
    );

    // Verify the two hyperbola branches sit strictly on opposite sides (`y < 0.45` vs `y > 0.45`)
    // at their closest approach to the saddle neck `(x ≈ 0.50, y ≈ 0.45)`:
    let mut branch_neck_dy = Vec::with_capacity(2);
    for br in &r4.branches {
        let mut closest = (f64::INFINITY, 0.0_f64);
        for seg in &br.segments {
            let [lo, hi] = seg.a.axis().domain();
            for m in 0..=4 {
                let s = lo + (hi - lo) * (m as f64) / 4.0;
                let uv = seg.a.jet(s).unwrap()[0];
                let pt = sa4.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                let base = unproject_point(pt, 1.0);
                let d_neck = (base[0] - 0.50).hypot(base[1] - 0.45);
                if d_neck < closest.0 {
                    closest = (d_neck, base[1] - 0.45);
                }
            }
        }
        branch_neck_dy.push(closest.1);
    }
    assert!(
        branch_neck_dy[0] * branch_neck_dy[1] < 0.0
            && (branch_neck_dy[0] - branch_neck_dy[1]).abs() >= 5.0e-9,
        "expected opposite-side sub-ULP hyperbola vertices (~ +/-5.36e-9), got {branch_neck_dy:?}"
    );

    // =========================================================================
    // 3. Original Test 5 (`tangential_intersection_curve` rounded degree-`4x2`):
    //    Exact stored ridge normal height `(S_B - S_A).n_A ∈ [-7.92e-17, -8.57e-18] mm < 0`
    //    with transverse curvature `+3.0 > 0`:
    //    True topology is TWO disjoint parallel open parabola-like branches!
    // =========================================================================
    let native_a5 = [[-1.0, 3.0], [4.0, 8.0]];
    let native_b5 = [[2.0, 7.0], [-3.0, 1.0]];
    let sa5 = build_deg4_2_ridge_surface(native_a5, 0.0, 0.0, 0.0);
    let sb5 = build_deg4_2_ridge_surface(native_b5, 1.5, 0.0, 0.0);
    let trim_a5 = FreeTrimRegion::new(
        sa5.clone(),
        uv_circle([0.50, 0.40], 0.32, native_a5, true),
        vec![],
    )
    .unwrap();
    let trim_b5 = FreeTrimRegion::untrimmed(sb5).unwrap();
    let r5 = intersect_trimmed_surfaces_stored_net_certified(
        &trim_a5,
        &trim_b5,
        CertifiedSsiOptions::default(),
    )
    .unwrap();
    assert!(
        matches!(
            r5.completeness,
            CompletenessStatus::CertifiedTransverseComplete { .. }
        ),
        "Original Test 5 exact stored topology must certify TransverseComplete, got {:?} (branches={}, unres={:?})",
        r5.completeness,
        r5.branches.len(),
        r5.unresolved_boxes.first()
    );
    assert!(r5.singularities.is_empty());
    assert_eq!(r5.singularity_core_boxes, 0);
    assert!(r5.unresolved_boxes.is_empty());
    assert_eq!(r5.branches.len(), 2);
    let mut mid_offsets = Vec::with_capacity(2);
    for (idx, br) in r5.branches.iter().enumerate() {
        assert!(!br.closed);
        let ends = br.endpoints.as_ref().unwrap();
        assert!(
            ends.iter()
                .all(|e| matches!(e, BranchEndpointRef::TrimOutline([Some(_), None]))),
            "twin parabola branch {idx} must terminate on trim_a's circle, got {ends:?}"
        );
        let mid_seg = &br.segments[br.segments.len() / 2];
        let [lo, hi] = mid_seg.a.axis().domain();
        let uv = mid_seg.a.jet(0.5 * (lo + hi)).unwrap()[0];
        let pt = sa5.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
        let base = unproject_point(pt, 1.0);
        mid_offsets.push(base[1] - (0.22 + 0.45 * base[0] * base[0]));
    }
    assert!(
        mid_offsets[0] * mid_offsets[1] < 0.0
            && (mid_offsets[0] - mid_offsets[1]).abs() >= 3.0e-9,
        "expected twin parabola branches flanking y = 0.22 + 0.45*x^2 by ~ +/-4e-9, got {mid_offsets:?}"
    );
    let (_, max_gap5) = verify_certified_transverse_lifts(&trim_a5, &trim_b5, &r5);
    assert!(max_gap5 <= 1e-7, "max_gap5={max_gap5:e}");

    println!(
        "[CARBON-V3-EVIDENCE] test3_micro_loop: semi=({semi_x:.3e},{semi_y:.3e}) checked={} sep={} expl={}; test4_saddle: neck_dy={branch_neck_dy:?} checked={} sep={} trim={} expl={}; test5_twin_ridge: dy={mid_offsets:?} checked={} sep={} trim={} expl={}",
        r3.checked_boxes,
        r3.separated_boxes,
        r3.explained_unique_boxes,
        r4.checked_boxes,
        r4.separated_boxes,
        r4.trim_excluded_boxes,
        r4.explained_unique_boxes,
        r5.checked_boxes,
        r5.separated_boxes,
        r5.trim_excluded_boxes,
        r5.explained_unique_boxes,
    );
}

#[test]
fn adversarial_sub_ulp_positive_near_miss_bowl_and_curved_ridge_certified_no_intersection() {
    // 1. Sub-ULP positive near-miss bowl (`delta = +2.5e-16 mm`, net height `~ +1.5e-16 mm > 0`):
    let native_a = [[-3.0, 2.0], [1.0, 5.0]];
    let native_b = [[4.0, 9.0], [-2.0, 3.0]];
    let sa_bowl = rational_quad_multispan(
        [0.65, 0.35],
        native_a,
        1.0,
        |x| 0.20 * x * x + 0.80 * (x - 0.42).powi(2),
        |y| 0.15 * y * y + 1.10 * (y - 0.56).powi(2),
        0.0,
    );
    let sb_bowl = rational_quad_multispan(
        [0.25, 0.75],
        native_b,
        1.0,
        |x| 0.20 * x * x - 0.40 * (x - 0.42).powi(2) - 2.5e-16,
        |y| 0.15 * y * y - 0.50 * (y - 0.56).powi(2),
        0.0,
    );
    let r_bowl =
        intersect_surfaces_stored_net_certified(&sa_bowl, &sb_bowl, CertifiedSsiOptions::default())
            .unwrap();
    assert!(r_bowl.branches.is_empty());
    assert!(r_bowl.singularities.is_empty());
    assert_eq!(r_bowl.singularity_core_boxes, 0);
    assert!(r_bowl.unresolved_boxes.is_empty());
    match r_bowl.completeness {
        CompletenessStatus::CertifiedNoIntersection {
            min_separation_lower_mm: Some(gap),
        } => {
            assert!(
                gap > 0.0 && gap <= 5.0e-16,
                "expected sub-ULP positive bowl lower bound in (0, 5e-16], got {gap:e}"
            );
        }
        other => panic!("expected CertifiedNoIntersection on +2.5e-16 bowl, got {other:?}"),
    }

    // 2. Sub-ULP positive near-miss curved parabolic ridge (`ridge_delta = +2.5e-16 mm`,
    //    net ridge height `∈ [+1.7e-16, +2.4e-16] mm > 0` on degree-`(4, 2)` rational surfaces):
    let na_r = [[-1.0, 3.0], [4.0, 8.0]];
    let nb_r = [[2.0, 7.0], [-3.0, 1.0]];
    let sa_r = build_deg4_2_ridge_surface(na_r, 0.0, 0.0, 0.0);
    let sb_r = build_deg4_2_ridge_surface(nb_r, 1.5, 2.5e-16, 0.0);
    let ta_r =
        FreeTrimRegion::new(sa_r, uv_circle([0.50, 0.40], 0.32, na_r, true), vec![]).unwrap();
    let tb_r = FreeTrimRegion::untrimmed(sb_r).unwrap();
    let r_ridge = intersect_trimmed_surfaces_stored_net_certified(
        &ta_r,
        &tb_r,
        CertifiedSsiOptions::default(),
    )
    .unwrap();
    assert!(r_ridge.branches.is_empty());
    assert!(r_ridge.singularities.is_empty());
    assert_eq!(r_ridge.singularity_core_boxes, 0);
    assert!(r_ridge.unresolved_boxes.is_empty());
    match r_ridge.completeness {
        CompletenessStatus::CertifiedNoIntersection {
            min_separation_lower_mm: Some(gap),
        } => {
            assert!(
                gap > 0.0 && gap <= 5.0e-16,
                "expected sub-ULP positive curved-ridge lower bound in (0, 5e-16], got {gap:e}"
            );
        }
        other => panic!("expected CertifiedNoIntersection on +2.5e-16 curved ridge, got {other:?}"),
    }
}

#[test]
fn adversarial_non_affine_sheared_multispan_rational_sub_ulp_micro_loop_and_saddle_with_curved_trim(
) {
    // Genuinely NON-AFFINE (nonlinearly sheared XY + cross-terms + power-of-two varying
    // rational weights + C1 `3x3` multi-span knots + tilted common tangent plane
    // `z = 0.25*(x - 1) + 0.5*(y - 1)` + curved circular FreeTrimRegions), perturbed ONLY
    // at center pole `(2, 2)` by exact sub-ULP dyadic height `+/- 2^-52 mm ≈ +/- 2.22e-16 mm`:
    let build_non_affine_pair = |saddle: bool,
                                 center_dz: f64,
                                 radius_a: f64,
                                 radius_b: f64|
     -> (FreeTrimRegion, FreeTrimRegion) {
        let ua_ax = axis(2, 0.0, &[1.0, 2.0], 3.0);
        let va_ax = axis(2, 0.0, &[1.0, 2.0], 3.0);
        let ub_ax = axis(2, -3.0, &[-1.0, 1.0], 3.0);
        let vb_ax = axis(2, 2.0, &[4.0, 6.0], 8.0);

        let wa_1d = [0.75, 1.25, 1.0, 0.875, 1.125];
        let wb_1d = [1.125, 0.875, 1.0, 1.25, 0.75];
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
        let sa = Surface::new(ua_ax, va_ax, poles_a, weights_a).unwrap();
        let sb = Surface::new(ub_ax, vb_ax, poles_b, weights_b).unwrap();
        let ta = FreeTrimRegion::new(
            sa,
            uv_circle([0.50, 0.50], radius_a, [[0.0, 3.0]; 2], true),
            vec![],
        )
        .unwrap();
        let tb = FreeTrimRegion::new(
            sb,
            uv_circle([0.50, 0.50], radius_b, [[-3.0, 3.0], [2.0, 8.0]], true),
            vec![],
        )
        .unwrap();
        (ta, tb)
    };

    let dz = 2.0_f64.powi(-52); // 2.220446049250313e-16 mm

    // 1. Non-affine multi-span elliptic `+2^-52 mm`: CertifiedNoIntersection!
    let (ta_pos, tb_pos) = build_non_affine_pair(false, dz, 0.30, 0.30);
    let r_pos = intersect_trimmed_surfaces_stored_net_certified(
        &ta_pos,
        &tb_pos,
        CertifiedSsiOptions::default(),
    )
    .unwrap();
    assert!(r_pos.branches.is_empty());
    assert!(r_pos.singularities.is_empty());
    assert_eq!(r_pos.singularity_core_boxes, 0);
    assert!(r_pos.unresolved_boxes.is_empty());
    assert!(matches!(
        r_pos.completeness,
        CompletenessStatus::CertifiedNoIntersection {
            min_separation_lower_mm: Some(g)
        } if g > 0.0 && g < 3.0e-16
    ));

    // 2. Non-affine multi-span elliptic `-2^-52 mm`: 1 closed penetration micro-loop!
    let (ta_neg, tb_neg) = build_non_affine_pair(false, -dz, 0.30, 0.30);
    let r_neg = intersect_trimmed_surfaces_stored_net_certified(
        &ta_neg,
        &tb_neg,
        CertifiedSsiOptions::default(),
    )
    .unwrap();
    assert!(matches!(
        r_neg.completeness,
        CompletenessStatus::CertifiedTransverseComplete { .. }
    ));
    assert!(r_neg.singularities.is_empty());
    assert_eq!(r_neg.singularity_core_boxes, 0);
    assert!(r_neg.unresolved_boxes.is_empty());
    assert_eq!(r_neg.branches.len(), 1);
    assert!(r_neg.branches[0].closed);
    verify_certified_transverse_lifts(&ta_neg, &tb_neg, &r_neg);

    // 3. Non-affine `3x3`-span sheared hyperbolic saddle `+2^-52 mm` with `radius = 0.30 / 0.32`
    //    (crossing the interior knots `u = 1, 2` and `v = 1, 2` of the 3x3 span grid and clipping
    //    to curved circular FreeTrimRegions!):
    let (ta_sad, tb_sad) = build_non_affine_pair(true, dz, 0.30, 0.32);
    let r_sad = intersect_trimmed_surfaces_stored_net_certified(
        &ta_sad,
        &tb_sad,
        CertifiedSsiOptions::default(),
    )
    .unwrap();
    assert!(
        matches!(
            r_sad.completeness,
            CompletenessStatus::CertifiedTransverseComplete { .. }
        ),
        "non-affine multi-span sub-ULP saddle must certify TransverseComplete, got {:?} (branches={}, unres={:?})",
        r_sad.completeness,
        r_sad.branches.len(),
        r_sad.unresolved_boxes.first()
    );
    assert!(r_sad.singularities.is_empty());
    assert_eq!(r_sad.singularity_core_boxes, 0);
    assert!(r_sad.unresolved_boxes.is_empty());
    assert!(r_sad.trim_excluded_boxes > 0);
    assert_eq!(r_sad.branches.len(), 2);
    let smooth_crossings: usize = r_sad
        .branches
        .iter()
        .flat_map(|b| &b.knot_events)
        .filter(|e| e.joint == KnotJoint::Smooth)
        .count();
    assert!(
        smooth_crossings >= 2,
        "expected sub-ULP saddle hyperbolas to cross multi-span interior knots, got {smooth_crossings}"
    );
    verify_certified_transverse_lifts(&ta_sad, &tb_sad, &r_sad);
}

#[test]
fn adversarial_sub_ulp_sign_changing_ridge_pinch_and_sub_representable_offset_honestly_refuse() {
    // 1. Sign-changing sub-ULP tangential ridge pinch:
    //    Along the curved parabola `y = 0.22 + 0.45*x^2`, `z_B - z_A` has sub-ULP slope
    //    `-2.0e-16 + 4.0e-16 * x`, changing sign inside `trim_a`'s circle (`x ∈ [0.18, 0.82]`)
    //    at `x ≈ 0.50`! Must NEVER claim CertifiedNoIntersection, CertifiedTransverseComplete,
    //    or TangentialCurve — must honestly refuse with `IncompleteUnresolved` and `0` cores!
    let na = [[-1.0, 3.0], [4.0, 8.0]];
    let nb = [[2.0, 7.0], [-3.0, 1.0]];
    let sa_pinch = build_deg4_2_ridge_surface(na, 0.0, 0.0, 0.0);
    let sb_pinch = build_deg4_2_ridge_surface(nb, 1.5, -2.0e-16, 4.0e-16);
    let ta_pinch =
        FreeTrimRegion::new(sa_pinch, uv_circle([0.50, 0.40], 0.32, na, true), vec![]).unwrap();
    let tb_pinch = FreeTrimRegion::untrimmed(sb_pinch).unwrap();
    let r_pinch = intersect_trimmed_surfaces_stored_net_certified(
        &ta_pinch,
        &tb_pinch,
        CertifiedSsiOptions::default(),
    )
    .unwrap();
    assert_eq!(
        r_pinch.completeness,
        CompletenessStatus::IncompleteUnresolved
    );
    assert!(r_pinch.singularities.is_empty());
    assert_eq!(r_pinch.singularity_core_boxes, 0);
    assert!(!r_pinch.unresolved_boxes.is_empty());

    // 2. Sub-`f64`-pole-resolution elliptic penetration offset (`-2.5e-33 mm` at `(u*, v*) = (1, 1)`):
    //    Corners `+4.0`, edge-midpoints `-2.0`, center `-1.0e-32` on `S_A` (vs `-4.0, +2.0, 0.0` on `S_B`):
    //    At `(u, v) = (1, 1)`, exact value is `(1/4)*4 + (1/2)*(-2) + (1/4)*(-1e-32) = -2.5e-33 mm < 0`
    //    with positive-definite relative Hessian! True loop radius in UV is `~ 2e-17 < 0.1 * ulp(1.0)`,
    //    which CANNOT be represented by distinct IEEE-754 `f64` `UvCurve` control points.
    //    192-bit `BfIv` proves `h(p*) < 0` (refusing false `IsolatedTangency` and `CertifiedNoIntersection`)
    //    and `f64_distinct_poles_4d` honestly refuses degenerate `f64` pcurves (`IncompleteUnresolved`)!
    let ax2 = axis(2, 0.0, &[], 2.0);
    let mut pa = Vec::with_capacity(9);
    let mut pb = Vec::with_capacity(9);
    let mut weights = Vec::with_capacity(9);
    for j in 0..3 {
        for i in 0..3 {
            let su = (i as f64) - 1.0;
            let sv = (j as f64) - 1.0;
            let w = if i == 1 && j == 1 { 1.0 } else { 2.0 };
            let x = (su + 0.125 * su * sv) / w;
            let y = (sv - 0.0625 * su * sv) / w;
            let za = match (i, j) {
                (1, 1) => -1.0e-32,
                (1, _) | (_, 1) => -2.0,
                _ => 4.0,
            };
            let zb = match (i, j) {
                (1, 1) => 0.0,
                (1, _) | (_, 1) => 2.0,
                _ => -4.0,
            };
            pa.push([x, y, za]);
            pb.push([x, y, zb]);
            weights.push(w);
        }
    }
    let sa_sub = Surface::new(ax2.clone(), ax2.clone(), pa, weights.clone()).unwrap();
    let sb_sub = Surface::new(ax2.clone(), ax2, pb, weights).unwrap();
    let r_sub =
        intersect_surfaces_stored_net_certified(&sa_sub, &sb_sub, CertifiedSsiOptions::default())
            .unwrap();
    assert_eq!(r_sub.completeness, CompletenessStatus::IncompleteUnresolved);
    assert!(r_sub.singularities.is_empty());
    assert_eq!(r_sub.singularity_core_boxes, 0);
    assert!(!r_sub.unresolved_boxes.is_empty());
}
