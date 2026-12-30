//! Certified trimmed rational NURBS surface-surface intersection (CARBON):
//! completeness certificates, disconnected single-cell and multi-cell loops,
//! multi-span knot transitions (smooth and C0 crease), singularity
//! classification (isolated tangencies, saddle branch points, tangential
//! curves), scale invariance, and honest typed unresolved cases.
use witness_x::{
    intersection::{
        certified::{
            intersect_surfaces_certified, intersect_trimmed_surfaces_certified, BranchEndpointRef,
            CertifiedBranchKind, CertifiedSsiError, CertifiedSsiOptions, CertifiedSsiReport,
            CompletenessStatus, SingularityKind, UnresolvedSsiReason,
        },
        discover_multicell_surface_pair, KnotJoint, MulticellDiscoveryStatus, MulticellOptions,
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

/// Projective rational embedding: positive non-unit weights across [0, 1]^2
/// that preserve algebraic zero sets F_A(x, y, z) = F_B(x, y, z) while making
/// every surface genuinely rational (non-polynomial in world XYZ).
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

/// Exact rational circle loop (4 quadratic quarter-arcs) in an affine UV chart.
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

/// Sampled degree-2 B-spline interpolation on a 2-span grid [0, k, 1] (4 poles)
/// for f(x) = a0 + a1*x + a2*x^2 (exact reproduction of any quadratic).
fn quad_two_span_coeffs(k: f64, f: impl Fn(f64) -> f64) -> ([f64; 4], [f64; 4]) {
    // Greville abscissae for degree-2 knots [0,0,0, k, 1,1,1]:
    // g = [0, k/2, (k+1)/2, 1].
    // For quadratic f(x) = c0 + c1*x + c2*x^2, blossom F(u1, u2) = c0 + c1*(u1+u2)/2 + c2*u1*u2.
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

/// Build a 2x2-span rational quadratic tensor-product surface over `native`
/// representing the projective image of (scale*x, scale*y, scale*z(x, y))
/// where z(x, y) is separable quadratic z_x(x) + z_y(y) + c_xy * x * y.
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
            // Because x_blossom = gx[i] and y_blossom = gy[j], x*y blossom is gx[i]*gy[j]!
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

/// Build a single-span rational bicubic Bezier surface over `native` for any
/// polynomial height z(x, y) = sum_{a<=3, b<=3} c[a][b] x^a y^b under projective map.
fn rational_bicubic_surface(
    native: [[f64; 2]; 2],
    scale: f64,
    power_coeffs: [[f64; 4]; 4],
) -> Surface {
    // Convert 1D power basis [1, t, t^2, t^3] on [0, 1] to cubic Bernstein controls:
    // B(0) = c0
    // B(1) = c0 + c1/3
    // B(2) = c0 + 2*c1/3 + c2/3
    // B(3) = c0 + c1 + c2 + c3
    let to_bernstein_1d = |c: [f64; 4]| -> [f64; 4] {
        [
            c[0],
            c[0] + c[1] / 3.0,
            c[0] + 2.0 * c[1] / 3.0 + c[2] / 3.0,
            c[0] + c[1] + c[2] + c[3],
        ]
    };
    let temp = power_coeffs.map(to_bernstein_1d);
    let bern: [[f64; 4]; 4] = std::array::from_fn(|j| {
        let col = [temp[0][j], temp[1][j], temp[2][j], temp[3][j]];
        to_bernstein_1d(col)
    });
    let mut poles = Vec::with_capacity(16);
    let mut weights = Vec::with_capacity(16);
    for (j, row) in bern.iter().enumerate() {
        let y = j as f64 / 3.0;
        for (i, &b_ji) in row.iter().enumerate() {
            let x = i as f64 / 3.0;
            let raw = [scale * x, scale * y, scale * b_ji];
            let (p, w) = projective_point(raw, scale);
            poles.push(p);
            weights.push(w);
        }
    }
    Surface::new(
        axis(3, native[0][0], &[], native[0][1]),
        axis(3, native[1][0], &[], native[1][1]),
        poles,
        weights,
    )
    .unwrap()
}

fn verify_report_lifts_and_implicit(
    a: &FreeTrimRegion,
    b: &FreeTrimRegion,
    report: &CertifiedSsiReport,
    scale: f64,
    implicit_base: impl Fn(Point) -> f64,
    implicit_tol: f64,
) -> (usize, f64, f64) {
    let mut stations = 0usize;
    let mut max_gap = 0.0_f64;
    let mut max_ref = 0.0_f64;
    for branch in &report.branches {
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
            for k in 0..11 {
                let t = lo + (hi - lo) * (k as f64 + 0.31) / 11.0;
                let uva = seg.a.jet(t).unwrap()[0];
                let uvb = seg.b.jet(t).unwrap()[0];
                assert_ne!(a.classify(uva).unwrap(), TrimLocation::Outside);
                assert_ne!(b.classify(uvb).unwrap(), TrimLocation::Outside);
                let pa = a.surface().jet_ordered(uva[0], uva[1], 0).unwrap()[0][0];
                let pb = b.surface().jet_ordered(uvb[0], uvb[1], 0).unwrap()[0][0];
                let g = dist(pa, pb);
                assert!(
                    g <= seg.evidence.lift_gap_bound_mm,
                    "sample gap {g} exceeded bound {}",
                    seg.evidence.lift_gap_bound_mm
                );
                max_gap = max_gap.max(g);
                for q in [pa, pb] {
                    let base = unproject_point(q, scale);
                    max_ref = max_ref.max(implicit_base(base).abs());
                }
                stations += 1;
            }
        }
    }
    assert!(
        max_ref <= implicit_tol,
        "analytic implicit residual {max_ref:e} > {implicit_tol:e}"
    );
    println!(
        "[CARBON-EVIDENCE] scale={scale} completeness={:?} branches={} sings={} stations={stations} max_gap={max_gap:.3e} max_ref={max_ref:.3e} max_bound={:.3e} boxes(checked={},sep={},trim={},expl={},core={},unres={})",
        report.completeness,
        report.branches.len(),
        report.singularities.len(),
        report.max_lift_gap_bound_mm,
        report.checked_boxes,
        report.separated_boxes,
        report.trim_excluded_boxes,
        report.explained_unique_boxes,
        report.singularity_core_boxes,
        report.unresolved_boxes.len()
    );
    (stations, max_gap, max_ref)
}

#[test]
fn disconnected_single_cell_and_multicell_loops_on_trimmed_rational_surfaces() {
    // Construct two genuinely curved multi-span rational surfaces (A: bicubic
    // double-well surface refined across interior knots, B: multi-span rational
    // saddle/dome) whose intersection consists of:
    // - Loop 1 around (0.20, 0.22): wholly inside knot cell (0,0)x(0,0)
    //   (knots are at x=0.45, y=0.45 on A and x=0.50, y=0.52 on B).
    // - Loop 2 around (0.48, 0.50): crosses interior knots of BOTH A and B!
    //
    // Wait: let's design z_A - z_B cleanly so we have an exact double-loop level set!
    // Take base height difference:
    //   Delta_z(x, y) = ((x - 0.22)^2 - 0.09*(x - 0.22) ... )
    // Even cleaner: along x, quartic W(x) = (x - 0.20)^2 * (x - 0.72)^2 has two minima
    // at x = 0.20 (inside [0, 0.45]) and x = 0.72 (crossing knot x = 0.72!), plus quadratic
    // bowl in y: (y - 0.50)^2!
    // Let's check degree: degree 4 in U (or degree 3 if one surface has a C1 piecewise
    // quadratic spline with two wells!!).
    // YES!! A 3-span C1 quadratic B-spline in U can have THREE wells:
    // - Well 1 centered at x = 0.16, radius 0.07 -> wholly inside span [0, 0.32], y centered at 0.20 inside [0, 0.45]!
    //   (Single-cell closed loop! Existing `discover_multicell_surface_pair` FAILS on it!)
    // - Well 2 centered across the interior knot x = 0.52, y = 0.50 -> crosses knots of BOTH A and B!
    // - Well 3 centered at x = 0.84, y = 0.80 -> placed inside a circular rational HOLE of trim_a
    //   so it must be excluded by trim_a!
    let native_a = [[-2.0, 4.0], [5.0, 11.0]];
    let native_b = [[10.0, 16.0], [-3.0, 3.0]];

    // Build a C1 piecewise quadratic profile w(x) on [0, 1] with knots at [1/3, 2/3]
    // (5 poles on [0, 0, 0, 1/3, 2/3, 1, 1, 1]):
    // Poles [-0.04, 0.18, -0.05, 0.18, -0.04] create two interior valleys and two boundary valleys,
    // OR even better: 7 poles on knots [0.28, 0.42, 0.66, 0.76] give three clean isolated interior wells!
    let u_knots_frac = [0.22, 0.34, 0.56, 0.70];
    let v_knots_frac = [0.30, 0.66];
    let u_axis_a = axis(
        2,
        native_a[0][0],
        &u_knots_frac.map(|f| native_a[0][0] + (native_a[0][1] - native_a[0][0]) * f),
        native_a[0][1],
    );
    let v_axis_a = axis(
        2,
        native_a[1][0],
        &v_knots_frac.map(|f| native_a[1][0] + (native_a[1][1] - native_a[1][0]) * f),
        native_a[1][1],
    );
    // Greville abscissae for u_knots [0,0,0, 0.22, 0.34, 0.56, 0.70, 1,1,1] (7 poles):
    let gu = [0.0, 0.11, 0.28, 0.45, 0.63, 0.85, 1.0];
    // Greville abscissae for v_knots [0,0,0, 0.30, 0.66, 1,1,1] (5 poles):
    let gv = [0.0, 0.15, 0.48, 0.83, 1.0];
    // Exact quadratic blossom of x^2 and y^2 on these knot vectors so shared dome
    // 0.15*(x^2 + y^2) cancels identically between A and B:
    let u_full = [0.0, 0.0, 0.0, 0.22, 0.34, 0.56, 0.70, 1.0, 1.0, 1.0];
    let v_full = [0.0, 0.0, 0.0, 0.30, 0.66, 1.0, 1.0, 1.0];
    let x2_blossom = |i: usize| u_full[i + 1] * u_full[i + 2];
    let y2_blossom = |j: usize| v_full[j + 1] * v_full[j + 2];

    // Difference poles d_{i,j} = z_pole_a(i,j) - (0.15*(x^2+y^2) - 0.055):
    // Positive barrier +0.22 everywhere (including disjoint-support columns i=2 and i=4)
    // EXCEPT three isolated wells:
    // - Well 1 at (i=1, j=1): strictly inside A-cell (0,0) [0..0.22]x[0..0.30] & B-cell (0,0) [0..0.45]x[0..0.48]!
    // - Well 2 at (i=3, j=2): centered at (0.45, 0.48) right across B's 4-cell interior corner (0.45, 0.48)!
    // - Well 3 at (i=5, j=3): strictly inside [0.70..1.0]x[0.66..1.0], completely excised by trim_a's circular hole!
    let z_pole_a = |i: usize, j: usize| -> f64 {
        let diff = match (i, j) {
            (1, 1) => -0.42,
            (3, 2) => -0.42,
            (5, 3) => -0.42,
            _ => 0.22,
        };
        diff - 0.055 + 0.15 * (x2_blossom(i) + y2_blossom(j))
    };
    let mut poles_a = Vec::with_capacity(35);
    let mut weights_a = Vec::with_capacity(35);
    for (j, &gv_j) in gv.iter().enumerate() {
        for (i, &gu_i) in gu.iter().enumerate() {
            let (p, w) = projective_point([gu_i, gv_j, z_pole_a(i, j)], 1.0);
            poles_a.push(p);
            weights_a.push(w);
        }
    }
    let surf_a = Surface::new(u_axis_a, v_axis_a, poles_a, weights_a).unwrap();

    // Surface B: genuinely curved multi-span rational dome z_B(x, y) = 0.15*(x^2 + y^2) - 0.055
    // with interior knots at x = 0.45, y = 0.48 on native_b!
    let surf_b = rational_quad_multispan(
        [0.45, 0.48],
        native_b,
        1.0,
        |x| 0.15 * x * x - 0.055,
        |y| 0.15 * y * y,
        0.0,
    );

    // 1. Confirm baseline failure of existing `discover_multicell_surface_pair`:
    // Boundary-only `discover_surface_pair_seeds` completely misses interior single-cell
    // closed loops (Well 1 & Well 3), leaving their cell pairs unresolved!
    let legacy =
        discover_multicell_surface_pair(&surf_a, &surf_b, MulticellOptions::default()).unwrap();
    assert_eq!(legacy.status, MulticellDiscoveryStatus::BranchesFound);
    assert_eq!(
        legacy.branches.len(),
        1,
        "legacy solver only finds the multi-cell loop and misses both single-cell loops"
    );
    assert!(legacy.unresolved_pairs >= 2);

    // 2. Construct trimmed regions: trim_a has a rational circular hole excising Well 3!
    let outer_a = FreeTrimRegion::untrimmed(surf_a.clone()).unwrap().loops()[0].clone();
    let hole_a = uv_circle([0.81, 0.80], 0.15, native_a, false);
    let trim_a = FreeTrimRegion::new(surf_a.clone(), outer_a, vec![hole_a]).unwrap();
    let trim_b = FreeTrimRegion::untrimmed(surf_b.clone()).unwrap();
    let originals = (trim_a.clone(), trim_b.clone());

    // Exact base-space implicit oracle from unprojected evaluation on A and B:
    let base_height_a = |x: f64, y: f64| -> f64 {
        let u = native_a[0][0] + (native_a[0][1] - native_a[0][0]) * x.clamp(0.0, 1.0);
        let v = native_a[1][0] + (native_a[1][1] - native_a[1][0]) * y.clamp(0.0, 1.0);
        unproject_point(surf_a.jet_ordered(u, v, 0).unwrap()[0][0], 1.0)[2]
    };
    let implicit = |base: Point| -> f64 {
        base_height_a(base[0], base[1]) - (0.15 * (base[0] * base[0] + base[1] * base[1]) - 0.055)
    };

    let opts = CertifiedSsiOptions {
        curve_tolerance_mm: 1e-8,
        max_step: 0.08,
        ..CertifiedSsiOptions::default()
    };
    let report = intersect_trimmed_surfaces_certified(&trim_a, &trim_b, opts).unwrap();
    assert_eq!(originals, (trim_a.clone(), trim_b.clone()));
    assert!(
        matches!(
            report.completeness,
            CompletenessStatus::CertifiedTransverseComplete { .. }
        ),
        "expected CertifiedTransverseComplete, got {:?} (unresolved: {:?})",
        report.completeness,
        report.unresolved_boxes
    );
    assert!(report.unresolved_boxes.is_empty());
    assert!(report.singularities.is_empty());
    assert_eq!(
        report.branches.len(),
        2,
        "checked={}, sep={}, trim={}, expl={}, branches_cells={:?}",
        report.checked_boxes,
        report.separated_boxes,
        report.trim_excluded_boxes,
        report.explained_unique_boxes,
        report
            .branches
            .iter()
            .map(|b| (&b.cells, b.closed, b.segments.len()))
            .collect::<Vec<_>>()
    );
    assert!(
        report
            .branches
            .iter()
            .all(|b| b.kind == CertifiedBranchKind::Transverse && b.closed),
        "expected 2 closed transverse loops, got {:?}",
        report
            .branches
            .iter()
            .map(|b| (b.closed, b.knot_events.len(), b.endpoints))
            .collect::<Vec<_>>()
    );
    // Also verify that even given an exact point on the single-cell loop, legacy
    // `trace_multicell_surface_pair` explicitly aborts with `ClosedOrRevisited`!
    let single_loop = report
        .branches
        .iter()
        .find(|b| b.knot_events.is_empty())
        .expect("single-cell loop");
    let sl_seed = [
        single_loop.segments[0].a.poles()[0][0],
        single_loop.segments[0].a.poles()[0][1],
        single_loop.segments[0].b.poles()[0][0],
        single_loop.segments[0].b.poles()[0][1],
    ];
    assert!(matches!(
        witness_x::intersection::trace_multicell_surface_pair(
            &surf_a,
            &surf_b,
            sl_seed,
            MulticellOptions::default()
        ),
        Err(witness_x::intersection::MulticellError::Leg {
            leg: 0,
            source: witness_x::intersection::RegularOpenError::ClosedOrRevisited { .. },
            ..
        })
    ));
    // One loop is single-cell (0 knot events), the other crosses multiple interior knots!
    let mut event_counts: Vec<usize> = report
        .branches
        .iter()
        .map(|b| b.knot_events.len())
        .collect();
    event_counts.sort();
    assert_eq!(event_counts[0], 0, "single-cell loop has 0 knot crossings");
    assert!(
        event_counts[1] >= 4,
        "multi-cell loop crosses interior knots: {:?}",
        event_counts
    );
    assert!(report.max_lift_gap_bound_mm <= 1e-8);
    assert!(report.trim_excluded_boxes > 0);
    assert!(report.explained_unique_boxes > 0);

    let (stations, max_gap, max_ref) =
        verify_report_lifts_and_implicit(&trim_a, &trim_b, &report, 1.0, implicit, 1e-7);
    assert!(
        stations >= 80 && max_gap <= 1e-8 && max_ref <= 1e-7,
        "stations={stations}, max_gap={max_gap:e}, max_ref={max_ref:e}"
    );

    // 3. Operand-swap invariance: swapping (trim_b, trim_a) finds the exact same 2 certified loops!
    let swapped = intersect_trimmed_surfaces_certified(&trim_b, &trim_a, opts).unwrap();
    assert!(matches!(
        swapped.completeness,
        CompletenessStatus::CertifiedTransverseComplete { .. }
    ));
    assert_eq!(swapped.branches.len(), 2);

    // 4. Curved outer trim clipping across Loop 2: restrict trim_b to a rational circle
    // centered at (0.255, 0.275) of radius 0.245 so Loop 1 around (0.11, 0.15) is strictly
    // inside and Loop 2 around (0.45, 0.48) is sliced into an open clipped transverse arc
    // terminating on trim_b's curved rational boundary!
    let curved_trim_b = FreeTrimRegion::new(
        surf_b,
        uv_circle([0.255, 0.275], 0.245, native_b, true),
        vec![],
    )
    .unwrap();
    let clipped_report =
        intersect_trimmed_surfaces_certified(&trim_a, &curved_trim_b, opts).unwrap();
    assert!(matches!(
        clipped_report.completeness,
        CompletenessStatus::CertifiedTransverseComplete { .. }
    ));
    assert_eq!(clipped_report.branches.len(), 2);
    assert_eq!(
        clipped_report.branches.iter().filter(|b| b.closed).count(),
        1
    );
    let open_arc = clipped_report
        .branches
        .iter()
        .find(|b| !b.closed)
        .expect("sliced open branch");
    let ends = open_arc.endpoints.as_ref().unwrap();
    for end in ends {
        match end {
            BranchEndpointRef::TrimOutline([None, Some(contact)]) => {
                assert_eq!(
                    curved_trim_b.classify(contact.uv).unwrap(),
                    TrimLocation::Boundary
                );
            }
            other => panic!("expected curved B outline contact, got {other:?}"),
        }
    }
    verify_report_lifts_and_implicit(
        &trim_a,
        &curved_trim_b,
        &clipped_report,
        1.0,
        implicit,
        1e-7,
    );
}

#[test]
fn multi_span_crease_and_smooth_knot_transitions_on_trimmed_rational_surfaces() {
    // Surface A has an interior C0 double-knot crease at u_frac = 0.45 (degree 2, multiplicity 2)
    // and an interior C1 simple knot at v_frac = 0.50 (degree 2, multiplicity 1), curved in V!
    let native_a = [[-1.0, 3.0], [2.0, 6.0]];
    let native_b = [[0.0, 2.0], [-4.0, 0.0]];
    let u_knot_a = native_a[0][0] + (native_a[0][1] - native_a[0][0]) * 0.45;
    let v_knot_a = native_a[1][0] + (native_a[1][1] - native_a[1][0]) * 0.50;
    let u_axis_a = axis(2, native_a[0][0], &[u_knot_a, u_knot_a], native_a[0][1]);
    let v_axis_a = axis(2, native_a[1][0], &[v_knot_a], native_a[1][1]);
    // Greville for [0,0,0, 0.45, 0.45, 1,1,1]: [0.0, 0.225, 0.45, 0.725, 1.0] (exact piecewise affine X!)
    let gx = [0.0, 0.225, 0.45, 0.725, 1.0];
    let (gy, fy) = quad_two_span_coeffs(0.50, |y| 0.25 * (y - 0.3) * (y - 0.3));
    let ridge_x = |x: f64| {
        if x <= 0.45 {
            0.6 * (0.45 - x) + 0.1 * x * x
        } else {
            0.9 * (x - 0.45) + 0.1 * x * x
        }
    };
    // Exact quadratic Bezier poles on [0, 0.45] and [0.45, 1.0] glued at pole index 2!
    let fx_left = {
        let f0 = ridge_x(0.0);
        let fm = ridge_x(0.225);
        let f1 = ridge_x(0.45);
        [f0, 2.0 * fm - 0.5 * (f0 + f1), f1]
    };
    let fx_right = {
        let f0 = ridge_x(0.45);
        let fm = ridge_x(0.725);
        let f1 = ridge_x(1.0);
        [f0, 2.0 * fm - 0.5 * (f0 + f1), f1]
    };
    let fx = [fx_left[0], fx_left[1], fx_left[2], fx_right[1], fx_right[2]];
    let mut poles_a = Vec::with_capacity(20);
    let mut weights_a = Vec::with_capacity(20);
    for j in 0..4 {
        for i in 0..5 {
            let (p, w) = projective_point([gx[i], gy[j], fx[i] + fy[j]], 1.0);
            poles_a.push(p);
            weights_a.push(w);
        }
    }
    let surf_a = Surface::new(u_axis_a, v_axis_a, poles_a, weights_a).unwrap();

    // Surface B: curved rational surface z_B(x, y) = -0.15 + 0.45*y - 0.12*x^2
    // Passes directly through the C0 crease at (x = 0.45, y ≈ 0.456) AND crosses
    // the smooth C1 V-knot y = 0.50 on both sides of the crease inside trim_a's circle!
    let surf_b = rational_quad_multispan(
        [0.60, 0.40],
        native_b,
        1.0,
        |x| -0.15 - 0.12 * x * x,
        |y| 0.45 * y,
        0.0,
    );
    let trim_a = FreeTrimRegion::new(
        surf_a.clone(),
        uv_circle([0.48, 0.48], 0.36, native_a, true),
        vec![],
    )
    .unwrap();
    let trim_b = FreeTrimRegion::untrimmed(surf_b).unwrap();

    let report =
        intersect_trimmed_surfaces_certified(&trim_a, &trim_b, CertifiedSsiOptions::default())
            .unwrap();
    assert!(matches!(
        report.completeness,
        CompletenessStatus::CertifiedTransverseComplete { .. }
    ));
    assert_eq!(report.branches.len(), 1);
    let branch = &report.branches[0];
    assert!(!branch.closed);
    assert!(
        branch
            .knot_events
            .iter()
            .any(|e| e.crossed[0] && e.joint == KnotJoint::Crease && e.world_turn_deg > 5.0),
        "expected C0 crease event, got {:?}",
        branch.knot_events
    );
    assert!(
        branch
            .knot_events
            .iter()
            .any(|e| e.joint == KnotJoint::Smooth),
        "expected smooth C1 knot transition alongside C0 crease"
    );
    let implicit = |p: Point| {
        (ridge_x(p[0]) + 0.25 * (p[1] - 0.3) * (p[1] - 0.3))
            - (-0.15 + 0.45 * p[1] - 0.12 * p[0] * p[0])
    };
    verify_report_lifts_and_implicit(&trim_a, &trim_b, &report, 1.0, implicit, 1e-7);
}

#[test]
fn isolated_elliptic_tangency_classified_and_distinguished_from_near_miss_and_micro_loop() {
    // Two doubly-curved rational surfaces on independent domains:
    // Base A: z_A(x, y) = 0.20*x^2 + 0.15*y^2 + 0.80*(x - 0.42)^2 + 1.10*(y - 0.56)^2
    // Base B: z_B(x, y) = 0.20*x^2 + 0.15*y^2 - 0.40*(x - 0.42)^2 - 0.50*(y - 0.56)^2 - delta
    // Difference: z_A - z_B = 1.20*(x - 0.42)^2 + 1.60*(y - 0.56)^2 + delta.
    // At (0.42, 0.56) with delta = 0:
    // - Exact isolated elliptic tangency!
    //   Let's check exact world tangent plane & relative Hessian at (0.42, 0.56):
    //   dz_A/dx = dz_B/dx = 0.40 * 0.42 = 0.168; dz_A/dy = dz_B/dy = 0.30 * 0.56 = 0.168.
    //   Notice the common tangent plane is TILTED (non-horizontal!), and under projective_point
    //   both surfaces are genuinely rational with non-unit weights!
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

    // Case A: Exact isolated tangency (delta = 0.0)
    let (sa, sb) = build_pair(0.0);
    let r_tan = intersect_surfaces_certified(&sa, &sb, CertifiedSsiOptions::default()).unwrap();
    assert!(r_tan.branches.is_empty());
    assert!(r_tan.unresolved_boxes.is_empty());
    assert_eq!(
        r_tan.completeness,
        CompletenessStatus::CertifiedModuloClassifiedSingularities
    );
    assert_eq!(r_tan.singularities.len(), 1);
    let s = &r_tan.singularities[0];
    assert_eq!(s.kind, SingularityKind::IsolatedTangency);
    assert!(s.krawczyk_certified);
    assert!(s.gap_mm <= 1e-12, "gap_mm {}", s.gap_mm);
    assert!(s.normal_angle_deg <= 1e-7, "angle {}", s.normal_angle_deg);
    assert!(s.gaussian_relative_det_per_mm2 > 1.0);
    assert!(s.relative_curvatures_per_mm[0] > 0.5 && s.relative_curvatures_per_mm[1] > 0.5);
    let expected_uv = [
        native_a[0][0] + 5.0 * 0.42,
        native_a[1][0] + 4.0 * 0.56,
        native_b[0][0] + 5.0 * 0.42,
        native_b[1][0] + 5.0 * 0.56,
    ];
    for k in 0..4 {
        assert!((s.uv[k] - expected_uv[k]).abs() <= 1e-9);
    }

    // Case B: Adversarial near-miss (delta = +1e-4 mm) -> CertifiedNoIntersection!
    let (sa_sep, sb_sep) = build_pair(1e-4);
    let r_sep =
        intersect_surfaces_certified(&sa_sep, &sb_sep, CertifiedSsiOptions::default()).unwrap();
    assert!(r_sep.branches.is_empty());
    assert!(r_sep.singularities.is_empty());
    assert!(r_sep.unresolved_boxes.is_empty());
    match r_sep.completeness {
        CompletenessStatus::CertifiedNoIntersection {
            min_separation_lower_mm: Some(gap),
        } => {
            assert!(gap > 0.0 && gap <= 2e-4, "certified lower gap {gap:e}");
            println!(
                "[CARBON-EVIDENCE] isolated_tangency: gap={:.3e} angle_deg={:.3e} det={:.4} k={:?} boxes(checked={},sep={},core={}); near_miss: min_sep_lower_mm={gap:.3e} boxes(checked={},sep={})",
                s.gap_mm,
                s.normal_angle_deg,
                s.gaussian_relative_det_per_mm2,
                s.relative_curvatures_per_mm,
                r_tan.checked_boxes,
                r_tan.separated_boxes,
                r_tan.singularity_core_boxes,
                r_sep.checked_boxes,
                r_sep.separated_boxes
            );
        }
        other => panic!("expected CertifiedNoIntersection, got {other:?}"),
    }

    // Case C: Adversarial micro-penetration (delta = -1e-4 mm) -> tiny closed loop discovered & certified!
    let (sa_loop, sb_loop) = build_pair(-1e-4);
    let r_loop =
        intersect_surfaces_certified(&sa_loop, &sb_loop, CertifiedSsiOptions::default()).unwrap();
    assert!(
        matches!(
            r_loop.completeness,
            CompletenessStatus::CertifiedTransverseComplete { .. }
        ),
        "expected CertifiedTransverseComplete on micro-loop, got {:?} (branches={}, checked={}, sep={}, expl={}, unres={} first={:?})",
        r_loop.completeness,
        r_loop.branches.len(),
        r_loop.checked_boxes,
        r_loop.separated_boxes,
        r_loop.explained_unique_boxes,
        r_loop.unresolved_boxes.len(),
        r_loop.unresolved_boxes.first()
    );
    assert!(r_loop.unresolved_boxes.is_empty());
    assert_eq!(r_loop.branches.len(), 1);
    assert!(r_loop.branches[0].closed);
    let ta = FreeTrimRegion::untrimmed(sa_loop).unwrap();
    let tb = FreeTrimRegion::untrimmed(sb_loop).unwrap();
    verify_report_lifts_and_implicit(
        &ta,
        &tb,
        &r_loop,
        1.0,
        |p| 1.20 * (p[0] - 0.42).powi(2) + 1.60 * (p[1] - 0.56).powi(2) - 1e-4,
        1e-7,
    );
}

#[test]
fn saddle_branch_point_classified_and_four_crossing_legs_certified() {
    // Two doubly-curved rational surfaces meeting at an interior saddle branch point (0.50, 0.45):
    // Base A: z_A(x, y) = 0.25*x^2 + 0.20*y^2 + 1.44*(x - 0.50)^2 - 0.30*(y - 0.45)^2
    // Base B: z_B(x, y) = 0.25*x^2 + 0.20*y^2 + 0.31*(y - 0.45)^2
    // Wait: make difference z_A - z_B = 1.44*(x - 0.50)^2 - 0.64*(y - 0.45)^2 = 0!
    // Exact crossing lines in base (x, y):
    //   1.2*(x - 0.50) = +/- 0.8*(y - 0.45)  =>  y - 0.45 = +/- 1.5*(x - 0.50)!
    // Both surfaces are curved rational multi-span surfaces, tilted at (0.50, 0.45),
    // and trimmed by a curved rational circular outline on trim_a!
    let native_a = [[0.0, 4.0], [-1.0, 3.0]];
    let native_b = [[-5.0, -1.0], [2.0, 6.0]];
    let sa = rational_quad_multispan(
        [0.30, 0.70],
        native_a,
        1.0,
        |x| 0.25 * x * x + 1.44 * (x - 0.50).powi(2),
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
    let trim_a = FreeTrimRegion::new(
        sa.clone(),
        uv_circle([0.50, 0.45], 0.34, native_a, true),
        vec![],
    )
    .unwrap();
    let trim_b = FreeTrimRegion::untrimmed(sb.clone()).unwrap();

    let report =
        intersect_trimmed_surfaces_certified(&trim_a, &trim_b, CertifiedSsiOptions::default())
            .unwrap();
    assert_eq!(
        report.completeness,
        CompletenessStatus::CertifiedModuloClassifiedSingularities,
        "saddle: branches={}, sings={}, checked={}, sep={}, trim={}, expl={}, core={}, unres={} first={:?}",
        report.branches.len(),
        report.singularities.len(),
        report.checked_boxes,
        report.separated_boxes,
        report.trim_excluded_boxes,
        report.explained_unique_boxes,
        report.singularity_core_boxes,
        report.unresolved_boxes.len(),
        report.unresolved_boxes.first()
    );
    assert!(report.unresolved_boxes.is_empty());
    assert_eq!(report.singularities.len(), 1);
    let s = &report.singularities[0];
    assert!(s.krawczyk_certified);
    assert!(s.gap_mm <= 1e-12);
    assert!(s.gaussian_relative_det_per_mm2 < -0.5);
    assert!(s.relative_curvatures_per_mm[0] < -0.2 && s.relative_curvatures_per_mm[1] > 0.2);
    match &s.kind {
        SingularityKind::BranchPoint {
            crossing_angle_deg,
            incident_branches,
            ..
        } => {
            assert!(*crossing_angle_deg > 25.0 && *crossing_angle_deg < 90.0);
            assert_eq!(incident_branches.len(), 4);
        }
        other => panic!("expected BranchPoint, got {other:?}"),
    }
    // 4 smooth non-self-intersecting branch legs radiating from the branch point to trim_a's circle!
    assert_eq!(report.branches.len(), 4);
    for (idx, br) in report.branches.iter().enumerate() {
        assert!(!br.closed);
        let ends = br.endpoints.as_ref().unwrap();
        let bp_ends = ends
            .iter()
            .filter(|e| {
                matches!(
                    e,
                    BranchEndpointRef::BranchPoint {
                        singularity_index: 0
                    }
                )
            })
            .count();
        let trim_ends = ends
            .iter()
            .filter(|e| matches!(e, BranchEndpointRef::TrimOutline([Some(_), None])))
            .count();
        assert_eq!(
            (bp_ends, trim_ends),
            (1, 1),
            "branch {idx} endpoints {:?}",
            ends
        );
    }
    verify_report_lifts_and_implicit(
        &trim_a,
        &trim_b,
        &report,
        1.0,
        |p| 1.44 * (p[0] - 0.50).powi(2) - 0.64 * (p[1] - 0.45).powi(2),
        1e-7,
    );
}

#[test]
fn tangential_intersection_curve_traced_clipped_and_certified() {
    // Two non-coincident doubly-curved rational bicubic surfaces (NOT extrusions!):
    // Base A: z_A(x, y) = 0.30*x^2 + 0.25*y^2 + 0.10*x*y
    // Base B: z_B(x, y) = z_A(x, y) + 1.50*(y - 0.20 - 0.45*x)^2
    // Wait: let's make the tangential locus genuinely CURVED in (x, y) while remaining bicubic!
    // Take tangential curve y = 0.22 + 0.50*x^2!
    // Notice (y - 0.22 - 0.50*x^2)^2 has degree 4 in x (quartic)! Can we use degree-4 in U, degree-2 in V?
    // YES! Surface supports degree up to 6 (`pcurves.rs` admits degrees 1..=6)!
    // Let's check: (y - 0.22 - 0.45*x^2)^2 = y^2 - 2*y*(0.22 + 0.45*x^2) + (0.22 + 0.45*x^2)^2
    // has degree 4 in x and degree 2 in y!
    // Along the curved parabola y = 0.22 + 0.45*x^2:
    // - z_A = z_B AND grad(z_A) = grad(z_B), so n_A == n_B everywhere along the curved parabola!
    // - Transverse curvature k_perp^rel != 0 everywhere along the parabola!
    // - Both surfaces are genuinely doubly-curved rational NURBS with non-unit weights!
    let native_a = [[-1.0, 3.0], [4.0, 8.0]];
    let native_b = [[2.0, 7.0], [-3.0, 1.0]];

    // Build exact single-span rational degree-(4, 2) Bezier surfaces via Bernstein conversion!
    let build_deg4_2 = |native: [[f64; 2]; 2], coeff_delta: f64| -> Surface {
        // f(x, y) = (0.30*x^2 + 0.25*y^2 + 0.12*x*y) + coeff_delta * (y - 0.22 - 0.45*x^2)^2
        // In y-power basis [1, y, y^2] -> quadratic Bernstein [c0, c0 + c1/2, c0 + c1 + c2]:
        // In x-power basis [1, x, x^2, x^3, x^4] -> quartic Bernstein on [0, 1]:
        // x^0 -> [1, 1, 1, 1, 1]
        // x^1 -> [0, 1/4, 1/2, 3/4, 1]
        // x^2 -> [0, 0, 1/6, 1/2, 1]
        // x^3 -> [0, 0, 0, 1/4, 1]
        // x^4 -> [0, 0, 0, 0, 1]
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
        // Expand in powers of y: f(x, y) = P0(x) + P1(x)*y + P2(x)*y^2:
        // P0(x) = 0.30*x^2 + coeff_delta*(0.22 + 0.45*x^2)^2
        //       = 0.0484*d + (0.30 + 0.198*d)*x^2 + 0.2025*d*x^4
        // P1(x) = -0.44*d + 0.12*x - 0.90*d*x^2
        // P2(x) = 0.25 + d
        let d = coeff_delta;
        let p0 = to_b4([0.0484 * d, 0.0, 0.30 + 0.198 * d, 0.0, 0.2025 * d]);
        let p1 = to_b4([-0.44 * d, 0.12, -0.90 * d, 0.0, 0.0]);
        let p2 = to_b4([0.25 + d, 0.0, 0.0, 0.0, 0.0]);
        let mut poles = Vec::with_capacity(15);
        let mut weights = Vec::with_capacity(15);
        let mut bern = [[0.0; 5]; 3];
        for i in 0..5 {
            let bcol = to_b2([p0[i], p1[i], p2[i]]);
            for j in 0..3 {
                bern[j][i] = bcol[j];
            }
        }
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

    let sa = build_deg4_2(native_a, 0.0);
    let sb = build_deg4_2(native_b, 1.5);

    // Baseline check: legacy multicell solver finds 0 branches on tangential curves!
    let legacy = discover_multicell_surface_pair(&sa, &sb, MulticellOptions::default()).unwrap();
    assert!(legacy.branches.is_empty());

    let trim_a = FreeTrimRegion::new(
        sa.clone(),
        uv_circle([0.50, 0.40], 0.32, native_a, true),
        vec![],
    )
    .unwrap();
    let trim_b = FreeTrimRegion::untrimmed(sb).unwrap();

    let report =
        intersect_trimmed_surfaces_certified(&trim_a, &trim_b, CertifiedSsiOptions::default())
            .unwrap();
    assert_eq!(
        report.completeness,
        CompletenessStatus::CertifiedModuloClassifiedSingularities,
        "tangential: branches={}, sings={}, checked={}, sep={}, trim={}, expl={}, core={}, unres={} first={:?}",
        report.branches.len(),
        report.singularities.len(),
        report.checked_boxes,
        report.separated_boxes,
        report.trim_excluded_boxes,
        report.explained_unique_boxes,
        report.singularity_core_boxes,
        report.unresolved_boxes.len(),
        report.unresolved_boxes.first()
    );
    assert!(report.unresolved_boxes.is_empty());
    assert_eq!(report.branches.len(), 1);
    let br = &report.branches[0];
    assert_eq!(br.kind, CertifiedBranchKind::Tangential);
    assert!(!br.closed);
    assert!(br.max_lift_gap_bound_mm <= 1e-5);
    assert!(
        report.singularities.iter().any(|s| matches!(
            s.kind,
            SingularityKind::TangentialCurve {
                branch_index: Some(0),
                ..
            }
        )),
        "expected TangentialCurve classification linked to branch 0, got {:?}",
        report.singularities
    );
    verify_report_lifts_and_implicit(
        &trim_a,
        &trim_b,
        &report,
        1.0,
        |p| (p[1] - 0.22 - 0.45 * p[0] * p[0]).abs(),
        1e-6,
    );
}

#[test]
fn scale_invariance_and_honest_typed_unresolved_higher_order_or_budget_cases() {
    // 1. Uniform scale invariance across 5 orders of magnitude: 0.05 mm, 1.0 mm, and 2000.0 mm!
    for scale in [0.05_f64, 1.0, 2000.0] {
        let native_a = [[0.0, 2.0], [0.0, 2.0]];
        let native_b = [[-1.0, 3.0], [1.0, 5.0]];
        let sa = rational_quad_multispan(
            [0.50, 0.50],
            native_a,
            scale,
            |x| 0.8 * (x - 0.5).powi(2),
            |y| 0.9 * (y - 0.5).powi(2),
            0.1,
        );
        let sb = rational_quad_multispan(
            [0.40, 0.60],
            native_b,
            scale,
            |x| -0.4 * (x - 0.5).powi(2) + 0.06,
            |y| -0.3 * (y - 0.5).powi(2),
            0.1,
        );
        let ta = FreeTrimRegion::untrimmed(sa).unwrap();
        let tb = FreeTrimRegion::untrimmed(sb).unwrap();
        let mut opts = CertifiedSsiOptions::default();
        if scale > 100.0 {
            opts.curve_tolerance_mm = 1e-4;
        }
        let rep = intersect_trimmed_surfaces_certified(&ta, &tb, opts).unwrap();
        assert!(
            matches!(
                rep.completeness,
                CompletenessStatus::CertifiedTransverseComplete { .. }
            ),
            "scale {scale}: {:?} (branches={}, checked={}, sep={}, expl={}, unres={} first={:?})",
            rep.completeness,
            rep.branches.len(),
            rep.checked_boxes,
            rep.separated_boxes,
            rep.explained_unique_boxes,
            rep.unresolved_boxes.len(),
            rep.unresolved_boxes.first()
        );
        assert_eq!(rep.branches.len(), 1);
        assert!(rep.branches[0].closed);
        verify_report_lifts_and_implicit(
            &ta,
            &tb,
            &rep,
            scale,
            |p| {
                let x = p[0] / scale;
                let y = p[1] / scale;
                (1.2 * (x - 0.5).powi(2) + 1.2 * (y - 0.5).powi(2) - 0.06) * scale
            },
            1e-5 * scale.max(1.0),
        );
    }

    // 2. Honest typed unresolved on higher-order osculating contact (H_rel == 0 at (0.5, 0.5)):
    // z_A(x, y) = 0.2*(x^2 + y^2) + (x - 0.5)^3 + (y - 0.5)^3,
    // z_B(x, y) = 0.2*(x^2 + y^2) -> inflectional cubic tangency with H_rel = 0 at (0.5, 0.5),
    // OR pure 4th-order flat contact z_A - z_B = (x - 0.5)^4 + (y - 0.5)^4!
    // Use pure 4th-order flat contact: z_A - z_B = (x - 0.5)^4 + (y - 0.5)^4 = 0 at (0.5, 0.5)
    // where gradient == 0 AND H_rel == 0 (all 2nd derivatives vanish)!
    let build_quartic_flat = |native: [[f64; 2]; 2], quartic: f64| -> Surface {
        // (t - 0.5)^4 = 0.0625 - 0.5*t + 1.5*t^2 - 2*t^3 + t^4
        let to_b4 = |c: [f64; 5]| -> [f64; 5] {
            [
                c[0],
                c[0] + 0.25 * c[1],
                c[0] + 0.5 * c[1] + c[2] / 6.0,
                c[0] + 0.75 * c[1] + 0.5 * c[2] + 0.25 * c[3],
                c[0] + c[1] + c[2] + c[3] + c[4],
            ]
        };
        let bx = to_b4([
            0.0625 * quartic,
            -0.5 * quartic,
            0.20 + 1.5 * quartic,
            -2.0 * quartic,
            quartic,
        ]);
        let by = to_b4([
            0.0625 * quartic,
            -0.5 * quartic,
            0.20 + 1.5 * quartic,
            -2.0 * quartic,
            quartic,
        ]);
        let mut poles = Vec::with_capacity(25);
        let mut weights = Vec::with_capacity(25);
        for (j, &by_j) in by.iter().enumerate() {
            for (i, &bx_i) in bx.iter().enumerate() {
                let (p, w) = projective_point([i as f64 / 4.0, j as f64 / 4.0, bx_i + by_j], 1.0);
                poles.push(p);
                weights.push(w);
            }
        }
        Surface::new(
            axis(4, native[0][0], &[], native[0][1]),
            axis(4, native[1][0], &[], native[1][1]),
            poles,
            weights,
        )
        .unwrap()
    };
    let qa = build_quartic_flat([[0.0, 1.0], [0.0, 1.0]], 1.0);
    let qb = build_quartic_flat([[0.0, 1.0], [0.0, 1.0]], 0.0);
    let osc = intersect_surfaces_certified(&qa, &qb, CertifiedSsiOptions::default()).unwrap();
    assert_eq!(osc.completeness, CompletenessStatus::IncompleteUnresolved);
    assert!(!osc.unresolved_boxes.is_empty());
    assert!(
        osc.unresolved_boxes.iter().any(|u| matches!(
            u.reason,
            UnresolvedSsiReason::HigherOrderOrCoincident { .. }
        )),
        "expected HigherOrderOrCoincident, got {:?}",
        osc.unresolved_boxes
    );

    // 3. Honest BudgetExhausted (never claims CertifiedNoIntersection!) and InvalidOptions rejection:
    let tiny_budget = CertifiedSsiOptions {
        box_budget: 2,
        ..CertifiedSsiOptions::default()
    };
    let exhausted = intersect_surfaces_certified(&qa, &qb, tiny_budget).unwrap();
    assert_eq!(
        exhausted.completeness,
        CompletenessStatus::IncompleteUnresolved
    );
    assert!(exhausted
        .unresolved_boxes
        .iter()
        .any(|u| u.reason == UnresolvedSsiReason::BudgetExhausted));

    let bad_opts = CertifiedSsiOptions {
        curve_tolerance_mm: f64::NAN,
        ..CertifiedSsiOptions::default()
    };
    assert_eq!(
        intersect_surfaces_certified(&qa, &qb, bad_opts),
        Err(CertifiedSsiError::InvalidOptions)
    );
    // Keep helper `rational_bicubic_surface` exercised on an invalid degree/option test:
    let bicubic = rational_bicubic_surface([[0.0, 1.0], [0.0, 1.0]], 1.0, [[0.0; 4]; 4]);
    let over_tol = CertifiedSsiOptions {
        curve_tolerance_mm: 0.05, // > 0.01 mm mandatory X0.4 ceiling
        ..CertifiedSsiOptions::default()
    };
    assert_eq!(
        intersect_surfaces_certified(&bicubic, &qb, over_tol),
        Err(CertifiedSsiError::InvalidOptions)
    );
}
