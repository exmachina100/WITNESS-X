use witness_x::{
    boundary::{match_trimmed_neighbors, trim_edge_jet_strip, trim_edge_strip, TrimEdgeMatch},
    network::Edge,
    nurbs::{Axis, Surface},
    refine::{elevate_degree, Direction},
    trim::{FreeTrimRegion, UvCurve},
};
fn bezier(p: usize, [a, b]: [f64; 2]) -> Axis {
    Axis::new(p, [vec![a; p + 1], vec![b; p + 1]].concat()).unwrap()
}
fn fixture(degree: usize, repeated: bool) -> FreeTrimRegion {
    fixture_axes(degree, degree, repeated, false)
}
fn fixture_axes(du: usize, dv: usize, repeated: bool, rational_curve: bool) -> FreeTrimRegion {
    let interior = if repeated { vec![4., 4.] } else { vec![4.] };
    let u = Axis::new(du, [vec![0.; du + 1], interior, vec![10.; du + 1]].concat()).unwrap();
    let v = Axis::new(dv, [vec![0.; dv + 1], vec![6.], vec![10.; dv + 1]].concat()).unwrap();
    let (nu, nv) = (u.pole_count(), v.pole_count());
    let greville = |a: &Axis, i: usize| {
        a.knots()[i + 1..=i + a.degree()].iter().sum::<f64>() / a.degree() as f64
    };
    let mut p = vec![];
    for j in 0..nv {
        for i in 0..nu {
            let x = greville(&u, i);
            let y = greville(&v, j);
            // Two genuine knot directions with nontrivial smooth
            // native spline shapes (not a global polynomial with inserted knots).
            let z = 0.08 * ((i * 7) % 5) as f64 + 0.07 * ((j * 3) % 7) as f64 + 0.01 * x * y;
            p.push([x, y, z]);
        }
    }
    let s = Surface::new(u, v, p, vec![1.; nu * nv]).unwrap();
    let vertices = [[2., 2.], [8., 8.], [8., 9.], [2., 9.]];
    let mut outer: Vec<_> = (0..4)
        .map(|i| {
            UvCurve::new(
                bezier(1, [-2., 4.]),
                vec![vertices[i], vertices[(i + 1) % 4]],
                vec![1.; 2],
            )
            .unwrap()
        })
        .collect();
    if rational_curve {
        outer[0] = UvCurve::new(
            bezier(2, [-2., 4.]),
            vec![vertices[0], [4.7, 4.2], vertices[1]],
            vec![1., 0.8, 1.],
        )
        .unwrap();
    }
    FreeTrimRegion::new(s, outer, vec![]).unwrap()
}
fn near(a: [f64; 3], b: [f64; 3], tol: f64) {
    assert!(
        a.into_iter().zip(b).all(|(x, y)| (x - y).abs() < tol),
        "{a:?} {b:?}"
    );
}

#[test]
fn auxiliary_jet_strip_crosses_both_native_knots_and_matches_g1_g2() {
    for (degree, order) in [(3, 1), (5, 2)] {
        let face = fixture(degree, false);
        let original = face.clone();
        let span = [-1.8, 3.8];
        let offset = [-0.25, 0.25];
        // The original-equivalent collar still refuses slanted knot
        // preimages; the explicitly named jet strip makes no off-trim claim.
        assert!(trim_edge_strip(&face, 0, 0, span, offset).is_err());
        let strip = trim_edge_jet_strip(&face, 0, 0, span, offset, order).unwrap();
        assert!(strip.axes().0.pole_count() > strip.axes().0.degree() + 1);
        assert_eq!(strip.axes().1.degree(), order);
        let t = 1.9;
        let c = face.loops()[0][0].jet(t).unwrap()[0];
        let original_off_trim = face
            .surface()
            .jet_ordered(c[0] + offset[0], c[1] + offset[1], 0)
            .unwrap()[0][0];
        let auxiliary_off_trim = strip.jet_ordered(t, 1., 0).unwrap()[0][0];
        assert!((original_off_trim[2] - auxiliary_off_trim[2]).abs() > 1e-9);
        for t in [-1.8, -0.25, -0.00001, 0.00001, 1.99999, 2.00001, 3.8] {
            let c = face.loops()[0][0].jet(t).unwrap();
            let source = face.surface().jet_ordered(c[0][0], c[0][1], order).unwrap();
            let x = strip.jet_ordered(t, 0., order).unwrap();
            near(x[0][0], source[0][0], 1e-8);
            near(
                x[0][1],
                std::array::from_fn(|i| source[1][0][i] * offset[0] + source[0][1][i] * offset[1]),
                1e-7,
            );
            if order == 2 {
                near(
                    x[0][2],
                    std::array::from_fn(|i| {
                        source[2][0][i] * offset[0] * offset[0]
                            + 2. * source[1][1][i] * offset[0] * offset[1]
                            + source[0][2][i] * offset[1] * offset[1]
                    }),
                    1e-7,
                );
            }
        }
        let mut candidate = trim_edge_jet_strip(&face, 0, 0, span, [0.25, -0.25], order).unwrap();
        while candidate.axes().1.degree() < 5 {
            candidate = elevate_degree(&candidate, Direction::V).unwrap();
        }
        let nu = candidate.axes().0.pole_count();
        let mut p = candidate.poles().to_vec();
        p[nu + 2][2] += 0.002;
        p[2 * nu + 2][2] -= 0.001;
        candidate = Surface::new(
            candidate.axes().0.clone(),
            candidate.axes().1.clone(),
            p,
            candidate.weights().to_vec(),
        )
        .unwrap();
        let saved = candidate.clone();
        let m = TrimEdgeMatch::new(Edge::VMin, &face, 0, 0, span, false, order, offset);
        let r = match_trimmed_neighbors(&candidate, &[m], [0., 0., -1.])
            .unwrap_or_else(|e| panic!("order={order}: {e:?}"));
        assert!(r.edges[0].used_auxiliary_jet_strip);
        println!("auxiliary jet order={order}, source stations={}, gap_mm={:.12e}, angle_deg={:.12e}, shape_gap={:?}",r.edges[0].stations,r.edges[0].max_gap_mm,r.edges[0].max_normal_angle_deg.unwrap(),r.edges[0].max_shape_operator_gap);
        assert!(r.edges[0].max_gap_mm < 1e-8);
        assert!(r.edges[0].max_normal_angle_deg.unwrap() < 0.1);
        if order == 2 {
            assert!(r.edges[0].max_shape_operator_gap.unwrap() < 1e-7);
        }
        assert_eq!(candidate, saved);
        assert_eq!(face, original);
    }
}
#[test]
fn rejects_insufficient_knot_regularity_for_g2_auxiliary_jet_strip() {
    let face = fixture(3, true);
    assert!(trim_edge_jet_strip(&face, 0, 0, [-1.8, 3.8], [-0.25, 0.25], 2).is_err());
}

#[test]
fn curved_rational_trim_crosses_both_genuine_knots_in_actual_g1_match() {
    // U is genuinely C1 and V genuinely C2. The transverse offset is
    // along V, so the U crossing does not lower the exact transverse
    // Taylor field's continuity. V has a slanted knot preimage.
    let face = fixture_axes(2, 3, false, true);
    let span = [-1.8, 3.8];
    let offset = [0., 0.25];
    assert!(trim_edge_strip(&face, 0, 0, span, offset).is_err());
    let mut candidate = trim_edge_jet_strip(&face, 0, 0, span, [0., -0.25], 1).unwrap();
    while candidate.axes().1.degree() < 5 {
        candidate = elevate_degree(&candidate, Direction::V).unwrap();
    }
    let m = TrimEdgeMatch::new(Edge::VMin, &face, 0, 0, span, false, 1, offset);
    let r = match_trimmed_neighbors(&candidate, &[m], [0., 0., -1.]).unwrap();
    assert!(r.edges[0].used_auxiliary_jet_strip);
    assert!(r.edges[0].max_gap_mm < 1e-8);
    assert!(r.edges[0].max_normal_angle_deg.unwrap() < 0.1);
    println!(
        "curved rational auxiliary trim G1: stations={}, gap_mm={:.12e}, angle_deg={:.12e}",
        r.edges[0].stations,
        r.edges[0].max_gap_mm,
        r.edges[0].max_normal_angle_deg.unwrap()
    );
}

#[test]
fn g0_slanted_knot_uses_stronger_auxiliary_preparation_without_claiming_g1() {
    let face = fixture(3, false);
    let saved = face.clone();
    let span = [-1.8, 3.8];
    let candidate = trim_edge_jet_strip(&face, 0, 0, span, [0.25, -0.25], 1).unwrap();
    let immutable = candidate.clone();
    let m = TrimEdgeMatch::new(Edge::VMin, &face, 0, 0, span, false, 0, [-0.25, 0.25]);
    let r = match_trimmed_neighbors(&candidate, &[m], [0., 0., -1.]).unwrap();
    let report = &r.edges[0];
    assert_eq!(report.requested_order, 0);
    assert!(report.used_auxiliary_jet_strip);
    assert!(report.max_gap_mm < 1e-8 && r.max_protected_edge_gap_mm < 1e-8);
    assert!(report.max_normal_angle_deg.is_none() && report.max_shape_operator_gap.is_none());
    assert_eq!(candidate, immutable);
    assert_eq!(face, saved);
}

fn coincident_rational_knot_face() -> FreeTrimRegion {
    let u = Axis::new(3, vec![0., 0., 0., 0., 4., 4., 10., 10., 10., 10.]).unwrap();
    let v = Axis::new(5, [vec![0.; 6], vec![6.], vec![10.; 6]].concat()).unwrap();
    let nu = u.pole_count();
    let nv = v.pole_count();
    let greville = |a: &Axis, i: usize| {
        a.knots()[i + 1..=i + a.degree()].iter().sum::<f64>() / a.degree() as f64
    };
    let mut poles = Vec::new();
    for j in 0..nv {
        for i in 0..nu {
            let x = greville(&u, i);
            let y = greville(&v, j);
            let z = 0.13 * ((i * 7) % 5) as f64 + 0.05 * ((j * 3) % 7) as f64 + 0.01 * x * y;
            poles.push([x, y, z]);
        }
    }
    let support = Surface::new(u, v, poles, vec![1.; nu * nv]).unwrap();
    let ring = [[4., 2.], [4., 8.], [2., 8.], [2., 2.]];
    let arcs = (0..4)
        .map(|i| {
            UvCurve::new(
                bezier(1, [-2., 4.]),
                vec![ring[i], ring[(i + 1) % 4]],
                if i == 0 { vec![1., 0.8] } else { vec![1.; 2] },
            )
            .unwrap()
        })
        .collect();
    FreeTrimRegion::new(support, arcs, vec![]).unwrap()
}

#[test]
fn rational_trim_coincident_with_c1_knot_uses_actual_retained_g2_side() {
    use witness_x::boundary::{TrimMatchError, TrimStripIssue};
    use witness_x::differential::{compare_ordered, NormalAlignment};
    use witness_x::refine::restrict_surface;
    let face = coincident_rational_knot_face();
    let saved = face.clone();
    let span = [-1.8, 3.8];
    let offset = [-0.25, 0.1];
    assert!(trim_edge_strip(&face, 0, 0, span, offset).is_err());
    let strip = trim_edge_jet_strip(&face, 0, 0, span, offset, 2).unwrap();
    let retained = restrict_surface(face.surface(), [[0., 4.], [0., 10.]]).unwrap();
    let opposite = restrict_surface(face.surface(), [[4., 10.], [0., 10.]]).unwrap();
    assert!(strip.axes().0.pole_count() > strip.axes().0.degree() + 1);
    let mut max_side_difference = 0.0_f64;
    for i in 0..=64 {
        let t = span[0] + (span[1] - span[0]) * i as f64 / 64.;
        let c = face.loops()[0][0].jet(t).unwrap();
        let a = retained.jet_ordered(c[0][0], c[0][1], 2).unwrap();
        let b = opposite.jet_ordered(c[0][0], c[0][1], 2).unwrap();
        let x = strip.jet_ordered(t, 0., 2).unwrap();
        near(x[0][0], a[0][0], 1e-8);
        near(
            x[0][1],
            std::array::from_fn(|j| a[1][0][j] * offset[0] + a[0][1][j] * offset[1]),
            1e-7,
        );
        near(
            x[0][2],
            std::array::from_fn(|j| {
                a[2][0][j] * offset[0].powi(2)
                    + 2. * a[1][1][j] * offset[0] * offset[1]
                    + a[0][2][j] * offset[1].powi(2)
            }),
            1e-7,
        );
        max_side_difference = max_side_difference.max((a[2][0][2] - b[2][0][2]).abs());
    }
    assert!(max_side_difference > 1e-3);
    // Exact homogeneous reflection of the retained Taylor polynomial
    // across its trim. This is not the opposite original support cell.
    let nu = strip.axes().0.pole_count();
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    for j in 0..3 {
        for i in 0..nu {
            let h = |k: usize| {
                let w = strip.weights()[k * nu + i];
                let p = strip.poles()[k * nu + i];
                [p[0] * w, p[1] * w, p[2] * w, w]
            };
            let [a, b, c] = [h(0), h(1), h(2)];
            let r: [f64; 4] = std::array::from_fn(|d| match j {
                0 => a[d],
                1 => 2. * a[d] - b[d],
                _ => 4. * a[d] - 4. * b[d] + c[d],
            });
            assert!(r[3] > 0.);
            poles.push([r[0] / r[3], r[1] / r[3], r[2] / r[3]]);
            weights.push(r[3]);
        }
    }
    let mut candidate = Surface::new(
        strip.axes().0.clone(),
        strip.axes().1.clone(),
        poles,
        weights,
    )
    .unwrap();
    while candidate.axes().1.degree() < 5 {
        candidate = elevate_degree(&candidate, Direction::V).unwrap();
    }
    let mut poles = candidate.poles().to_vec();
    poles[nu + 2][2] += 0.002;
    candidate = Surface::new(
        candidate.axes().0.clone(),
        candidate.axes().1.clone(),
        poles,
        candidate.weights().to_vec(),
    )
    .unwrap();
    let immutable = candidate.clone();
    let m = TrimEdgeMatch::new(Edge::VMin, &face, 0, 0, span, false, 2, offset);
    let matched = match_trimmed_neighbors(&candidate, &[m], [0., 0., -1.]).unwrap();
    assert!(matched.edges[0].used_auxiliary_jet_strip);
    assert!(matched.edges[0].max_gap_mm < 1e-8);
    assert!(matched.edges[0].max_shape_operator_gap.unwrap() < 1e-7);
    let mut max_opposite = 0.0_f64;
    for i in 0..=64 {
        let t = span[0] + (span[1] - span[0]) * i as f64 / 64.;
        let p = face.loops()[0][0].jet(t).unwrap()[0];
        let a = matched.patch.surface.jet_ordered(t, 0., 2).unwrap();
        let b = retained.jet_ordered(p[0], p[1], 2).unwrap();
        let c = opposite.jet_ordered(p[0], p[1], 2).unwrap();
        let q = compare_ordered(&a, &b, NormalAlignment::Opposite, 2).unwrap();
        assert!(q.position_gap_mm < 1e-8 && q.shape_operator_gap.unwrap() < 1e-7);
        let q = compare_ordered(&a, &c, NormalAlignment::Opposite, 2).unwrap();
        max_opposite = max_opposite.max(q.shape_operator_gap.unwrap());
    }
    assert!(max_opposite > 1e-3);
    let outside = TrimEdgeMatch::new(Edge::VMin, &face, 0, 0, span, false, 2, [0.25, -0.1]);
    assert!(matches!(
        match_trimmed_neighbors(&candidate, &[outside], [0., 0., -1.]),
        Err(TrimMatchError::Unsupported(TrimStripIssue::TransverseSide))
    ));
    let edited = matched
        .patch
        .surface
        .poles()
        .iter()
        .zip(candidate.poles())
        .map(|(a, b)| (a[2] - b[2]).abs())
        .fold(0., f64::max);
    assert!(edited > 1e-4);
    assert_eq!(candidate, immutable);
    assert_eq!(face, saved);
    println!("RETAINED-KNOT-G2 original_side_difference={max_side_difference:.12e} opposite_shape_gap={max_opposite:.12e} movement_mm={edited:.12e} retained_gap={:.12e}",matched.edges[0].max_gap_mm);
}
