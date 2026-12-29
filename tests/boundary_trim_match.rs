use witness_x::{
    boundary::{
        match_mixed_neighbors, match_trimmed_neighbors, trim_edge_strip, EdgeMatch, TrimEdgeMatch,
        TrimMatchError,
    },
    network::Edge,
    nurbs::{Axis, Surface},
    refine::{elevate_degree, restrict_surface, Direction},
    trim::{FreeTrimRegion, UvCurve},
};

fn bezier(p: usize, [lo, hi]: [f64; 2]) -> Axis {
    Axis::new(p, [vec![lo; p + 1], vec![hi; p + 1]].concat()).unwrap()
}

fn support(rational: bool) -> Surface {
    // Native UV coordinates are not normalized and the geometry is nonplanar.
    let u = bezier(2, [2., 8.]);
    let v = bezier(2, [10., 20.]);
    let mut p = vec![];
    let mut w = vec![];
    for j in 0..3 {
        for i in 0..3 {
            p.push([
                2. + 3. * i as f64,
                10. + 5. * j as f64,
                0.25 * (i * j) as f64 + if j == 2 { 0.2 } else { 0. },
            ]);
            w.push(if rational {
                1. + 0.1 * (i * j) as f64
            } else {
                1.
            });
        }
    }
    Surface::new(u, v, p, w).unwrap()
}

fn arc(p: Vec<[f64; 2]>, rational: bool) -> UvCurve {
    let mut w = vec![1.; p.len()];
    if rational {
        w[1] = 0.65;
    }
    UvCurve::new(bezier(p.len() - 1, [-2., 4.]), p, w).unwrap()
}
fn ring(p: &[[f64; 2]]) -> Vec<UvCurve> {
    (0..p.len())
        .map(|i| arc(vec![p[i], p[(i + 1) % p.len()]], false))
        .collect()
}
fn curved_region(rational_support: bool, rational_arc: bool) -> FreeTrimRegion {
    let mut outer = ring(&[[3., 13.], [7., 13.], [7., 18.], [3., 18.]]);
    outer[0] = arc(vec![[3., 13.], [5., 12.], [7., 13.]], rational_arc);
    FreeTrimRegion::new(support(rational_support), outer, vec![]).unwrap()
}
fn near(a: [f64; 3], b: [f64; 3], tol: f64) {
    assert!(
        a.into_iter().zip(b).all(|(x, y)| (x - y).abs() < tol),
        "{a:?} {b:?}"
    );
}

#[test]
fn exact_curved_rational_trim_pullback_matches_native_positions_and_derivatives() {
    // Forty native selections, each checked on a 9x5 independent source grid.
    for rational_support in [false, true] {
        for rational_arc in [false, true] {
            let face = curved_region(rational_support, rational_arc);
            for k in 0..10 {
                let span = [-1.9 + k as f64 * 0.03, 3.9 - k as f64 * 0.02];
                let offset = [0., 0.25 + k as f64 * 0.04];
                let strip = trim_edge_strip(&face, 0, 0, span, offset).unwrap();
                assert_eq!(strip.axes().0.domain(), span);
                assert_eq!(strip.axes().1.domain(), [0., 1.]);
                for i in 0..=8 {
                    let t = if i == 8 {
                        span[1]
                    } else {
                        span[0] + (span[1] - span[0]) * i as f64 / 8.
                    };
                    let g = face.loops()[0][0].jet(t).unwrap();
                    for j in 0..=4 {
                        let s = j as f64 / 4.;
                        let uv = [g[0][0] + s * offset[0], g[0][1] + s * offset[1]];
                        let a = strip.jet_ordered(t, s, 2).unwrap();
                        let b = face.surface().jet_ordered(uv[0], uv[1], 2).unwrap();
                        near(a[0][0], b[0][0], 1e-9);
                        near(
                            a[1][0],
                            std::array::from_fn(|q| g[1][0] * b[1][0][q] + g[1][1] * b[0][1][q]),
                            1e-8,
                        );
                        near(
                            a[0][1],
                            std::array::from_fn(|q| {
                                offset[0] * b[1][0][q] + offset[1] * b[0][1][q]
                            }),
                            1e-8,
                        );
                        near(
                            a[0][2],
                            std::array::from_fn(|q| {
                                offset[0] * offset[0] * b[2][0][q]
                                    + 2. * offset[0] * offset[1] * b[1][1][q]
                                    + offset[1] * offset[1] * b[0][2][q]
                            }),
                            1e-8,
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn mixed_continuities_on_four_hole_trim_edges_preserve_original_boundaries() {
    let source = support(false);
    let outer = ring(&[[2., 10.], [8., 10.], [8., 20.], [2., 20.]]);
    let hole = ring(&[[3., 12.], [7., 12.], [7., 17.], [3., 17.]]);
    let face = FreeTrimRegion::new(source.clone(), outer, vec![hole]).unwrap();
    let mut candidate = restrict_surface(&source, [[3., 7.], [12., 17.]]).unwrap();
    for dir in [Direction::U, Direction::V] {
        while (if dir == Direction::U {
            candidate.axes().0.degree()
        } else {
            candidate.axes().1.degree()
        }) < 5
        {
            candidate = elevate_degree(&candidate, dir).unwrap();
        }
    }
    let mut p = candidate.poles().to_vec();
    let nu = candidate.axes().0.pole_count();
    p[nu + 1][2] += 0.1;
    p[2 * nu + 1][2] -= 0.08;
    candidate = Surface::new(
        candidate.axes().0.clone(),
        candidate.axes().1.clone(),
        p,
        candidate.weights().to_vec(),
    )
    .unwrap();
    let original = candidate.clone();
    let neighbor = face.clone();
    let mut m = [
        TrimEdgeMatch::new(Edge::VMin, &face, 1, 0, [-2., 4.], false, 2, [0., -1.]),
        TrimEdgeMatch::new(Edge::UMax, &face, 1, 1, [-2., 4.], false, 1, [0.8, 0.]),
        TrimEdgeMatch::new(Edge::VMax, &face, 1, 2, [-2., 4.], true, 0, [0., 1.]),
        TrimEdgeMatch::new(Edge::UMin, &face, 1, 3, [-2., 4.], true, 2, [-0.8, 0.]),
    ];
    for (match_, factor) in m.iter_mut().zip([5., 5., 5., 5.]) {
        match_.map.scale = factor;
    }
    let result = match_trimmed_neighbors(&candidate, &m, [0., 0., 1.]).unwrap();
    assert_eq!(candidate, original);
    assert_eq!(face, neighbor);
    assert_eq!(result.edges.len(), 4);
    assert!(result.max_protected_edge_gap_mm <= 1e-8);
    for edge in &result.edges {
        assert!(edge.max_gap_mm <= 1e-8);
        if edge.requested_order > 0 {
            assert!(edge.max_normal_angle_deg.unwrap() <= 0.1);
        }
        if edge.requested_order > 1 {
            assert!(edge.max_shape_operator_gap.unwrap() <= 1e-7);
        }
    }
}

#[test]
fn refusal_for_non_transverse_and_out_of_support_offsets_or_mismatched_candidate() {
    let face = curved_region(false, true);
    assert!(trim_edge_strip(&face, 0, 0, [-2., 4.], [0., 0.]).is_err());
    assert!(trim_edge_strip(&face, 0, 0, [-2., 4.], [0., 100.]).is_err());
    assert!(trim_edge_strip(&face, 0, 0, [-3., 4.], [0., 1.]).is_err());
    let candidate = support(false);
    let m = TrimEdgeMatch::new(Edge::VMin, &face, 0, 0, [-2., 4.], false, 0, [0., 1.]);
    assert!(matches!(
        match_trimmed_neighbors(&candidate, &[m], [0., 0., 1.]),
        Err(TrimMatchError::BoundaryGap { gap_mm, .. }) if gap_mm > 1e-8
    ));
}

#[test]
fn curved_rational_pcurve_g1_g2_matching_preserves_all_boundaries() {
    use witness_x::refine::{reparameterize, UvAffineMap};
    for order in [1, 2] {
        for reverse in [false, true] {
            for rational in [false, true] {
                let face = curved_region(false, rational);
                let span = [-1.75, 3.25];
                // Opposite side of the exact same support. This fixture
                // explicitly constructs an admitted denominator profile.
                let mut candidate = trim_edge_strip(&face, 0, 0, span, [0., -0.6]).unwrap();
                while candidate.axes().1.degree() < 5 {
                    candidate = elevate_degree(&candidate, Direction::V).unwrap();
                }
                let mut p = candidate.poles().to_vec();
                let nu = candidate.axes().0.pole_count();
                p[2 * nu + 2][2] += 0.03;
                p[nu + 2][2] -= 0.025;
                candidate = Surface::new(
                    candidate.axes().0.clone(),
                    candidate.axes().1.clone(),
                    p,
                    candidate.weights().to_vec(),
                )
                .unwrap();
                if reverse {
                    let map = UvAffineMap::new(
                        [span, [0., 1.]],
                        [[5., 12.], [0., 1.]],
                        false,
                        [true, false],
                    )
                    .unwrap();
                    candidate = reparameterize(&candidate, &map).unwrap();
                }
                let direction = if reverse { [0., 0., 1.] } else { [0., 0., -1.] };
                let m =
                    TrimEdgeMatch::new(Edge::VMin, &face, 0, 0, span, reverse, order, [0., 0.6]);
                let r = match_trimmed_neighbors(&candidate, &[m], direction).unwrap_or_else(|e| {
                    panic!("order={order} reverse={reverse} rational={rational}: {e:?}")
                });
                assert!(r.edges[0].max_gap_mm < 1e-8);
                assert!(r.edges[0].max_normal_angle_deg.unwrap() < 0.1);
                assert!(r.max_protected_edge_gap_mm <= 1e-8);
                if order == 2 {
                    assert!(r.edges[0].max_shape_operator_gap.unwrap() < 1e-7);
                }
            }
        }
    }
}

#[test]
fn diagonal_trim_and_regular_grid_edge_share_one_continuity_solve() {
    let src = support(false);
    let region = FreeTrimRegion::new(
        src.clone(),
        ring(&[[3., 12.], [6., 15.], [6., 18.], [3., 18.]]),
        vec![],
    )
    .unwrap();
    let span = [-1., 3.];
    let mut candidate = trim_edge_strip(&region, 0, 0, span, [0.3, -0.3]).unwrap();
    while candidate.axes().1.degree() < 5 {
        candidate = elevate_degree(&candidate, Direction::V).unwrap();
    }
    let neighbor = restrict_surface(&candidate, [span, [0.8, 1.]]).unwrap();
    let mut p = candidate.poles().to_vec();
    let nu = candidate.axes().0.pole_count();
    p[nu + 2][2] += 0.01;
    candidate = Surface::new(
        candidate.axes().0.clone(),
        candidate.axes().1.clone(),
        p,
        candidate.weights().to_vec(),
    )
    .unwrap();
    let trim = TrimEdgeMatch::new(Edge::VMin, &region, 0, 0, span, false, 2, [-0.3, 0.3]);
    // G0 on the top candidate boundary; native neighbor is intentionally
    // the same known boundary. Mixed order and source kinds in one solve.
    let native = EdgeMatch::new(Edge::VMax, &neighbor, Edge::VMax, span, false, 0);
    let r = match_mixed_neighbors(&candidate, &[native], &[trim], [0., 0., -1.]).unwrap();
    assert_eq!(r.native_edges.len(), 1);
    assert_eq!(r.edges.len(), 1);
    assert!(r.edges[0].max_shape_operator_gap.unwrap() < 1e-7);
    assert!(r.native_edges[0].max_gap_mm < 1e-8);
    assert!(r.max_protected_edge_gap_mm < 1e-8);
}
