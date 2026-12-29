use witness_x::{
    boundary::{
        fill_n_sided, match_corner_fan_mixed_neighbors, FanEdgeMatch, FanTrimEdgeMatch, NSidedFill,
    },
    network::Edge,
    nurbs::{Axis, IsoCurve, Surface},
    trim::{FreeTrimRegion, UvCurve},
};
fn axis(p: usize, [a, b]: [f64; 2]) -> Axis {
    Axis::new(p, [vec![a; p + 1], vec![b; p + 1]].concat()).unwrap()
}
fn graph(x: f64, y: f64, curved: bool) -> [f64; 3] {
    [x, y, if curved { (x * x + y * y) / 64. } else { 0. }]
}
fn fixture(curved: bool, knots: bool) -> (NSidedFill, FreeTrimRegion, Surface) {
    let v = [[2., 2.], [8., 8.], [2., 8.]];
    let edges: Vec<_> = (0..3)
        .map(|i| {
            let [a, b] = [v[i], v[(i + 1) % 3]];
            let p = graph(a[0], a[1], curved);
            let q = graph(b[0], b[1], curved);
            let mid = graph((a[0] + b[0]) * 0.5, (a[1] + b[1]) * 0.5, curved);
            IsoCurve::new(
                axis(2, [0., 1.]),
                vec![p, [mid[0], mid[1], 2. * mid[2] - (p[2] + q[2]) * 0.5], q],
                vec![1.; 3],
            )
            .unwrap()
        })
        .collect();
    let fill = fill_n_sided(&edges, [0., 0., 1.]).unwrap();
    let support = if knots {
        assert!(!curved);
        let a = Axis::new(1, vec![0., 0., 5., 16., 16.]).unwrap();
        let p = [0., 5., 16.]
            .into_iter()
            .flat_map(|y| [0., 5., 16.].into_iter().map(move |x| [x, y, 0.]))
            .collect();
        Surface::new(a.clone(), a, p, vec![1.; 9]).unwrap()
    } else {
        let a = axis(2, [0., 16.]);
        let p = (0..3)
            .flat_map(|j| {
                (0..3).map(move |i| {
                    [
                        8. * i as f64,
                        8. * j as f64,
                        if curved {
                            4. * (usize::from(i == 2) + usize::from(j == 2)) as f64
                        } else {
                            0.
                        },
                    ]
                })
            })
            .collect();
        Surface::new(a.clone(), a, p, vec![1.; 9]).unwrap()
    };
    // Neighbor occupies exterior of first original edge. The trim is
    // diagonal in native UV, both halves of one native pcurve.
    let vertices = [[2., 2.], [8., 8.], [8., 2.]];
    let outer = (0..3)
        .map(|i| {
            UvCurve::new(
                axis(1, [-2., 4.]),
                vec![vertices[i], vertices[(i + 1) % 3]],
                vec![1.; 2],
            )
            .unwrap()
        })
        .collect();
    let trim = FreeTrimRegion::new(support, outer, vec![]).unwrap();
    let a = edges[1].axis().clone();
    let mut p = edges[1].poles().to_vec();
    p.extend(edges[1].poles().iter().map(|p| [p[0], p[1] + 2., p[2]]));
    let grid = Surface::new(a, axis(1, [0., 1.]), p, vec![1.; 6]).unwrap();
    (fill, trim, grid)
}
#[test]
fn joint_fan_matches_true_trim_halves_and_native_neighbor() {
    for (curved, knots, order) in [(true, false, 1), (false, true, 2), (false, true, 0)] {
        let (fill, face, grid) = fixture(curved, knots);
        let original = [face.clone()];
        let saved = fill.clone();
        let mut trim = FanTrimEdgeMatch::from_single_neighbor(
            0,
            &face,
            0,
            0,
            [-2., 4.],
            false,
            order,
            [0.25, -0.25],
        )
        .unwrap();
        for h in &mut trim.halves {
            h.map.scale = 6.;
            h.shear = [0.5, 0.];
        }
        let native =
            FanEdgeMatch::from_single_neighbor(1, &grid, Edge::VMin, [0., 1.], false, 0).unwrap();
        let r = match_corner_fan_mixed_neighbors(&fill, &[native], &[trim], &[0; 3], [0., 0., 1.])
            .unwrap_or_else(|e| panic!("curved={curved}, knots={knots}, order={order}: {e:?}"));
        assert_eq!(r.patches.len(), 3);
        assert_eq!(r.native_edges.len(), 1);
        assert_eq!(r.trimmed_edges.len(), 1);
        assert_eq!(r.trimmed_edges[0].requested_order, order);
        assert_eq!(r.trimmed_edges[0].halves[0].neighbor_span, [-2., 1.]);
        assert_eq!(r.trimmed_edges[0].halves[1].neighbor_span, [1., 4.]);
        assert!(!r.trimmed_edges[0].halves[0].reverse && r.trimmed_edges[0].halves[1].reverse);
        for h in &r.trimmed_edges[0].halves {
            assert_eq!(h.used_auxiliary_jet_strip, knots);
            println!("trim fan order={order} aux={} source_span={:?} gap_mm={:.12e} angle_deg={:?} shape_gap={:?}",h.used_auxiliary_jet_strip,h.neighbor_span,h.max_gap_mm,h.max_normal_angle_deg,h.max_shape_operator_gap);
            assert!(h.max_gap_mm < 1e-8);
            assert_eq!(h.max_normal_angle_deg.is_some(), order > 0);
            assert_eq!(h.max_shape_operator_gap.is_some(), order > 1);
            if let Some(angle) = h.max_normal_angle_deg {
                assert!(angle < 0.1);
            }
            if order == 2 {
                assert!(h.max_shape_operator_gap.unwrap() < 1e-7);
            }
        }
        assert!(r
            .spokes
            .iter()
            .all(|s| s.max_gap_mm < 1e-8 && s.max_normal_angle_deg.is_none()));
        assert!(r.max_boundary_gap_mm < 1e-8 && r.max_center_gap_mm < 1e-8);
        assert_eq!(fill, saved);
        assert_eq!([face], original);
    }
}
#[test]
fn fan_trim_rejects_outward_source_offset_and_duplicate_edge() {
    let (fill, face, grid) = fixture(false, false);
    let wrong =
        FanTrimEdgeMatch::from_single_neighbor(0, &face, 0, 0, [-2., 4.], false, 1, [-0.25, 0.25])
            .unwrap();
    assert!(match_corner_fan_mixed_neighbors(&fill, &[], &[wrong], &[1; 3], [0., 0., 1.]).is_err());
    let m =
        FanTrimEdgeMatch::from_single_neighbor(0, &face, 0, 0, [-2., 4.], false, 1, [0.25, -0.25])
            .unwrap();
    let duplicate =
        FanEdgeMatch::from_single_neighbor(0, &grid, Edge::VMin, [0., 1.], false, 0).unwrap();
    assert!(
        match_corner_fan_mixed_neighbors(&fill, &[duplicate], &[m], &[1; 3], [0., 0., 1.]).is_err()
    );
}

fn target_half_trim(s: &Surface, edge: Edge, reverse: bool, delta: f64) -> FreeTrimRegion {
    let (u, v) = s.axes();
    let (nu, nv) = (u.pole_count(), v.pole_count());
    let along_u = edge == Edge::VMin;
    let (along_n, across_degree) = if along_u {
        (nu, v.degree())
    } else {
        (nv, u.degree())
    };
    let mut p = vec![];
    for r in [-1., 1.] {
        for i in 0..along_n {
            let i = if reverse { along_n - 1 - i } else { i };
            let (a, b) = if along_u {
                (i, nu + i)
            } else {
                (i * nu, i * nu + 1)
            };
            let a = s.poles()[a];
            let b = s.poles()[b];
            // Exact linear-in-cross continuation of the target's
            // boundary tangent field. Trim r=0 is interior to support.
            p.push(std::array::from_fn(|k| {
                a[k] - r * delta * across_degree as f64 * (b[k] - a[k])
            }));
        }
    }
    let source = Surface::new(
        axis(along_n - 1, [-2., 4.]),
        axis(1, [-1., 1.]),
        p,
        vec![1.; along_n * 2],
    )
    .unwrap();
    let vertices = [[-2., 0.], [4., 0.], [4., 1.], [-2., 1.]];
    let outer = (0..4)
        .map(|i| {
            UvCurve::new(
                axis(1, [-2., 4.]),
                vec![vertices[i], vertices[(i + 1) % 4]],
                vec![1.; 2],
            )
            .unwrap()
        })
        .collect();
    FreeTrimRegion::new(source, outer, vec![]).unwrap()
}

#[test]
fn compatible_nonplanar_trim_halves_preserve_joint_g1_spokes() {
    use witness_x::boundary::{smooth_corner_fan, TrimEdgeMatch};
    let (fill, _, _) = fixture(true, false);
    let target = smooth_corner_fan(&fill, 1, [0., 0., 1.]).unwrap();
    let delta = 0.125;
    let a = target_half_trim(&target.patches[0].surface, Edge::VMin, false, delta);
    let b = target_half_trim(&target.patches[1].surface, Edge::UMin, true, delta);
    let saved = [a.clone(), b.clone()];
    let mut first = TrimEdgeMatch::new(Edge::VMin, &a, 0, 0, [-2., 4.], false, 1, [0., 1.]);
    let mut second = TrimEdgeMatch::new(Edge::UMin, &b, 0, 0, [-2., 4.], true, 1, [0., 1.]);
    first.map.scale = 1. / delta;
    second.map.scale = 1. / delta;
    let m = FanTrimEdgeMatch {
        boundary_index: 0,
        halves: [first, second],
    };
    let r = match_corner_fan_mixed_neighbors(&fill, &[], &[m], &[1; 3], [0., 0., 1.]).unwrap();
    assert_eq!([a, b], saved);
    for h in &r.trimmed_edges[0].halves {
        assert!(!h.used_auxiliary_jet_strip);
        assert!(h.max_gap_mm < 1e-8 && h.max_normal_angle_deg.unwrap() < 0.1);
        println!(
            "nonplanar joint G1 half: gap_mm={:.12e}, angle_deg={:.12e}",
            h.max_gap_mm,
            h.max_normal_angle_deg.unwrap()
        );
    }
    assert!(r.spokes.iter().all(|s| s.requested_order == 1
        && s.max_gap_mm < 1e-8
        && s.max_normal_angle_deg.unwrap() < 0.1));
}
