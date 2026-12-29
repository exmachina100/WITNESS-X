use witness_x::{
    boundary::{bridge_opposite_vertical_neighbors, EdgeMatch},
    network::Edge,
    nurbs::{Axis, Surface},
};
fn axis(p: usize, [a, b]: [f64; 2]) -> Axis {
    Axis::new(p, [vec![a; p + 1], vec![b; p + 1]].concat()).unwrap()
}
fn near(a: [f64; 3], b: [f64; 3]) {
    assert!(
        a.into_iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-8),
        "{a:?} {b:?}"
    );
}
fn fixture() -> (Surface, Surface, Surface) {
    let point = |along: f64, across: f64, z: f64| {
        [
            2. + 3. * along - 4. * across,
            7. + 4. * along + 3. * across,
            z,
        ]
    };
    // Original two selected boundary curves and synthetic U side rails.
    let seed = Surface::new(
        axis(1, [5., 11.]),
        axis(1, [-2., 2.]),
        vec![
            point(0., 0., 0.),
            point(1., 0., 0.),
            point(0., 1., 0.),
            point(1., 1., 0.),
        ],
        vec![1.; 4],
    )
    .unwrap();
    // Lower source: along U, quadratic vertical parameter, selected
    // native U interval [-5,1] from wider [-5,7] source.
    let lower = Surface::new(
        axis(1, [-5., 7.]),
        axis(2, [10., 14.]),
        [-2., -1.5, 0.]
            .into_iter()
            .flat_map(|z| [point(0., 0., z), point(2., 0., z)])
            .collect(),
        vec![1.; 6],
    )
    .unwrap();
    // Upper source uses UMin instead, V is along and reversed.
    let upper = Surface::new(
        axis(2, [2., 6.]),
        axis(1, [-3., 3.]),
        [1., 0.]
            .into_iter()
            .flat_map(|a| [0., -0.5, -2.].into_iter().map(move |z| point(a, 1., z)))
            .collect(),
        vec![1.; 6],
    )
    .unwrap();
    (seed, lower, upper)
}

#[test]
fn direct_vertical_bridge_preserves_partial_reversed_edges_and_mixed_continuity() {
    let (seed, a, b) = fixture();
    let immutable = [seed.clone(), a.clone(), b.clone()];
    for [left, right] in [[1, 1], [1, 2], [2, 1], [2, 2]] {
        let mut m0 = EdgeMatch::new(Edge::VMin, &a, Edge::VMax, [-5., 1.], false, left);
        let mut m1 = EdgeMatch::new(Edge::VMax, &b, Edge::UMin, [-3., 3.], true, right);
        m0.widths = [2., 4.];
        m0.map.scale = 1.5;
        m1.widths = [3., 2.];
        m1.map.scale = 0.5;
        // Reverse request order; reports retain request ordering.
        let r = bridge_opposite_vertical_neighbors(&seed, &[m1, m0], [0., 0., 1.]).unwrap();
        let patch = &r.patch.surface;
        assert_eq!(patch.axes().0, seed.axes().0);
        assert_eq!(patch.axes().1.domain(), seed.axes().1.domain());
        assert_eq!(
            patch.axes().1.degree(),
            if left == 2 || right == 2 { 5 } else { 3 }
        );
        assert_eq!(r.edges[0].requested_order, right);
        assert_eq!(r.edges[1].requested_order, left);
        assert_eq!(r.regularity.zero_projected_normal_on_v_edges, [true, true]);
        assert!(r.regularity.spatial_normal_lower_bound > 0.);
        for e in &r.edges {
            assert!(e.max_gap_mm <= 1e-8 && e.max_normal_angle_deg.unwrap() <= 0.1);
            assert_eq!(e.max_shape_operator_gap.is_some(), e.requested_order == 2);
            if let Some(c) = e.max_shape_operator_gap {
                assert!(c < 1e-7);
            }
        }
        for i in 0..=8 {
            let f = i as f64 / 8.;
            let u = 5. + 6. * f;
            for (m, source, uv, v, sign, scale) in [
                (m0, &a, [-5. + 6. * f, 14.], -2., 1., 0.75),
                (m1, &b, [2., 3. - 6. * f], 2., -1., 0.75),
            ] {
                let actual = patch.jet_ordered(u, v, m.order).unwrap();
                let own = seed.jet_ordered(u, v, 0).unwrap();
                let orig = source.jet_ordered(uv[0], uv[1], m.order).unwrap();
                near(actual[0][0], own[0][0]);
                near(actual[0][0], orig[0][0]);
                // Native derivative conversion: both selected source cross
                // extents and output extent are 4. Candidate inward sign
                // and source outward signs determine the first derivative.
                let source_first = if m.neighbor_edge == Edge::VMax {
                    orig[0][1]
                } else {
                    orig[1][0].map(|x| -x)
                };
                near(actual[0][1], source_first.map(|x| x * scale * sign));
                if m.order == 2 {
                    let source_second = if m.neighbor_edge == Edge::VMax {
                        orig[0][2]
                    } else {
                        orig[2][0]
                    };
                    near(actual[0][2], source_second.map(|x| x * scale * scale));
                }
            }
        }
    }
    assert_eq!([seed, a, b], immutable);
}

#[test]
fn direct_bridge_refuses_incompatible_maps_and_nonvertical_source() {
    let (seed, a, b) = fixture();
    let m0 = EdgeMatch::new(Edge::VMin, &a, Edge::VMax, [-5., 1.], false, 2);
    let m1 = EdgeMatch::new(Edge::VMax, &b, Edge::UMin, [-3., 3.], true, 1);
    let mut bad = m0;
    bad.shear = [0.1, 0.1];
    assert!(bridge_opposite_vertical_neighbors(&seed, &[bad, m1], [0., 0., 1.]).is_err());
    bad = m0;
    bad.map.acceleration = 0.1;
    assert!(bridge_opposite_vertical_neighbors(&seed, &[bad, m1], [0., 0., 1.]).is_err());
    let mut p = a.poles().to_vec();
    p[0][1] += 0.1;
    let nonvertical = Surface::new(
        a.axes().0.clone(),
        a.axes().1.clone(),
        p,
        a.weights().to_vec(),
    )
    .unwrap();
    bad = EdgeMatch {
        neighbor: &nonvertical,
        ..m0
    };
    assert!(bridge_opposite_vertical_neighbors(&seed, &[bad, m1], [0., 0., 1.]).is_err());
}
