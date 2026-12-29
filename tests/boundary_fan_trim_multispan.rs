use witness_x::{
    boundary::{
        fill_n_sided, match_corner_fan_mixed_neighbors, FanEdgeMatch, FanTrimEdgeMatch,
        FanTrimMatchError, NSidedFill, TrimMatchError, TrimStripIssue,
    },
    differential::{compare_ordered, NormalAlignment},
    network::Edge,
    nurbs::{Axis, IsoCurve, Surface},
    refine::{restrict_surface, Direction},
    trim::{FreeTrimRegion, UvCurve},
};
fn bezier(p: usize, [a, b]: [f64; 2]) -> Axis {
    Axis::new(p, [vec![a; p + 1], vec![b; p + 1]].concat()).unwrap()
}
fn fixture(multiplicity: usize) -> (NSidedFill, FreeTrimRegion, Surface) {
    let mut knots = vec![0.; 4];
    knots.extend(vec![3.; multiplicity]);
    knots.extend(vec![7.; multiplicity]);
    knots.extend([10.; 4]);
    let u = Axis::new(3, knots).unwrap();
    let n = u.pole_count();
    let mut poles = Vec::new();
    for y in [0., 4.] {
        for i in 0..n {
            let x = u.knots()[i + 1..=i + 3].iter().sum::<f64>() / 3.;
            poles.push([x, y, 0.3 + 0.11 * (i as f64 * 1.27).cos()]);
        }
    }
    let source = Surface::new(u, bezier(1, [0., 4.]), poles, vec![1.; 2 * n]).unwrap();
    let edge_support = restrict_surface(&source, [[2., 8.], [0., 4.]]).unwrap();
    let edge0 = edge_support.iso_curve(Direction::U, 2.).unwrap();
    let [lo, hi] = edge0.axis().domain();
    let top_axis = Axis::new(
        edge0.axis().degree(),
        edge0
            .axis()
            .knots()
            .iter()
            .rev()
            .map(|t| lo + (hi - t))
            .collect(),
    )
    .unwrap();
    let a = edge0.poles()[0];
    let b = *edge0.poles().last().unwrap();
    let mut c = b;
    let mut d = a;
    c[1] = 8.;
    d[1] = 8.;
    let edge1 = IsoCurve::new(bezier(1, [0., 1.]), vec![b, c], vec![1.; 2]).unwrap();
    let mut tp = edge0.poles().to_vec();
    tp.reverse();
    for p in &mut tp {
        p[1] = 8.;
    }
    let mut tw = edge0.weights().to_vec();
    tw.reverse();
    let edge2 = IsoCurve::new(top_axis, tp, tw).unwrap();
    let edge3 = IsoCurve::new(bezier(1, [0., 1.]), vec![d, a], vec![1.; 2]).unwrap();
    let fill = fill_n_sided(&[edge0, edge1, edge2, edge3.clone()], [0., 0., 1.]).unwrap();
    let ring = [[1., 2.], [9., 2.], [9., 0.5], [1., 0.5]];
    let arcs = (0..4)
        .map(|i| {
            UvCurve::new(
                bezier(1, [0., 8.]),
                vec![ring[i], ring[(i + 1) % 4]],
                vec![1.; 2],
            )
            .unwrap()
        })
        .collect();
    let face = FreeTrimRegion::new(source, arcs, vec![]).unwrap();
    let mut p = edge3.poles().to_vec();
    p.extend(edge3.poles().iter().map(|p| [p[0] - 1., p[1], p[2]]));
    let native = Surface::new(edge3.axis().clone(), bezier(1, [0., 1.]), p, vec![1.; 4]).unwrap();
    (fill, face, native)
}
fn matches<'a>(
    face: &'a FreeTrimRegion,
    grid: &'a Surface,
    order: usize,
) -> (FanTrimEdgeMatch<'a>, FanEdgeMatch<'a>) {
    let mut trim =
        FanTrimEdgeMatch::from_single_neighbor(0, face, 0, 0, [1., 7.], false, order, [0., -0.25])
            .unwrap();
    for h in &mut trim.halves {
        h.map.scale = 12.;
    }
    let native =
        FanEdgeMatch::from_single_neighbor(3, grid, Edge::VMin, [0., 1.], false, 0).unwrap();
    (trim, native)
}
#[test]
fn actual_two_multispan_trim_halves_joint_g1_and_g2() {
    for order in [1, 2] {
        let (fill, face, grid) = fixture(1);
        let immutable = (fill.clone(), face.clone(), grid.clone());
        let (trim, native) = matches(&face, &grid, order);
        let solved =
            match_corner_fan_mixed_neighbors(&fill, &[native], &[trim], &[0; 4], [0., 0., 1.])
                .unwrap_or_else(|e| panic!("order={order}, {e:?}"));
        assert_eq!((fill.clone(), face.clone(), grid.clone()), immutable);
        assert_eq!(solved.native_edges.len(), 1);
        assert_eq!(solved.trimmed_edges[0].requested_order, order);
        assert!(
            solved.max_boundary_gap_mm < 1e-8
                && solved.max_center_gap_mm < 1e-8
                && solved.max_neighbor_pole_gap_mm < 1e-8
        );
        for (h, rep) in solved.trimmed_edges[0].halves.iter().enumerate() {
            assert_eq!(rep.requested_order, order);
            assert!(!rep.used_auxiliary_jet_strip);
            assert!(rep.stations > 33);
            let s = &solved.patches[h].surface;
            let axis = if h == 0 { s.axes().0 } else { s.axes().1 };
            assert!(axis.knots().windows(2).filter(|w| w[0] < w[1]).count() > 1);
            let [lo, hi] = axis.domain();
            for f in [0., 0.137, 1. / 3., 0.493, 2. / 3., 0.817, 1.] {
                let t = lo + (hi - lo) * f;
                let uv = if h == 0 {
                    [t, s.axes().1.domain()[0]]
                } else {
                    [s.axes().0.domain()[0], t]
                };
                let source_t = if h == 0 { 1. + 3. * f } else { 7. - 3. * f };
                let p = face.loops()[0][0].jet(source_t).unwrap()[0];
                let a = s.jet_ordered(uv[0], uv[1], order).unwrap();
                let b = face.surface().jet_ordered(p[0], p[1], order).unwrap();
                let q = compare_ordered(&a, &b, NormalAlignment::Same, order).unwrap();
                assert!(
                    q.position_gap_mm < 1e-8
                        && q.normal_angle_deg.unwrap() < 0.1
                        && q.shape_operator_gap.is_none_or(|x| x < 1e-7),
                    "{q:?}"
                );
            }
        }
        println!(
            "FAN-MULTISPAN G{order} reports={:?}",
            solved.trimmed_edges[0].halves
        );
    }
}
#[test]
fn refuses_g2_when_true_native_source_only_c1() {
    let (fill, face, grid) = fixture(2);
    let (trim, native) = matches(&face, &grid, 2);
    let e = match_corner_fan_mixed_neighbors(&fill, &[native], &[trim], &[0; 4], [0., 0., 1.])
        .unwrap_err();
    assert!(
        matches!(
            e,
            FanTrimMatchError::Trim {
                cause: TrimMatchError::Unsupported(TrimStripIssue::KnotContinuity { .. }),
                ..
            }
        ),
        "{e:?}"
    );
    println!("C1 source G2 refusal: {e:?}");
}

/// Extend the homogeneous transverse line of an initial rational fan half
/// exactly across its boundary. The trim lies at an interior V=0 location
/// on the extended native support; the retained side is V<0.
fn rational_neighbor_from_half(s: &Surface, edge: Edge) -> FreeTrimRegion {
    let (u, v) = s.axes();
    let (along, transverse) = if edge == Edge::VMin { (u, v) } else { (v, u) };
    assert_eq!(transverse.degree(), 1);
    assert_eq!(transverse.pole_count(), 2);
    let n = along.pole_count();
    let nu = u.pole_count();
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    for f in [-0.75, 0.25] {
        for i in 0..n {
            let (a, b) = if edge == Edge::VMin {
                (i, i + nu)
            } else {
                (i * nu, i * nu + 1)
            };
            let wa = s.weights()[a];
            let wb = s.weights()[b];
            let w = (1. - f) * wa + f * wb;
            let h = std::array::from_fn(|d| {
                ((1. - f) * s.poles()[a][d] * wa + f * s.poles()[b][d] * wb) / w
            });
            assert!(w > 0.);
            poles.push(h);
            weights.push(w);
        }
    }
    let support = Surface::new(along.clone(), bezier(1, [-0.75, 0.25]), poles, weights).unwrap();
    let [a, b] = along.domain();
    let ring = [[a, 0.], [b, 0.], [b, -0.5], [a, -0.5]];
    let arcs = (0..4)
        .map(|i| {
            UvCurve::new(
                bezier(1, [0., 1.]),
                vec![ring[i], ring[(i + 1) % 4]],
                vec![1.; 2],
            )
            .unwrap()
        })
        .collect();
    FreeTrimRegion::new(support, arcs, vec![]).unwrap()
}
fn rational_fan_fixture() -> (NSidedFill, Vec<FreeTrimRegion>) {
    let axis = Axis::new(3, vec![0., 0., 0., 0., 1., 3., 4., 4., 4., 4.]).unwrap();
    let weights = vec![1., 0.9, 1.1, 1.1, 0.9, 1.];
    let xs: Vec<_> = (0..axis.pole_count())
        .map(|i| axis.knots()[i + 1..=i + 3].iter().sum::<f64>() / 3. * 2.)
        .collect();
    let bottom = IsoCurve::new(
        axis.clone(),
        xs.iter().map(|&x| [x, 0., 0.]).collect(),
        weights.clone(),
    )
    .unwrap();
    let right = IsoCurve::new(
        bezier(1, [0., 4.]),
        vec![[8., 0., 0.], [8., 8., 0.]],
        vec![1.; 2],
    )
    .unwrap();
    let top = IsoCurve::new(
        axis,
        xs.iter().rev().map(|&x| [x, 8., 0.]).collect(),
        weights,
    )
    .unwrap();
    let left = IsoCurve::new(
        bezier(1, [0., 4.]),
        vec![[0., 8., 0.], [0., 0., 0.]],
        vec![1.; 2],
    )
    .unwrap();
    let mut fill = fill_n_sided(&[bottom, right, top, left], [0., 0., 1.]).unwrap();
    let neighbors = [
        (0, Edge::VMin),
        (1, Edge::UMin),
        (2, Edge::VMin),
        (3, Edge::UMin),
    ]
    .into_iter()
    .map(|(p, e)| rational_neighbor_from_half(&fill.patches[p].surface, e))
    .collect::<Vec<_>>();
    assert!(neighbors
        .iter()
        .all(|f| f.surface().weights().iter().any(|&w| (w - 1.).abs() > 1e-5)));
    // Elevate exact native seeds and introduce only interior defects:
    // every input perimeter, spoke endpoint and center stays unchanged.
    for (i, patch) in fill.patches.iter_mut().enumerate() {
        let mut s = patch.surface.clone();
        for d in [Direction::U, Direction::V] {
            while (if d == Direction::U {
                s.axes().0
            } else {
                s.axes().1
            })
            .degree()
                < 5
            {
                s = witness_x::refine::elevate_degree(&s, d).unwrap();
            }
        }
        let nu = s.axes().0.pole_count();
        let mut p = s.poles().to_vec();
        p[nu + 1][2] = 0.08 + 0.01 * i as f64;
        patch.surface = Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            p,
            s.weights().to_vec(),
        )
        .unwrap();
    }
    (fill, neighbors)
}
#[test]
fn joint_rational_multispan_trim_g1_g2_preserves_denominator_and_sources() {
    use witness_x::boundary::TrimEdgeMatch;
    let (fill, neighbors) = rational_fan_fixture();
    let immutable = (fill.clone(), neighbors.clone());
    let selected = [0, 2].map(|i| {
        let order = if i == 0 { 1 } else { 2 };
        let halves = std::array::from_fn(|h| {
            let mut m = TrimEdgeMatch::new(
                if h == 0 { Edge::VMin } else { Edge::UMin },
                &neighbors[i + h],
                0,
                0,
                [0., 1.],
                false,
                order,
                [0., -0.25],
            );
            m.map.scale = 4.;
            m
        });
        FanTrimEdgeMatch {
            boundary_index: i,
            halves,
        }
    });
    let solved =
        match_corner_fan_mixed_neighbors(&fill, &[], &selected, &[0; 4], [0., 0., 1.]).unwrap();
    assert_eq!((fill.clone(), neighbors.clone()), immutable);
    assert_eq!(solved.trimmed_edges.len(), 2);
    assert_eq!(solved.trimmed_edges[0].requested_order, 1);
    assert_eq!(solved.trimmed_edges[1].requested_order, 2);
    let mut max_gap = 0.0_f64;
    let mut max_angle = 0.0_f64;
    let mut max_shape = 0.0_f64;
    for (edge, report) in selected.iter().zip(&solved.trimmed_edges) {
        for h in 0..2 {
            let m = edge.halves[h];
            let s = &solved.patches[edge.boundary_index + h].surface;
            assert!(s.weights().iter().any(|&w| (w - 1.).abs() > 1e-5));
            assert!(report.halves[h].stations > 33);
            let (u, v) = s.axes();
            for k in 0..=64 {
                let f = k as f64 / 64.;
                let uv = if h == 0 {
                    [
                        u.domain()[0] + (u.domain()[1] - u.domain()[0]) * f,
                        v.domain()[0],
                    ]
                } else {
                    [
                        u.domain()[0],
                        v.domain()[0] + (v.domain()[1] - v.domain()[0]) * f,
                    ]
                };
                let src = m.neighbor.loops()[0][0].jet(f).unwrap()[0];
                let a = s.jet_ordered(uv[0], uv[1], m.order).unwrap();
                let b = m
                    .neighbor
                    .surface()
                    .jet_ordered(src[0], src[1], m.order)
                    .unwrap();
                // Reversed transverse orientation on the actual retained side:
                // compare_ordered requires selecting orientation from actual jets.
                let cross = |a: [f64; 3], b: [f64; 3]| {
                    [
                        a[1] * b[2] - a[2] * b[1],
                        a[2] * b[0] - a[0] * b[2],
                        a[0] * b[1] - a[1] * b[0],
                    ]
                };
                let n1 = cross(a[1][0], a[0][1]);
                let n2 = cross(b[1][0], b[0][1]);
                let align = if n1.into_iter().zip(n2).map(|(x, y)| x * y).sum::<f64>() >= 0. {
                    NormalAlignment::Same
                } else {
                    NormalAlignment::Opposite
                };
                let q = compare_ordered(&a, &b, align, m.order).unwrap();
                max_gap = max_gap.max(q.position_gap_mm);
                max_angle = max_angle.max(q.normal_angle_deg.unwrap());
                max_shape = max_shape.max(q.shape_operator_gap.unwrap_or(0.));
            }
        }
    }
    assert!(max_gap < 1e-8 && max_angle < 1e-7 && max_shape < 1e-7);
    let mut movement = 0.0_f64;
    for (a, b) in fill.patches.iter().zip(&solved.patches) {
        let (u, v) = a.surface.axes();
        let uv = [
            u.domain()[0] + (u.domain()[1] - u.domain()[0]) * 0.2,
            v.domain()[0] + (v.domain()[1] - v.domain()[0]) * 0.2,
        ];
        let x = a.surface.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
        let y = b.surface.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
        movement = movement.max((x[2] - y[2]).abs());
    }
    assert!(movement > 1e-4);
    assert!(
        solved.max_boundary_gap_mm < 1e-8
            && solved.max_center_gap_mm < 1e-8
            && solved.max_neighbor_pole_gap_mm < 1e-8
    );
    println!("RATIONAL-FAN mixed G1/G2 gap={max_gap:.12e} angle={max_angle:.12e} shape={max_shape:.12e} movement={movement:.12e}");
}

#[test]
fn rational_fixed_weight_jet_incompatibility_is_measured_without_edit() {
    use witness_x::boundary::{FanMatchError, TrimEdgeMatch};
    let (fill, neighbors) = rational_fan_fixture();
    let immutable = (fill.clone(), neighbors.clone());
    let halves = std::array::from_fn(|h| {
        let mut m = TrimEdgeMatch::new(
            if h == 0 { Edge::VMin } else { Edge::UMin },
            &neighbors[h],
            0,
            0,
            [0., 1.],
            false,
            2,
            [0., -0.25],
        );
        m.map.scale = if h == 0 { 3. } else { 4. };
        m
    });
    let result = match_corner_fan_mixed_neighbors(
        &fill,
        &[],
        &[FanTrimEdgeMatch {
            boundary_index: 0,
            halves,
        }],
        &[0; 4],
        [0., 0., 1.],
    );
    match result {
        Err(FanTrimMatchError::Fan(FanMatchError::DenominatorConflict {
            seam_index,
            requested_order,
            max_normalized_weight_jet_gap,
            target,
        })) => {
            assert_eq!(seam_index, 4);
            assert_eq!(requested_order, 2);
            assert!(
                max_normalized_weight_jet_gap > target && max_normalized_weight_jet_gap.is_finite()
            );
            println!("RATIONAL-DENOMINATOR-REFUSAL residual={max_normalized_weight_jet_gap:.12e} target={target:.12e}");
        }
        other => panic!("expected measured denominator conflict, got {other:?}"),
    }
    assert_eq!((fill, neighbors), immutable);
}
