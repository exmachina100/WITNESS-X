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
