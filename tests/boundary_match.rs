use witness_x::{
    boundary::{match_boundary_neighbors, EdgeMatch},
    network::Edge,
    nurbs::{Axis, Surface},
};
fn panel(
    x0: f64,
    dx: f64,
    y0: f64,
    dy: f64,
    [udeg, vdeg]: [usize; 2],
    ur: [f64; 2],
    perturb: bool,
) -> Surface {
    let u = Axis::new(
        udeg,
        vec![ur[0]; udeg + 1]
            .into_iter()
            .chain(vec![ur[1]; udeg + 1])
            .collect(),
    )
    .unwrap();
    let v = Axis::new(
        vdeg,
        vec![0.; vdeg + 1]
            .into_iter()
            .chain(vec![1.; vdeg + 1])
            .collect(),
    )
    .unwrap();
    let d = udeg as f64;
    let e = vdeg as f64;
    let mut p = Vec::new();
    for j in 0..=vdeg {
        for i in 0..=udeg {
            let x = x0 + dx * i as f64 / d;
            let y = y0 + dy * j as f64 / e;
            let y2 = y0 * y0
                + 2. * y0 * dy * j as f64 / e
                + dy * dy * (j * (j.saturating_sub(1))) as f64 / (e * (e - 1.));
            let x2 = x0 * x0
                + 2. * x0 * dx * i as f64 / d
                + dx * dx * (i * (i.saturating_sub(1))) as f64 / (d * (d - 1.));
            let bump = if perturb && i > 0 && i < udeg && (j == 1 || j == 2) {
                0.3
            } else {
                0.
            };
            p.push([x, y, 0.1 * y + 0.03 * y2 + 0.01 * x2 + bump]);
        }
    }
    Surface::new(u, v, p, vec![1.; (udeg + 1) * (vdeg + 1)]).unwrap()
}
fn swap(s: Surface) -> Surface {
    let (u, v) = s.axes();
    let nu = u.pole_count();
    let nv = v.pole_count();
    let mut p = Vec::new();
    let mut w = Vec::new();
    for j in 0..nu {
        for i in 0..nv {
            p.push(s.poles()[i * nu + j]);
            w.push(s.weights()[i * nu + j]);
        }
    }
    Surface::new(v.clone(), u.clone(), p, w).unwrap()
}
fn near(a: [f64; 3], b: [f64; 3]) {
    assert!(
        a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-8),
        "{a:?} {b:?}"
    );
}

#[test]
fn forty_partial_edge_matches_support_mixed_degrees_reverse_and_uv_orientation() {
    for order in [1, 2] {
        for i in 0..20 {
            let shift = i as f64 * 0.05;
            let reverse = i % 2 == 1;
            let rotated = i % 3 == 0;
            let a = panel(2. + shift, 4., 0., 1., [3, 5], [0., 1.], true);
            let b = if reverse {
                panel(10., -10., -1., 1., [2, 2], [0., 10.], false)
            } else {
                panel(0., 10., -1., 1., [2, 2], [0., 10.], false)
            };
            let range = if reverse {
                [4. - shift, 8. - shift]
            } else {
                [2. + shift, 6. + shift]
            };
            let (a, b, ea, eb) = if rotated {
                (swap(a), swap(b), Edge::UMin, Edge::UMax)
            } else {
                (a, b, Edge::VMin, Edge::VMax)
            };
            let olda = a.clone();
            let oldb = b.clone();
            let m = EdgeMatch::new(ea, &b, eb, range, reverse, order);
            let direction = if rotated { [0., 0., -1.] } else { [0., 0., 1.] };
            let result = match_boundary_neighbors(&a, &[m], direction)
                .unwrap_or_else(|e| panic!("order={order} i={i} {e:?}"));
            assert_eq!(a, olda);
            assert_eq!(b, oldb);
            assert!(result.max_protected_edge_gap_mm <= 1e-8);
            assert_eq!(result.edges.len(), 1);
            assert!(result.edges[0].max_gap_mm <= 1e-8);
            assert!(result.edges[0].max_normal_angle_deg.unwrap() <= 0.1);
            if order == 2 {
                assert!(result.edges[0].max_shape_operator_gap.unwrap() <= 1e-7);
            }
        }
    }
}
#[test]
fn two_opposite_matches_are_solved_together_without_disturbing_other_edges() {
    let a = panel(2., 4., 0., 1., [3, 5], [0., 1.], true);
    let b = panel(0., 10., -1., 1., [2, 2], [0., 10.], false);
    let c = panel(0., 10., 1., 1., [2, 2], [0., 10.], false);
    let old = [a.clone(), b.clone(), c.clone()];
    let r = match_boundary_neighbors(
        &a,
        &[
            EdgeMatch::new(Edge::VMin, &b, Edge::VMax, [2., 6.], false, 2),
            EdgeMatch::new(Edge::VMax, &c, Edge::VMin, [2., 6.], false, 2),
        ],
        [0., 0., 1.],
    )
    .unwrap();
    assert_eq!([a.clone(), b, c], old);
    assert!(r
        .edges
        .iter()
        .all(|e| e.max_shape_operator_gap.unwrap() <= 1e-7));
    for j in 0..=20 {
        let v = j as f64 / 20.;
        near(
            r.patch.surface.jet_ordered(0., v, 0).unwrap()[0][0],
            a.jet_ordered(0., v, 0).unwrap()[0][0],
        );
        near(
            r.patch.surface.jet_ordered(1., v, 0).unwrap()[0][0],
            a.jet_ordered(1., v, 0).unwrap()[0][0],
        );
    }
}
#[test]
fn rejects_invalid_native_span_duplicate_edge_and_incompatible_corners() {
    let a = panel(2., 4., 0., 1., [3, 5], [0., 1.], true);
    let b = panel(0., 10., -1., 1., [2, 2], [0., 10.], false);
    let m = EdgeMatch::new(Edge::VMin, &b, Edge::VMax, [2., 6.], false, 1);
    assert!(match_boundary_neighbors(&a, &[m, m], [0., 0., 1.]).is_err());
    let bad = EdgeMatch::new(Edge::VMin, &b, Edge::VMax, [-1., 6.], false, 1);
    assert!(match_boundary_neighbors(&a, &[bad], [0., 0., 1.]).is_err());
    let wrong = EdgeMatch::new(Edge::VMin, &b, Edge::VMax, [3., 7.], false, 1);
    assert!(match_boundary_neighbors(&a, &[wrong], [0., 0., 1.]).is_err());
}

#[test]
fn four_neighbour_faces_are_held_in_one_g2_solve() {
    let a = panel(2., 4., 0., 1., [3, 5], [0., 1.], true);
    let bottom = panel(2., 4., -1., 1., [2, 2], [0., 1.], false);
    let top = panel(2., 4., 1., 1., [2, 2], [0., 1.], false);
    let left = panel(-2., 4., 0., 1., [2, 2], [0., 1.], false);
    let right = panel(6., 4., 0., 1., [2, 2], [0., 1.], false);
    let old = [
        a.clone(),
        bottom.clone(),
        top.clone(),
        left.clone(),
        right.clone(),
    ];
    let m = [
        EdgeMatch::new(Edge::VMin, &bottom, Edge::VMax, [0., 1.], false, 2),
        EdgeMatch::new(Edge::VMax, &top, Edge::VMin, [0., 1.], false, 2),
        EdgeMatch::new(Edge::UMin, &left, Edge::UMax, [0., 1.], false, 2),
        EdgeMatch::new(Edge::UMax, &right, Edge::UMin, [0., 1.], false, 2),
    ];
    let r = match_boundary_neighbors(&a, &m, [0., 0., 1.]).unwrap();
    assert_eq!([a, bottom, top, left, right], old);
    assert_eq!(r.edges.len(), 4);
    assert!(r
        .edges
        .iter()
        .all(|e| e.max_shape_operator_gap.unwrap() <= 1e-7));
}

#[test]
fn compatible_rational_partial_neighbour_has_exact_source_geometry() {
    use witness_x::refine::restrict_surface;
    let u = Axis::new(2, vec![0., 0., 0., 10., 10., 10.]).unwrap();
    let v = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let mut points = Vec::new();
    for j in 0..3 {
        for i in 0..3 {
            let y = -1. + j as f64 * 0.5;
            points.push([i as f64 * 5., y, 0.3 * y + if i == 1 { 0.4 } else { 0. }]);
        }
    }
    let b = Surface::new(u, v, points, vec![1., 0.85, 1., 1., 0.85, 1., 1., 0.85, 1.]).unwrap();
    let b0 = b.clone();
    let strip = restrict_surface(&b, [[2., 6.], [0., 1.]]).unwrap();
    let (u, v) = strip.axes();
    let mut points = strip.poles().to_vec();
    for p in &mut points {
        p[1] += 1.;
        p[2] += 0.3;
    }
    points[4][2] += 0.08;
    let a = Surface::new(u.clone(), v.clone(), points, strip.weights().to_vec()).unwrap();
    let a0 = a.clone();
    let r = match_boundary_neighbors(
        &a,
        &[EdgeMatch::new(
            Edge::VMin,
            &b,
            Edge::VMax,
            [2., 6.],
            false,
            2,
        )],
        [0., 0., 1.],
    )
    .unwrap();
    assert_eq!(a, a0);
    assert_eq!(b, b0);
    assert!(r.edges[0].max_gap_mm <= 1e-8);
    assert!(r.edges[0].max_shape_operator_gap.unwrap() <= 1e-7);
}

#[test]
fn mixed_g0_g1_g2_orders_are_independent_in_one_native_fill() {
    let a = panel(2., 4., 0., 1., [3, 5], [0., 1.], true);
    let bottom = panel(2., 4., -1., 1., [2, 2], [0., 1.], false);
    let top = panel(2., 4., 1., 1., [2, 2], [0., 1.], false);
    let left = panel(-2., 4., 0., 1., [2, 2], [0., 1.], false);
    let right = panel(6., 4., 0., 1., [2, 2], [0., 1.], false);
    let original = [&a, &bottom, &top, &left, &right].map(Clone::clone);
    let m = [
        EdgeMatch::new(Edge::VMin, &bottom, Edge::VMax, [0., 1.], false, 2),
        EdgeMatch::new(Edge::VMax, &top, Edge::VMin, [0., 1.], false, 1),
        EdgeMatch::new(Edge::UMin, &left, Edge::UMax, [0., 1.], false, 0),
        EdgeMatch::new(Edge::UMax, &right, Edge::UMin, [0., 1.], false, 1),
    ];
    let result = match_boundary_neighbors(&a, &m, [0., 0., 1.]).unwrap();
    assert_eq!([a, bottom, top, left, right], original);
    assert_eq!(result.edges.len(), 4);
    for (edge, order) in result.edges.iter().zip([2, 1, 0, 1]) {
        assert_eq!(edge.requested_order, order);
        assert!(edge.max_gap_mm <= 1e-8);
        assert_eq!(edge.max_normal_angle_deg.is_some(), order >= 1);
        assert_eq!(edge.max_shape_operator_gap.is_some(), order >= 2);
        if let Some(angle) = edge.max_normal_angle_deg {
            assert!(angle <= 0.1);
        }
        if let Some(curvature) = edge.max_shape_operator_gap {
            assert!(curvature <= 1e-7);
        }
    }
}
