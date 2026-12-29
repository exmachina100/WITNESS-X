use witness_x::{
    boundary::{bridge_g1, bridge_two_curves},
    network::Edge,
    nurbs::{Axis, IsoCurve, Surface},
};
fn panel(y: f64, scale: f64, slope: f64, w: f64, reverse: bool) -> Surface {
    let u = Axis::new(2, vec![-2., -2., -2., 4., 4., 4.]).unwrap();
    let v = Axis::new(1, vec![3., 3., 5., 5.]).unwrap();
    let mut p = Vec::new();
    for j in 0..2 {
        for i in 0..3 {
            let x = if reverse { 2 - i } else { i };
            p.push([
                x as f64 * 5. * scale,
                (y + j as f64) * scale,
                (slope * (y + j as f64) + (if x == 1 { 0.3 } else { 0. })) * scale,
            ]);
        }
    }
    Surface::new(u, v, p, vec![1., w, 1., 1., w, 1.]).unwrap()
}
fn near(a: [f64; 3], b: [f64; 3]) {
    assert!(
        a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-8),
        "{a:?} {b:?}"
    );
}

#[test]
fn forty_rational_g1_bridges_hold_both_original_faces() {
    for w in [0.8, 0.85, 0.9, 0.95, 1.] {
        for j in 0..8 {
            let scale = 1. + j as f64 * 0.2;
            let a = panel(0., scale, 0.25, w, false);
            let b = panel(3., scale, 0.45, w, j % 2 == 1);
            let aa = a.clone();
            let bb = b.clone();
            let g = bridge_g1(
                &a,
                Edge::VMax,
                &b,
                Edge::VMin,
                j % 2 == 1,
                [4., 4.],
                [0., 0., 1.],
            )
            .unwrap();
            assert_eq!(a, aa);
            assert_eq!(b, bb);
            assert!(g.max_position_gap_mm <= 1e-8);
            assert!(g.max_normal_angle_deg <= 0.1);
            assert!(g.patch.projected_normal_lower_bound > 0.);
            let s = &g.patch.surface;
            for i in 0..=30 {
                let u = i as f64 / 30.;
                let ua = -2. + 6. * u;
                let ub = if j % 2 == 1 { 4. - 6. * u } else { ua };
                near(
                    s.jet_ordered(u, 0., 0).unwrap()[0][0],
                    a.jet_ordered(ua, 5., 0).unwrap()[0][0],
                );
                near(
                    s.jet_ordered(u, 1., 0).unwrap()[0][0],
                    b.jet_ordered(ub, 3., 0).unwrap()[0][0],
                );
            }
        }
    }
}
#[test]
fn rejects_wrong_direction_incompatible_weights_and_nonpositive_tension() {
    let a = panel(0., 1., 0.25, 0.9, false);
    let b = panel(3., 1., 0.45, 0.9, false);
    assert!(bridge_g1(
        &a,
        Edge::VMax,
        &b,
        Edge::VMin,
        false,
        [4., 4.],
        [0., 0., -1.]
    )
    .is_err());
    assert!(bridge_g1(
        &a,
        Edge::VMax,
        &b,
        Edge::VMin,
        false,
        [0., 4.],
        [0., 0., 1.]
    )
    .is_err());
    let c = panel(3., 1., 0.4, 0.8, false);
    assert!(bridge_g1(
        &a,
        Edge::VMax,
        &c,
        Edge::VMin,
        false,
        [4., 4.],
        [0., 0., 1.]
    )
    .is_err());
}
#[test]
fn two_curves_with_mixed_degree_and_domains_create_native_ruled_bridge() {
    let a = IsoCurve::new(
        Axis::new(1, vec![-2., -2., 3., 3.]).unwrap(),
        vec![[0., 0., 0.], [10., 0., 0.]],
        vec![1.; 2],
    )
    .unwrap();
    let b = IsoCurve::new(
        Axis::new(2, vec![3., 3., 3., 7., 7., 7.]).unwrap(),
        vec![[0., 5., 0.], [5., 5., 1.], [10., 5., 0.]],
        vec![1., 0.9, 1.],
    )
    .unwrap();
    let p = bridge_two_curves(&a, &b, false, [0., 0., 1.])
        .unwrap()
        .surface;
    for i in 0..=20 {
        let u = i as f64 / 20.;
        near(
            p.jet_ordered(u, 0., 0).unwrap()[0][0],
            a.jet_ordered(-2. + 5. * u, 0).unwrap()[0],
        );
        near(
            p.jet_ordered(u, 1., 0).unwrap()[0][0],
            b.jet_ordered(3. + 4. * u, 0).unwrap()[0],
        );
    }
}

#[test]
fn forty_rational_g2_bridges_match_curvature_of_locked_neighbours() {
    use witness_x::boundary::bridge_g2;
    fn bend(y: f64, scale: f64, w: f64, flip: bool) -> Surface {
        let u = Axis::new(2, vec![-1., -1., -1., 2., 2., 2.]).unwrap();
        let v = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let p = (0..3)
            .flat_map(|j| {
                (0..3).map(move |i| {
                    let x = if flip { 2 - i } else { i };
                    let dy = j as f64 * 0.5;
                    // A nonzero transverse second derivative and a rational U shape.
                    [
                        x as f64 * 5. * scale,
                        (y + dy) * scale,
                        (0.2 * (y + dy) + 0.04 * (j * j) as f64 + if x == 1 { 0.4 } else { 0. })
                            * scale,
                    ]
                })
            })
            .collect();
        Surface::new(u, v, p, vec![1., w, 1., 1., w, 1., 1., w, 1.]).unwrap()
    }
    for w in [0.8, 0.85, 0.9, 0.95, 1.] {
        for i in 0..8 {
            let s = 1. + i as f64 * 0.2;
            let a = bend(0., s, w, false);
            let b = bend(3., s, w, i % 2 == 1);
            let old_a = a.clone();
            let old_b = b.clone();
            let g = bridge_g2(
                &a,
                Edge::VMax,
                &b,
                Edge::VMin,
                i % 2 == 1,
                [2., 2.],
                [0., 0., 1.],
            )
            .unwrap();
            assert_eq!(a, old_a);
            assert_eq!(b, old_b);
            assert!(g.max_position_gap_mm <= 1e-8);
            assert!(g.max_normal_angle_deg <= 0.1);
            assert!(g.max_shape_operator_gap <= 1e-7);
            assert!(g.patch.projected_normal_lower_bound > 0.);
            assert_eq!(g.patch.surface.axes().1.degree(), 5);
        }
    }
}

#[test]
fn rotated_surface_parameter_axes_are_admitted_without_changing_neighbours() {
    let swap = |s: Surface| {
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
    };
    let a = swap(panel(0., 1., 0.25, 0.9, false));
    let b = swap(panel(3., 1., 0.45, 0.9, false));
    let g = bridge_g1(
        &a,
        Edge::UMax,
        &b,
        Edge::UMin,
        false,
        [4., 4.],
        [0., 0., 1.],
    )
    .unwrap();
    assert!(g.max_normal_angle_deg < 1e-6);
}
#[test]
fn g2_refuses_cross_axis_weight_variation() {
    let a = panel(0., 1., 0.25, 0.9, false);
    let b = panel(3., 1., 0.45, 0.9, false);
    let (u, v) = a.axes();
    let bad = Surface::new(
        u.clone(),
        v.clone(),
        a.poles().to_vec(),
        vec![1., 0.9, 1., 0.6, 0.54, 0.6],
    )
    .unwrap();
    assert!(witness_x::boundary::bridge_g2(
        &bad,
        Edge::VMax,
        &b,
        Edge::VMin,
        false,
        [4., 4.],
        [0., 0., 1.]
    )
    .is_err());
}
