use witness_x::{
    boundary::{infer_edge_match_map, match_boundary_neighbors, EdgeMapInferenceError, EdgeMatch},
    network::Edge,
    nurbs::{Axis, Surface},
    Point,
};

const Y: Point = [0.2, -1., 0.3];
const Z: Point = [0.1, 0.1, 0.08];
fn axis(deg: usize, a: f64, b: f64) -> Axis {
    Axis::new(deg, [vec![a; deg + 1], vec![b; deg + 1]].concat()).unwrap()
}
fn add(a: Point, b: Point) -> Point {
    std::array::from_fn(|k| a[k] + b[k])
}
fn mul(a: Point, s: f64) -> Point {
    a.map(|x| x * s)
}
fn neighbor() -> Surface {
    // Source along u [10,20], retained inward r_B with width 5 mm
    // measured from VMax (native v=9). B(u,r)= [u,0,0]+rY+r²Z/2.
    let rows = [add(mul(Y, 5.), mul(Z, 12.5)), mul(Y, 2.5), [0.; 3]];
    let poles = rows
        .into_iter()
        .flat_map(|c| [[10., 0., 0.], [20., 0., 0.]].map(|p| add(c, p)))
        .collect();
    Surface::new(axis(1, 10., 20.), axis(2, 4., 9.), poles, vec![1.; 6]).unwrap()
}
fn candidate(
    reverse: bool,
    scales: [f64; 2],
    shears: [f64; 2],
    accels: [f64; 2],
    second_offset: Point,
    first_offset: Point,
) -> Surface {
    let wa = 2.;
    let t = if reverse { [-6., 0., 0.] } else { [6., 0., 0.] };
    let mut rows = [Vec::new(), Vec::new(), Vec::new()];
    for i in 0..2 {
        let x = if reverse {
            18. - 6. * i as f64
        } else {
            12. + 6. * i as f64
        };
        let p = [x, 0., 0.];
        let d = add(add(mul(Y, -scales[i]), mul(t, shears[i])), first_offset);
        let dd = add(
            add(mul(Z, scales[i] * scales[i]), mul(Y, accels[i])),
            second_offset,
        );
        rows[0].push(p);
        rows[1].push(add(p, mul(d, wa / 2.)));
        rows[2].push(add(add(p, mul(d, wa)), mul(dd, wa * wa / 2.)));
    }
    Surface::new(
        axis(1, 2., 5.),
        axis(2, 7., 11.),
        rows.into_iter().flatten().collect(),
        vec![1.; 6],
    )
    .unwrap()
}
fn request(n: &Surface, reverse: bool, order: usize) -> EdgeMatch<'_> {
    let mut m = EdgeMatch::new(Edge::VMin, n, Edge::VMax, [12., 18.], reverse, order);
    m.widths = [2., 5.];
    m
}
fn near(a: f64, b: f64, eps: f64) {
    assert!((a - b).abs() <= eps, "{a} != {b}");
}

#[test]
fn infer_nondefault_g1_map_from_full_3d_locked_corner_jets_and_reversal() {
    let n = neighbor();
    for reverse in [false, true] {
        let a = candidate(reverse, [1.4; 2], [-0.12, 0.18], [0.; 2], [0.; 3], [0.; 3]);
        let m = request(&n, reverse, 1);
        let r = infer_edge_match_map(&a, m, [true, true]).unwrap();
        near(r.map.scale, 1.4, 1e-12);
        near(r.shear[0], -0.12, 1e-12);
        near(r.shear[1], 0.18, 1e-12);
        assert!(r
            .endpoints
            .iter()
            .flatten()
            .all(|e| e.first_derivative_residual <= 1e-8
                && e.normal_angle_deg <= 0.1
                && e.second_derivative_residual.is_none()));
        assert_eq!(r.map.acceleration, 0.);
        let mut solved = m;
        solved.map = r.map;
        solved.shear = r.shear;
        let up = if reverse { [0., 0., -1.] } else { [0., 0., 1.] };
        let filled = match_boundary_neighbors(&a, &[solved], up).unwrap();
        assert!(filled.edges[0].max_normal_angle_deg.unwrap() <= 0.1);
        assert!(filled.max_protected_edge_gap_mm <= 1e-8);
    }
}
#[test]
fn infer_g2_acceleration_and_reject_unrepresentable_second_order() {
    let n = neighbor();
    for reverse in [false, true] {
        let a = candidate(
            reverse,
            [1.2; 2],
            [0.08, -0.07],
            [0.25; 2],
            [0.; 3],
            [0.; 3],
        );
        let r = infer_edge_match_map(&a, request(&n, reverse, 2), [true, true]).unwrap();
        near(r.map.scale, 1.2, 1e-12);
        near(r.map.acceleration, 0.25, 1e-12);
        assert!(r
            .endpoints
            .iter()
            .flatten()
            .all(|e| e.second_derivative_residual.unwrap() <= 1e-8));
        let mut m = request(&n, reverse, 2);
        m.map = r.map;
        m.shear = r.shear;
        let up = if reverse { [0., 0., -1.] } else { [0., 0., 1.] };
        let solved = match_boundary_neighbors(&a, &[m], up).unwrap();
        assert!(solved.edges[0].max_shape_operator_gap.unwrap() <= 1e-7);
        assert!(solved.max_protected_edge_gap_mm <= 1e-8);
    }
    let a = candidate(
        false,
        [1.2; 2],
        [0.08, -0.07],
        [0.25; 2],
        [0.2, 0., 0.],
        [0.; 3],
    );
    assert!(matches!(
        infer_edge_match_map(&a, request(&n, false, 2), [true, true]),
        Err(EdgeMapInferenceError::SecondDerivativeMismatch { .. })
    ));
    // Same geometry is feasible at G1: the fixed second derivative was not requested.
    assert!(infer_edge_match_map(&a, request(&n, false, 1), [true, true]).is_ok());
    let a = candidate(
        false,
        [1.2; 2],
        [0.08, -0.07],
        [0.25, -0.2],
        [0.; 3],
        [0.; 3],
    );
    assert!(matches!(
        infer_edge_match_map(&a, request(&n, false, 2), [true, true]),
        Err(EdgeMapInferenceError::AccelerationMismatch { .. })
    ));
}
#[test]
fn single_fixed_exterior_corner_does_not_overconstrain_the_free_rail() {
    let n = neighbor();
    let a = candidate(
        false,
        [1.3, 1.8],
        [0.15, -0.1],
        [0.1, -0.4],
        [0.; 3],
        [0.; 3],
    );
    let r = infer_edge_match_map(&a, request(&n, false, 2), [true, false]).unwrap();
    near(r.map.scale, 1.3, 1e-12);
    near(r.map.acceleration, 0.1, 1e-12);
    near(r.shear[0], 0.15, 1e-12);
    near(r.shear[1], 0.15, 1e-12);
    assert!(r.endpoints[0].is_some() && r.endpoints[1].is_none());
    assert!(matches!(
        infer_edge_match_map(&a, request(&n, false, 1), [true, true]),
        Err(EdgeMapInferenceError::ScaleMismatch { .. })
    ));
}
#[test]
fn reject_incompatible_actual_3d_tangent_and_wrong_side() {
    let n = neighbor();
    let a = candidate(false, [1.3; 2], [0.05; 2], [0.; 2], [0.; 3], [0., 0., 0.5]);
    assert!(matches!(
        infer_edge_match_map(&a, request(&n, false, 1), [true, false]),
        Err(EdgeMapInferenceError::FirstDerivativeMismatch { .. })
    ));
    let a = candidate(false, [-1.3; 2], [0.05; 2], [0.; 2], [0.; 3], [0.; 3]);
    assert!(matches!(
        infer_edge_match_map(&a, request(&n, false, 1), [true, false]),
        Err(EdgeMapInferenceError::MapOutOfBounds { .. })
    ));
    let a = candidate(false, [1.3; 2], [0.05; 2], [0.; 2], [0.; 3], [0.; 3]);
    let mut bad = request(&n, false, 1);
    bad.neighbor_span = [11., 18.];
    assert!(matches!(
        infer_edge_match_map(&a, bad, [true, true]),
        Err(EdgeMapInferenceError::BoundaryMismatch { .. })
    ));
    assert!(matches!(
        infer_edge_match_map(&a, bad, [false, false]),
        Err(EdgeMapInferenceError::InvalidInput)
    ));
}

#[test]
fn infer_both_real_corner_fan_halves_from_locked_original_curves() {
    use witness_x::{boundary::fill_n_sided, nurbs::IsoCurve};
    let vertices = [[0., 0., 0.], [8., 0., 0.], [2., 6., 0.]];
    let edges = (0..3)
        .map(|i| {
            IsoCurve::new(
                axis(1, 0., 1.),
                vec![vertices[i], vertices[(i + 1) % 3]],
                vec![1.; 2],
            )
            .unwrap()
        })
        .collect::<Vec<_>>();
    let fill = fill_n_sided(&edges, [0., 0., 1.]).unwrap();
    let patch = &fill.patches[0].surface;
    let neighbor_for = |a: Point, b: Point, inward: Point| {
        Surface::new(
            axis(1, 0., 1.),
            axis(1, 0., 1.),
            vec![add(a, inward), add(b, inward), a, b],
            vec![1.; 4],
        )
        .unwrap()
    };
    let ab = neighbor_for(vertices[0], vertices[1], [0., -4., 0.]);
    let ca = neighbor_for(vertices[2], vertices[0], [-6., 2., 0.]);
    let m = EdgeMatch::new(Edge::VMin, &ab, Edge::VMax, [0., 0.5], false, 1);
    let r = infer_edge_match_map(patch, m, [true, false]).unwrap();
    near(r.map.scale, 0.75, 1e-12);
    near(r.shear[0], 0.25, 1e-12);
    let m = EdgeMatch::new(Edge::UMin, &ca, Edge::VMax, [0.5, 1.], true, 1);
    let r = infer_edge_match_map(patch, m, [true, false]).unwrap();
    near(r.map.scale, 0.6, 1e-12);
    near(r.shear[0], 0.4, 1e-12);
}
