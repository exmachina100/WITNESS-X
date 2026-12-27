use witness_x::correspondence::{GraphCorrespondence, ProjectedGraph};
use witness_x::nurbs::{Axis, Surface};
use witness_x::refine::{insert_knot, reparameterize, Direction, UvAffineMap};

fn axis(d: usize, a: f64, b: f64) -> Axis {
    Axis::new(
        d,
        vec![a; d + 1].into_iter().chain(vec![b; d + 1]).collect(),
    )
    .unwrap()
}
fn graph(rational: bool) -> Surface {
    let mut p = Vec::new();
    let mut w = Vec::new();
    for j in 0..2 {
        for i in 0..2 {
            let x = 10.0 * i as f64;
            let y = 10.0 * j as f64;
            p.push([x, y, x + 2.0 * y]);
            w.push(if rational && i == 0 { 0.5 } else { 1.0 });
        }
    }
    Surface::new(axis(1, 0.0, 1.0), axis(1, 0.0, 1.0), p, w).unwrap()
}
fn altered(s: &Surface, f: impl Fn(usize, [f64; 3]) -> [f64; 3]) -> Surface {
    Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        s.poles()
            .iter()
            .copied()
            .enumerate()
            .map(|(i, p)| f(i, p))
            .collect(),
        s.weights().to_vec(),
    )
    .unwrap()
}
fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-8, "{a} != {b}");
}
fn shear() -> Surface {
    let mut p = Vec::new();
    for j in 0..3 {
        for i in 0..2 {
            let x = 10.0 * i as f64;
            let y = 5.0 * j as f64 + if i == 1 && j == 1 { 2.0 } else { 0.0 };
            p.push([x, y, x + 2.0 * y]);
        }
    }
    Surface::new(axis(1, 0.0, 1.0), axis(2, 0.0, 1.0), p, vec![1.0; 6]).unwrap()
}
#[test]
fn projected_rectangle_inventory() {
    let s = graph(false);
    let g = ProjectedGraph::new(&s).unwrap();
    assert_eq!(g.bounds(), [[0.0, 10.0], [0.0, 10.0]]);
    assert!(!g.reverses_orientation());
}
#[test]
fn reject_nonrectangular_boundary() {
    let s = altered(&graph(false), |i, mut p| {
        if i == 3 {
            p[1] += 1.0;
        }
        p
    });
    assert!(ProjectedGraph::new(&s).is_err());
}
#[test]
fn reject_nonmonotone_x() {
    let s = Surface::new(
        axis(2, 0.0, 1.0),
        axis(1, 0.0, 1.0),
        vec![
            [0.0, 0.0, 0.0],
            [12.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [0.0, 10.0, 0.0],
            [12.0, 10.0, 0.0],
            [10.0, 10.0, 0.0],
        ],
        vec![1.0; 6],
    )
    .unwrap();
    assert!(ProjectedGraph::new(&s).is_err());
}
#[test]
fn reject_folded_y() {
    let s = altered(&shear(), |i, mut p| {
        if i == 3 {
            p[1] = 20.0;
        }
        p
    });
    assert!(ProjectedGraph::new(&s).is_err());
}
#[test]
fn admit_coupled_rational_weights() {
    let a = graph(false);
    let s = Surface::new(
        a.axes().0.clone(),
        a.axes().1.clone(),
        a.poles().to_vec(),
        vec![0.5, 1.0, 1.0, 0.5],
    )
    .unwrap();
    let g = ProjectedGraph::new(&s).unwrap();
    let xy = s.jet(0.3, 0.7).unwrap()[0][0];
    let uv = g.invert([xy[0], xy[1]]).unwrap();
    close(uv[0], 0.3);
    close(uv[1], 0.7);
}
#[test]
fn invert_exact_corners() {
    let s = graph(true);
    let g = ProjectedGraph::new(&s).unwrap();
    for u in [0.0, 1.0] {
        for v in [0.0, 1.0] {
            assert_eq!(g.invert([10.0 * u, 10.0 * v]).unwrap(), [u, v]);
        }
    }
}
#[test]
fn invert_analytic_rational() {
    let s = graph(true);
    let g = ProjectedGraph::new(&s).unwrap();
    for x in [0.0, 0.2, 0.5, 0.9, 1.0] {
        let uv = g.invert([10.0 * x, 3.0]).unwrap();
        close(uv[0], x / (2.0 - x));
        close(uv[1], 0.3);
    }
}
#[test]
fn reversed_native_axes() {
    let s = graph(true);
    let m = UvAffineMap::new(
        [[0.0, 1.0]; 2],
        [[2.0, 4.0], [-3.0, 5.0]],
        false,
        [true, false],
    )
    .unwrap();
    let t = reparameterize(&s, &m).unwrap();
    let g = ProjectedGraph::new(&t).unwrap();
    assert!(g.reverses_orientation());
    let uv = g.invert([5.0, 5.0]).unwrap();
    close(uv[0], 4.0 - 2.0 / 3.0);
    close(uv[1], 1.0);
}
#[test]
fn multispan_c1_graph() {
    let s = insert_knot(&shear(), Direction::V, 0.5).unwrap();
    let g = ProjectedGraph::new(&s).unwrap();
    let p = s.jet(0.3, 0.5).unwrap()[0][0];
    let uv = g.invert([p[0], p[1]]).unwrap();
    close(uv[0], 0.3);
    close(uv[1], 0.5);
    let t = insert_knot(&s, Direction::V, 0.5).unwrap();
    assert!(ProjectedGraph::new(&t).is_err());
}
#[test]
fn invalid_projection_coordinates() {
    let s = graph(false);
    let g = ProjectedGraph::new(&s).unwrap();
    assert!(g.invert([f64::NAN, 0.0]).is_err());
    assert!(g.invert([-0.01, 0.0]).is_err());
    assert!(g.invert([0.0, 10.01]).is_err());
}
#[test]
fn common_rectangle_required() {
    let a = graph(false);
    let b = altered(&a, |_, mut p| {
        p[0] += 1.0;
        p
    });
    assert!(GraphCorrespondence::new(&a, &b).is_err());
}
#[test]
fn nonlinear_map_unequal_domains() {
    let a = graph(false);
    let b = graph(true);
    let t = reparameterize(
        &b,
        &UvAffineMap::new(
            [[0.0, 1.0]; 2],
            [[2.0, 4.0], [-3.0, 5.0]],
            false,
            [false; 2],
        )
        .unwrap(),
    )
    .unwrap();
    let m = GraphCorrespondence::new(&a, &t).unwrap();
    let j = m.jet([0.5, 0.25], 0).unwrap();
    close(j.target_uv[0], 2.0 + 2.0 / 3.0);
    close(j.target_uv[1], -1.0);
}
#[test]
fn first_derivative_analytic() {
    let a = graph(false);
    let b = graph(true);
    let m = GraphCorrespondence::new(&a, &b).unwrap();
    let j = m.jet([0.5, 0.2], 1).unwrap();
    close(j.derivatives[1][0][0], 2.0 / 1.5_f64.powi(2));
    close(j.derivatives[0][1][1], 1.0);
    close(j.derivatives[1][0][1], 0.0);
    close(j.derivatives[0][1][0], 0.0);
}
#[test]
fn second_derivative_analytic() {
    let a = graph(false);
    let b = graph(true);
    let m = GraphCorrespondence::new(&a, &b).unwrap();
    let j = m.jet([0.5, 0.2], 2).unwrap();
    close(j.derivatives[2][0][0], 4.0 / 1.5_f64.powi(3));
    close(j.derivatives[1][1][0], 0.0);
}
#[test]
fn third_derivative_analytic() {
    let a = graph(false);
    let b = graph(true);
    let m = GraphCorrespondence::new(&a, &b).unwrap();
    let j = m.jet([0.5, 0.2], 3).unwrap();
    close(j.derivatives[3][0][0], 12.0 / 1.5_f64.powi(4));
}
#[test]
fn nonlinear_shear_mixed_pullback() {
    let a = graph(false);
    let b = shear();
    let m = GraphCorrespondence::new(&a, &b).unwrap();
    let j = m.jet([0.5, 0.5], 3).unwrap();
    assert!(j.derivatives[1][1][1].abs() > 1e-4);
    let expected = a.jet(0.5, 0.5).unwrap();
    for (u, row) in j.mapped_jet.iter().enumerate() {
        for (v, p) in row.iter().enumerate().take(4 - u) {
            for (&x, y) in p.iter().zip(expected[u][v]) {
                close(x, y);
            }
        }
    }
}
#[test]
fn requested_order_and_invalid() {
    let a = graph(false);
    let b = graph(true);
    let m = GraphCorrespondence::new(&a, &b).unwrap();
    let j = m.jet([0.5, 0.25], 1).unwrap();
    assert_eq!(j.derivatives[2][0], [0.0; 2]);
    assert_eq!(j.mapped_jet[2][0], [0.0; 3]);
    assert!(m.jet([0.5, 0.25], 4).is_err());
    assert!(m.jet([-1.0, 0.0], 1).is_err());
}
#[test]
fn independent_g3_geometry_comparison() {
    let a = graph(false);
    let b = graph(true);
    let m = GraphCorrespondence::new(&a, &b).unwrap();
    let r = m.compare_at([0.25, 0.7], 3).unwrap();
    assert!(r.position_gap_mm <= 1e-8);
    assert!(r.normal_angle_deg.unwrap() <= 1e-8);
    assert!(r.shape_operator_gap.unwrap() <= 1e-8);
    assert!(r.curvature_gradient_gap.unwrap() <= 1e-8);
}
#[test]
fn projected_match_not_world_match() {
    let a = graph(false);
    let b = altered(&graph(true), |_, mut p| {
        p[2] += 2.0;
        p
    });
    let m = GraphCorrespondence::new(&a, &b).unwrap();
    let j = m.jet([0.5, 0.25], 3).unwrap();
    assert!(j.projected_residual_mm <= 1e-8);
    close(m.compare_at([0.5, 0.25], 3).unwrap().position_gap_mm, 2.0);
}
#[test]
fn roundtrip_and_reversed_g3() {
    let a = graph(false);
    let b = graph(true);
    let t = reparameterize(
        &b,
        &UvAffineMap::new([[0.0, 1.0]; 2], [[0.0, 1.0]; 2], false, [true, false]).unwrap(),
    )
    .unwrap();
    let m = GraphCorrespondence::new(&a, &t).unwrap();
    let n = GraphCorrespondence::new(&t, &a).unwrap();
    let j = m.jet([0.7, 0.4], 3).unwrap();
    assert!(j.determinant.unwrap() < 0.0);
    let q = n.jet(j.target_uv, 0).unwrap();
    close(q.target_uv[0], 0.7);
    close(q.target_uv[1], 0.4);
    assert!(
        m.compare_at([0.7, 0.4], 3)
            .unwrap()
            .curvature_gradient_gap
            .unwrap()
            <= 1e-8
    );
}
