use witness_x::correspondence::{GraphIntersection, ProjectedGraph, WorldSide};
use witness_x::differential::projected_height_gradient_bounds;
use witness_x::nurbs::{Axis, Surface};
use witness_x::refine::{insert_knot, reparameterize, Direction, UvAffineMap};

fn pair() -> (Surface, Surface) {
    let a = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let mut pa = Vec::new();
    let mut pb = Vec::new();
    for y in [0.0, 10.0] {
        for x in [0.0, 10.0] {
            pa.push([x, y, x + 0.1 * y + 0.05 * x * y]);
            pb.push([x, y, 4.0 + 0.2 * y]);
        }
    }
    (
        Surface::new(a.clone(), a.clone(), pa, vec![1.0; 4]).unwrap(),
        Surface::new(a.clone(), a, pb, vec![0.5, 1.0, 0.5, 1.0]).unwrap(),
    )
}
fn close(x: f64, y: f64) {
    assert!((x - y).abs() <= 1e-8, "{x} != {y}");
}
fn changed(s: &Surface, f: impl Fn([f64; 3]) -> [f64; 3]) -> Surface {
    Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        s.poles().iter().copied().map(f).collect(),
        s.weights().to_vec(),
    )
    .unwrap()
}
fn reversed(s: &Surface) -> Surface {
    let m = UvAffineMap::new(
        [[0.0, 1.0]; 2],
        [[2.0, 4.0], [-3.0, 5.0]],
        false,
        [true, false],
    )
    .unwrap();
    reparameterize(s, &m).unwrap()
}
#[test]
fn slope_bounds_cover_analytic_graph() {
    let (a, b) = pair();
    let p = projected_height_gradient_bounds(&a).unwrap();
    let q = projected_height_gradient_bounds(&b).unwrap();
    assert!(p[0][0] <= 1.0 && p[0][1] >= 1.5);
    assert!(q[0][0] <= 0.0 && q[0][1] >= 0.0);
    assert!(p[0][0] > q[0][1]);
}
#[test]
fn bounds_cover_multispan() {
    let (a, _) = pair();
    let a = insert_knot(&a, Direction::U, 0.5).unwrap();
    let p = projected_height_gradient_bounds(&a).unwrap();
    assert!(p[0][0] <= 1.0 && p[0][1] >= 1.5);
}
#[test]
fn slope_bounds_reverse_orientation() {
    let (a, _) = pair();
    let p = projected_height_gradient_bounds(&reversed(&a)).unwrap();
    assert!(p[0][0] <= 1.0 && p[0][1] >= 1.5 && p[0][0] > 0.9);
}
#[test]
fn degenerate_projection_rejected() {
    let (a, _) = pair();
    assert!(projected_height_gradient_bounds(&changed(&a, |p| [0.0, p[1], p[2]])).is_err());
}
#[test]
fn world_position_maps_native() {
    let (_, b) = pair();
    let g = ProjectedGraph::new(&b).unwrap();
    let j = g.world_jet([5.0, 3.0], 0).unwrap();
    close(j.native_uv[0], 1.0 / 3.0);
    close(j.native_uv[1], 0.3);
    close(j.xyz[0][0][2], 4.6);
}
#[test]
fn world_first_derivatives() {
    let (a, _) = pair();
    let g = ProjectedGraph::new(&a).unwrap();
    let j = g.world_jet([3.0, 4.0], 1).unwrap();
    close(j.xyz[1][0][2], 1.2);
    close(j.xyz[0][1][2], 0.25);
}
#[test]
fn world_second_derivatives() {
    let (a, _) = pair();
    let g = ProjectedGraph::new(&a).unwrap();
    let j = g.world_jet([3.0, 4.0], 2).unwrap();
    close(j.xyz[1][1][2], 0.05);
    close(j.xyz[2][0][2], 0.0);
}
#[test]
fn world_third_derivatives() {
    let (_, b) = pair();
    let g = ProjectedGraph::new(&b).unwrap();
    let j = g.world_jet([5.0, 3.0], 3).unwrap();
    close(j.xyz[3][0][2], 0.0);
    close(j.native_derivatives[3][0][0], 0.012 / 1.5_f64.powi(4));
}
#[test]
fn world_projection_residual() {
    let (_, b) = pair();
    let g = ProjectedGraph::new(&b).unwrap();
    let j = g.world_jet([3.0, 7.0], 3).unwrap();
    assert!(j.max_projection_residual <= 1e-8);
    close(j.xyz[1][0][0], 1.0);
    close(j.xyz[0][1][1], 1.0);
}
#[test]
fn world_invalid_order_and_domain() {
    let (a, _) = pair();
    let g = ProjectedGraph::new(&a).unwrap();
    assert!(g.world_jet([0.0, 0.0], 4).is_err());
    assert!(g.world_jet([-1.0, 0.0], 0).is_err());
    assert!(g.world_jet([f64::NAN, 0.0], 0).is_err());
}
#[test]
fn common_rectangle_required() {
    let (a, b) = pair();
    let c = changed(&b, |p| [p[0] + 1.0, p[1], p[2]]);
    assert!(GraphIntersection::new(&a, &c, Direction::U).is_err());
}
#[test]
fn missing_edge_sign_rejected() {
    let (a, b) = pair();
    let c = changed(&b, |p| [p[0], p[1], p[2] + 30.0]);
    assert!(GraphIntersection::new(&a, &c, Direction::U).is_err());
}
#[test]
fn slope_overlap_rejected() {
    let (a, b) = pair();
    let c = changed(&b, |p| [p[0], p[1], p[2] + 1.2 * p[0]]);
    assert!(GraphIntersection::new(&a, &c, Direction::U).is_err());
}
#[test]
fn continuous_section_world_x() {
    let (a, b) = pair();
    let s = GraphIntersection::new(&a, &b, Direction::U).unwrap();
    assert_eq!(s.fixed_domain(), [0.0, 10.0]);
    for y in [0.0, 2.5, 5.0, 10.0] {
        let j = s.jet(y, 0).unwrap();
        close(j.xyz[0][0], (4.0 + 0.1 * y) / (1.0 + 0.05 * y));
        close(j.xyz[0][1], y);
    }
}
#[test]
fn independent_native_lifts() {
    let (a, b) = pair();
    let b = reversed(&b);
    let s = GraphIntersection::new(&a, &b, Direction::U).unwrap();
    let j = s.jet(4.0, 3).unwrap();
    let p = a.jet(j.a_uv[0][0], j.a_uv[0][1]).unwrap()[0][0];
    let q = b.jet(j.b_uv[0][0], j.b_uv[0][1]).unwrap()[0][0];
    for (x, y) in p.into_iter().zip(q) {
        close(x, y);
    }
    assert!(j.max_jet_gap <= 1e-8);
}
#[test]
fn analytic_section_derivatives() {
    let (a, b) = pair();
    let s = GraphIntersection::new(&a, &b, Direction::U).unwrap();
    let j = s.jet(5.0, 3).unwrap();
    let d = 1.25_f64;
    close(j.xyz[1][0], -0.1 / d.powi(2));
    close(j.xyz[2][0], 0.01 / d.powi(3));
    close(j.xyz[3][0], -0.0015 / d.powi(4));
    close(j.xyz[1][1], 1.0);
}
#[test]
fn coincident_and_invalid_section_rejected() {
    let (a, b) = pair();
    assert!(GraphIntersection::new(&a, &a, Direction::U).is_err());
    let s = GraphIntersection::new(&a, &b, Direction::U).unwrap();
    assert!(s.jet(-1.0, 0).is_err());
    assert!(s.jet(0.0, 4).is_err());
}
#[test]
fn common_world_side_classification() {
    let (a, b) = pair();
    let b = reversed(&b);
    let s = GraphIntersection::new(&a, &b, Direction::U).unwrap();
    let j = s.jet(5.0, 0).unwrap();
    assert_eq!(s.classify_a(j.a_uv[0]).unwrap(), WorldSide::Boundary);
    assert_eq!(s.classify_b(j.b_uv[0]).unwrap(), WorldSide::Boundary);
    assert_eq!(s.classify_a([0.1, 0.5]).unwrap(), WorldSide::Lower);
    assert_eq!(s.classify_b([2.1, 1.0]).unwrap(), WorldSide::Upper);
}
#[test]
fn restricted_original_faces() {
    let (a, b) = pair();
    let s = GraphIntersection::new(&a, &b, Direction::U).unwrap();
    let j = s.face_a_jet(WorldSide::Lower, [0.1, 0.5], 2).unwrap();
    assert_eq!(j, a.jet_ordered(0.1, 0.5, 2).unwrap());
    assert!(s.face_a_jet(WorldSide::Upper, [0.1, 0.5], 2).is_err());
    assert!(s.face_b_jet(WorldSide::Lower, [0.9, 0.5], 0).is_err());
}
#[test]
fn world_y_section_and_swapped_pair() {
    let (a, b) = pair();
    let a = changed(&a, |p| [p[1], p[0], p[2]]);
    let b = changed(&b, |p| [p[1], p[0], p[2]]);
    // Swap native axes too, restoring the admitted X-control ordering.
    let m = UvAffineMap::new([[0.0, 1.0]; 2], [[0.0, 1.0]; 2], true, [false; 2]).unwrap();
    let a = reparameterize(&a, &m).unwrap();
    let b = reparameterize(&b, &m).unwrap();
    let before = a.clone();
    let s = GraphIntersection::new(&b, &a, Direction::V).unwrap();
    let j = s.jet(5.0, 3).unwrap();
    close(j.xyz[0][0], 5.0);
    close(j.xyz[0][1], 4.5 / 1.25);
    assert_eq!(a, before);
}
