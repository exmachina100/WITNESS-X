use witness_x::nurbs::{Axis, Surface};
use witness_x::refine::{
    control_hull_bounds, insert_knot, projected_hull_range, remove_knot, remove_knots,
    reparameterize, surface_deviation_bound, Direction, UvAffineMap,
};
use witness_x::Jet;

fn fixture() -> Surface {
    let u = Axis::new(2, vec![2.0, 2.0, 2.0, 4.0, 4.0, 4.0]).unwrap();
    let v = Axis::new(2, vec![-3.0, -3.0, -3.0, 5.0, 5.0, 5.0]).unwrap();
    let mut p = Vec::new();
    let mut w = Vec::new();
    for j in 0..3 {
        for i in 0..3 {
            p.push([10.0 * i as f64, 5.0 * j as f64, (i * j) as f64]);
            w.push(1.0 + 0.125 * (i + j) as f64);
        }
    }
    Surface::new(u, v, p, w).unwrap()
}
fn bounds(s: &Surface) -> [[f64; 2]; 2] {
    [s.axes().0.domain(), s.axes().1.domain()]
}
fn map(s: &Surface, swap: bool, reverse: [bool; 2]) -> UvAffineMap {
    UvAffineMap::new(bounds(s), [[10.0, 14.0], [20.0, 24.0]], swap, reverse).unwrap()
}
fn close(a: [f64; 3], b: [f64; 3], tol: f64) {
    assert!(
        a.iter().zip(b).all(|(x, y)| (x - y).abs() <= tol),
        "{a:?} != {b:?}"
    );
}
fn jets(a: Jet, b: Jet) {
    for i in 0..=3 {
        for j in 0..=3 - i {
            close(a[i][j], b[i][j], 1e-8);
        }
    }
}
#[test]
fn map_admission_and_domains() {
    let s = fixture();
    let m = map(&s, false, [false; 2]);
    assert_eq!(m.source(), bounds(&s));
    assert_eq!(m.target(), [[10.0, 14.0], [20.0, 24.0]]);
    assert!(UvAffineMap::new([[1.0, 1.0], [0.0, 1.0]], m.target(), false, [false; 2]).is_err());
}
#[test]
fn map_rejects_bad_conditioning() {
    let a = [[0.0, 1.0]; 2];
    assert!(UvAffineMap::new(a, [[0.0, 1e-9], [0.0, 1.0]], false, [false; 2]).is_err());
    assert!(UvAffineMap::new(a, [[0.0, f64::INFINITY], [0.0, 1.0]], false, [false; 2]).is_err());
}
#[test]
fn native_endpoints_and_outside() {
    let m = map(&fixture(), false, [false; 2]);
    assert_eq!(m.map_point([2.0, -3.0]).unwrap(), [10.0, 20.0]);
    assert_eq!(m.map_point([4.0, 5.0]).unwrap(), [14.0, 24.0]);
    assert!(m.map_point([1.99, 0.0]).is_err());
}
#[test]
fn swapped_axes() {
    let m = map(&fixture(), true, [false; 2]);
    assert_eq!(m.map_point([2.0, 5.0]).unwrap(), [14.0, 20.0]);
    assert_eq!(m.map_point([3.0, 1.0]).unwrap(), [12.0, 22.0]);
}
#[test]
fn orientation_parity() {
    let s = fixture();
    for swap in [false, true] {
        for a in [false, true] {
            for b in [false, true] {
                let m = map(&s, swap, [a, b]);
                assert_eq!(m.reverses_orientation(), swap ^ a ^ b);
            }
        }
    }
    assert_eq!(
        map(&s, false, [true, false])
            .map_point([2.0, -3.0])
            .unwrap(),
        [14.0, 20.0]
    );
}
#[test]
fn inverse_roundtrip() {
    let s = fixture();
    for swap in [false, true] {
        for a in [false, true] {
            for b in [false, true] {
                let m = map(&s, swap, [a, b]);
                let inv = m.inverse().unwrap();
                let p = [2.75, 0.5];
                let q = inv.map_point(m.map_point(p).unwrap()).unwrap();
                assert!(p.iter().zip(q).all(|(a, b)| (a - b).abs() <= 1e-12));
            }
        }
    }
}
#[test]
fn mixed_jet_chain_rule() {
    let m = map(&fixture(), true, [true, false]);
    let mut j = [[[0.0; 3]; 4]; 4];
    j[1][2] = [2.0, 3.0, 4.0];
    j[2][1] = [1.0, 2.0, 3.0];
    let p = m.pullback_jet(&j, 3).unwrap();
    // target u=-0.5 source v; target v=2 source u.
    assert_eq!(p[2][1], [-4.0, -6.0, -8.0]);
    assert_eq!(p[1][2], [0.5, 1.0, 1.5]);
    assert_eq!(m.pullback_jet(&j, 1).unwrap()[2][1], [0.0; 3]);
    assert!(m.pullback_jet(&j, 4).is_err());
}
#[test]
fn reparameterized_rational_geometry_and_jets() {
    let s = fixture();
    for swap in [false, true] {
        for a in [false, true] {
            for b in [false, true] {
                let m = map(&s, swap, [a, b]);
                let t = reparameterize(&s, &m).unwrap();
                let uv = m.map_point([2.75, 0.5]).unwrap();
                jets(
                    s.jet(2.75, 0.5).unwrap(),
                    m.pullback_jet(&t.jet(uv[0], uv[1]).unwrap(), 3).unwrap(),
                );
            }
        }
    }
}
#[test]
fn mapped_weight_and_knot_lattice() {
    let s = insert_knot(&fixture(), Direction::U, 2.5).unwrap();
    let m = map(&s, true, [false, true]);
    let t = reparameterize(&s, &m).unwrap();
    assert_eq!(
        t.axes().1.knots(),
        &[20.0, 20.0, 20.0, 23.0, 24.0, 24.0, 24.0]
    );
    assert_eq!(t.poles()[0], s.poles()[s.axes().0.pole_count() - 1]);
    assert_eq!(t.weights()[0], s.weights()[s.axes().0.pole_count() - 1]);
}
#[test]
fn endpoint_and_collapsed_knot_rejection() {
    let s = fixture();
    let m = map(&s, true, [true, true]);
    let t = reparameterize(&s, &m).unwrap();
    let q = m.map_point([2.0, -3.0]).unwrap();
    jets(
        s.jet(2.0, -3.0).unwrap(),
        m.pullback_jet(&t.jet(q[0], q[1]).unwrap(), 3).unwrap(),
    );
    let x = insert_knot(&s, Direction::U, 2.000000000001).unwrap();
    let m = UvAffineMap::new(
        bounds(&x),
        [[1e12, 1e12 + 2.0], [-3.0, 5.0]],
        false,
        [false; 2],
    )
    .unwrap();
    assert!(reparameterize(&x, &m).is_err());
}
#[test]
fn remove_u_knot() {
    let s = fixture();
    let t = insert_knot(&s, Direction::U, 3.0).unwrap();
    let q = remove_knot(&t, Direction::U, 3.0).unwrap();
    assert_eq!(q.axes(), s.axes());
    jets(q.jet(2.75, 0.5).unwrap(), s.jet(2.75, 0.5).unwrap());
}
#[test]
fn remove_v_knot() {
    let s = fixture();
    let t = insert_knot(&s, Direction::V, 1.0).unwrap();
    let q = remove_knot(&t, Direction::V, 1.0).unwrap();
    assert_eq!(q.axes(), s.axes());
    jets(q.jet(2.75, 0.5).unwrap(), s.jet(2.75, 0.5).unwrap());
}
#[test]
fn remove_repeated_knot_one_at_a_time() {
    let s = fixture();
    let t = insert_knot(
        &insert_knot(&s, Direction::U, 3.0).unwrap(),
        Direction::U,
        3.0,
    )
    .unwrap();
    let q = remove_knot(&t, Direction::U, 3.0).unwrap();
    assert_eq!(q.axes().0.knots().iter().filter(|&&x| x == 3.0).count(), 1);
    jets(q.jet(3.25, 0.0).unwrap(), s.jet(3.25, 0.0).unwrap());
}
#[test]
fn reject_irreducible_and_endpoint_knots() {
    let s = insert_knot(&fixture(), Direction::U, 3.0).unwrap();
    let mut p = s.poles().to_vec();
    p[1][2] += 2.0;
    let q = Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        p,
        s.weights().to_vec(),
    )
    .unwrap();
    assert!(remove_knot(&q, Direction::U, 3.0).is_err());
    assert!(remove_knot(&s, Direction::U, 2.0).is_err());
    assert!(remove_knot(&s, Direction::U, 2.5).is_err());
}
#[test]
fn reconstructed_candidate_bound() {
    let s = insert_knot(&fixture(), Direction::U, 3.25).unwrap();
    let q = remove_knot(&s, Direction::U, 3.25).unwrap();
    let restored = insert_knot(&q, Direction::U, 3.25).unwrap();
    assert!(surface_deviation_bound(&s, &restored).unwrap() <= 1e-8);
}
#[test]
fn bounded_atomic_multiple_removal() {
    let s = fixture();
    let t = insert_knot(
        &insert_knot(&s, Direction::U, 3.0).unwrap(),
        Direction::V,
        1.0,
    )
    .unwrap();
    let q = remove_knots(&t, &[(Direction::U, 3.0), (Direction::V, 1.0)]).unwrap();
    assert_eq!(q.axes(), s.axes());
    assert!(remove_knots(&t, &[(Direction::U, 3.0), (Direction::U, 3.0)]).is_err());
    assert!(remove_knots(&t, &vec![(Direction::U, 3.0); 33]).is_err());
    assert_eq!(remove_knots(&t, &[]).unwrap(), t);
}
#[test]
fn compatible_basis_world_deviation() {
    let s = fixture();
    let p = s
        .poles()
        .iter()
        .map(|p| [p[0], p[1], p[2] + 0.25])
        .collect();
    let t = Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        p,
        s.weights().to_vec(),
    )
    .unwrap();
    let b = surface_deviation_bound(&s, &t).unwrap();
    assert!(b >= 0.25 - 1e-12);
    for i in 0..=8 {
        let u = 2.0 + i as f64 / 4.0;
        let a = s.jet(u, 0.5).unwrap()[0][0];
        let c = t.jet(u, 0.5).unwrap()[0][0];
        assert!((a[2] - c[2]).abs() <= b + 1e-12);
    }
    assert_eq!(surface_deviation_bound(&s, &s).unwrap(), 0.0);
    assert!(surface_deviation_bound(&s, &insert_knot(&s, Direction::U, 3.0).unwrap()).is_err());
}
#[test]
fn translated_geometry_has_local_error_bound() {
    let s = fixture();
    let translate = |q: &Surface| {
        Surface::new(
            q.axes().0.clone(),
            q.axes().1.clone(),
            q.poles()
                .iter()
                .map(|p| [p[0] + 1e9, p[1] - 1e9, p[2]])
                .collect(),
            q.weights().to_vec(),
        )
        .unwrap()
    };
    let a = translate(&s);
    let p = a
        .poles()
        .iter()
        .map(|p| [p[0], p[1], p[2] + 0.25])
        .collect();
    let b = Surface::new(
        a.axes().0.clone(),
        a.axes().1.clone(),
        p,
        a.weights().to_vec(),
    )
    .unwrap();
    let bound = surface_deviation_bound(&a, &b).unwrap();
    assert!((0.25 - 1e-12..=0.5).contains(&bound));
}
#[test]
fn positive_weight_control_hull() {
    let s = fixture();
    let b = control_hull_bounds(&s);
    assert_eq!(b, [[0.0, 20.0], [0.0, 10.0], [0.0, 4.0]]);
    for i in 0..=8 {
        let p = s.jet(2.0 + i as f64 / 4.0, 0.5).unwrap()[0][0];
        assert!((0..3).all(|k| b[k][0] <= p[k] && p[k] <= b[k][1]));
    }
}
#[test]
fn directional_hull_and_invalid_normal() {
    let s = fixture();
    assert_eq!(
        projected_hull_range(&s, [0.0, 0.0, 2.0]).unwrap(),
        [0.0, 4.0]
    );
    assert_eq!(
        projected_hull_range(&s, [-1.0, 0.0, 0.0]).unwrap(),
        [-20.0, 0.0]
    );
    assert!(projected_hull_range(&s, [0.0; 3]).is_err());
    assert!(projected_hull_range(&s, [f64::NAN, 0.0, 0.0]).is_err());
}
