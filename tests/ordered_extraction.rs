use witness_x::nurbs::{Axis, Surface};
use witness_x::refine::{bezier_cells, insert_knot, restrict_surface, split_surface, Direction};

fn axis() -> Axis {
    Axis::new(2, vec![2.0, 2.0, 2.0, 3.0, 4.0, 4.0, 4.0]).unwrap()
}
fn surface() -> Surface {
    let u = axis();
    let v = Axis::new(2, vec![-3.0, -3.0, -3.0, 5.0, 5.0, 5.0]).unwrap();
    let mut p = Vec::new();
    let mut w = Vec::new();
    for j in 0..3 {
        for i in 0..4 {
            p.push([i as f64 * 10.0, j as f64 * 5.0, (i * j) as f64]);
            w.push(1.0 + (i + j) as f64 * 0.125);
        }
    }
    Surface::new(u, v, p, w).unwrap()
}
fn tiny() -> Surface {
    let u = Axis::new(3, vec![0.0, 0.0, 0.0, 0.0, 1e-110, 1e-110, 1e-110, 1e-110]).unwrap();
    let v = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let p = (0..8)
        .map(|i| [(i % 4) as f64, (i / 4) as f64, 0.0])
        .collect();
    Surface::new(u, v, p, vec![1.0; 8]).unwrap()
}
fn close(a: [f64; 3], b: [f64; 3]) {
    assert!(
        a.iter().zip(b).all(|(x, y)| (x - y).abs() <= 1e-8),
        "{a:?} != {b:?}"
    );
}
fn compare_at(s: &Surface, t: &Surface, u: f64, v: f64) {
    let a = s.jet(u, v).unwrap();
    let b = t.jet(u, v).unwrap();
    for i in 0..=3 {
        for k in 0..=3 - i {
            close(a[i][k], b[i][k]);
        }
    }
}
#[test]
fn ordered_basis_zero_through_three() {
    let a = axis();
    let full = a.basis_derivatives(2.5, 3).unwrap();
    for order in 0..=3 {
        let b = a.basis_derivatives(2.5, order).unwrap();
        for (x, y) in b.iter().zip(&full) {
            for i in 0..=3 {
                assert_eq!(x[i], if i <= order { y[i] } else { 0.0 });
            }
        }
    }
}
#[test]
fn invalid_basis_order_and_domain() {
    let a = axis();
    assert!(a.basis_derivatives(3.0, 4).is_err());
    assert!(a.basis_derivatives(f64::NAN, 0).is_err());
    assert!(a.basis_derivatives(1.0, 0).is_err());
}
#[test]
fn local_active_support_is_sparse() {
    let a = Axis::new(2, vec![0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0]).unwrap();
    let b = a.basis_derivatives(0.125, 3).unwrap();
    assert!(b[3..].iter().flatten().all(|x| *x == 0.0));
    assert_eq!(b.iter().filter(|x| x[0] > 0.0).count(), 3);
}
#[test]
fn position_does_not_require_high_derivatives() {
    let s = tiny();
    let p = s.jet_ordered(0.5e-110, 0.5, 0).unwrap();
    close(p[0][0], [1.5, 0.5, 0.0]);
    assert!(s.jet(0.5e-110, 0.5).is_err());
}
#[test]
fn first_order_remains_finite() {
    let j = tiny().jet_ordered(0.5e-110, 0.5, 1).unwrap();
    assert!((j[1][0][0] * 1e-110 - 3.0).abs() < 1e-12);
    close(j[0][1], [0.0, 1.0, 0.0]);
}
#[test]
fn second_order_remains_finite() {
    let j = tiny().jet_ordered(0.5e-110, 0.5, 2).unwrap();
    assert!(j[2][0].iter().all(|x| x.is_finite()));
    assert_eq!(j[3][0], [0.0; 3]);
}
#[test]
fn legacy_full_jet_equivalence() {
    let s = surface();
    assert_eq!(
        s.jet_ordered(2.5, 0.0, 3).unwrap(),
        s.jet(2.5, 0.0).unwrap()
    );
    assert!(s.jet_ordered(2.5, 0.0, 4).is_err());
}
#[test]
fn ordered_pole_sensitivities_reconstruct_requested_jet() {
    let s = surface();
    for order in 0..=3 {
        let j = s.jet_ordered(2.6, 0.1, order).unwrap();
        let terms = s.pole_sensitivities_ordered(2.6, 0.1, order).unwrap();
        for (a, row) in j.iter().enumerate().take(order + 1) {
            for (b, expected) in row.iter().enumerate().take(order - a + 1) {
                let p = std::array::from_fn(|k| {
                    terms
                        .iter()
                        .map(|t| t.jet[a][b] * s.poles()[t.index][k])
                        .sum()
                });
                close(p, *expected);
            }
        }
        assert!(terms.iter().all(|t| t.jet[3][3] == 0.0));
    }
    assert!(tiny().pole_sensitivities_ordered(0.5e-110, 0.5, 1).is_ok());
}
#[test]
fn basis_partition_at_knots_and_endpoints() {
    let a = axis();
    for x in [2.0, 2.5, 3.0, 3.5, 4.0] {
        let b = a.basis_derivatives(x, 3).unwrap();
        assert!((b.iter().map(|v| v[0]).sum::<f64>() - 1.0).abs() < 1e-12);
        for k in 1..=3 {
            assert!(b.iter().map(|v| v[k]).sum::<f64>().abs() < 1e-12);
        }
    }
}
#[test]
fn requested_order_matches_full_for_rational_surface() {
    let s = surface();
    for order in 0..=3 {
        let j = s.jet_ordered(3.25, 1.0, order).unwrap();
        let full = s.jet(3.25, 1.0).unwrap();
        for a in 0..=3 {
            for b in 0..=3 - a {
                assert_eq!(j[a][b], if a + b <= order { full[a][b] } else { [0.0; 3] });
            }
        }
    }
}
#[test]
fn split_u_preserves_shape() {
    let s = surface();
    let (a, b) = split_surface(&s, Direction::U, 2.5).unwrap();
    assert_eq!(a.axes().0.domain(), [2.0, 2.5]);
    assert_eq!(b.axes().0.domain(), [2.5, 4.0]);
    compare_at(&s, &a, 2.25, 0.0);
    compare_at(&s, &b, 3.5, 0.0);
}
#[test]
fn split_v_preserves_shape() {
    let s = surface();
    let (a, b) = split_surface(&s, Direction::V, 1.0).unwrap();
    assert_eq!(a.axes().1.domain(), [-3.0, 1.0]);
    assert_eq!(b.axes().1.domain(), [1.0, 5.0]);
    compare_at(&s, &a, 2.5, -1.0);
    compare_at(&s, &b, 2.5, 3.0);
}
#[test]
fn split_existing_knot_matches_right_limit() {
    let s = surface();
    let (a, b) = split_surface(&s, Direction::U, 3.0).unwrap();
    close(
        a.jet(3.0, 0.0).unwrap()[0][0],
        b.jet(3.0, 0.0).unwrap()[0][0],
    );
    compare_at(&s, &b, 3.0, 0.0);
    assert_eq!(a.axes().0.pole_count(), 3);
    assert_eq!(b.axes().0.pole_count(), 3);
}
#[test]
fn subdivision_native_rational_and_invalid_input() {
    let s = surface();
    let (a, b) = split_surface(&s, Direction::U, 2.75).unwrap();
    assert_eq!(a.axes().1, s.axes().1);
    assert_eq!(b.axes().1, s.axes().1);
    assert!(a.weights().iter().any(|w| *w != 1.0));
    assert!(split_surface(&s, Direction::U, 2.0).is_err());
    assert!(split_surface(&s, Direction::U, f64::NAN).is_err());
}
#[test]
fn exact_rectangular_restriction() {
    let s = surface();
    let p = restrict_surface(&s, [[2.25, 3.75], [-1.0, 3.0]]).unwrap();
    assert_eq!(p.axes().0.domain(), [2.25, 3.75]);
    assert_eq!(p.axes().1.domain(), [-1.0, 3.0]);
    compare_at(&s, &p, 2.5, 0.0);
    compare_at(&s, &p, 3.5, 2.0);
}
#[test]
fn full_restriction_and_invalid_ranges() {
    let s = surface();
    assert_eq!(restrict_surface(&s, [[2.0, 4.0], [-3.0, 5.0]]).unwrap(), s);
    assert!(restrict_surface(&s, [[3.0, 2.0], [-3.0, 5.0]]).is_err());
    assert!(restrict_surface(&s, [[1.0, 4.0], [-3.0, 5.0]]).is_err());
}
#[test]
fn bezier_cells_cover_native_knot_rectangles() {
    let s = insert_knot(&surface(), Direction::V, 1.0).unwrap();
    let cells = bezier_cells(&s).unwrap();
    assert_eq!(cells.len(), 4);
    for c in cells {
        let (u, v) = c.axes();
        assert_eq!(u.pole_count(), u.degree() + 1);
        assert_eq!(v.pole_count(), v.degree() + 1);
        let [a, b] = u.domain();
        let [d, e] = v.domain();
        compare_at(&s, &c, (a + b) * 0.5, (d + e) * 0.5);
    }
}
#[test]
fn exact_u_isocurve() {
    let s = surface();
    let c = s.iso_curve(Direction::U, 0.5).unwrap();
    assert_eq!(c.axis(), s.axes().0);
    for u in [2.0, 2.5, 3.0, 3.5, 4.0] {
        close(c.jet(u).unwrap()[0], s.jet(u, 0.5).unwrap()[0][0]);
    }
}
#[test]
fn exact_v_isocurve() {
    let s = surface();
    let c = s.iso_curve(Direction::V, 3.5).unwrap();
    assert_eq!(c.axis(), s.axes().1);
    for v in [-3.0, 0.0, 5.0] {
        close(c.jet(v).unwrap()[0], s.jet(3.5, v).unwrap()[0][0]);
    }
}
#[test]
fn isocurve_analytic_derivatives_and_errors() {
    let s = surface();
    for direction in [Direction::U, Direction::V] {
        let (fixed, t) = if direction == Direction::U {
            (0.5, 2.6)
        } else {
            (2.6, 0.5)
        };
        let c = s.iso_curve(direction, fixed).unwrap();
        let j = s.jet(2.6, 0.5).unwrap();
        let q = c.jet(t).unwrap();
        for k in 0..=3 {
            close(
                q[k],
                if direction == Direction::U {
                    j[k][0]
                } else {
                    j[0][k]
                },
            );
        }
        assert_eq!(c.jet_ordered(t, 1).unwrap()[2], [0.0; 3]);
        assert!(c.jet_ordered(t, 4).is_err());
    }
    assert!(s.iso_curve(Direction::U, 6.0).is_err());
}
