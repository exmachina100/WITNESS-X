use witness_x::nurbs::{Axis, Surface};
use witness_x::refine::{elevate_degree, Direction};

fn fixture() -> Surface {
    let u = Axis::new(
        3,
        vec![2.0, 2.0, 2.0, 2.0, 2.7, 4.2, 4.2, 5.0, 5.0, 5.0, 5.0],
    )
    .unwrap();
    let v = Axis::new(2, vec![-2.0, -2.0, -2.0, 0.0, 3.0, 3.0, 3.0]).unwrap();
    let count = u.pole_count() * v.pole_count();
    let poles = (0..count)
        .map(|i| {
            let x = (i % u.pole_count()) as f64;
            let y = (i / u.pole_count()) as f64;
            [25.0 * x, 35.0 * y, 8.0 * (x * 0.6 + y * 0.4).sin()]
        })
        .collect();
    let weights = (0..count).map(|i| 0.7 + 0.01 * (i % 11) as f64).collect();
    Surface::new(u, v, poles, weights).unwrap()
}

#[test]
fn multi_span_elevation_preserves_shape_and_continuity_multiplicity() {
    let a = fixture();
    let b = elevate_degree(&a, Direction::U).unwrap();
    let c = elevate_degree(&b, Direction::V).unwrap();
    assert_eq!(c.axes().0.degree(), 4);
    assert_eq!(c.axes().1.degree(), 3);
    assert_eq!(
        c.axes().0.knots(),
        &[2.0, 2.0, 2.0, 2.0, 2.0, 2.7, 2.7, 4.2, 4.2, 4.2, 5.0, 5.0, 5.0, 5.0, 5.0]
    );
    assert_eq!(
        c.axes().1.knots(),
        &[-2.0, -2.0, -2.0, -2.0, 0.0, 0.0, 3.0, 3.0, 3.0, 3.0]
    );
    for u in [
        2.0,
        2.3,
        2.7 - 1e-6,
        2.7,
        2.7 + 1e-6,
        3.4,
        4.2 - 1e-6,
        4.2,
        4.2 + 1e-6,
        4.8,
        5.0,
    ] {
        for v in [-2.0, -1.2, -1e-6, 0.0, 1e-6, 1.5, 3.0] {
            let x = a.jet(u, v).unwrap();
            let y = c.jet(u, v).unwrap();
            for (i, row) in x.iter().enumerate() {
                for (j, p) in row.iter().enumerate().take(4 - i) {
                    for (m, n) in p.iter().zip(y[i][j]) {
                        assert!(
                            (m - n).abs() < 1e-7,
                            "jet ({i},{j}) at ({u},{v}): {m} != {n}"
                        );
                    }
                }
            }
        }
    }
    assert_eq!(a, fixture());
}

#[test]
fn linear_multispan_corner_survives_elevation() {
    let u = Axis::new(1, vec![0.0, 0.0, 0.3, 1.0, 1.0]).unwrap();
    let v = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let poles = [0.0, 10.0]
        .into_iter()
        .flat_map(|y| [[0.0, y, 0.0], [3.0, y, 2.0], [10.0, y, 0.0]])
        .collect();
    let s = Surface::new(u, v, poles, vec![1.0; 6]).unwrap();
    let t = elevate_degree(&s, Direction::U).unwrap();
    assert_eq!(
        t.axes().0.knots(),
        &[0.0, 0.0, 0.0, 0.3, 0.3, 1.0, 1.0, 1.0]
    );
    for u in [0.0, 0.2, 0.3, 0.5, 1.0] {
        let a = s.jet(u, 0.5).unwrap();
        let b = t.jet(u, 0.5).unwrap();
        for (i, row) in a.iter().enumerate() {
            for (j, p) in row.iter().enumerate().take(4 - i) {
                for (x, y) in p.iter().zip(b[i][j]) {
                    assert!((x - y).abs() < 1e-7);
                }
            }
        }
    }
}
