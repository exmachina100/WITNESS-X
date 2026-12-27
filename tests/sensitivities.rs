use witness_x::nurbs::{Axis, Surface};

fn fixture() -> Surface {
    let u = Axis::new(
        3,
        vec![2.0, 2.0, 2.0, 2.0, 2.7, 4.2, 4.2, 5.0, 5.0, 5.0, 5.0],
    )
    .unwrap();
    let v = Axis::new(2, vec![-2.0, -2.0, -2.0, 0.0, 3.0, 3.0, 3.0]).unwrap();
    let count = u.pole_count() * v.pole_count();
    let poles = (0..count)
        .map(|i| [i as f64, (i as f64).sin(), (i as f64).cos()])
        .collect();
    let weights = (0..count).map(|i| 0.5 + 0.02 * (i % 13) as f64).collect();
    Surface::new(u, v, poles, weights).unwrap()
}

#[test]
fn sparse_analytic_pole_derivatives_reconstruct_surface_jet() {
    let s = fixture();
    for u in [2.0, 2.3, 2.7, 4.2, 4.8, 5.0] {
        for v in [-2.0, -1.0, 0.0, 2.0, 3.0] {
            let terms = s.pole_sensitivities(u, v).unwrap();
            assert!(terms.len() <= 12);
            assert!(terms.windows(2).all(|w| w[0].index < w[1].index));
            let actual = s.jet(u, v).unwrap();
            for (a, row) in actual.iter().enumerate() {
                for (b, point) in row.iter().enumerate().take(4 - a) {
                    let sum: f64 = terms.iter().map(|t| t.jet[a][b]).sum();
                    let expected = if a + b == 0 { 1.0 } else { 0.0 };
                    assert!((sum - expected).abs() < 1e-8);
                    for (k, expected) in point.iter().enumerate() {
                        let reconstructed: f64 = terms
                            .iter()
                            .map(|t| t.jet[a][b] * s.poles()[t.index][k])
                            .sum();
                        assert!((reconstructed - expected).abs() < 1e-8);
                    }
                }
            }
        }
    }
}

#[test]
fn pole_sensitivity_predicts_finite_edit_with_fixed_weights() {
    let s = fixture();
    let (u, v) = (3.1, 0.4);
    let terms = s.pole_sensitivities(u, v).unwrap();
    let term = &terms[terms.len() / 2];
    let mut poles = s.poles().to_vec();
    poles[term.index][2] += 0.25;
    let changed = Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        poles,
        s.weights().to_vec(),
    )
    .unwrap();
    let a = s.jet(u, v).unwrap();
    let b = changed.jet(u, v).unwrap();
    for i in 0..4 {
        for j in 0..4 - i {
            assert!((b[i][j][2] - a[i][j][2] - 0.25 * term.jet[i][j]).abs() < 1e-8);
        }
    }
    assert!(s.pole_sensitivities(f64::NAN, v).is_err());
    assert!(s.pole_sensitivities(u, 9.0).is_err());
}
