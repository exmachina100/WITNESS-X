//! Regression against the original dense recurrence, including both knot sides.
use witness_x::{
    nurbs::{Axis, IsoCurve, Surface},
    Error,
};
fn dense(axis: &Axis, t: f64, order: usize) -> Result<Vec<[f64; 4]>, Error> {
    if order > 3 {
        return Err(Error::InvalidInput);
    }
    let [start, end] = axis.domain();
    if !(start..=end).contains(&t) {
        return Err(Error::InvalidInput);
    }
    let span = if t == end {
        axis.pole_count() - 1
    } else {
        axis.knots().partition_point(|k| *k <= t) - 1
    };
    let mut old = vec![[0.0; 4]; axis.knots().len() - 1];
    old[span][0] = 1.0;
    for degree in 1..=axis.degree() {
        let mut next = vec![[0.0; 4]; old.len() - 1];
        for (i, dest) in next
            .iter_mut()
            .enumerate()
            .take(span + 1)
            .skip(span.saturating_sub(degree))
        {
            let a = axis.knots()[i + degree] - axis.knots()[i];
            let b = axis.knots()[i + degree + 1] - axis.knots()[i + 1];
            if a > 0.0 && old[i][0] != 0.0 {
                dest[0] += ((t - axis.knots()[i]) / a) * old[i][0];
            }
            if b > 0.0 && old[i + 1][0] != 0.0 {
                dest[0] += ((axis.knots()[i + degree + 1] - t) / b) * old[i + 1][0];
            }
            for (order, value) in dest.iter_mut().enumerate().take(order + 1).skip(1) {
                if order > degree {
                    break;
                }
                if a > 0.0 && old[i][order - 1] != 0.0 {
                    *value += (degree as f64 / a) * old[i][order - 1];
                }
                if b > 0.0 && old[i + 1][order - 1] != 0.0 {
                    *value -= (degree as f64 / b) * old[i + 1][order - 1];
                }
            }
        }
        old = next;
    }
    if !old.iter().flatten().all(|x| x.is_finite()) {
        return Err(Error::Singular);
    }
    Ok(old)
}
#[test]
fn matches_dense_basis_all_degrees_and_repeated_knots() {
    for d in 1..=12 {
        let mut knots = vec![-2.; d + 1];
        knots.extend(vec![-0.5; d]);
        knots.extend([0.2, 1.7]);
        knots.extend(vec![4.; d + 1]);
        let a = Axis::new(d, knots).unwrap();
        for t in [
            -2.,
            -1.5,
            -0.5 - 1e-12,
            -0.5,
            -0.5 + 1e-12,
            0.2,
            1.7,
            3.9,
            4.,
        ] {
            for o in 0..=3 {
                let expected = dense(&a, t, o).unwrap();
                let actual = a.basis_derivatives(t, o).unwrap();
                for (p, q) in actual.iter().flatten().zip(expected.iter().flatten()) {
                    assert_eq!(p.to_bits(), q.to_bits());
                }
            }
        }
        assert!(a.basis_derivatives(f64::NAN, 0).is_err());
        assert!(a.basis_derivatives(-2.1, 0).is_err());
        assert!(a.basis_derivatives(0., 4).is_err());
    }
}
#[test]
fn distant_nonunit_weight_preserves_rational_contract_and_sparse_indices() {
    let n = 256;
    let mut knots = vec![0.; 4];
    knots.extend((1..n - 3).map(|i| i as f64 / (n - 3) as f64));
    knots.extend([1.; 4]);
    let a = Axis::new(3, knots).unwrap();
    let poles: Vec<_> = (0..n * n)
        .map(|k| [(k % n) as f64, (k / n) as f64, 0.])
        .collect();
    let mut weights = vec![1.; n * n];
    weights[0] = 0.75;
    let s = Surface::new(a.clone(), a.clone(), poles, weights).unwrap();
    for (u, v) in [(0., 0.), (0.5, 0.6), (1., 1.)] {
        let sensitivities = s.pole_sensitivities(u, v).unwrap();
        assert!(sensitivities.len() <= 16);
        assert!(sensitivities.windows(2).all(|w| w[0].index < w[1].index));
        let jet = s.jet(u, v).unwrap();
        for (i, row) in jet.iter().enumerate() {
            for (j, point) in row.iter().enumerate().take(4 - i) {
                for (c, coordinate) in point.iter().enumerate() {
                    let reconstructed: f64 = sensitivities
                        .iter()
                        .map(|x| x.jet[i][j] * s.poles()[x.index][c])
                        .sum();
                    let tol = 1e-6 * (1. + coordinate.abs());
                    assert!((reconstructed - coordinate).abs() <= tol);
                }
            }
        }
        let curve = IsoCurve::new(
            a.clone(),
            (0..n).map(|k| [k as f64, 0., 0.]).collect(),
            vec![1.; n],
        )
        .unwrap();
        assert!(curve
            .jet(u)
            .unwrap()
            .iter()
            .flatten()
            .all(|x| x.is_finite()));
    }
}
