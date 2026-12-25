use witness_x::constraints::{solve, Constraint, SolveError, SparseFactorization};

#[test]
fn connected_chain_of_1024_poles_projects_to_exact_mean() {
    let count = 1024;
    let terms: Vec<_> = (0..count - 1)
        .map(|i| vec![(i, 1.0), (i + 1, -1.0)])
        .collect();
    let factor = SparseFactorization::new(count, &terms).unwrap();
    assert_eq!(factor.rank(), count - 1);
    assert!(factor.factor_entries() <= 2 * count);
    let reference: Vec<_> = (0..count)
        .map(|i| [(i % 17) as f64, (i % 11) as f64, -(i as f64) / 100.0])
        .collect();
    let mean: [f64; 3] =
        std::array::from_fn(|k| reference.iter().map(|p| p[k]).sum::<f64>() / count as f64);
    let result = factor
        .project(&reference, &vec![[0.0; 3]; count - 1])
        .unwrap();
    assert!(result.max_residual <= 1e-8);
    for p in result.points {
        for (x, y) in p.iter().zip(mean) {
            assert!((x - y).abs() < 1e-7);
        }
    }
}

#[test]
fn reused_sparse_factors_match_dense_projection() {
    let terms = vec![
        vec![(0, 2.0), (1, 1.0)],
        vec![(1, 1.0), (2, -2.0)],
        vec![(0, 1.0), (2, 1.0), (3, 1.0)],
    ];
    let factor = SparseFactorization::new(5, &terms).unwrap();
    for j in 0..5 {
        let reference = [[j as f64, 2.0, 3.0]; 5];
        let targets = [[1.0, j as f64, 2.0], [0.0, 1.0, 4.0], [5.0, 2.0, 1.0]];
        let rows: Vec<_> = terms
            .iter()
            .zip(targets)
            .map(|(terms, target)| Constraint {
                terms: terms.clone(),
                target,
            })
            .collect();
        let expected = solve(&reference, &rows).unwrap();
        let actual = factor.project(&reference, &targets).unwrap();
        assert_eq!(actual.rank, expected.rank);
        assert_eq!(actual.points[4], reference[4]);
        for (a, b) in expected.points.iter().zip(actual.points) {
            for (x, y) in a.iter().zip(b) {
                assert!((x - y).abs() < 1e-8);
            }
        }
    }
}

#[test]
fn unsupported_rank_deficiency_and_invalid_rows_fail_closed() {
    assert!(matches!(
        SparseFactorization::new(2, &[vec![(0, 1.0)], vec![(0, 2.0)]]),
        Err(SolveError::IllConditioned)
    ));
    assert!(matches!(
        SparseFactorization::new(2, &[vec![(2, 1.0)]]),
        Err(SolveError::InvalidInput)
    ));
    assert!(matches!(
        SparseFactorization::new(2, &[vec![(0, 1.0), (0, -1.0)]]),
        Err(SolveError::InvalidInput)
    ));
    let factor = SparseFactorization::new(2, &[vec![(0, 1.0), (1, -1.0)]]).unwrap();
    assert_eq!(
        factor.project(&[[0.0; 3]; 2], &[]),
        Err(SolveError::InvalidInput)
    );
    assert_eq!(
        factor.project(&[[0.0; 3]; 2], &[[f64::NAN; 3]]),
        Err(SolveError::InvalidInput)
    );
}
