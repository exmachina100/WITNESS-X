use witness_x::constraints::{SolveError, SparseFactorization};

#[test]
fn certified_redundant_rows_in_large_connected_system() {
    let n = 512;
    let mut rows = vec![
        vec![(0, 1.0), (1, -1.0)],
        vec![(1, 1.0), (2, -1.0)],
        vec![(0, 1.0), (2, -1.0)],
    ];
    rows.extend((2..n - 1).map(|i| vec![(i, 1.0), (i + 1, -1.0)]));
    let factor = SparseFactorization::new_rank_aware(n, &rows).unwrap();
    assert_eq!(factor.rank(), n - 1);
    let reference: Vec<_> = (0..n).map(|i| [(i % 13) as f64, 0.0, 2.0]).collect();
    let mut targets = vec![[0.0; 3]; rows.len()];
    let actual = factor.project(&reference, &targets).unwrap();
    let mean = reference.iter().map(|p| p[0]).sum::<f64>() / n as f64;
    assert!(actual.points.iter().all(|p| (p[0] - mean).abs() < 1e-7));
    assert!(actual.max_residual <= 1e-8);
    targets[2][0] = 1.0;
    assert_eq!(
        factor.project(&reference, &targets),
        Err(SolveError::Infeasible)
    );
    targets[0][0] = 0.25;
    targets[1][0] = 0.75;
    let actual = factor.project(&reference, &targets).unwrap();
    assert!((actual.points[0][0] - actual.points[2][0] - 1.0).abs() < 1e-8);
}

#[test]
fn near_dependence_is_not_misclassified_as_redundancy() {
    let rows = vec![vec![(0, 1.0)], vec![(0, 1.0), (1, 1e-8)]];
    assert!(matches!(
        SparseFactorization::new_rank_aware(2, &rows),
        Err(SolveError::IllConditioned)
    ));
}

#[test]
fn overdetermined_consistent_rows_are_checked_each_time() {
    let rows = vec![vec![(0, 1.0)], vec![(0, -2.0)], vec![(0, 3.0)]];
    let factor = SparseFactorization::new_rank_aware(1, &rows).unwrap();
    assert_eq!(factor.rank(), 1);
    assert_eq!(
        factor
            .project(&[[0.0; 3]], &[[1.0; 3], [-2.0; 3], [3.0; 3]])
            .unwrap()
            .points,
        vec![[1.0; 3]]
    );
    assert_eq!(
        factor.project(&[[0.0; 3]], &[[1.0; 3], [-2.0; 3], [4.0; 3]]),
        Err(SolveError::Infeasible)
    );
}
