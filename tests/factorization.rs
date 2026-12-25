use witness_x::constraints::{solve, Constraint, Factorization, SolveError};

#[test]
fn reused_factors_match_fresh_solves_for_changing_targets_and_references() {
    let terms = vec![
        vec![(0, 2.0), (1, 1.0)],
        vec![(1, 1.0), (2, -1.0)],
        vec![(0, 4.0), (1, 2.0)],
    ];
    let factor = Factorization::new(4, &terms).unwrap();
    assert_eq!(factor.rank(), 2);
    for k in 0..12 {
        let t = k as f64;
        let reference = [
            [t, 1.0, 3.0],
            [0.0, 2.0, t],
            [2.0, 0.0, 0.0],
            [10.0, 20.0, 30.0],
        ];
        let targets = [[t, 4.0, 5.0], [0.0, t, 2.0], [2.0 * t, 8.0, 10.0]];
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
        assert_eq!(expected.rank, actual.rank);
        assert_eq!(actual.points[3], reference[3]);
        assert!(actual.max_residual <= 1e-8);
        for (a, b) in expected.points.iter().zip(actual.points) {
            for (x, y) in a.iter().zip(b) {
                assert!((x - y).abs() <= 1e-8);
            }
        }
    }
}

#[test]
fn redundant_target_conflicts_and_nonfinite_inputs_are_rejected_on_each_projection() {
    let factor = Factorization::new(1, &[vec![(0, 1.0)], vec![(0, 2.0)]]).unwrap();
    let reference = [[0.0; 3]];
    assert_eq!(
        factor.project(&reference, &[[1.0; 3], [3.0; 3]]),
        Err(SolveError::Infeasible)
    );
    assert_eq!(
        factor.project(&reference, &[[f64::NAN; 3], [2.0; 3]]),
        Err(SolveError::InvalidInput)
    );
    assert_eq!(
        factor.project(&reference, &[]),
        Err(SolveError::InvalidInput)
    );
    assert_eq!(
        factor
            .project(&reference, &[[1.0; 3], [2.0; 3]])
            .unwrap()
            .points,
        vec![[1.0; 3]]
    );
}

#[test]
fn malformed_or_numerically_ambiguous_factors_are_rejected() {
    assert!(matches!(
        Factorization::new(1, &[vec![(0, 1.0), (0, -1.0)]]),
        Err(SolveError::InvalidInput)
    ));
    assert!(matches!(
        Factorization::new(2, &[vec![(0, 1.0)], vec![(0, 1.0), (1, 1e-11)]]),
        Err(SolveError::IllConditioned)
    ));
}
