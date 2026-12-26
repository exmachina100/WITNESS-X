use witness_x::constraints::{PivotedFactorization, SolveError};

#[test]
fn moderate_redundant_system_projects_without_relaxing_constraints() {
    let n = 320;
    let mut rows = Vec::new();
    let mut targets = Vec::new();
    for i in 0..n - 1 {
        rows.push(vec![(i, 1.0), (i + 1, -1.0)]);
        targets.push([0.0; 3]);
    }
    for i in 0..20 {
        rows.push(vec![(i, 1.0), (i + 2, -1.0)]);
        targets.push([0.0; 3]);
    }
    let factors = PivotedFactorization::new(n, &rows).unwrap();
    let mut reference = vec![[0.0; 3]; n];
    reference[0] = [320.0, 640.0, 960.0];
    let s = factors.project(&reference, &targets).unwrap();
    assert_eq!(s.rank, n - 1);
    assert!(s.max_residual <= 1e-8);
    for p in &s.points {
        assert!(
            (p[0] - 1.0).abs() < 1e-8 && (p[1] - 2.0).abs() < 1e-8 && (p[2] - 3.0).abs() < 1e-8
        );
    }
    targets[n - 1] = [1.0, 0.0, 0.0];
    assert_eq!(
        factors.project(&reference, &targets),
        Err(SolveError::Infeasible)
    );
}

#[test]
fn pivoted_projection_rejects_ambiguous_rank() {
    let rows = vec![vec![(0, 1.0)], vec![(0, 1.0), (1, 1e-11)]];
    assert!(matches!(
        PivotedFactorization::new(2, &rows),
        Err(SolveError::IllConditioned)
    ));
}
