use witness_x::constraints::{solve, solve_components, Constraint, SolveError};

#[test]
fn independent_pairs_scale_beyond_dense_budget() {
    let reference = vec![[0.0; 3]; 2048];
    let rows: Vec<_> = (0..1024)
        .map(|i| Constraint {
            terms: vec![(2 * i, 0.5), (2 * i + 1, 0.5)],
            target: [0.0, 0.0, i as f64],
        })
        .collect();
    let result = solve_components(&reference, &rows).unwrap();
    assert_eq!(result.rank, 1024);
    assert!(result.max_residual <= 1e-8);
    for (i, p) in result.points.iter().enumerate() {
        assert!((p[2] - (i / 2) as f64).abs() <= 1e-8);
    }
    assert_eq!(solve(&reference, &rows), Err(SolveError::InvalidInput));
}

#[test]
fn interleaved_components_match_dense_minimum_motion() {
    let reference = [[1.0, 2.0, 3.0]; 6];
    let rows = [
        Constraint {
            terms: vec![(0, 2.0), (4, 1.0), (2, 3.0), (2, -3.0)],
            target: [8.0, 9.0, 10.0],
        },
        Constraint {
            terms: vec![(1, 1.0), (3, -1.0)],
            target: [0.0, 1.0, 2.0],
        },
        Constraint {
            terms: vec![(4, 1.0), (5, 1.0)],
            target: [4.0, 5.0, 6.0],
        },
    ];
    let a = solve(&reference, &rows).unwrap();
    let b = solve_components(&reference, &rows).unwrap();
    assert_eq!(a.rank, b.rank);
    assert_eq!(b.points[2], reference[2]);
    for (p, q) in a.points.iter().zip(&b.points) {
        for (x, y) in p.iter().zip(q) {
            assert!((x - y).abs() <= 1e-8);
        }
    }
}

#[test]
fn invalid_and_conflicting_rows_are_not_silently_discarded() {
    let reference = [[0.0; 3]; 2];
    let a = Constraint {
        terms: vec![(0, 1.0)],
        target: [0.0; 3],
    };
    let b = Constraint {
        terms: vec![(0, 1.0)],
        target: [0.0, 0.0, 1.0],
    };
    assert_eq!(
        solve_components(&reference, &[a, b]),
        Err(SolveError::Infeasible)
    );
    for terms in [
        vec![(2, 1.0)],
        vec![(0, f64::NAN)],
        vec![(0, 1.0), (0, -1.0)],
    ] {
        assert_eq!(
            solve_components(
                &reference,
                &[Constraint {
                    terms,
                    target: [0.0; 3]
                }]
            ),
            Err(SolveError::InvalidInput)
        );
    }
}

#[test]
fn connected_oversize_is_explicitly_rejected() {
    let reference = vec![[0.0; 3]; 257];
    let rows: Vec<_> = (0..256)
        .map(|i| Constraint {
            terms: vec![(i, 1.0), (i + 1, -1.0)],
            target: [0.0; 3],
        })
        .collect();
    assert_eq!(
        solve_components(&reference, &rows),
        Err(SolveError::InvalidInput)
    );
}
