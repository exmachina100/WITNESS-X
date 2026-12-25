use witness_x::constraints::{solve, Constraint, SolveError};

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-8, "{a} != {b}");
}

#[test]
fn one_constraint_moves_two_poles_by_minimum_distance() {
    let reference = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
    let rows = [Constraint {
        terms: vec![(0, 0.5), (1, 0.5)],
        target: [1.0, 0.0, 8.0],
    }];
    let s = solve(&reference, &rows).unwrap();
    assert_eq!(s.rank, 1);
    close(s.points[0][2], 8.0);
    close(s.points[1][2], 8.0);
    close(s.points[0][0], 0.0);
    close(s.points[1][0], 2.0);
    assert!(s.max_residual <= 1e-8);
}

#[test]
fn protected_pole_and_coupled_edit_are_hard_constraints() {
    let reference = [[0.0; 3]; 3];
    let rows = [
        Constraint {
            terms: vec![(0, 1.0)],
            target: [0.0; 3],
        },
        Constraint {
            terms: vec![(1, 1.0), (2, -1.0)],
            target: [0.0; 3],
        },
        Constraint {
            terms: vec![(0, 0.25), (1, 0.25), (2, 0.5)],
            target: [0.0, 0.0, 9.0],
        },
    ];
    let s = solve(&reference, &rows).unwrap();
    assert_eq!(s.rank, 3);
    assert_eq!(s.points[0], [0.0; 3]);
    close(s.points[1][2], 12.0);
    close(s.points[2][2], 12.0);
}

#[test]
fn redundant_rows_are_safe_but_incompatible_rows_are_rejected() {
    let reference = [[0.0; 3]; 2];
    let mut rows = [
        Constraint {
            terms: vec![(0, 1.0), (1, 1.0)],
            target: [0.0, 0.0, 2.0],
        },
        Constraint {
            terms: vec![(0, 3.0), (1, 3.0)],
            target: [0.0, 0.0, 6.0],
        },
    ];
    assert_eq!(solve(&reference, &rows).unwrap().rank, 1);
    rows[1].target[2] += 1.0;
    assert_eq!(solve(&reference, &rows), Err(SolveError::Infeasible));
}

#[test]
fn bad_inputs_and_ill_conditioning_fail_without_mutating_reference() {
    let reference = [[0.0; 3]; 2];
    let invalid = Constraint {
        terms: vec![(2, 1.0)],
        target: [0.0; 3],
    };
    assert_eq!(solve(&reference, &[invalid]), Err(SolveError::InvalidInput));
    let rows = [
        Constraint {
            terms: vec![(0, 1.0)],
            target: [0.0; 3],
        },
        Constraint {
            terms: vec![(0, 1.0), (1, 1e-11)],
            target: [0.0, 0.0, 1.0],
        },
    ];
    assert_eq!(solve(&reference, &rows), Err(SolveError::IllConditioned));
    assert_eq!(reference, [[0.0; 3]; 2]);
}

#[test]
fn order_and_row_scale_do_not_change_the_well_conditioned_solution() {
    let reference = [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]];
    let a = Constraint {
        terms: vec![(0, 1.0), (1, 1.0)],
        target: [4.0, 6.0, 10.0],
    };
    let b = Constraint {
        terms: vec![(1, 2.0), (2, -1.0)],
        target: [0.0, 0.0, 2.0],
    };
    let x = solve(&reference, &[a.clone(), b.clone()]).unwrap();
    let scaled = Constraint {
        terms: a.terms.iter().map(|(i, c)| (*i, c * 1e5)).collect(),
        target: a.target.map(|v| v * 1e5),
    };
    let y = solve(&reference, &[b, scaled]).unwrap();
    for (p, q) in x.points.iter().zip(y.points.iter()) {
        for (u, v) in p.iter().zip(q) {
            close(*u, *v);
        }
    }
}
