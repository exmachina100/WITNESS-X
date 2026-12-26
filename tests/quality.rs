use witness_x::constraints::{solve_quality, Constraint, Objective, SolveError};
use witness_x::network::{Edit, Network};
use witness_x::Patch;

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-8, "{a} != {b}");
}

#[test]
fn regional_stiffness_distributes_motion_as_inverse_weight() {
    let reference = [[0.0; 3]; 2];
    let hard = [Constraint {
        terms: vec![(0, 0.5), (1, 0.5)],
        target: [0.0, 0.0, 10.0],
    }];
    let s = solve_quality(&reference, &hard, &[1.0, 9.0], &[]).unwrap();
    close(s.points[0][2], 18.0);
    close(s.points[1][2], 2.0);
    assert_eq!(s.rank, 1);
    assert!(s.max_residual <= 1e-8);
}

#[test]
fn quadratic_fairness_cannot_relax_fixed_endpoints() {
    let reference = [[0.0; 3]; 3];
    let hard = [
        Constraint {
            terms: vec![(0, 1.0)],
            target: [0.0; 3],
        },
        Constraint {
            terms: vec![(2, 1.0)],
            target: [0.0, 0.0, 10.0],
        },
    ];
    let soft = [Objective {
        row: Constraint {
            terms: vec![(0, 1.0), (1, -2.0), (2, 1.0)],
            target: [0.0; 3],
        },
        weight: 6.0,
    }];
    let s = solve_quality(&reference, &hard, &[1.0; 3], &soft).unwrap();
    close(s.points[0][2], 0.0);
    close(s.points[1][2], 4.0);
    close(s.points[2][2], 10.0);
    assert_eq!(s.rank, 2);
}

#[test]
fn invalid_stiffness_and_conflicting_hard_rows_are_rejected() {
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
        solve_quality(&reference, &[a.clone(), b], &[1.0; 2], &[]),
        Err(SolveError::Infeasible)
    );
    assert_eq!(
        solve_quality(&reference, &[a], &[1.0, 0.0], &[]),
        Err(SolveError::InvalidInput)
    );
}

fn energy(p: &Patch) -> f64 {
    let mut e = 0.0;
    let poles = p.poles();
    for row in poles {
        for w in row.windows(3) {
            for ((a, b), c) in w[0].iter().zip(w[1]).zip(w[2]) {
                e += (a - 2.0 * b + c).powi(2);
            }
        }
    }
    for rows in poles.windows(3) {
        for ((a, b), c) in rows[0].iter().zip(rows[1].iter()).zip(rows[2].iter()) {
            for k in 0..3 {
                e += (a[k] - 2.0 * b[k] + c[k]).powi(2);
            }
        }
    }
    e
}

#[test]
fn surface_quality_reduces_control_net_bending_without_missing_handle() {
    let poles = std::array::from_fn(|v| {
        std::array::from_fn(|u| [100.0 * u as f64 / 3.0, 120.0 * v as f64 / 3.0, 0.0])
    });
    let p = Patch::new(poles, [[1.0; 4]; 4]).unwrap();
    let n = Network::new(vec![p], vec![]).unwrap();
    let edit = [Edit::Point {
        patch: 0,
        uv: [0.5, 0.5],
        target: [50.0, 60.0, 12.0],
    }];
    let ordinary = n.propose(&edit).unwrap();
    let fair = n.propose_with_quality(&edit, &[1.0; 16], 20.0).unwrap();
    assert!(energy(&fair.patches[0]) < energy(&ordinary.patches[0]) * 0.5);
    assert!(fair.max_edit_residual <= 1e-8);
}
