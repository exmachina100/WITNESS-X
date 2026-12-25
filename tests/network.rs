use witness_x::constraints::SolveError;
use witness_x::network::{Edge, EdgeRef, Edit, Network, NetworkError, Seam};
use witness_x::Patch;

fn planar(x: f64, width: f64, reverse: bool) -> Patch {
    let poles = std::array::from_fn(|v| {
        std::array::from_fn(|u| {
            let y = if reverse { 3 - v } else { v };
            [x + width * u as f64 / 3.0, 120.0 * y as f64 / 3.0, 0.0]
        })
    });
    Patch::new(poles, [[1.0; 4]; 4]).unwrap()
}

fn seam() -> Seam {
    Seam {
        a: EdgeRef {
            patch: 0,
            edge: Edge::UMax,
        },
        b: EdgeRef {
            patch: 1,
            edge: Edge::UMin,
        },
        reverse: true,
        order: 2,
        widths: [100.0, 200.0],
    }
}

#[test]
fn reversed_unequal_seam_propagates_with_fixed_perimeter() {
    let patches = vec![planar(0.0, 100.0, false), planar(100.0, 200.0, true)];
    let n = Network::new(patches.clone(), vec![seam()]).unwrap();
    let mut edits = Vec::new();
    for (i, patch) in patches.iter().enumerate() {
        for (v, row) in patch.poles().iter().enumerate() {
            for (u, point) in row.iter().enumerate() {
                if v == 0 || v == 3 || (i == 0 && u == 0) || (i == 1 && u == 3) {
                    edits.push(Edit::Pole {
                        patch: i,
                        u,
                        v,
                        target: *point,
                    });
                }
            }
        }
    }
    edits.push(Edit::Point {
        patch: 0,
        uv: [1.0, 0.5],
        target: [100.0, 60.0, 10.0],
    });
    let candidate = n.propose(&edits).unwrap();
    assert_eq!(n.patches(), patches);
    assert!(candidate.patches[1].jet(0.3, 0.5).unwrap()[0][0][2] > 0.1);
    for t in [0.0, 0.1, 0.5, 0.9, 1.0] {
        let a = candidate.patches[0].jet(1.0, t).unwrap();
        let b = candidate.patches[1].jet(0.0, 1.0 - t).unwrap();
        for (k, scale) in [(0, 1.0), (1, 100.0), (2, 10_000.0)] {
            for xyz in 0..3 {
                assert!(
                    (a[k][0][xyz] / scale - b[k][0][xyz] / (scale * 2.0_f64.powi(k as i32))).abs()
                        < 1e-8
                );
            }
        }
        for (i, patch) in candidate.patches.iter().enumerate() {
            for v in [0.0, 1.0] {
                let original = patches[i].jet(t, v).unwrap()[0][0];
                let changed = patch.jet(t, v).unwrap()[0][0];
                for (x, y) in original.into_iter().zip(changed) {
                    assert!((x - y).abs() < 1e-8);
                }
            }
        }
    }
    assert!(candidate.max_seam_residual <= 1e-8);
    assert!(candidate.max_edit_residual <= 1e-8);
}

#[test]
fn incompatible_locks_reject_candidate_without_mutation() {
    let n = Network::new(vec![planar(0.0, 100.0, false)], vec![]).unwrap();
    let locked = Edit::Pole {
        patch: 0,
        u: 1,
        v: 1,
        target: [0.0; 3],
    };
    let conflicting = Edit::Pole {
        patch: 0,
        u: 1,
        v: 1,
        target: [0.0, 0.0, 4.0],
    };
    assert_eq!(
        n.propose(&[locked, conflicting]),
        Err(NetworkError::Solve(SolveError::Infeasible))
    );
    assert_eq!(n.patches()[0], planar(0.0, 100.0, false));
}

#[test]
fn unsupported_rational_weights_and_nonmanifold_edge_are_rejected() {
    let p = planar(0.0, 100.0, false);
    let mut w = [[1.0; 4]; 4];
    w[1][1] = 0.5;
    let rational = Patch::new(*p.poles(), w).unwrap();
    assert!(matches!(
        Network::new(vec![rational], vec![]),
        Err(NetworkError::Unsupported)
    ));
    let patches = vec![p, planar(100.0, 200.0, true)];
    assert!(matches!(
        Network::new(patches, vec![seam(), seam()]),
        Err(NetworkError::InvalidInput)
    ));
}
