use witness_x::energy::patch_energy;
use witness_x::network::{Edge, EdgeRef, Edit, Network, NetworkDocument, NetworkError, Seam};
use witness_x::optimize::{OptimizationOptions, Termination};
use witness_x::Patch;

fn fixture() -> (Network, Vec<Edit>) {
    let patches: Vec<_> = (0..2)
        .map(|i| {
            let poles = std::array::from_fn(|v| {
                std::array::from_fn(|u| {
                    let z = if v == 1 && u == 1 {
                        18.0
                    } else if v == 2 && u == 2 {
                        -12.0
                    } else {
                        0.0
                    };
                    [
                        100.0 * (i as f64 + u as f64 / 3.0),
                        100.0 * v as f64 / 3.0,
                        z,
                    ]
                })
            });
            Patch::new(poles, [[1.0; 4]; 4]).unwrap()
        })
        .collect();
    let seam = Seam {
        a: EdgeRef {
            patch: 0,
            edge: Edge::UMax,
        },
        b: EdgeRef {
            patch: 1,
            edge: Edge::UMin,
        },
        reverse: false,
        order: 1,
        widths: [100.0; 2],
    };
    let mut edits = Vec::new();
    for (i, p) in patches.iter().enumerate() {
        for (v, row) in p.poles().iter().enumerate() {
            for (u, target) in row.iter().enumerate() {
                if v == 0 || v == 3 || (i == 0 && u == 0) || (i == 1 && u == 3) {
                    edits.push(Edit::Pole {
                        patch: i,
                        u,
                        v,
                        target: *target,
                    });
                }
            }
        }
    }
    edits.push(Edit::Point {
        patch: 0,
        uv: [1.0, 0.5],
        target: [100.0, 50.0, 4.0],
    });
    (Network::new(patches, vec![seam]).unwrap(), edits)
}

fn options() -> OptimizationOptions {
    OptimizationOptions {
        iterations: 4,
        step_mm: 4.0,
        max_displacement_mm: 12.0,
        variation_length_mm: 10.0,
        subdivisions: 1,
    }
}

#[test]
fn nonlinear_energy_decreases_without_relaxing_seam_or_locks() {
    let (n, edits) = fixture();
    let before = n.propose(&edits).unwrap();
    let result = n.optimize(&edits, options()).unwrap();
    assert!(result.energy_history.len() > 1);
    assert!(result.energy_history.windows(2).all(|w| w[1] < w[0]));
    assert!(result.energy_history.last().unwrap() < &(0.95 * result.energy_history[0]));
    assert!(result.candidate.max_edit_residual <= 1e-8);
    assert!(result.candidate.max_seam_residual <= 1e-8);
    for (a, b) in before.patches.iter().zip(&result.candidate.patches) {
        for (p, q) in a.poles().iter().flatten().zip(b.poles().iter().flatten()) {
            let d = (p[0] - q[0]).hypot(p[1] - q[1]).hypot(p[2] - q[2]);
            assert!(d <= 12.0 + 1e-8);
        }
    }
    let sum = |patches: &[Patch]| -> f64 {
        patches
            .iter()
            .map(|p| {
                let e = patch_energy(p, 2).unwrap();
                e.bending + 100.0 * e.variation
            })
            .sum()
    };
    assert!(sum(&result.candidate.patches) < sum(&before.patches));
    assert_eq!(n.optimize(&edits, options()).unwrap(), result);
}

#[test]
fn completely_locked_network_does_not_move() {
    let (n, _) = fixture();
    let p = n.patches()[0].clone();
    let n = Network::new(vec![p.clone()], vec![]).unwrap();
    let mut edits = Vec::new();
    for (v, row) in p.poles().iter().enumerate() {
        for (u, target) in row.iter().enumerate() {
            edits.push(Edit::Pole {
                patch: 0,
                u,
                v,
                target: *target,
            });
        }
    }
    let r = n.optimize(&edits, options()).unwrap();
    assert_eq!(r.termination, Termination::FullyConstrained);
    assert_eq!(r.energy_history.len(), 1);
    assert_eq!(r.candidate.patches, vec![p]);
}

#[test]
fn invalid_options_and_stale_optimized_commit_are_rejected() {
    let (n, edits) = fixture();
    let mut bad = options();
    bad.max_displacement_mm = f64::NAN;
    assert!(matches!(
        n.optimize(&edits, bad),
        Err(NetworkError::InvalidInput)
    ));
    let mut doc = NetworkDocument::new(n).unwrap();
    let mut small = options();
    small.iterations = 1;
    let first = doc.preview_optimized(&edits, small).unwrap();
    let stale = doc.preview_optimized(&edits, small).unwrap();
    let expected = first.candidate().patches.clone();
    assert_eq!(doc.revision(), 0);
    doc.commit(first).unwrap();
    assert_eq!(doc.network().patches(), expected);
    assert_eq!(doc.commit(stale), Err(NetworkError::StaleProposal));
    doc.undo().unwrap();
    assert_eq!(doc.revision(), 2);
}
