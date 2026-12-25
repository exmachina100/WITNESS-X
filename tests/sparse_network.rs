use witness_x::constraints::SolveError;
use witness_x::network::{Edge, EdgeRef, Edit, NetworkError, Seam};
use witness_x::nurbs::{Axis, Surface};
use witness_x::spline_network::{SplineDocument, SplineNetwork};

fn fixture(count: usize) -> (Vec<Surface>, Vec<Seam>, Vec<Edit>) {
    let axis = Axis::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let greville = [0.0, 1.0 / 6.0, 0.5, 5.0 / 6.0, 1.0];
    let surfaces: Vec<_> = (0..count)
        .map(|patch| {
            let mut poles = Vec::new();
            for v in greville {
                for u in greville {
                    poles.push([100.0 * (patch as f64 + u), 120.0 * v, 0.0]);
                }
            }
            Surface::new(axis.clone(), axis.clone(), poles, vec![1.0; 25]).unwrap()
        })
        .collect();
    let seams = (0..count - 1)
        .map(|i| Seam {
            a: EdgeRef {
                patch: i,
                edge: Edge::UMax,
            },
            b: EdgeRef {
                patch: i + 1,
                edge: Edge::UMin,
            },
            reverse: false,
            order: 2,
            widths: [100.0; 2],
        })
        .collect();
    let mut edits = Vec::new();
    for (patch, s) in surfaces.iter().enumerate() {
        for v in 0..5 {
            for u in 0..5 {
                if v == 0 || v == 4 || (patch == 0 && u == 0) || (patch == count - 1 && u == 4) {
                    edits.push(Edit::Pole {
                        patch,
                        u,
                        v,
                        target: s.poles()[v * 5 + u],
                    });
                }
            }
        }
    }
    edits.push(Edit::Point {
        patch: count / 2 - 1,
        uv: [1.0, 0.5],
        target: [100.0 * (count / 2) as f64, 60.0, 8.0],
    });
    (surfaces, seams, edits)
}

#[test]
fn sparse_network_over_dense_budget_preserves_seams_and_perimeter() {
    let (surfaces, seams, edits) = fixture(12);
    assert!(matches!(
        SplineNetwork::new(surfaces.clone(), seams.clone()),
        Err(NetworkError::InvalidInput)
    ));
    let n = SplineNetwork::new_sparse(surfaces.clone(), seams).unwrap();
    let c = n.propose(&edits).unwrap();
    assert_eq!(c.surfaces.len(), 12);
    assert!(c.max_seam_residual <= 1e-8);
    assert!(c.max_edit_residual <= 1e-8);
    assert!(c.surfaces[6].jet(0.1, 0.5).unwrap()[0][0][2] > 0.5);
    assert_eq!(n.surfaces(), surfaces);
    for (a, b) in surfaces.iter().zip(&c.surfaces) {
        assert_eq!(a.axes(), b.axes());
        assert_eq!(a.weights(), b.weights());
    }
}

#[test]
fn sparse_and_dense_geometry_match_on_small_network() {
    let (surfaces, seams, edits) = fixture(2);
    let a = SplineNetwork::new(surfaces.clone(), seams.clone())
        .unwrap()
        .propose(&edits)
        .unwrap();
    let b = SplineNetwork::new_sparse(surfaces, seams)
        .unwrap()
        .propose(&edits)
        .unwrap();
    assert_eq!(a.rank, b.rank);
    for (s, t) in a.surfaces.iter().zip(b.surfaces) {
        for (p, q) in s.poles().iter().zip(t.poles()) {
            for (x, y) in p.iter().zip(q) {
                assert!((x - y).abs() < 1e-8);
            }
        }
    }
}

#[test]
fn large_sparse_document_commit_undo_and_conflict_rejection() {
    let (surfaces, seams, mut edits) = fixture(12);
    let mut d =
        SplineDocument::new(SplineNetwork::new_sparse(surfaces.clone(), seams).unwrap()).unwrap();
    let p = d.preview(&edits).unwrap();
    let stale = d.preview(&edits).unwrap();
    let expected = p.candidate().surfaces.clone();
    d.commit(p).unwrap();
    assert_eq!(d.network().surfaces(), expected);
    assert_eq!(d.commit(stale), Err(NetworkError::StaleProposal));
    d.undo().unwrap();
    assert_eq!(d.network().surfaces(), surfaces);
    edits.push(Edit::Point {
        patch: 5,
        uv: [1.0, 0.5],
        target: [600.0, 60.0, 9.0],
    });
    assert!(matches!(
        d.preview(&edits),
        Err(NetworkError::Solve(SolveError::Infeasible))
    ));
    assert_eq!(d.revision(), 2);
    assert_eq!(d.network().surfaces(), surfaces);
}

#[test]
fn large_sparse_optimizer_reuses_constraints_and_improves_surface_energy() {
    use witness_x::energy::surface_energy;
    use witness_x::optimize::OptimizationOptions;
    let (surfaces, seams, edits) = fixture(12);
    let n = SplineNetwork::new_sparse(surfaces.clone(), seams).unwrap();
    let baseline = n.propose(&edits).unwrap();
    let options = OptimizationOptions {
        iterations: 2,
        step_mm: 4.0,
        max_displacement_mm: 10.0,
        variation_length_mm: 10.0,
        subdivisions: 1,
    };
    let result = n.optimize(&edits, options).unwrap();
    assert!(result.energy_history.len() > 1);
    assert!(result.energy_history.windows(2).all(|w| w[1] < w[0]));
    assert!(result.candidate.max_edit_residual <= 1e-8);
    assert!(result.candidate.max_seam_residual <= 1e-8);
    let objective = |surfaces: &[Surface]| -> f64 {
        surfaces
            .iter()
            .map(|s| {
                let e = surface_energy(s, 2).unwrap();
                e.bending + 100.0 * e.variation
            })
            .sum()
    };
    assert!(objective(&result.candidate.surfaces) < objective(&baseline.surfaces));
    for (a, b) in baseline.surfaces.iter().zip(&result.candidate.surfaces) {
        assert_eq!(a.axes(), b.axes());
        assert_eq!(a.weights(), b.weights());
        for (p, q) in a.poles().iter().zip(b.poles()) {
            assert!((p[0] - q[0]).hypot(p[1] - q[1]).hypot(p[2] - q[2]) <= 10.0 + 1e-8);
        }
    }
    let mut d = SplineDocument::new(n).unwrap();
    let p = d.preview_optimized(&edits, options).unwrap();
    assert_eq!(p.optimization_report(), Some(&result));
    let expected = p.candidate().surfaces.clone();
    assert_eq!(d.network().surfaces(), surfaces);
    d.commit(p).unwrap();
    assert_eq!(d.network().surfaces(), expected);
    d.undo().unwrap();
    assert_eq!(d.network().surfaces(), surfaces);
}
