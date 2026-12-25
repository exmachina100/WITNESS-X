use witness_x::energy::surface_energy;
use witness_x::network::{Edge, EdgeRef, Edit, NetworkError, Seam};
use witness_x::nurbs::{Axis, Surface};
use witness_x::optimize::{OptimizationOptions, Termination};
use witness_x::spline_network::{SplineDocument, SplineNetwork};

fn fixture() -> (SplineNetwork, Vec<Edit>) {
    let surfaces: Vec<_> = (0..2)
        .map(|patch| {
            let u = Axis::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]).unwrap();
            let v = Axis::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap();
            let mut poles = Vec::new();
            let mut weights = Vec::new();
            for j in 0..5 {
                let y = v.knots()[j + 1..j + 4].iter().sum::<f64>() / 3.0;
                for i in 0..5 {
                    let x = u.knots()[i + 1..i + 4].iter().sum::<f64>() / 3.0;
                    let z = if i == 1 && j == 1 {
                        12.0
                    } else if i == 3 && j == 3 {
                        -8.0
                    } else {
                        0.0
                    };
                    poles.push([100.0 * (patch as f64 + x), 100.0 * y, z]);
                    weights.push([1.0, 0.9, 0.8, 0.9, 1.0][j]);
                }
            }
            Surface::new(u, v, poles, weights).unwrap()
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
    for (patch, s) in surfaces.iter().enumerate() {
        for v in 0..5 {
            for u in 0..5 {
                if v == 0 || v == 4 || (patch == 0 && u == 0) || (patch == 1 && u == 4) {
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
    let mut target = surfaces[0].jet(1.0, 0.5).unwrap()[0][0];
    target[2] += 4.0;
    edits.push(Edit::Point {
        patch: 0,
        uv: [1.0, 0.5],
        target,
    });
    (SplineNetwork::new(surfaces, vec![seam]).unwrap(), edits)
}

fn options() -> OptimizationOptions {
    OptimizationOptions {
        iterations: 3,
        step_mm: 4.0,
        max_displacement_mm: 12.0,
        variation_length_mm: 10.0,
        subdivisions: 1,
    }
}

#[test]
fn rational_multispan_descent_preserves_constraints_and_native_bases() {
    let (n, edits) = fixture();
    let baseline = n.propose(&edits).unwrap();
    let result = n.optimize(&edits, options()).unwrap();
    assert!(result.energy_history.len() > 1);
    assert!(result.energy_history.windows(2).all(|w| w[1] < w[0]));
    assert!(result.energy_history.last().unwrap() < &(0.95 * result.energy_history[0]));
    assert!(result.candidate.max_edit_residual <= 1e-8);
    assert!(result.candidate.max_seam_residual <= 1e-8);
    for (a, b) in baseline.surfaces.iter().zip(&result.candidate.surfaces) {
        assert_eq!(a.axes(), b.axes());
        assert_eq!(a.weights(), b.weights());
        for (p, q) in a.poles().iter().zip(b.poles()) {
            assert!((p[0] - q[0]).hypot(p[1] - q[1]).hypot(p[2] - q[2]) <= 12.0 + 1e-8);
        }
    }
    let energy = |surfaces: &[Surface]| -> f64 {
        surfaces
            .iter()
            .map(|s| {
                let e = surface_energy(s, 2).unwrap();
                e.bending + 100.0 * e.variation
            })
            .sum()
    };
    assert!(energy(&result.candidate.surfaces) < energy(&baseline.surfaces));
    assert_eq!(n.optimize(&edits, options()).unwrap(), result);
}

#[test]
fn fully_locked_and_invalid_options() {
    let (n, _) = fixture();
    let s = n.surfaces()[0].clone();
    let n = SplineNetwork::new(vec![s.clone()], vec![]).unwrap();
    let edits: Vec<_> = s
        .poles()
        .iter()
        .enumerate()
        .map(|(i, p)| Edit::Pole {
            patch: 0,
            u: i % 5,
            v: i / 5,
            target: *p,
        })
        .collect();
    let r = n.optimize(&edits, options()).unwrap();
    assert_eq!(r.termination, Termination::FullyConstrained);
    assert_eq!(r.candidate.surfaces, vec![s]);
    let mut bad = options();
    bad.step_mm = f64::NAN;
    assert!(matches!(
        n.optimize(&edits, bad),
        Err(NetworkError::InvalidInput)
    ));
}

#[test]
fn optimized_multispan_proposal_commits_and_undoes_with_revision_check() {
    let (n, edits) = fixture();
    let original = n.surfaces().to_vec();
    let mut doc = SplineDocument::new(n).unwrap();
    let mut opt = options();
    opt.iterations = 1;
    let p = doc.preview_optimized(&edits, opt).unwrap();
    let stale = doc.preview_optimized(&edits, opt).unwrap();
    let expected = p.candidate().surfaces.clone();
    assert_eq!(doc.network().surfaces(), original);
    doc.commit(p).unwrap();
    assert_eq!(doc.network().surfaces(), expected);
    assert_eq!(doc.commit(stale), Err(NetworkError::StaleProposal));
    doc.undo().unwrap();
    assert_eq!(doc.network().surfaces(), original);
}
