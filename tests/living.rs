use witness_x::network::{Edge, EdgeRef, Edit, Network, NetworkDocument, NetworkError, Seam};
use witness_x::Patch;

fn patch(start: f64, reverse: bool, rational: bool) -> Patch {
    let poles = std::array::from_fn(|v| {
        std::array::from_fn(|u| {
            let t = if reverse { 3 - v } else { v };
            [start + 100.0 * u as f64 / 3.0, 120.0 * t as f64 / 3.0, 0.0]
        })
    });
    let weights = std::array::from_fn(|v| {
        let t = if reverse { 3 - v } else { v };
        [if rational {
            [1.0, 0.8, 0.6, 1.0][t]
        } else {
            1.0
        }; 4]
    });
    Patch::new(poles, weights).unwrap()
}

fn seam(a: usize, b: usize, order: usize) -> Seam {
    Seam {
        a: EdgeRef {
            patch: a,
            edge: Edge::UMax,
        },
        b: EdgeRef {
            patch: b,
            edge: Edge::UMin,
        },
        reverse: true,
        order,
        widths: [100.0, 100.0],
    }
}

#[test]
fn rational_network_preserves_weights_and_c3_under_edit() {
    let patches = vec![patch(0.0, false, true), patch(100.0, true, true)];
    let n = Network::new_rational(patches.clone(), vec![seam(0, 1, 3)]).unwrap();
    let mut target = patches[0].jet(1.0, 0.45).unwrap()[0][0];
    target[2] += 12.0;
    let candidate = n
        .propose(&[Edit::Point {
            patch: 0,
            uv: [1.0, 0.45],
            target,
        }])
        .unwrap();
    for (a, b) in candidate.patches.iter().zip(&patches) {
        assert_eq!(a.weights(), b.weights());
    }
    assert!(candidate.patches[1].jet(0.2, 0.55).unwrap()[0][0][2] > 1.0);
    assert!(candidate.max_seam_residual <= 1e-8);
    assert!(candidate.max_edit_residual <= 1e-8);
    assert_eq!(n.patches(), patches);
}

#[test]
fn incompatible_denominator_jets_are_rejected() {
    let a = patch(0.0, false, true);
    let b = patch(100.0, true, false);
    assert!(matches!(
        Network::new_rational(vec![a, b], vec![seam(0, 1, 2)]),
        Err(NetworkError::Unsupported)
    ));
}

#[test]
fn network_transaction_rejects_stale_foreign_and_preserves_undo() {
    let p = patch(0.0, false, false);
    let n = Network::new(vec![p.clone()], vec![]).unwrap();
    let mut doc = NetworkDocument::new(n.clone()).unwrap();
    let other = NetworkDocument::new(n).unwrap();
    let edit = Edit::Point {
        patch: 0,
        uv: [0.5, 0.5],
        target: [50.0, 60.0, 10.0],
    };
    let first = doc.preview(&[edit]).unwrap();
    let stale = doc.preview(&[edit]).unwrap();
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.network().patches(), std::slice::from_ref(&p));
    assert_eq!(
        doc.commit(other.preview(&[edit]).unwrap()),
        Err(NetworkError::StaleProposal)
    );
    doc.commit(first).unwrap();
    assert_eq!(doc.revision(), 1);
    assert_eq!(doc.commit(stale), Err(NetworkError::StaleProposal));
    assert!(doc.network().patches()[0].jet(0.5, 0.5).unwrap()[0][0][2] > 9.99);
    doc.undo().unwrap();
    assert_eq!(doc.revision(), 2);
    assert_eq!(doc.network().patches(), &[p]);
    assert_eq!(doc.undo(), Err(NetworkError::NoUndo));
}

#[test]
fn five_patch_c3_curved_panel_uses_general_solver() {
    let baseline = witness_x::Panel::new(0.0).unwrap();
    let patches = baseline.patches().to_vec();
    let seams = (0..4)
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
            order: 3,
            widths: [200.0, 200.0],
        })
        .collect();
    let n = Network::new(patches.clone(), seams).unwrap();
    let mut edits = Vec::new();
    for (i, p) in patches.iter().enumerate() {
        for (v, row) in p.poles().iter().enumerate() {
            for (u, point) in row.iter().enumerate() {
                if v == 0 || v == 3 || (i == 0 && u == 0) || (i == 4 && u == 3) {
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
    let mut target = patches[2].jet(0.5, 0.5).unwrap()[0][0];
    target[2] += 37.0;
    edits.push(Edit::Point {
        patch: 2,
        uv: [0.5, 0.5],
        target,
    });
    let candidate = n.propose(&edits).unwrap();
    assert!(candidate.max_seam_residual <= 1e-8);
    assert!(candidate.max_edit_residual <= 1e-8);
    for (a, b) in patches.iter().zip(&candidate.patches) {
        assert!(b.jet(0.5, 0.5).unwrap()[0][0][2] - a.jet(0.5, 0.5).unwrap()[0][0][2] > 1.0);
    }
    assert_eq!(n.patches(), patches);
}
