use witness_x::network::{Edit, NetworkError};
use witness_x::nurbs::{Axis, Surface};
use witness_x::spline_network::{SplineDocument, SplineNetwork};

fn document() -> SplineDocument {
    let axis = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let poles = vec![
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [0.0, 10.0, 0.0],
        [10.0, 10.0, 0.0],
    ];
    let surface = Surface::new(axis.clone(), axis, poles, vec![1.0; 4]).unwrap();
    SplineDocument::new(SplineNetwork::new_sparse(vec![surface], vec![]).unwrap()).unwrap()
}

fn edits(z: f64) -> [Edit; 2] {
    [
        Edit::Pole {
            patch: 0,
            u: 0,
            v: 0,
            target: [0.0, 0.0, 0.0],
        },
        Edit::Point {
            patch: 0,
            uv: [0.5, 0.5],
            target: [5.0, 5.0, z],
        },
    ]
}

#[test]
fn repeated_previews_match_cold_solve_and_commit() {
    let mut doc = document();
    let original = doc.network().surfaces().to_vec();
    let drag = doc.prepare_drag(&edits(0.0)).unwrap();
    for z in [-1.0, 0.0, 2.0, 4.0] {
        let warm = drag.preview(&[[0.0, 0.0, 0.0], [5.0, 5.0, z]]).unwrap();
        let cold = doc.preview(&edits(z)).unwrap();
        assert_eq!(warm.candidate(), cold.candidate());
        assert_eq!(warm.candidate().surfaces[0].poles()[0], [0.0; 3]);
        assert_eq!(doc.revision(), 0);
        assert_eq!(doc.network().surfaces(), original.as_slice());
    }
    let proposal = drag.preview(&[[0.0; 3], [5.0, 5.0, 2.0]]).unwrap();
    let stale = drag.preview(&[[0.0; 3], [5.0, 5.0, 3.0]]).unwrap();
    drop(drag);
    doc.commit(proposal).unwrap();
    assert_eq!(doc.revision(), 1);
    assert_eq!(doc.commit(stale), Err(NetworkError::StaleProposal));
    doc.undo().unwrap();
    assert_eq!(doc.network().surfaces(), original.as_slice());
}

#[test]
fn invalid_or_inconsistent_targets_do_not_mutate() {
    let doc = document();
    let duplicate = [edits(0.0)[0]; 2];
    let drag = doc.prepare_drag(&duplicate).unwrap();
    assert!(matches!(drag.preview(&[]), Err(NetworkError::InvalidInput)));
    assert!(matches!(
        drag.preview(&[[0.0; 3], [f64::NAN, 0.0, 0.0]]),
        Err(NetworkError::InvalidInput)
    ));
    assert!(drag.preview(&[[0.0; 3], [1.0, 0.0, 0.0]]).is_err());
    assert!(drag.preview(&[[0.0; 3]; 2]).is_ok());
    assert_eq!(doc.revision(), 0);
}

#[test]
fn cache_reuses_coefficients_not_reference_or_targets() {
    let mut doc = document();
    let original = doc.network().surfaces().to_vec();
    let drag = doc.prepare_drag(&edits(0.0)).unwrap();
    assert!(!drag.reused_factors());
    let proposal = drag.preview(&[[0.0; 3], [5.0, 5.0, 2.0]]).unwrap();
    drop(drag);
    doc.commit(proposal).unwrap();

    let drag = doc.prepare_drag(&edits(3.0)).unwrap();
    assert!(drag.reused_factors());
    let warm = drag.preview(&[[0.0; 3], [5.0, 5.0, 4.0]]).unwrap();
    assert_eq!(
        warm.candidate(),
        doc.preview(&edits(4.0)).unwrap().candidate()
    );
    drop(drag);
    doc.undo().unwrap();
    assert_eq!(doc.network().surfaces(), original.as_slice());

    let drag = doc.prepare_drag(&edits(0.0)).unwrap();
    assert!(drag.reused_factors());
    drop(drag);
    let mut changed = edits(0.0);
    changed[1] = Edit::Point {
        patch: 0,
        uv: [0.25, 0.5],
        target: [2.5, 5.0, 1.0],
    };
    let drag = doc.prepare_drag(&changed).unwrap();
    assert!(!drag.reused_factors());
    let warm = drag.preview(&[[0.0; 3], [2.5, 5.0, 1.0]]).unwrap();
    assert_eq!(warm.candidate(), doc.preview(&changed).unwrap().candidate());
    drop(drag);
    assert!(!doc.prepare_drag(&edits(0.0)).unwrap().reused_factors());
    assert!(doc.prepare_drag(&edits(0.0)).unwrap().reused_factors());
    assert!(!document()
        .prepare_drag(&edits(0.0))
        .unwrap()
        .reused_factors());
}
