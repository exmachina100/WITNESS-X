use witness_x::differential::NormalAlignment;
use witness_x::network::{Edit, NetworkError};
use witness_x::nurbs::{Axis, Surface};
use witness_x::trim::{
    TrimDocument, TrimDomain, TrimJoin, TrimNetwork, TrimSeam, TrimSegment, TrimmedSurface,
};

fn fixture() -> TrimNetwork {
    let a = Axis::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    for j in 0..4 {
        for i in 0..4 {
            poles.push([100.0 * i as f64 / 3.0, 100.0 * j as f64 / 3.0, 0.0]);
            weights.push(0.8 + 0.02 * (i + j) as f64);
        }
    }
    let s = Surface::new(a.clone(), a, poles, weights).unwrap();
    let faces = [(0.1, 0.5), (0.5, 0.9)]
        .into_iter()
        .map(|(lo, hi)| {
            let domain = TrimDomain::new(
                [[0.0, 1.0]; 2],
                vec![[0.2, lo], [0.8, lo], [0.8, hi], [0.2, hi]],
                vec![],
            )
            .unwrap();
            TrimmedSurface::new(s.clone(), domain).unwrap()
        })
        .collect();
    let seam = TrimSeam {
        a: TrimSegment {
            loop_index: 0,
            segment_index: 2,
        },
        b: TrimSegment {
            loop_index: 0,
            segment_index: 0,
        },
        reverse: true,
        alignment: NormalAlignment::Same,
    };
    TrimNetwork::new(faces, vec![TrimJoin { a: 0, b: 1, seam }]).unwrap()
}

fn edits(n: &TrimNetwork) -> Vec<Edit> {
    let mut target = n.faces()[0].jet(0.5, 0.5).unwrap()[0][0];
    target[2] += 5.0;
    vec![
        Edit::Pole {
            patch: 0,
            u: 0,
            v: 0,
            target: n.faces()[0].surface().poles()[0],
        },
        Edit::Pole {
            patch: 1,
            u: 3,
            v: 3,
            target: n.faces()[1].surface().poles()[15],
        },
        Edit::Point {
            patch: 0,
            uv: [0.5, 0.5],
            target,
        },
    ]
}

#[test]
fn fixed_weight_rational_trim_join_transfers_handle_and_retains_domains() {
    let n = fixture();
    let c = n.propose(&edits(&n)).unwrap();
    assert!(c.max_position_gap_mm <= 1e-8 && c.max_edit_residual <= 1e-8);
    assert!((c.faces[1].jet(0.5, 0.5).unwrap()[0][0][2] - 5.0).abs() < 1e-8);
    for (a, b) in n.faces().iter().zip(&c.faces) {
        assert_eq!(a.domain(), b.domain());
        assert_eq!(a.surface().axes(), b.surface().axes());
        assert_eq!(a.surface().weights(), b.surface().weights());
    }
    assert_eq!(n.faces()[0].jet(0.5, 0.5).unwrap()[0][0][2], 0.0);
    for k in 0..=100 {
        let u = 0.2 + 0.6 * k as f64 / 100.0;
        let a = c.faces[0].jet(u, 0.5).unwrap()[0][0];
        let b = c.faces[1].jet(u, 0.5).unwrap()[0][0];
        assert!(a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-8));
    }
}

#[test]
fn outside_trim_handle_and_conflicting_edits_are_rejected() {
    let n = fixture();
    assert!(matches!(
        n.propose(&[Edit::Point {
            patch: 0,
            uv: [0.5, 0.7],
            target: [50.0, 70.0, 1.0]
        }]),
        Err(NetworkError::InvalidInput)
    ));
    let mut edits = edits(&n);
    edits.push(Edit::Point {
        patch: 0,
        uv: [0.5, 0.5],
        target: [50.0, 50.0, 8.0],
    });
    assert!(n.propose(&edits).is_err());
}

#[test]
fn trimmed_document_is_revision_safe_and_undo_preserves_domains() {
    let n = fixture();
    let original = n.faces().to_vec();
    let edits = edits(&n);
    let mut d = TrimDocument::new(n.clone()).unwrap();
    let p = d.preview(&edits).unwrap();
    let expected = p.candidate().faces.clone();
    let stale = d.preview(&edits).unwrap();
    let foreign = TrimDocument::new(n).unwrap().preview(&edits).unwrap();
    assert_eq!(d.network().faces(), original);
    assert_eq!(d.commit(foreign), Err(NetworkError::StaleProposal));
    d.commit(p).unwrap();
    assert_eq!(d.revision(), 1);
    assert_eq!(d.network().faces(), expected);
    assert_eq!(d.commit(stale), Err(NetworkError::StaleProposal));
    d.undo().unwrap();
    assert_eq!(d.revision(), 2);
    assert_eq!(d.network().faces(), original);
    assert_eq!(d.undo(), Err(NetworkError::NoUndo));
}

fn multispan_fixture() -> (Vec<TrimmedSurface>, Vec<TrimJoin>) {
    use witness_x::refine::{insert_knot, Direction};
    let n = fixture();
    let faces = n
        .faces()
        .iter()
        .enumerate()
        .map(|(i, f)| {
            let s =
                insert_knot(f.surface(), Direction::U, if i == 0 { 0.37 } else { 0.68 }).unwrap();
            TrimmedSurface::new(s, f.domain().clone()).unwrap()
        })
        .collect();
    (faces, n.joins().to_vec())
}

#[test]
fn multispan_trim_join_with_different_knot_partitions() {
    let (faces, joins) = multispan_fixture();
    let n = TrimNetwork::new(faces.clone(), joins).unwrap();
    let mut target = faces[0].jet(0.5, 0.5).unwrap()[0][0];
    target[2] += 4.0;
    let c = n
        .propose(&[Edit::Point {
            patch: 0,
            uv: [0.5, 0.5],
            target,
        }])
        .unwrap();
    assert!(c.max_position_gap_mm <= 1e-8);
    for i in 0..=150 {
        let u = 0.2 + 0.6 * i as f64 / 150.0;
        let p = c.faces[0].jet(u, 0.5).unwrap()[0][0];
        let q = c.faces[1].jet(u, 0.5).unwrap()[0][0];
        assert!(p.iter().zip(q).all(|(a, b)| (a - b).abs() < 1e-8));
    }
    for (a, b) in faces.iter().zip(c.faces) {
        assert_eq!(a.domain(), b.domain());
        assert_eq!(a.surface().axes(), b.surface().axes());
        assert_eq!(a.surface().weights(), b.surface().weights());
    }
}

#[test]
fn matched_native_trim_jets_preserve_geometric_g3_under_edit() {
    use witness_x::differential::compare;
    let n = fixture();
    let n = TrimNetwork::new_matched_jets(n.faces().to_vec(), n.joins().to_vec(), 3).unwrap();
    let edits = edits(&n);
    let mut d = TrimDocument::new(n).unwrap();
    let p = d.preview(&edits).unwrap();
    for i in 0..=100 {
        let u = 0.2 + 0.6 * i as f64 / 100.0;
        let a = p.candidate().faces[0].jet(u, 0.5).unwrap();
        let b = p.candidate().faces[1].jet(u, 0.5).unwrap();
        let r = compare(&a, &b, NormalAlignment::Same).unwrap();
        assert!(
            r.position_gap_mm < 1e-8
                && r.normal_angle_deg < 1e-8
                && r.shape_operator_gap < 1e-8
                && r.curvature_gradient_gap < 1e-8
        );
        for (du, row) in a.iter().enumerate() {
            for (dv, x) in row.iter().enumerate().take(4 - du) {
                assert!(x.iter().zip(b[du][dv]).all(|(x, y)| (x - y).abs() < 1e-8));
            }
        }
    }
    d.commit(p).unwrap();
    assert_eq!(d.network().matched_order(), 3);
    d.undo().unwrap();
    assert_eq!(d.network().matched_order(), 3);
}

#[test]
fn incompatible_matched_trim_metadata_fails_closed() {
    let n = fixture();
    assert!(matches!(
        TrimNetwork::new_matched_jets(n.faces().to_vec(), n.joins().to_vec(), 4),
        Err(NetworkError::InvalidInput)
    ));
    let mut joins = n.joins().to_vec();
    joins[0].seam.reverse = false;
    assert!(matches!(
        TrimNetwork::new_matched_jets(n.faces().to_vec(), joins, 3),
        Err(NetworkError::Unsupported)
    ));
    let (faces, joins) = multispan_fixture();
    assert!(matches!(
        TrimNetwork::new_matched_jets(faces, joins, 3),
        Err(NetworkError::Unsupported)
    ));
}
