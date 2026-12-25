use witness_x::network::{Edge, EdgeRef, Edit, NetworkError, Seam};
use witness_x::nurbs::{Axis, Surface};
use witness_x::refine::{align_pair, insert_knot, Direction};
use witness_x::spline_network::{SplineDocument, SplineNetwork};

fn sheet(right: bool) -> Surface {
    let u = Axis::new(2, vec![2.0, 2.0, 2.0, 5.0, 5.0, 5.0]).unwrap();
    let v = Axis::new(
        2,
        if right {
            vec![10.0, 10.0, 10.0, 18.0, 20.0, 20.0, 20.0]
        } else {
            vec![0.0, 0.0, 0.0, 0.6, 1.0, 1.0, 1.0]
        },
    )
    .unwrap();
    let mut poles = Vec::new();
    for j in 0..v.pole_count() {
        let g = (v.knots()[j + 1] + v.knots()[j + 2]) / 2.0;
        let t = if right { (20.0 - g) / 10.0 } else { g };
        for i in 0..3 {
            poles.push([
                100.0 * i as f64 / 2.0 + if right { 100.0 } else { 0.0 },
                120.0 * t,
                0.0,
            ]);
        }
    }
    Surface::new(u, v, poles, vec![1.0; 12]).unwrap()
}

fn check_geometry(a: &Surface, b: &Surface) {
    let (u, v) = a.axes();
    for i in 0..=9 {
        for j in 0..=9 {
            let [x, y] = u.domain();
            let [s, t] = v.domain();
            let a = a
                .jet(x + (y - x) * i as f64 / 9.0, s + (t - s) * j as f64 / 9.0)
                .unwrap();
            let b = b
                .jet(x + (y - x) * i as f64 / 9.0, s + (t - s) * j as f64 / 9.0)
                .unwrap();
            for (r, row) in a.iter().enumerate() {
                for (q, pt) in row.iter().enumerate().take(4 - r) {
                    for (x, y) in pt.iter().zip(b[r][q]) {
                        assert!((x - y).abs() < 1e-7, "jet changed: {x} {y}");
                    }
                }
            }
        }
    }
}

#[test]
fn rational_refinement_preserves_jets_and_native_domains() {
    let s = sheet(false);
    let (u, v) = s.axes();
    let weights = (0..12).map(|i| 0.7 + 0.02 * i as f64).collect();
    let poles = s
        .poles()
        .iter()
        .enumerate()
        .map(|(i, p)| [p[0], p[1], (i as f64).sin() * 8.0])
        .collect();
    let s = Surface::new(u.clone(), v.clone(), poles, weights).unwrap();
    let t = insert_knot(&s, Direction::U, 3.1).unwrap();
    let t = insert_knot(&t, Direction::V, 0.4).unwrap();
    check_geometry(&s, &t);
    assert_eq!(t.axes().0.pole_count(), 4);
    assert_eq!(t.axes().1.pole_count(), 5);
    assert_eq!(s.axes().0.domain(), t.axes().0.domain());
    assert!(insert_knot(&s, Direction::U, 2.0).is_err());
    assert!(insert_knot(&s, Direction::V, f64::NAN).is_err());
    let t = insert_knot(&s, Direction::V, 0.6).unwrap();
    assert!(insert_knot(&t, Direction::V, 0.6).is_err());
}

#[test]
fn align_reversed_mismatched_knots_before_connected_edit() {
    let a = sheet(false);
    let b = sheet(true);
    let seam = Seam {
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
        widths: [100.0, 100.0],
    };
    assert!(matches!(
        SplineNetwork::new(vec![a.clone(), b.clone()], vec![seam]),
        Err(NetworkError::Unsupported)
    ));
    let (x, y) = align_pair(&a, Edge::UMax, &b, Edge::UMin, true).unwrap();
    check_geometry(&a, &x);
    check_geometry(&b, &y);
    assert_eq!(x.axes().1.pole_count(), 5);
    assert_eq!(y.axes().1.pole_count(), 5);
    let n = SplineNetwork::new(vec![x, y], vec![seam]).unwrap();
    let edits = [Edit::Point {
        patch: 0,
        uv: [5.0, 0.5],
        target: [100.0, 60.0, 6.0],
    }];
    let c = n.propose(&edits).unwrap();
    assert!(c.max_seam_residual <= 1e-8);
    assert!(c.max_edit_residual <= 1e-8);
}

#[test]
fn multi_span_document_rejects_stale_and_foreign_proposals_and_undoes() {
    let s = sheet(false);
    let n = SplineNetwork::new(vec![s.clone()], vec![]).unwrap();
    let mut d = SplineDocument::new(n.clone()).unwrap();
    let other = SplineDocument::new(n).unwrap();
    let edits = [Edit::Point {
        patch: 0,
        uv: [3.5, 0.5],
        target: [50.0, 60.0, 7.0],
    }];
    let p = d.preview(&edits).unwrap();
    let stale = d.preview(&edits).unwrap();
    assert_eq!(d.network().surfaces(), std::slice::from_ref(&s));
    assert_eq!(
        d.commit(other.preview(&edits).unwrap()),
        Err(NetworkError::StaleProposal)
    );
    let expected = p.candidate().surfaces.clone();
    d.commit(p).unwrap();
    assert_eq!(d.network().surfaces(), expected);
    assert_eq!(d.commit(stale), Err(NetworkError::StaleProposal));
    d.undo().unwrap();
    assert_eq!(d.revision(), 2);
    assert_eq!(d.network().surfaces(), &[s]);
}
