use witness_x::{
    chronos::{ChronosDocument, ChronosError, IntentChange, IntentHandle},
    network::{Edge, EdgeRef, Edit, Seam},
    nurbs::{Axis, Surface},
};

fn fixture() -> (Vec<Surface>, Vec<Seam>, Vec<IntentHandle>, Vec<Edit>) {
    let axis = Axis::new(3, vec![0., 0., 0., 0., 0.5, 1., 1., 1., 1.]).unwrap();
    let mut surfaces = Vec::new();
    for patch in 0..2 {
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for j in 0..axis.pole_count() {
            for i in 0..axis.pole_count() {
                let x = axis.knots()[i + 1..=i + 3].iter().sum::<f64>() / 3.;
                let y = axis.knots()[j + 1..=j + 3].iter().sum::<f64>() / 3.;
                points.push([50. * (patch as f64 + x), 60. * y, 0.]);
                weights.push([1., 0.9, 0.6, 0.8, 1.][j]);
            }
        }
        surfaces.push(Surface::new(axis.clone(), axis.clone(), points, weights).unwrap());
    }
    let seams = vec![Seam {
        a: EdgeRef {
            patch: 0,
            edge: Edge::UMax,
        },
        b: EdgeRef {
            patch: 1,
            edge: Edge::UMin,
        },
        reverse: false,
        order: 2,
        widths: [50., 50.],
    }];
    let handles = vec![
        IntentHandle {
            id: 10,
            patch: 0,
            uv: [1., 0.3],
        },
        IntentHandle {
            id: 20,
            patch: 1,
            uv: [0., 0.7],
        },
        IntentHandle {
            id: 30,
            patch: 1,
            uv: [0., 0.3],
        }, // equivalent seam position across a distinct source chart
    ];
    let mut protected = Vec::new();
    for (p, s) in surfaces.iter().enumerate() {
        let nu = s.axes().0.pole_count();
        let nv = s.axes().1.pole_count();
        for v in 0..nv {
            for u in 0..nu {
                if v == 0 || v == nv - 1 || (p == 0 && u == 0) || (p == 1 && u == nu - 1) {
                    protected.push(Edit::Pole {
                        patch: p,
                        u,
                        v,
                        target: s.poles()[v * nu + u],
                    });
                }
            }
        }
    }
    (surfaces, seams, handles, protected)
}
fn doc() -> ChronosDocument {
    let (s, seams, handles, protected) = fixture();
    ChronosDocument::new(s, seams, handles, protected, vec![[0., 0., 1.]; 2]).unwrap()
}
fn change(d: &ChronosDocument, id: u64, z: f64) -> IntentChange {
    let mut p = d.original_handle_position(id).unwrap();
    p[2] += z;
    IntentChange {
        id,
        target: Some(p),
    }
}
#[test]
fn compatible_semantic_branches_merge_replay_and_undo_exact() {
    let mut d = doc();
    let original = d.surfaces("trunk").unwrap().to_vec();
    d.fork("left", "trunk").unwrap();
    d.fork("right", "trunk").unwrap();
    let a = d.preview_edit("left", &[change(&d, 10, 3.)]).unwrap();
    let left = d.commit(a).unwrap();
    let b = d.preview_edit("right", &[change(&d, 20, -2.)]).unwrap();
    let right = d.commit(b).unwrap();
    let l = d.surfaces("left").unwrap().to_vec();
    let r = d.surfaces("right").unwrap().to_vec();
    assert_eq!(d.surfaces("trunk").unwrap(), original);
    let p = d.preview_merge("left", "right").unwrap();
    assert_eq!(p.merge_base(), Some(0));
    assert_eq!(p.parents(), [left, right]);
    let combined = p.surfaces().to_vec();
    let m = d.commit(p).unwrap();
    assert_eq!(d.head("left").unwrap(), m);
    assert_eq!(d.revision_parents(m).unwrap(), [left, right]);
    assert_eq!(d.surfaces("left").unwrap(), combined);
    assert_eq!(d.surfaces("right").unwrap(), r);
    for (id, z) in [(10, 3.), (20, -2.)] {
        let actual = d.handle_position("left", id).unwrap();
        let source = d.original_handle_position(id).unwrap();
        assert!((actual[2] - source[2] - z).abs() < 1e-8);
    }
    let mut max_seam = 0_f64;
    for j in 0..=50 {
        let t = j as f64 / 50.;
        let a = combined[0].jet(1., t).unwrap();
        let b = combined[1].jet(0., t).unwrap();
        for k in 0..=2 {
            for xyz in 0..3 {
                max_seam =
                    max_seam.max((a[k][0][xyz] - b[k][0][xyz]).abs() / 50_f64.powi(k as i32));
            }
        }
    }
    assert!(max_seam < 1e-8);
    println!("chronos merge parents={left},{right} base=0 max seam {max_seam:e}");
    // Replaying the same intent map in one independent edit is bitwise identical.
    d.fork("replay", "trunk").unwrap();
    let p = d
        .preview_edit("replay", &[change(&d, 20, -2.), change(&d, 10, 3.)])
        .unwrap();
    assert_eq!(p.surfaces(), combined);
    d.commit(p).unwrap();
    d.undo("left").unwrap();
    assert_eq!(d.surfaces("left").unwrap(), l);
    d.rollback("left", 0).unwrap();
    assert_eq!(d.surfaces("left").unwrap(), original);
    assert_eq!(d.revision_surfaces(m).unwrap(), combined);
}
#[test]
fn semantic_and_geometric_conflicts_and_stale_aba_refuse_atomically() {
    let mut d = doc();
    d.fork("a", "trunk").unwrap();
    d.fork("b", "trunk").unwrap();
    d.fork("c", "trunk").unwrap();
    let a = d.preview_edit("a", &[change(&d, 10, 1.)]).unwrap();
    d.commit(a).unwrap();
    let b = d.preview_edit("b", &[change(&d, 10, -1.)]).unwrap();
    d.commit(b).unwrap();
    let c = d.preview_edit("c", &[change(&d, 30, -1.)]).unwrap();
    d.commit(c).unwrap();
    let ah = d.head("a").unwrap();
    let asurf = d.surfaces("a").unwrap().to_vec();
    assert!(matches!(
        d.preview_merge("a", "b"),
        Err(ChronosError::IntentConflict(10))
    ));
    assert!(matches!(
        d.preview_merge("a", "c"),
        Err(ChronosError::Geometry(_))
    ));
    assert_eq!(d.head("a").unwrap(), ah);
    assert_eq!(d.surfaces("a").unwrap(), asurf);
    let stale = d.preview_edit("trunk", &[change(&d, 10, 2.)]).unwrap();
    let fresh = d.preview_edit("trunk", &[change(&d, 20, 2.)]).unwrap();
    d.commit(fresh).unwrap();
    d.undo("trunk").unwrap();
    assert_eq!(d.head("trunk").unwrap(), 0);
    assert!(matches!(d.commit(stale), Err(ChronosError::StaleProposal)));
    let other = doc();
    let foreign = other
        .preview_edit("trunk", &[change(&other, 10, 1.)])
        .unwrap();
    assert!(matches!(
        d.commit(foreign),
        Err(ChronosError::StaleProposal)
    ));
}

#[test]
fn merge_base_tracks_prior_history_and_source_epoch_changes() {
    let mut d = doc();
    let initial = d.preview_edit("trunk", &[change(&d, 10, 1.)]).unwrap();
    let common = d.commit(initial).unwrap();
    d.fork("left", "trunk").unwrap();
    d.fork("right", "trunk").unwrap();
    // Removing an inherited active target is a semantic change, not an ignored edit.
    let left = d
        .preview_edit(
            "left",
            &[IntentChange {
                id: 10,
                target: None,
            }],
        )
        .unwrap();
    d.commit(left).unwrap();
    let right = d.preview_edit("right", &[change(&d, 20, 2.)]).unwrap();
    let r = d.commit(right).unwrap();
    let p = d.preview_merge("left", "right").unwrap();
    assert_eq!(p.merge_base(), Some(common));
    // The source returns to the same revision after an edit+undo, changing its epoch.
    let temporary = d.preview_edit("right", &[change(&d, 20, 3.)]).unwrap();
    d.commit(temporary).unwrap();
    d.undo("right").unwrap();
    assert_eq!(d.head("right").unwrap(), r);
    assert!(matches!(d.commit(p), Err(ChronosError::StaleProposal)));
    let p = d.preview_merge("left", "right").unwrap();
    let combined = p.surfaces().to_vec();
    d.commit(p).unwrap();
    // Direct branch from original with only the surviving handle, exact replay.
    d.fork("replay", "left").unwrap();
    d.rollback("replay", 0).unwrap();
    let direct = d.preview_edit("replay", &[change(&d, 20, 2.)]).unwrap();
    assert_eq!(direct.surfaces(), combined);
}
