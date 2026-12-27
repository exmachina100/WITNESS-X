use witness_x::orthogonal::{
    BooleanOp, Box3, OrthogonalSolid, PointLocation, SolidDocument, SolidEdit, SolidGuards,
};
use witness_x::Error;

fn s(a: [f64; 3], b: [f64; 3]) -> OrthogonalSolid {
    OrthogonalSolid::from_boxes(&[Box3::new(a, b).unwrap()]).unwrap()
}
fn base() -> OrthogonalSolid {
    s([0.0; 3], [4.0; 3])
}
fn cut() -> SolidEdit {
    SolidEdit::new(BooleanOp::Difference, s([1.0; 3], [2.0; 3]))
}
fn doc() -> SolidDocument {
    SolidDocument::new(base(), SolidGuards::default()).unwrap()
}
#[test]
fn exact_volume_containment() {
    let a = base();
    assert!(a.contains_solid(&s([0.0; 3], [1.0; 3])).unwrap());
    assert!(!a.contains_solid(&s([3.0; 3], [5.0; 3])).unwrap());
    let b = a
        .boolean(&s([1.0; 3], [2.0; 3]), BooleanOp::Difference)
        .unwrap();
    assert!(!b.contains_solid(&s([0.5; 3], [2.5; 3])).unwrap());
    assert!(a
        .contains_solid(&OrthogonalSolid::from_boxes(&[]).unwrap())
        .unwrap());
}
#[test]
fn volume_overlap_distinguishes_contact() {
    let a = base();
    assert!(!a
        .overlaps_volume(&s([4.0, 0.0, 0.0], [5.0, 1.0, 1.0]))
        .unwrap());
    assert!(a.overlaps_volume(&s([3.0; 3], [5.0; 3])).unwrap());
}
#[test]
fn guards_validate_material_and_clearance() {
    let guards =
        SolidGuards::new(vec![s([0.0; 3], [1.0; 3])], vec![s([4.0; 3], [5.0; 3])]).unwrap();
    let d = SolidDocument::new(base(), guards).unwrap();
    assert!(d
        .preview(&[SolidEdit::new(BooleanOp::Difference, s([0.0; 3], [0.5; 3]))])
        .is_err());
    assert!(d
        .preview(&[SolidEdit::new(BooleanOp::Union, s([3.5; 3], [4.5; 3]))])
        .is_err());
    assert!(d.preview(&[cut()]).is_ok());
    let g = SolidGuards::new(vec![s([4.0; 3], [5.0; 3])], vec![]).unwrap();
    assert!(SolidDocument::new(base(), g).is_err());
}
#[test]
fn revision_bound_face_identity() {
    let mut d = doc();
    let other = doc();
    let r = d.face_ref(0).unwrap();
    assert_eq!(d.resolve_face(r).unwrap(), &d.solid().faces()[0]);
    assert!(other.resolve_face(r).is_err());
    assert!(d.face_ref(usize::MAX).is_err());
    let p = d.preview(&[cut()]).unwrap();
    d.commit(p).unwrap();
    assert!(d.resolve_face(r).is_err());
    assert!(d.resolve_face(d.face_ref(0).unwrap()).is_ok());
}
#[test]
fn immutable_preview_report() {
    let d = doc();
    let before = d.solid().clone();
    let p = d.preview(&[cut()]).unwrap();
    assert_eq!(d.revision(), 0);
    assert_eq!(d.solid(), &before);
    assert_eq!(p.base_revision(), 0);
    assert_eq!(p.candidate().volume_mm3(), 63.0);
    assert_eq!(p.report().before_volume_mm3, 64.0);
    assert_eq!(p.report().after_volume_mm3, 63.0);
    assert_eq!(p.report().shell_count, 2);
}
#[test]
fn ordered_batch_atomic_failure() {
    let mut d = doc();
    let extend = SolidEdit::new(BooleanOp::Union, s([4.0, 0.0, 0.0], [5.0, 4.0, 4.0]));
    let p = d.preview(&[extend.clone(), cut()]).unwrap();
    assert_eq!(p.candidate().volume_mm3(), 79.0);
    let bad = SolidEdit::new(BooleanOp::Union, s([5.0, 4.0, 4.0], [6.0, 5.0, 5.0]));
    assert!(d.preview(&[extend, bad]).is_err());
    assert_eq!(d.solid().volume_mm3(), 64.0);
    d.commit(p).unwrap();
    assert_eq!(d.revision(), 1);
    assert_eq!(d.solid().volume_mm3(), 79.0);
}
#[test]
fn reject_stale_and_foreign_proposals() {
    let mut a = doc();
    let mut b = doc();
    let p = a.preview(&[cut()]).unwrap();
    let q = a.preview(&[cut()]).unwrap();
    assert_eq!(b.commit(p), Err(Error::StaleProposal));
    let r = a.preview(&[cut()]).unwrap();
    a.commit(q).unwrap();
    assert_eq!(a.commit(r), Err(Error::StaleProposal));
    assert_eq!(a.revision(), 1);
    assert_eq!(b.revision(), 0);
}
#[test]
fn replay_commit_matches_preview_and_topology() {
    let mut d = doc();
    let p = d.preview(&[cut()]).unwrap();
    let expected = p.candidate().clone();
    let topology = expected.topology().unwrap();
    d.commit(p).unwrap();
    assert_eq!(d.solid(), &expected);
    assert_eq!(d.solid().topology().unwrap(), topology);
    assert_eq!(
        d.solid().classify([1.5; 3]).unwrap(),
        PointLocation::Outside
    );
}
#[test]
fn undo_redo_and_branch_invalidation() {
    let mut d = doc();
    let original = d.solid().clone();
    let p = d.preview(&[cut()]).unwrap();
    let edited = p.candidate().clone();
    d.commit(p).unwrap();
    let r = d.face_ref(0).unwrap();
    d.undo().unwrap();
    assert_eq!(d.solid(), &original);
    assert_eq!(d.revision(), 2);
    assert!(d.resolve_face(r).is_err());
    d.redo().unwrap();
    assert_eq!(d.solid(), &edited);
    assert_eq!(d.revision(), 3);
    d.undo().unwrap();
    let p = d.preview(&[cut()]).unwrap();
    d.commit(p).unwrap();
    assert!(d.redo().is_err());
}
#[test]
fn bounded_history_batch_and_policy() {
    let mut d = doc();
    assert!(d.preview(&[]).is_err());
    assert!(d.preview(&vec![cut(); 17]).is_err());
    assert!(SolidGuards::new(vec![base(); 17], vec![]).is_err());
    for _ in 0..34 {
        let p = d.preview(&[cut()]).unwrap();
        d.commit(p).unwrap();
    }
    for _ in 0..32 {
        d.undo().unwrap();
    }
    assert!(d.undo().is_err());
    assert_eq!(d.revision(), 66);
    assert_eq!(d.solid().volume_mm3(), 63.0);
}
