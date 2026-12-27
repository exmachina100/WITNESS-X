//! WX-K100 INTENT-001: protected solid edit previews, replay commits and history.
use std::time::Instant;
use witness_x::orthogonal::{
    BooleanOp, Box3, OrthogonalSolid, SolidDocument, SolidEdit, SolidGuards,
};
use witness_x::Error;

fn solid(min: [f64; 3], max: [f64; 3]) -> OrthogonalSolid {
    OrthogonalSolid::from_boxes(&[Box3::new(min, max).unwrap()]).unwrap()
}

fn main() {
    let mut times = Vec::new();
    for trial in 0..13 {
        let start = Instant::now();
        for i in 0..32 {
            let x = 8.0 * i as f64;
            let p = |v| [x + v, v, v];
            let original = solid(p(0.0), p(4.0));
            let material = solid(p(0.0), p(1.0));
            let clearance = solid(p(1.0), p(2.0));
            let initial = original.boolean(&clearance, BooleanOp::Difference).unwrap();
            let guards = SolidGuards::new(vec![material.clone()], vec![clearance.clone()]).unwrap();
            let mut doc = SolidDocument::new(initial.clone(), guards).unwrap();
            let cut = SolidEdit::new(BooleanOp::Difference, solid(p(2.5), p(3.5)));
            let reference = doc.face_ref(0).unwrap();
            let proposal = doc.preview(std::slice::from_ref(&cut)).unwrap();
            let stale = doc.preview(&[cut]).unwrap();
            assert_eq!(doc.solid(), &initial);
            assert_eq!(proposal.report().before_volume_mm3, 63.0);
            assert_eq!(proposal.report().after_volume_mm3, 62.0);
            assert_eq!(proposal.report().shell_count, 3);
            let expected = proposal.candidate().clone();
            doc.commit(proposal).unwrap();
            assert_eq!(doc.solid(), &expected);
            assert_eq!(doc.commit(stale), Err(Error::StaleProposal));
            assert!(doc.resolve_face(reference).is_err());
            assert!(doc
                .preview(&[SolidEdit::new(BooleanOp::Difference, material)])
                .is_err());
            assert!(doc
                .preview(&[SolidEdit::new(BooleanOp::Union, clearance)])
                .is_err());
            assert_eq!(doc.solid(), &expected);
            doc.undo().unwrap();
            assert_eq!(doc.solid(), &initial);
            doc.redo().unwrap();
            assert_eq!(doc.solid(), &expected);
            assert_eq!(doc.revision(), 3);
        }
        if trial >= 3 {
            times.push(start.elapsed().as_secs_f64() * 1000.0);
        }
    }
    times.sort_by(f64::total_cmp);
    println!("fixture=WX-K100-INTENT-001 status=pass documents_per_trial=32 warmups=3 trials=10");
    println!("guard_violations=0 replay_mismatches=0 history_mismatches=0");
    println!(
        "median_ms={:.6} p95_ms={:.6} competitor_comparison=untested",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
}
