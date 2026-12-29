#[path = "../tests/support/graph_lens_step.rs"]
mod fixture;
use fixture::{curved_lens, layers, lens};
use std::time::Instant;
use witness_x::graph_lens::{
    graph_lens_boolean, GraphLensBooleanEdit, GraphLensBooleanOp, GraphLensDocument,
    GraphLensTransactionError,
};

#[derive(Default)]
struct Evidence {
    cases: usize,
    outputs: usize,
    no_ops: usize,
    changed: usize,
    contact_collections: usize,
    stale_refusals: usize,
    undo_redo_steps: usize,
    protected_refusals: usize,
    preview_ms: Vec<f64>,
    commit_ms: Vec<f64>,
}
fn trial() -> Evidence {
    use GraphLensBooleanOp::*;
    let mut e = Evidence::default();
    for i in 0..40 {
        let (la, lb) = layers(i);
        let (a, b, op, keep_tool) = if i % 4 == 0 {
            (
                lens(i, [0., 2.], 0., 0., 0.),
                lens(i, [0., 2.], 4., 0., 0.),
                Difference,
                true,
            )
        } else {
            (
                curved_lens(i, la),
                curved_lens(i, lb),
                [Union, Intersection, Difference][i % 3],
                i % 2 == 0,
            )
        };
        let guard = lens(i, [0., 3.], 50., 25., 0.);
        let external = graph_lens_boolean(&a, &b, op, 0.001).unwrap();
        let mut d = GraphLensDocument::new(vec![a, b, guard], &[3]).unwrap();
        let original = d.bodies().clone();
        let target = d.body_ref(1).unwrap();
        let tool = d.body_ref(2).unwrap();
        let edit = GraphLensBooleanEdit {
            target,
            tool,
            op,
            keep_tool,
            tolerance_mm: 0.001,
        };
        let guard_edit = GraphLensBooleanEdit {
            target: d.body_ref(3).unwrap(),
            ..edit
        };
        assert!(matches!(
            d.preview_boolean(guard_edit),
            Err(GraphLensTransactionError::ProtectedBody(3))
        ));
        e.protected_refusals += 1;
        let old_face = d
            .face_ref(target, original[&1].solid().lower_face_id())
            .unwrap();
        let t = Instant::now();
        let p = d.preview_boolean(edit).unwrap();
        e.preview_ms.push(t.elapsed().as_secs_f64() * 1000.);
        assert_eq!(d.bodies(), &original);
        assert_eq!(d.revision(), 0);
        assert_eq!(p.report().outputs.len(), external.components.len());
        assert_eq!(p.report().volume_bounds_mm3, external.volume_bounds_mm3);
        assert_eq!(
            p.report().boundary_contact_possible,
            external.boundary_contact_possible
        );
        let candidate = p.candidate().clone();
        let expected = p.report().clone();
        let stale = d.preview_boolean(edit).unwrap();
        let t = Instant::now();
        let report = d.commit(p).unwrap();
        e.commit_ms.push(t.elapsed().as_secs_f64() * 1000.);
        assert_eq!(report, expected);
        assert_eq!(d.bodies(), &candidate);
        assert_eq!(d.bodies()[&3], original[&3]);
        if keep_tool {
            assert_eq!(d.bodies()[&2], original[&2])
        } else {
            assert!(!d.bodies().contains_key(&2))
        }
        for (o, c) in report.outputs.iter().zip(&external.components) {
            let b = &d.bodies()[&o.body_id];
            assert_eq!(b.solid().volume_bounds_mm3(), c.solid.volume_bounds_mm3());
            assert!(b.solid().enclosure_verified());
            assert_eq!(o.lower.source.body_id(), 1 + c.lower.operand as u64);
            assert_eq!(o.upper.source.body_id(), 1 + c.upper.operand as u64);
            for face in [o.lower, o.upper] {
                let source = original[&face.source.body_id()]
                    .solid()
                    .shell()
                    .faces()
                    .iter()
                    .find(|f| f.id == face.source.face_id())
                    .unwrap();
                let target = b
                    .solid()
                    .shell()
                    .faces()
                    .iter()
                    .find(|f| f.id == face.output_face_id)
                    .unwrap();
                assert_eq!(target.region, source.region);
            }
            if o.body_id != 1 {
                let p = b.provenance().unwrap();
                assert_eq!(p.lower, o.lower);
                assert_eq!(p.upper, o.upper);
                assert_eq!(
                    p.boundary_contact_possible,
                    report.boundary_contact_possible
                );
            }
            e.outputs += 1;
        }
        e.contact_collections += usize::from(report.boundary_contact_possible);
        if report.changed {
            assert_eq!(d.revision(), 1);
            assert!(matches!(
                d.commit(stale),
                Err(GraphLensTransactionError::StaleProposal)
            ));
            assert!(matches!(
                d.resolve_face(old_face),
                Err(GraphLensTransactionError::StaleReference)
            ));
            e.stale_refusals += 2;
            d.undo().unwrap();
            assert_eq!(d.bodies(), &original);
            assert_eq!(d.revision(), 2);
            d.redo().unwrap();
            assert_eq!(d.bodies(), &candidate);
            assert_eq!(d.revision(), 3);
            e.changed += 1;
            e.undo_redo_steps += 2;
        } else {
            assert_eq!(d.revision(), 0);
            assert!(d.resolve_face(old_face).is_ok());
            assert!(matches!(d.undo(), Err(GraphLensTransactionError::NoUndo)));
            e.no_ops += 1;
        }
        e.cases += 1;
    }
    e
}
fn percentile(a: &mut [f64]) -> (f64, f64) {
    a.sort_by(f64::total_cmp);
    let n = a.len();
    (
        (a[(n - 1) / 2] + a[n / 2]) * 0.5,
        a[(n * 95).div_ceil(100) - 1],
    )
}
fn main() {
    for _ in 0..3 {
        trial();
    }
    let mut e = Evidence::default();
    let mut times = Vec::new();
    let mut preview = Vec::new();
    let mut commit = Vec::new();
    for _ in 0..10 {
        let t = Instant::now();
        e = trial();
        times.push(t.elapsed().as_secs_f64() * 1000.);
        preview.extend(&e.preview_ms);
        commit.extend(&e.commit_ms);
    }
    let (m, p) = percentile(&mut times);
    let (pm, pp) = percentile(&mut preview);
    let (cm, cp) = percentile(&mut commit);
    println!("SOLID-TXN001 cases={} certified_outputs={} changed={} no_ops={} contact_collections={} stale_refusals={} undo_redo_steps={} protected_refusals={} warmups=3 trials=10 batch_median_ms={m:.6} batch_p95_ms={p:.6} preview_median_ms={pm:.6} preview_p95_ms={pp:.6} commit_median_ms={cm:.6} commit_p95_ms={cp:.6}",e.cases,e.outputs,e.changed,e.no_ops,e.contact_collections,e.stale_refusals,e.undo_redo_steps,e.protected_refusals);
}
