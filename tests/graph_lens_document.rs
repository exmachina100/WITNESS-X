#[path = "support/graph_lens_step.rs"]
mod fixture;
use fixture::{curved_lens, layers, lens};
use witness_x::graph_lens::{
    graph_lens_boolean, GraphLensBooleanEdit, GraphLensBooleanOp, GraphLensDocument,
    GraphLensTransactionError,
};
#[test]
fn forty_revision_safe_curved_boolean_cases() {
    use GraphLensBooleanOp::*;
    for i in 0..40 {
        let (la, lb) = layers(i);
        let a = curved_lens(i, la);
        let b = curved_lens(i, lb);
        let guard = lens(i, [0., 4.], 32., 20., 0.);
        let op = [Union, Intersection, Difference][i % 3];
        let keep_tool = i % 2 == 0;
        let expected = graph_lens_boolean(&a, &b, op, 0.001).unwrap();
        let mut doc =
            GraphLensDocument::new(vec![a.clone(), b.clone(), guard.clone()], &[3]).unwrap();
        let before = doc.bodies().clone();
        let target = doc.body_ref(1).unwrap();
        let tool = doc.body_ref(2).unwrap();
        let selected = doc.face_ref(target, a.lower_face_id()).unwrap();
        let edit = GraphLensBooleanEdit {
            target,
            tool,
            op,
            keep_tool,
            tolerance_mm: 0.001,
        };
        let proposal = doc.preview_boolean(edit).unwrap();
        assert_eq!(doc.revision(), 0);
        assert_eq!(doc.bodies(), &before);
        assert_eq!(proposal.base_revision(), 0);
        assert_eq!(proposal.report().outputs.len(), expected.components.len());
        assert_eq!(
            proposal.report().boundary_contact_possible,
            expected.boundary_contact_possible
        );
        assert_eq!(
            proposal.report().volume_bounds_mm3,
            expected.volume_bounds_mm3
        );
        let preview = proposal.candidate().clone();
        let report = proposal.report().clone();
        for (o, c) in report.outputs.iter().zip(&expected.components) {
            let result = preview.get(&o.body_id).unwrap();
            let solid = result.solid();
            assert_eq!(solid.volume_bounds_mm3(), c.solid.volume_bounds_mm3());
            assert_eq!(o.lower.source.body_id(), 1 + c.lower.operand as u64);
            assert_eq!(o.upper.source.body_id(), 1 + c.upper.operand as u64);
            assert_eq!(o.lower.source.face_id(), c.lower.face_id);
            assert_eq!(o.upper.source.face_id(), c.upper.face_id);
            assert!(solid.enclosure_verified());
            assert!(solid
                .shell()
                .faces()
                .iter()
                .any(|f| f.id == o.lower.output_face_id));
            for face in [o.lower, o.upper] {
                let source = before[&face.source.body_id()]
                    .solid()
                    .shell()
                    .faces()
                    .iter()
                    .find(|f| f.id == face.source.face_id())
                    .unwrap();
                let target = solid
                    .shell()
                    .faces()
                    .iter()
                    .find(|f| f.id == face.output_face_id)
                    .unwrap();
                assert_eq!(target.region, source.region);
            }
            if o.body_id != 1 {
                assert!(result.provenance().is_some());
            }
        }
        let duplicate = doc.preview_boolean(edit).unwrap();
        assert_eq!(doc.commit(proposal).unwrap(), report);
        assert_eq!(doc.bodies(), &preview);
        assert_eq!(doc.bodies()[&3].solid(), &guard);
        if keep_tool {
            assert_eq!(doc.bodies()[&2].solid(), &b);
        } else {
            assert!(!doc.bodies().contains_key(&2));
        }
        if report.changed {
            assert_eq!(doc.revision(), 1);
            assert!(matches!(
                doc.commit(duplicate),
                Err(GraphLensTransactionError::StaleProposal)
            ));
            assert!(doc.resolve_face(selected).is_err());
            doc.undo().unwrap();
            assert_eq!(doc.bodies(), &before);
            assert_eq!(doc.revision(), 2);
            doc.redo().unwrap();
            assert_eq!(doc.bodies(), &preview);
            assert_eq!(doc.revision(), 3);
        } else {
            assert_eq!(doc.revision(), 0);
            assert!(doc.resolve_face(selected).is_ok());
            assert!(matches!(doc.undo(), Err(GraphLensTransactionError::NoUndo)));
        }
    }
}

#[test]
fn no_op_keep_tool_does_not_invalidate_references_or_eat_redo() {
    let a = lens(3, [0., 2.], 0., 0., 0.);
    let b = lens(3, [0., 2.], 4., 0., 0.);
    let mut doc = GraphLensDocument::new(vec![a, b], &[]).unwrap();
    let edit = GraphLensBooleanEdit {
        target: doc.body_ref(1).unwrap(),
        tool: doc.body_ref(2).unwrap(),
        op: GraphLensBooleanOp::Difference,
        keep_tool: true,
        tolerance_mm: 0.001,
    };
    let snapshot = doc.bodies().clone();
    let p = doc.preview_boolean(edit).unwrap();
    assert!(!p.report().changed);
    assert_eq!(p.report().outputs[0].body_id, 1);
    doc.commit(p).unwrap();
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.bodies(), &snapshot);
}

#[test]
fn foreign_proposals_and_protected_operands_refuse_without_mutation() {
    let a = lens(3, [0., 3.], 0., 0., 0.);
    let b = lens(3, [1., 4.], 0., 0., 0.);
    let mut doc = GraphLensDocument::new(vec![a.clone(), b.clone()], &[2]).unwrap();
    let other = GraphLensDocument::new(vec![a, b], &[]).unwrap();
    let mut edit = GraphLensBooleanEdit {
        target: doc.body_ref(1).unwrap(),
        tool: doc.body_ref(2).unwrap(),
        op: GraphLensBooleanOp::Union,
        keep_tool: false,
        tolerance_mm: 0.001,
    };
    let before = doc.bodies().clone();
    assert!(matches!(
        doc.preview_boolean(edit),
        Err(GraphLensTransactionError::ProtectedBody(2))
    ));
    edit.keep_tool = true;
    assert!(doc.preview_boolean(edit).is_ok());
    let foreign = other
        .preview_boolean(GraphLensBooleanEdit {
            target: other.body_ref(1).unwrap(),
            tool: other.body_ref(2).unwrap(),
            ..edit
        })
        .unwrap();
    assert!(matches!(
        doc.commit(foreign),
        Err(GraphLensTransactionError::StaleProposal)
    ));
    edit.target = other.body_ref(1).unwrap();
    assert!(matches!(
        doc.preview_boolean(edit),
        Err(GraphLensTransactionError::StaleReference)
    ));
    assert_eq!(doc.bodies(), &before);
    assert_eq!(doc.revision(), 0);
}

#[test]
fn undo_branch_does_not_recycle_retired_output_ids() {
    let a = lens(0, [0., 5.], 0., 0., 0.);
    let b = lens(0, [1., 3.], 0., 0., 0.);
    let mut doc = GraphLensDocument::new(vec![a, b], &[]).unwrap();
    let edit = |d: &GraphLensDocument| GraphLensBooleanEdit {
        target: d.body_ref(1).unwrap(),
        tool: d.body_ref(2).unwrap(),
        op: GraphLensBooleanOp::Difference,
        keep_tool: true,
        tolerance_mm: 0.001,
    };
    let p = doc.preview_boolean(edit(&doc)).unwrap();
    let ids: Vec<_> = p.report().outputs.iter().map(|o| o.body_id).collect();
    assert_eq!(ids, vec![3, 4]);
    doc.commit(p).unwrap();
    doc.undo().unwrap();
    let p = doc.preview_boolean(edit(&doc)).unwrap();
    assert_eq!(
        p.report()
            .outputs
            .iter()
            .map(|o| o.body_id)
            .collect::<Vec<_>>(),
        vec![5, 6]
    );
    doc.commit(p).unwrap();
    assert!(matches!(doc.redo(), Err(GraphLensTransactionError::NoRedo)));
}

#[test]
fn invalid_same_operand_and_incompatible_geometry_are_atomic() {
    let a = lens(0, [0., 3.], 0., 0., 0.);
    let b = lens(0, [0., 3.], 0., 0.125, 0.);
    let doc = GraphLensDocument::new(vec![a, b], &[]).unwrap();
    let before = doc.bodies().clone();
    let mut edit = GraphLensBooleanEdit {
        target: doc.body_ref(1).unwrap(),
        tool: doc.body_ref(1).unwrap(),
        op: GraphLensBooleanOp::Union,
        keep_tool: false,
        tolerance_mm: 0.001,
    };
    assert!(matches!(
        doc.preview_boolean(edit),
        Err(GraphLensTransactionError::InvalidInput)
    ));
    edit.tool = doc.body_ref(2).unwrap();
    assert!(matches!(
        doc.preview_boolean(edit),
        Err(GraphLensTransactionError::Boolean(_))
    ));
    edit.tolerance_mm = f64::NAN;
    assert!(matches!(
        doc.preview_boolean(edit),
        Err(GraphLensTransactionError::Boolean(_))
    ));
    assert_eq!(doc.bodies(), &before);
    assert_eq!(doc.revision(), 0);
}

#[test]
fn no_op_after_undo_preserves_redo_and_history_identity() {
    let a = lens(0, [0., 2.], 0., 0., 0.);
    let b = lens(0, [0., 2.], 4., 0., 0.);
    let mut doc = GraphLensDocument::new(vec![a, b], &[]).unwrap();
    let edit = |d: &GraphLensDocument, keep_tool| GraphLensBooleanEdit {
        target: d.body_ref(1).unwrap(),
        tool: d.body_ref(2).unwrap(),
        op: GraphLensBooleanOp::Difference,
        keep_tool,
        tolerance_mm: 0.001,
    };
    let old = doc.body_ref(1).unwrap();
    let p = doc.preview_boolean(edit(&doc, false)).unwrap();
    doc.commit(p).unwrap();
    let after = doc.bodies().clone();
    doc.undo().unwrap();
    assert!(doc.resolve_body(old).is_err());
    let p = doc.preview_boolean(edit(&doc, true)).unwrap();
    assert!(!p.report().changed);
    doc.commit(p).unwrap();
    assert_eq!(doc.revision(), 2);
    doc.redo().unwrap();
    assert_eq!(doc.bodies(), &after);
    assert_eq!(doc.revision(), 3);
}

#[test]
fn committed_curved_body_remains_exportable_and_reimportable() {
    use witness_x::step::{export_graph_lens, StepFile};
    let a = curved_lens(7, [0., 5.]);
    let b = curved_lens(7, [1., 3.]);
    let mut doc = GraphLensDocument::new(vec![a, b], &[]).unwrap();
    let edit = GraphLensBooleanEdit {
        target: doc.body_ref(1).unwrap(),
        tool: doc.body_ref(2).unwrap(),
        op: GraphLensBooleanOp::Difference,
        keep_tool: false,
        tolerance_mm: 0.001,
    };
    let p = doc.preview_boolean(edit).unwrap();
    let report = doc.commit(p).unwrap();
    assert_eq!(report.outputs.len(), 2);
    for o in report.outputs {
        let body = doc.resolve_body(doc.body_ref(o.body_id).unwrap()).unwrap();
        assert!(body.provenance().unwrap().boundary_contact_possible);
        let solid = body.solid();
        let out = export_graph_lens(solid).unwrap();
        let imported = StepFile::parse(&out.text)
            .unwrap()
            .graph_lens_solid(out.solid_id, solid.projection_axes())
            .unwrap();
        assert_eq!(imported.volume_bounds_mm3(), solid.volume_bounds_mm3());
    }
}
