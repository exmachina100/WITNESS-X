#[path = "support/height_edit.rs"]
mod fixture;
use fixture::fixture;
use witness_x::graph_lens::{
    edit_graph_lens_height, GraphLensDocument, GraphLensDocumentHeightEdit,
    GraphLensHeightEditError, GraphLensTransactionError,
};
use witness_x::step::{export_graph_lens, StepFile};
fn midpoint([a, b]: [f64; 2]) -> f64 {
    a + (b - a) * 0.5
}
#[test]
fn forty_protected_native_height_edits_preserve_boundary_jets_and_volume() {
    for i in 0..40 {
        let (source, edit, expected) = fixture(i);
        let result =
            edit_graph_lens_height(&source, edit).unwrap_or_else(|e| panic!("case {i}: {e:?}"));
        assert!(result.report.changed);
        assert_eq!(result.report.locked_order, edit.locked_order);
        assert_eq!(result.report.actual_displacement_mm, edit.displacement_mm);
        assert_eq!(result.solid.lower_face_id(), source.lower_face_id());
        assert_eq!(result.solid.upper_face_id(), source.upper_face_id());
        let before = midpoint(source.volume_bounds_mm3());
        let after = midpoint(result.solid.volume_bounds_mm3());
        assert!((after - before - expected).abs() < 1e-10);
        for f in source.shell().faces() {
            let t = result
                .solid
                .shell()
                .faces()
                .iter()
                .find(|q| q.id == f.id)
                .unwrap();
            assert_eq!(f.arcs, t.arcs);
            assert_eq!(f.reversed, t.reversed);
            assert_eq!(f.region.loops(), t.region.loops());
            if f.id != edit.face_id {
                assert_eq!(f, t);
                continue;
            }
            let a = f.region.surface();
            let b = t.region.surface();
            assert_eq!(a.axes(), b.axes());
            assert_eq!(a.weights(), b.weights());
            let h = source.projection_axes()[2];
            for (k, (&x, &y)) in a.poles().iter().zip(b.poles()).enumerate() {
                if k == edit.v * a.axes().0.pole_count() + edit.u {
                    for j in 0..3 {
                        assert_eq!(y[j] - x[j], if j == h { edit.displacement_mm } else { 0. });
                    }
                } else {
                    assert_eq!(x, y);
                }
            }
            let [u0, u1] = a.axes().0.domain();
            let [v0, v1] = a.axes().1.domain();
            for k in 0..=8 {
                let u = if k == 8 {
                    u1
                } else {
                    u0 + (u1 - u0) * k as f64 / 8.
                };
                let v = if k == 8 {
                    v1
                } else {
                    v0 + (v1 - v0) * k as f64 / 8.
                };
                for [u, v] in [[u0, v], [u1, v], [u, v0], [u, v1]] {
                    assert_eq!(
                        a.jet_ordered(u, v, edit.locked_order).unwrap(),
                        b.jet_ordered(u, v, edit.locked_order).unwrap()
                    );
                }
            }
        }
        let step = export_graph_lens(&result.solid).unwrap();
        let round = StepFile::parse(&step.text)
            .unwrap()
            .graph_lens_solid(step.solid_id, source.projection_axes())
            .unwrap();
        assert_eq!(round.volume_bounds_mm3(), result.solid.volume_bounds_mm3());
        for face in result.solid.shell().faces() {
            let imported = round
                .shell()
                .faces()
                .iter()
                .find(|q| q.id == step.faces[&face.id])
                .unwrap();
            assert_eq!(imported.region.surface(), face.region.surface());
        }
    }
}
#[test]
fn document_height_edit_has_same_ids_atomic_commit_undo_stale_and_protection() {
    let (source, edit, _) = fixture(2);
    let (guard, _, _) = fixture(5);
    let mut doc = GraphLensDocument::new(vec![source.clone(), guard.clone()], &[2]).unwrap();
    let target = doc
        .face_ref(doc.body_ref(1).unwrap(), edit.face_id)
        .unwrap();
    let request = GraphLensDocumentHeightEdit {
        target,
        geometry: edit,
    };
    let before = doc.bodies().clone();
    let proposal = doc.preview_height(request).unwrap();
    let candidate = proposal.candidate().clone();
    let stale = doc.preview_height(request).unwrap();
    assert_eq!(doc.bodies(), &before);
    let report = doc.commit_height(proposal).unwrap();
    assert!(report.geometry.changed);
    assert_eq!(doc.revision(), 1);
    assert_eq!(doc.bodies(), &candidate);
    assert_eq!(doc.bodies()[&1].last_height_edit(), Some(&report));
    assert_eq!(doc.bodies()[&2].solid(), &guard);
    assert!(matches!(
        doc.commit_height(stale),
        Err(GraphLensTransactionError::StaleProposal)
    ));
    assert!(doc.resolve_face(target).is_err());
    assert!(doc
        .resolve_face(
            doc.face_ref(doc.body_ref(1).unwrap(), edit.face_id)
                .unwrap()
        )
        .is_ok());
    doc.undo().unwrap();
    assert_eq!(doc.bodies(), &before);
    doc.redo().unwrap();
    assert_eq!(doc.bodies(), &candidate);
    let protected = doc
        .face_ref(doc.body_ref(2).unwrap(), guard.upper_face_id())
        .unwrap();
    let mut geometry = edit;
    geometry.face_id = guard.upper_face_id();
    assert!(matches!(
        doc.preview_height(GraphLensDocumentHeightEdit {
            target: protected,
            geometry
        }),
        Err(GraphLensTransactionError::ProtectedBody(2))
    ));
}
#[test]
fn boundary_lock_invalid_input_and_crossing_are_refused() {
    let (source, mut trouble, _) = fixture(2);
    trouble.u = 0;
    assert!(matches!(
        edit_graph_lens_height(&source, trouble),
        Err(GraphLensHeightEditError::LockedPole)
    ));
    let (_, mut trouble, _) = fixture(2);
    trouble.locked_order = 3;
    assert!(matches!(
        edit_graph_lens_height(&source, trouble),
        Err(GraphLensHeightEditError::InvalidInput)
    ));
    trouble.locked_order = 2;
    trouble.displacement_mm = -100.;
    assert!(edit_graph_lens_height(&source, trouble).is_err());
    trouble.displacement_mm = f64::NAN;
    assert!(edit_graph_lens_height(&source, trouble).is_err());
}
#[test]
fn no_op_and_foreign_height_proposals_are_safe() {
    let (source, mut edit, _) = fixture(0);
    let mut d = GraphLensDocument::new(vec![source.clone()], &[]).unwrap();
    let other = GraphLensDocument::new(vec![source], &[]).unwrap();
    edit.displacement_mm = 0.;
    let target = d.face_ref(d.body_ref(1).unwrap(), edit.face_id).unwrap();
    let before = d.bodies().clone();
    let p = d
        .preview_height(GraphLensDocumentHeightEdit {
            target,
            geometry: edit,
        })
        .unwrap();
    assert!(!p.report().geometry.changed);
    assert!(!d.commit_height(p).unwrap().geometry.changed);
    assert_eq!(d.bodies(), &before);
    assert_eq!(d.revision(), 0);
    edit.displacement_mm = 0.25;
    let foreign = other
        .preview_height(GraphLensDocumentHeightEdit {
            target: other
                .face_ref(other.body_ref(1).unwrap(), edit.face_id)
                .unwrap(),
            geometry: edit,
        })
        .unwrap();
    assert!(matches!(
        d.commit_height(foreign),
        Err(GraphLensTransactionError::StaleProposal)
    ));
    assert!(matches!(d.undo(), Err(GraphLensTransactionError::NoUndo)));
}

#[test]
fn height_noop_after_undo_preserves_redo_and_face_mismatch_refuses() {
    let (source, mut edit, _) = fixture(1);
    let other_face = if source.upper_face_id() == edit.face_id {
        source.lower_face_id()
    } else {
        source.upper_face_id()
    };
    let mut d = GraphLensDocument::new(vec![source], &[]).unwrap();
    let target = d.face_ref(d.body_ref(1).unwrap(), edit.face_id).unwrap();
    let wrong = d.face_ref(d.body_ref(1).unwrap(), other_face).unwrap();
    assert!(matches!(
        d.preview_height(GraphLensDocumentHeightEdit {
            target: wrong,
            geometry: edit
        }),
        Err(GraphLensTransactionError::InvalidInput)
    ));
    let p = d
        .preview_height(GraphLensDocumentHeightEdit {
            target,
            geometry: edit,
        })
        .unwrap();
    d.commit_height(p).unwrap();
    let after = d.bodies().clone();
    d.undo().unwrap();
    let target = d.face_ref(d.body_ref(1).unwrap(), edit.face_id).unwrap();
    edit.displacement_mm = 0.;
    let p = d
        .preview_height(GraphLensDocumentHeightEdit {
            target,
            geometry: edit,
        })
        .unwrap();
    assert!(!d.commit_height(p).unwrap().geometry.changed);
    assert_eq!(d.revision(), 2);
    d.redo().unwrap();
    assert_eq!(d.bodies(), &after);
}

#[test]
fn edit_boolean_output_keeps_historical_provenance_and_same_topology() {
    use witness_x::graph_lens::{GraphLensBooleanEdit, GraphLensBooleanOp};
    let (source, edit, _) = fixture(0);
    let mut lower = edit;
    lower.displacement_mm = -0.25;
    let tool = edit_graph_lens_height(&source, lower).unwrap().solid;
    let mut d = GraphLensDocument::new(vec![source, tool], &[]).unwrap();
    let p = d
        .preview_boolean(GraphLensBooleanEdit {
            target: d.body_ref(1).unwrap(),
            tool: d.body_ref(2).unwrap(),
            op: GraphLensBooleanOp::Intersection,
            keep_tool: false,
            tolerance_mm: 0.001,
        })
        .unwrap();
    let r = d.commit(p).unwrap();
    let id = r.outputs[0].body_id;
    assert_ne!(id, 1);
    let historical = *d.bodies()[&id].provenance().unwrap();
    let pre = d.bodies().clone();
    let mut geometry = edit;
    geometry.face_id = d.bodies()[&id].solid().upper_face_id();
    geometry.displacement_mm = 0.125;
    let target = d
        .face_ref(d.body_ref(id).unwrap(), geometry.face_id)
        .unwrap();
    let p = d
        .preview_height(GraphLensDocumentHeightEdit { target, geometry })
        .unwrap();
    d.commit_height(p).unwrap();
    assert_eq!(d.bodies()[&id].provenance(), Some(&historical));
    assert!(d.bodies()[&id].last_height_edit().is_some());
    assert_eq!(
        d.bodies()[&id].solid().lower_face_id(),
        pre[&id].solid().lower_face_id()
    );
    assert_eq!(
        d.bodies()[&id].solid().upper_face_id(),
        pre[&id].solid().upper_face_id()
    );
    d.undo().unwrap();
    assert_eq!(d.bodies(), &pre);
}
