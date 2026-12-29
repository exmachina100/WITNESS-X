use witness_x::{
    cylinder_boolean::{
        build_native_cylinder, imprint_native_cylinder_side_pair, repair_native_cylinder_identity,
        split_native_cylinder_at_z, CylinderDocumentAction, CylinderDocumentBody,
        CylinderDocumentEdit, CylinderDocumentError, CylinderDraftAnchor, CylinderTopologyError,
        EmbeddedNativeCylinder, NativeCylinderDocument, NativeCylinderSpec,
    },
    sewing::sew_closed_native_trim_shell,
    trim::TrimLocation,
};
fn cyl(x: f64, r: f64, z: [f64; 2]) -> EmbeddedNativeCylinder {
    build_native_cylinder(
        NativeCylinderSpec {
            center_mm: [x, 0.],
            radius_mm: r,
            z_mm: z,
        },
        1e-7,
    )
    .unwrap()
}
#[test]
fn actual_native_cylinder_cut_into_two_original_support_closed_solids() {
    let c = cyl(0., 2., [0., 4.]);
    let imm = c.clone();
    let split = split_native_cylinder_at_z(&c, 1., 1e-7).unwrap();
    assert_eq!(split.native_cut_parameter, 0.25);
    let mut bounds = [0., 0.];
    for (s, band) in [(&split.lower, [0., 0.25]), (&split.upper, [0.25, 1.])] {
        assert!(s.enclosure_verified());
        assert_eq!(s.original_height_fraction(), band);
        let sh = s.shell();
        assert_eq!(
            (
                sh.faces().len(),
                sh.edges().len(),
                sh.vertex_count(),
                sh.euler_characteristic(),
                sh.genus()
            ),
            (6, 12, 8, 2, 0)
        );
        for f in sh.faces().iter().filter(|f| f.id <= 4) {
            let old = c.shell().faces().iter().find(|p| p.id == f.id).unwrap();
            assert_eq!(f.region.surface(), old.region.surface());
            assert_eq!(s.original_face_id(f.id), Some(f.id));
            assert_eq!(
                f.region.classify([0.5, (band[0] + band[1]) * 0.5]).unwrap(),
                TrimLocation::Inside
            );
        }
        assert_eq!(s.original_face_id(7), None);
        assert_eq!(
            sh.edges()
                .iter()
                .filter(|e| s.is_new_section_edge(e.id))
                .count(),
            4
        );
        let v = s.volume_bounds_mm3();
        bounds[0] += v[0];
        bounds[1] += v[1];
        let expected = std::f64::consts::PI * 4. * 4. * (band[1] - band[0]);
        assert!(v[0] <= expected && expected <= v[1]);
    }
    let a = split
        .lower
        .shell()
        .faces()
        .iter()
        .find(|f| f.id == 7)
        .unwrap();
    let b = split
        .upper
        .shell()
        .faces()
        .iter()
        .find(|f| f.id == 7)
        .unwrap();
    assert_eq!(a.region, b.region);
    assert_eq!(a.arcs, b.arcs);
    assert_ne!(a.reversed, b.reversed);
    let expected = std::f64::consts::PI * 16.;
    assert!(bounds[0] <= expected && expected <= bounds[1]);
    assert_eq!(c, imm);
    assert!(matches!(
        split_native_cylinder_at_z(&c, 4., 1e-7),
        Err(CylinderTopologyError::InvalidSelection)
    ));
    println!(
        "NATIVE CYLINDER SPLIT volumes {:?} {:?}, complementary exact cut IDs",
        split.lower.volume_bounds_mm3(),
        split.upper.volume_bounds_mm3()
    );
}
#[test]
fn original_cylindrical_side_paired_imprint_has_four_actual_native_regions() {
    let a = cyl(0., 5., [0., 4.]);
    let b = cyl(6.25, 3.75, [0., 4.]);
    let p = imprint_native_cylinder_side_pair(&a, &b, 1, 1e-7).unwrap();
    assert_eq!(
        p.original_branch.exact_world_endpoints,
        [[4., 3., 0.], [4., 3., 4.]]
    );
    let mut count = 0;
    let mut gap = 0.0_f64;
    for (s, side) in [(&a, &p.a), (&b, &p.b)] {
        let f = s
            .shell()
            .faces()
            .iter()
            .find(|f| f.id == side.original_face_id)
            .unwrap();
        assert_eq!(side.low_u.surface(), f.region.surface());
        assert_eq!(side.high_u.surface(), f.region.surface());
        let u = side.original_pcurve.poles()[0][0];
        assert_eq!(
            side.low_u.classify([u * 0.5, 0.5]).unwrap(),
            TrimLocation::Inside
        );
        assert_eq!(
            side.high_u.classify([u * 0.5, 0.5]).unwrap(),
            TrimLocation::Outside
        );
        assert_eq!(
            side.high_u.classify([(1. + u) * 0.5, 0.5]).unwrap(),
            TrimLocation::Inside
        );
        assert_eq!(side.low_u.loops()[0][side.low_arc], side.original_pcurve);
        assert_eq!(
            side.high_u.loops()[0][side.high_arc],
            side.original_pcurve.reversed_bezier().unwrap()
        );
        assert!(side.high_use_reversed);
        for i in 0..19 {
            let t = (i as f64 + 0.37) / 19.;
            let q = side.original_pcurve.jet(t).unwrap()[0];
            let w = f.region.surface().jet_ordered(q[0], q[1], 0).unwrap()[0][0];
            gap = gap.max((w[0] - 4.).hypot(w[1] - 3.).hypot(w[2] - 4. * t));
            count += 1;
        }
    }
    assert!(gap < 1e-12);
    let partial = cyl(6.25, 3.75, [1., 4.]);
    assert!(matches!(
        imprint_native_cylinder_side_pair(&a, &partial, 1, 1e-7),
        Err(CylinderTopologyError::UnsupportedIntersection)
    ));
    let tangent = cyl(8.75, 3.75, [0., 4.]);
    assert!(matches!(
        imprint_native_cylinder_side_pair(&a, &tangent, 0, 1e-7),
        Err(CylinderTopologyError::UnsupportedIntersection)
    ));
    println!("NATIVE CYLINDER IMPRINT four actual original regions, {count} source line stations gap {gap:e}");
}
#[test]
fn actual_native_topological_identity_repair_reports_changes_without_geometry_movement() {
    let c = cyl(0., 2., [0., 4.]);
    let mut bad = c.shell().faces().to_vec();
    bad[0].id += 100;
    for a in &mut bad[0].arcs {
        a.edge_id += 1000;
        a.vertices = a.vertices.map(|v| v + 1000);
    }
    assert!(sew_closed_native_trim_shell(&bad, 1e-7).is_err());
    let fixed = repair_native_cylinder_identity(&c, &bad, 1e-7).unwrap();
    assert_eq!(fixed.result, c);
    assert_eq!(fixed.changed_face_ids, vec![(101, 1)]);
    assert_eq!(fixed.changed_arc_ids.len(), 4);
    for r in &fixed.changed_arc_ids {
        assert_ne!(r.supplied, r.corrected);
        assert_eq!(r.original_face_id, 1);
    }
    let wrong = cyl(0., 3., [0., 4.]);
    assert!(matches!(
        repair_native_cylinder_identity(&c, wrong.shell().faces(), 1e-7),
        Err(CylinderTopologyError::SourceGeometryMismatch)
    ));
    let mut duplicate = c.shell().faces().to_vec();
    duplicate[1] = duplicate[0].clone();
    assert!(matches!(
        repair_native_cylinder_identity(&c, &duplicate, 1e-7),
        Err(CylinderTopologyError::AmbiguousSource)
    ));
}
fn apply(d: &mut NativeCylinderDocument, action: CylinderDocumentAction) {
    let p = d
        .preview(CylinderDocumentEdit {
            target: d.selected(),
            action,
        })
        .unwrap();
    let c = p.candidate().clone();
    assert!(d.commit(p, &c).unwrap());
}
#[test]
fn actual_revision_safe_cylinder_edit_replay_removal_and_nonrecycled_new_identity() {
    let original = cyl(0., 3., [0., 4.]);
    let mut d = NativeCylinderDocument::new(original.clone()).unwrap();
    let base = d.current().clone();
    let target = d.selected();
    let top = base.faces[&6];
    let action = CylinderDocumentAction::MoveCap {
        stable_face: top,
        offset_mm: 2.,
        tolerance_mm: 1e-7,
    };
    let p = d
        .preview(CylinderDocumentEdit {
            target,
            action: action.clone(),
        })
        .unwrap();
    let stale = d
        .preview(CylinderDocumentEdit {
            target,
            action: action.clone(),
        })
        .unwrap();
    let candidate = p.candidate().clone();
    let mut tamper = candidate.clone();
    tamper.faces.insert(6, u64::MAX);
    let p2 = d.preview(CylinderDocumentEdit { target, action }).unwrap();
    assert_eq!(
        d.commit(p2, &tamper),
        Err(CylinderDocumentError::ReplayMismatch)
    );
    assert_eq!(*d.current(), base);
    assert!(d.commit(p, &candidate).unwrap());
    assert_eq!(
        d.commit(stale, &candidate),
        Err(CylinderDocumentError::StaleProposal)
    );
    assert_eq!(d.current().faces, base.faces);
    let tool = cyl(0., 1., [0., 6.]);
    apply(
        &mut d,
        CylinderDocumentAction::ThroughCut {
            tool: tool.clone(),
            tolerance_mm: 1e-7,
        },
    );
    let hole = d.current().clone();
    let old_inner = hole
        .edges
        .iter()
        .filter(|(native, _)| **native >= 1000)
        .map(|(_, stable)| *stable)
        .collect::<Vec<_>>();
    assert_eq!(old_inner.len(), 12);
    apply(
        &mut d,
        CylinderDocumentAction::RemoveThroughHole { tolerance_mm: 1e-7 },
    );
    assert_eq!(*d.current(), candidate);
    d.undo().unwrap();
    assert_eq!(*d.current(), hole);
    d.redo().unwrap();
    assert_eq!(*d.current(), candidate);
    apply(
        &mut d,
        CylinderDocumentAction::ThroughCut {
            tool,
            tolerance_mm: 1e-7,
        },
    );
    assert!(d
        .current()
        .edges
        .iter()
        .filter(|(native, _)| **native >= 1000)
        .all(|(_, stable)| *stable > *old_inner.iter().max().unwrap()));
    d.undo().unwrap();
    assert_eq!(*d.current(), candidate);
    let faces = (1..=4).map(|id| d.current().faces[&id]).collect();
    apply(
        &mut d,
        CylinderDocumentAction::Draft {
            stable_faces: faces,
            anchor: CylinderDraftAnchor::Bottom,
            angle_deg: 0.125_f64.atan().to_degrees(),
            angle_tolerance_deg: 1e-9,
            tolerance_mm: 1e-7,
        },
    );
    assert!(matches!(d.current().body, CylinderDocumentBody::Draft(_)));
    assert_eq!(d.redo(), Err(CylinderDocumentError::NoRedo));
    assert_eq!(d.current().faces, base.faces);
    assert_eq!(d.original(), &original);
    println!(
        "NATIVE CYLINDER HISTORY actual move/cut/remove/draft revision {}",
        d.selected().revision()
    );
}
