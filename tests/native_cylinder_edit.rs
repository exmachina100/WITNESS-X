use witness_x::cylinder_boolean::{
    build_native_cylinder, cylinder_boolean, draft_native_cylinder, move_native_cylinder_cap,
    remove_native_cylindrical_hole, CylinderBooleanOp, CylinderDraftAnchor, CylinderEditError,
    CylinderEditFaceStatus, NativeCylinderSpec,
};
fn spec(r: f64, z: [f64; 2]) -> NativeCylinderSpec {
    NativeCylinderSpec {
        center_mm: [0., 0.],
        radius_mm: r,
        z_mm: z,
    }
}
#[test]
fn native_rational_frustum_draft_preserves_fixed_original_cap_and_actual_angle() {
    let original = build_native_cylinder(spec(2., [0., 4.]), 1e-7).unwrap();
    let imm = original.clone();
    let mut max = 0.0_f64;
    let mut count = 0;
    for (anchor, angle) in [
        (CylinderDraftAnchor::Bottom, 0.25_f64.atan().to_degrees()),
        (CylinderDraftAnchor::Top, -0.125_f64.atan().to_degrees()),
    ] {
        let d = draft_native_cylinder(&original, &[1, 2, 3, 4], anchor, angle, 1e-9, 1e-7).unwrap();
        assert!(d.enclosure_verified());
        let s = d.shell();
        assert_eq!(
            (
                s.faces().len(),
                s.edges().len(),
                s.vertex_count(),
                s.euler_characteristic(),
                s.genus()
            ),
            (6, 12, 8, 2, 0)
        );
        assert!((d.actual_angle_deg() - angle).abs() < 1e-9);
        let [a, b] = d.radii_mm();
        let fixed = if anchor == CylinderDraftAnchor::Bottom {
            5
        } else {
            6
        };
        let original_face = original
            .shell()
            .faces()
            .iter()
            .find(|f| f.id == fixed)
            .unwrap();
        assert_eq!(
            s.faces().iter().find(|f| f.id == fixed).unwrap(),
            original_face
        );
        assert_eq!(
            d.original_face_status(fixed),
            Some(CylinderEditFaceStatus::Unchanged)
        );
        for f in s.faces().iter().filter(|f| f.id <= 4) {
            assert_eq!(
                d.original_face_status(f.id),
                Some(CylinderEditFaceStatus::Regenerated)
            );
            for i in 0..13 {
                for j in 0..9 {
                    let u = (i as f64 + 0.37) / 13.;
                    let v = (j as f64 + 0.61) / 9.;
                    let p = f.region.surface().jet_ordered(u, v, 0).unwrap()[0][0];
                    let expected = a * (1. - v) + b * v;
                    max = max.max((p[0].hypot(p[1]) - expected).abs());
                    assert!((p[2] - 4. * v).abs() < 1e-12);
                    count += 1;
                }
            }
        }
        let volume = std::f64::consts::PI * 4. * (a * a + a * b + b * b) / 3.;
        let v = d.volume_bounds_mm3();
        assert!(v[0] <= volume && volume <= v[1]);
        println!(
            "CYLINDER DRAFT {anchor:?} requested {angle:e} actual {} radii {:?} volume {v:?}",
            d.actual_angle_deg(),
            d.radii_mm()
        );
    }
    assert!(max < 1e-12);
    assert_eq!(original, imm);
    assert!(matches!(
        draft_native_cylinder(
            &original,
            &[1],
            CylinderDraftAnchor::Bottom,
            10.,
            1e-9,
            1e-7
        ),
        Err(CylinderEditError::UnsupportedSelection)
    ));
    assert!(matches!(
        draft_native_cylinder(
            &original,
            &[1, 2, 3, 4],
            CylinderDraftAnchor::Bottom,
            -45.,
            1e-9,
            1e-7
        ),
        Err(CylinderEditError::Infeasible)
    ));
    println!("CYLINDER DRAFT original native radial stations {count}, gap {max:e}");
}
#[test]
fn direct_cap_move_regenerates_actual_neighboring_side_supports_and_keeps_ids() {
    let original = build_native_cylinder(spec(2., [0., 3.]), 1e-7).unwrap();
    let imm = original.clone();
    let mut count = 0;
    let mut max = 0.0_f64;
    for (id, offset, z) in [(6, 2., [0., 5.]), (5, 0.5, [0.5, 3.])] {
        let m = move_native_cylinder_cap(&original, id, offset, 1e-7).unwrap();
        let c = m.result();
        assert_eq!(c.spec().z_mm, z);
        assert_eq!(
            m.original_face_status(11 - id),
            Some(CylinderEditFaceStatus::Unchanged)
        );
        let old = original
            .shell()
            .faces()
            .iter()
            .find(|f| f.id == 11 - id)
            .unwrap();
        assert_eq!(
            c.shell().faces().iter().find(|f| f.id == 11 - id).unwrap(),
            old
        );
        assert_eq!(
            c.shell().edges().iter().map(|e| e.id).collect::<Vec<_>>(),
            original
                .shell()
                .edges()
                .iter()
                .map(|e| e.id)
                .collect::<Vec<_>>()
        );
        for f in c.shell().faces().iter().filter(|f| f.id <= 4) {
            let o = original
                .shell()
                .faces()
                .iter()
                .find(|p| p.id == f.id)
                .unwrap();
            assert!(o
                .region
                .surface()
                .poles()
                .iter()
                .zip(f.region.surface().poles())
                .all(|(a, b)| a[0] == b[0] && a[1] == b[1]));
            for i in 0..11 {
                let u = (i as f64 + 0.43) / 11.;
                let v = (i as f64 + 0.27) / 11.;
                let p = f.region.surface().jet_ordered(u, v, 0).unwrap()[0][0];
                max = max.max((p[2] - (z[0] + (z[1] - z[0]) * v)).abs());
                count += 1;
            }
        }
        let volume = std::f64::consts::PI * 4. * (z[1] - z[0]);
        let v = c.volume_bounds_mm3();
        assert!(v[0] <= volume && volume <= v[1]);
        println!("CYLINDER CAP MOVE selected {id} offset {offset} actual volume {v:?}");
    }
    assert!(max < 1e-12);
    assert_eq!(original, imm);
    assert!(matches!(
        move_native_cylinder_cap(&original, 4, 1., 1e-7),
        Err(CylinderEditError::UnsupportedSelection)
    ));
    assert!(matches!(
        move_native_cylinder_cap(&original, 6, -4., 1e-7),
        Err(CylinderEditError::Infeasible)
    ));
    println!("CYLINDER CAP MOVE original neighbor stations {count} height gap {max:e}");
}
#[test]
fn remove_actual_inner_wall_and_heal_original_target_cap_topology() {
    let a = build_native_cylinder(spec(3., [0., 4.]), 1e-7).unwrap();
    let b = build_native_cylinder(spec(1., [0., 4.]), 1e-7).unwrap();
    let cut = cylinder_boolean(&a, &b, CylinderBooleanOp::Difference, 1e-7).unwrap();
    let imm = cut.clone();
    let r = remove_native_cylindrical_hole(&cut, &a, 1e-7).unwrap();
    assert_eq!(r.result(), &a);
    assert_eq!(r.removed_faces(), &[1001, 1002, 1003, 1004]);
    assert_eq!(r.removed_edges().len(), 12);
    assert_eq!(r.removed_vertices().len(), 8);
    assert_eq!(r.restored_cap_ids(), [5, 6]);
    assert_eq!(cut, imm);
    assert_eq!(r.result().shell().genus(), 0);
    assert_eq!(cut.shell().genus(), 1);
    let wrong = build_native_cylinder(spec(4., [0., 4.]), 1e-7).unwrap();
    assert!(matches!(
        remove_native_cylindrical_hole(&cut, &wrong, 1e-7),
        Err(CylinderEditError::SourceMismatch)
    ));
    println!("CYLINDER HOLE REMOVE genus1 to genus0 actual volume {:?}, removed 4 faces 12 edges 8 vertices",r.result().volume_bounds_mm3());
}
