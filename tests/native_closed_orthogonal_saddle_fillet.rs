use witness_x::{
    cylinder_boolean::{build_native_cylinder, place_native_cylinder_world_x, NativeCylinderSpec},
    solid_fillet::{fillet_orthogonal_equal_cylinder_saddle, OrthogonalSaddleSolidError},
};
#[test]
fn actual_closed_equal_orthogonal_saddle_preserves_source_caps_and_whole_topology() {
    let z = build_native_cylinder(
        NativeCylinderSpec {
            center_mm: [0.; 2],
            radius_mm: 3.,
            z_mm: [-7., 7.],
        },
        1e-7,
    )
    .unwrap();
    let x = place_native_cylinder_world_x(&z, 1e-7).unwrap();
    let before = (z.clone(), x.clone());
    let f = fillet_orthogonal_equal_cylinder_saddle(&z, &x, 0.25, 1e-7).unwrap();
    let s = f.shell();
    assert_eq!(
        (
            s.faces().len(),
            s.edges().len(),
            s.vertex_count(),
            s.euler_characteristic(),
            s.genus()
        ),
        (60, 148, 90, 2, 0)
    );
    let mut original_count = 0;
    let mut cap_count = 0;
    for face in s.faces() {
        if let Some(p) = f.original_face(face.id) {
            original_count += 1;
            let old = if p.operand == 0 {
                z.shell().faces()
            } else {
                x.shell().faces()
            }
            .iter()
            .find(|f| f.id == p.original_id)
            .unwrap();
            assert_eq!(face.region.surface(), old.region.surface());
            assert_eq!(face.reversed, old.reversed);
            if p.original_id >= 5 {
                cap_count += 1;
                assert_eq!(face.region, old.region);
                for a in &face.arcs {
                    let origin = f.original_edge(a.edge_id).unwrap();
                    assert_eq!(origin.operand, p.operand);
                    let old = old
                        .arcs
                        .iter()
                        .find(|a| a.edge_id == origin.original_id)
                        .unwrap();
                    assert_eq!(
                        a.vertices.map(|id| id - p.operand as u64 * 1000),
                        old.vertices
                    );
                }
            }
        }
    }
    assert_eq!(original_count, 20);
    assert_eq!(cap_count, 4);
    assert_eq!(
        s.edges()
            .iter()
            .filter(|e| f.original_edge(e.id).is_some())
            .count(),
        32
    );
    assert!(f.max_shared_uv_roundoff() <= 64. * f64::EPSILON);
    let post_contact = s
        .edges()
        .iter()
        .filter(|e| (20000..20160).contains(&e.id))
        .map(|e| e.evidence.lift_gap_bound_mm)
        .fold(0., f64::max);
    let post_transverse = s
        .edges()
        .iter()
        .filter(|e| (22000..22400).contains(&e.id))
        .map(|e| e.evidence.lift_gap_bound_mm)
        .fold(0., f64::max);
    assert!(post_contact <= 1e-7 && post_transverse <= 1e-7);
    println!(
        "SADDLE_CANONICAL_UV {:e} POST_CONTACT {:e} POST_TRANSVERSE {:e}",
        f.max_shared_uv_roundoff(),
        post_contact,
        post_transverse
    );
    let mut ribbon_count = 0;
    for face in s
        .faces()
        .iter()
        .filter(|face| f.original_face(face.id).is_none())
    {
        let v = if face.region.loops()[0].len() == 3 {
            face.region.loops()[0][2].jet(0.5).unwrap()[0][1] * 0.5
        } else {
            0.5
        };
        let p = face.region.surface().jet_ordered(0.5, v, 0).unwrap()[0][0];
        println!("CLOSED_SADDLE_P {:.17} {:.17} {:.17}", p[0], p[1], p[2]);
        ribbon_count += 1;
    }
    assert_eq!(ribbon_count, 40);

    let lift = s
        .edges()
        .iter()
        .map(|e| e.evidence.lift_gap_bound_mm)
        .fold(0., f64::max);
    assert!(lift <= 1e-7);
    for node in [10000, 10001] {
        let edges = s
            .edges()
            .iter()
            .filter(|e| e.uses[0].vertices.contains(&node))
            .count();
        assert_eq!(edges, 12);
    }
    assert_eq!(f.unfilleted().shells().len(), 1);
    let m = f.measure();
    println!(
        "NATIVE_CLOSED_SADDLE {:.17} {:.17} {lift:e} {} {} {}",
        m.volume_mm3,
        m.area_mm2,
        s.faces().len(),
        s.edges().len(),
        s.vertex_count()
    );
    // Independent physical divergence integral of the analytic rolling law,
    // not an asserted match to OCCT fitted interior geometry.
    assert!((m.volume_mm3 - 647.8831713790921).abs() < 1e-5, "{m:?}");
    assert!((m.area_mm2 - 495.3418538821381).abs() < 1e-5, "{m:?}");
    assert!(m.centroid_mm.iter().all(|c| c.abs() < 1e-8));
    assert_eq!((z, x), before);
}
#[test]
fn unequal_axial_profile_and_interference_refuse() {
    let z = build_native_cylinder(
        NativeCylinderSpec {
            center_mm: [0.; 2],
            radius_mm: 3.,
            z_mm: [-7., 8.],
        },
        1e-7,
    )
    .unwrap();
    let x = place_native_cylinder_world_x(&z, 1e-7).unwrap();
    assert!(matches!(
        fillet_orthogonal_equal_cylinder_saddle(&z, &x, 0.25, 1e-7),
        Err(OrthogonalSaddleSolidError::UnsupportedProfile)
    ));
}
