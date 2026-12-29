use witness_x::{
    graph_lens::{
        blend_native_four_valence_corner, native_four_valence_source_planes,
        FourValenceCornerError, FourValenceCornerSpec,
    },
    nurbs::Surface,
};
fn spec() -> FourValenceCornerSpec {
    FourValenceCornerSpec {
        center_mm: [0.; 3],
        radius_mm: 89247829440. / 17179869184.,
        strip_parameter_length: 1.,
        position_tolerance_mm: 1e-4,
        normal_tolerance_deg: 1e-7,
        shape_tolerance_per_mm: 1e-7,
    }
}
#[test]
fn true_four_valence_convex_corner_retains_all_original_planes() {
    let s = spec();
    let planes = native_four_valence_source_planes(s).unwrap();
    let q = blend_native_four_valence_corner(&planes, s).unwrap();
    assert_eq!(q.original_planes, planes);
    for (i, p) in planes.iter().enumerate() {
        assert_eq!(q.retained_planes[i].surface(), p);
        let a = p.axes().0.domain()[0];
        let b = p.axes().1.domain()[0];
        let apex = p.jet_ordered(a, b, 0).unwrap()[0][0];
        let error = apex
            .iter()
            .zip(q.original_apex_mm)
            .map(|(x, y)| (x - y).abs())
            .fold(0., f64::max);
        assert!(error < 1e-12);
    }
    assert_eq!(q.cap.loops()[0].len(), 4);
    assert!(q.cap_whole_jacobian_lower > 0. && q.cylinder_whole_jacobian_lower > 0.);
    assert!(
        q.max_sphere_gap_mm < 1e-10
            && q.max_seam_gap_mm < 1e-10
            && q.max_original_and_cap_g1_normal_deg < 1e-8
            && q.max_expected_shape_jump_error_per_mm < 1e-8
    );
    let lift = q
        .cap_to_cylinder
        .iter()
        .chain(q.original_plane_to_cylinder.iter().flatten())
        .map(|e| e.lift_gap_bound_mm)
        .fold(0., f64::max);
    println!("actual four-valence native convex corner 4 original planes + 4 cylinders + 1 pole-regular spherical cap, {} sphere positions gap {:.6e} mm, {} true source/cap join stations gap {:.6e} mm normal {:.6e} deg shape jump error {:.6e}, paired lift {lift:.6e}, original apex {:?}",q.independent_cap_stations,q.max_sphere_gap_mm,q.independent_original_seam_stations,q.max_seam_gap_mm,q.max_original_and_cap_g1_normal_deg,q.max_expected_shape_jump_error_per_mm,q.original_apex_mm);
}
#[test]
fn incompatible_original_plane_and_nonrepresentable_radius_refuse() {
    let s = spec();
    let mut p = native_four_valence_source_planes(s).unwrap();
    let a = p[0].clone();
    let mut x = a.poles().to_vec();
    x[0][0] += 0.125;
    p[0] = Surface::new(
        a.axes().0.clone(),
        a.axes().1.clone(),
        x,
        a.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        blend_native_four_valence_corner(&p, s),
        Err(FourValenceCornerError::IncompatibleOriginalPlane { index: 0 })
    ));
    let mut bad = s;
    bad.radius_mm = 1.;
    assert!(native_four_valence_source_planes(bad).is_err());
}
