use witness_x::{
    graph_lens::{blend_native_variable_curved_rim, VariableCurvedRimError, VariableCurvedRimSpec},
    nurbs::{Axis, Surface},
    trim::UvCurve,
};
fn source() -> (Surface, Surface, UvCurve, VariableCurvedRimSpec) {
    let r = 30600. / 4096.;
    let h = 4.;
    let a = Axis::new(2, vec![-2., -2., -2., 3., 3., 3.]).unwrap();
    let w = vec![1., 0.25, 25. / 256.];
    let q = vec![[r, 0.], [r, 0.75 * r], [r / 25. * 7., r / 25. * 24.]];
    let rim = UvCurve::new(a.clone(), q.clone(), w.clone()).unwrap();
    let cyl = Surface::new(
        a,
        Axis::new(1, vec![0., 0., h, h]).unwrap(),
        [0., h]
            .into_iter()
            .flat_map(|z| q.iter().map(move |p| [p[0], p[1], z]))
            .collect(),
        [w.clone(), w].concat(),
    )
    .unwrap();
    let a = Axis::new(1, vec![0., 0., r, r]).unwrap();
    let plane = Surface::new(
        a.clone(),
        a,
        vec![[0., 0., h], [r, 0., h], [0., r, h], [r, r, h]],
        vec![1.; 4],
    )
    .unwrap();
    (
        cyl,
        plane,
        rim,
        VariableCurvedRimSpec {
            start_radius_fraction: 0.125,
            end_radius_fraction: 0.25,
            position_tolerance_mm: 1e-4,
            normal_tolerance_deg: 1e-7,
        },
    )
}
#[test]
fn variable_quarter_radius_on_actual_curved_original_cylinder_plane_pair() {
    let (c, p, r, s) = source();
    let q = blend_native_variable_curved_rim(&c, &p, &r, s).unwrap();
    assert_eq!(q.original_cylinder, c);
    assert_eq!(q.original_plane, p);
    assert_eq!(q.original_rim, r);
    assert_eq!(q.retained_cylinder.surface(), &c);
    assert_eq!(q.retained_plane.surface(), &p);
    assert_eq!(q.transition.surface().axes().0.degree(), 3);
    assert_eq!(q.source_plane_shoulder.axis().degree(), 3);
    assert!(
        q.width_endpoints_mm[0] < q.width_endpoints_mm[1]
            && q.whole_jacobian_lower_mm2_per_native_uv > 0.
    );
    assert!(
        q.max_patch_position_gap_mm < 1e-10
            && q.max_source_seam_gap_mm < 1e-10
            && q.max_source_g1_normal_deg < 1e-8
    );
    println!("native curved rim variable cross-section radius {:?}, {} independent patch stations gap {:.6e} mm; {} actual original source seams max pos {:.6e} mm normal {:.6e} deg, paired whole lifts {:.6e}/{:.6e}, whole Jacobian {:.6e}",q.width_endpoints_mm,q.independent_patch_stations,q.max_patch_position_gap_mm,q.independent_source_seam_stations,q.max_source_seam_gap_mm,q.max_source_g1_normal_deg,q.shoulder_paired_evidence.lift_gap_bound_mm,q.cap_paired_evidence.lift_gap_bound_mm,q.whole_jacobian_lower_mm2_per_native_uv);
}
#[test]
fn impossible_radius_and_constant_alias_refuse() {
    let (c, p, r, mut s) = source();
    s.end_radius_fraction = s.start_radius_fraction;
    assert!(matches!(
        blend_native_variable_curved_rim(&c, &p, &r, s),
        Err(VariableCurvedRimError::IncompatibleRadius)
    ));
    s.end_radius_fraction = 0.75;
    assert!(matches!(
        blend_native_variable_curved_rim(&c, &p, &r, s),
        Err(VariableCurvedRimError::IncompatibleRadius)
    ));
}
