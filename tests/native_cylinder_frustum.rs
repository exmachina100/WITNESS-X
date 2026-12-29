use witness_x::graph_lens::{
    build_native_right_circular_frustum, NativeFrustumError, NativeFrustumKind, NativeFrustumSpec,
};
fn spec(axes: [usize; 3], h: f64, r0: f64, r1: f64) -> NativeFrustumSpec {
    NativeFrustumSpec {
        axes,
        base_center_mm: [2., -1., 3.],
        signed_height_mm: h,
        base_radius_mm: r0,
        terminal_radius_mm: r1,
        position_tolerance_mm: 1e-6,
        normal_tolerance_deg: 1e-7,
        shape_tolerance_per_mm: 1e-7,
    }
}
#[test]
fn actual_closed_cylinder_and_positive_conical_frustum_native_primitives() {
    for s in [spec([0, 1, 2], 5., 3., 3.), spec([2, 1, 0], -6., 4., 1.5)] {
        let q = build_native_right_circular_frustum(s).unwrap();
        assert!(q.enclosure_verified());
        assert_eq!(q.shell().faces().len(), 6);
        assert_eq!(q.shell().edges().len(), 12);
        assert_eq!(q.shell().vertex_count(), 8);
        assert_eq!(q.shell().genus(), 0);
        assert_eq!(q.shell().euler_characteristic(), 2);
        assert_eq!(
            q.kind,
            if s.base_radius_mm == s.terminal_radius_mm {
                NativeFrustumKind::Cylinder
            } else {
                NativeFrustumKind::ConicalFrustum
            }
        );
        assert!(q
            .shell()
            .edges()
            .iter()
            .any(|e| e.id == q.angular_wrap_edge_id));
        let r0 = s.base_radius_mm;
        let r1 = s.terminal_radius_mm;
        let l = s.signed_height_mm.abs();
        let analytic = std::f64::consts::PI * l * (r0 * r0 + r0 * r1 + r1 * r1) / 3.;
        let v = q.volume_bounds_mm3();
        assert!(v[0] <= analytic && analytic <= v[1]);
        let mut max = 0.0_f64;
        for f in &q.shell().faces()[2..] {
            let a = f.region.surface();
            let [u0, u1] = a.axes().0.domain();
            for i in 0..19 {
                let u = u0 + (u1 - u0) * (i as f64 + 0.379) / 19.;
                for j in 0..17 {
                    let t = (j as f64 + 0.493) / 17.;
                    let p = a.jet_ordered(u, l * t, 0).unwrap()[0][0];
                    let r = (p[s.axes[0]] - s.base_center_mm[s.axes[0]])
                        .hypot(p[s.axes[1]] - s.base_center_mm[s.axes[1]]);
                    max = max.max((r - (r0 + (r1 - r0) * t)).abs());
                }
            }
        }
        assert!(
            max < 1e-10
                && q.evidence.max_side_seam_normal_angle_deg < 1e-8
                && q.evidence.max_side_seam_shape_gap_per_mm < 1e-8
        );
        eprintln!("native primitive {:?}: 1292 independent radius positions max {max:.6e} mm, actual 6F12E8V, analytic volume {analytic:.12} within {v:?}; native {} seam stations max {:.6e} mm, angular G2 shape {:.6e}, full lift {:.6e}",q.kind,q.evidence.seam_stations,q.evidence.max_seam_gap_mm,q.evidence.max_side_seam_shape_gap_per_mm,q.evidence.max_paired_lift_bound_mm);
    }
}
#[test]
fn cone_apex_and_zero_height_are_explicit_refusals() {
    assert!(matches!(
        build_native_right_circular_frustum(spec([0, 1, 2], 5., 3., 0.)),
        Err(NativeFrustumError::SingularApex)
    ));
    assert!(matches!(
        build_native_right_circular_frustum(spec([0, 1, 2], 0., 3., 3.)),
        Err(NativeFrustumError::InvalidInput)
    ));
}
