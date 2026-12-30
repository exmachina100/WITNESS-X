use witness_x::graph_lens::{
    build_native_right_circular_frustum, thicken_native_frustum_normal, FrustumWallError,
    NativeFrustumSpec,
};
fn spec() -> NativeFrustumSpec {
    NativeFrustumSpec {
        axes: [0, 1, 2],
        base_center_mm: [2., -1., 3.],
        signed_height_mm: 4.,
        base_radius_mm: 2.,
        terminal_radius_mm: 4.,
        position_tolerance_mm: 1e-6,
        normal_tolerance_deg: 1e-7,
        shape_tolerance_per_mm: 1e-7,
    }
}
#[test]
fn conical_wall_has_real_nonplanar_caps_and_true_signed_normal_thickness() {
    let a = spec();
    let b = NativeFrustumSpec {
        axes: [2, 1, 0],
        signed_height_mm: -4.,
        base_radius_mm: 4.,
        terminal_radius_mm: 2.,
        ..a
    };
    for s in [a, b] {
        let original = build_native_right_circular_frustum(s).unwrap();
        let snapshot = original.clone();
        let result = thicken_native_frustum_normal(&original, [-0.25, 0.125]).unwrap();
        assert_eq!(result.original(), &snapshot);
        let shell = result.shell();
        assert_eq!(
            (
                shell.faces().len(),
                shell.edges().len(),
                shell.vertex_count(),
                shell.genus()
            ),
            (16, 32, 16, 1)
        );
        assert!(result.enclosure_verified());
        // The base transition follows the tilted source normal, not a fixed
        // Z trim: endpoints differ in both radial/axial coordinates.
        let cap = shell.faces()[0].region.surface();
        let p = cap.jet_ordered(0., 0., 0).unwrap()[0][0];
        let q = cap.jet_ordered(0., 1., 0).unwrap()[0][0];
        assert!((q[s.axes[2]] - p[s.axes[2]]).abs() > 0.1);
        assert_eq!(result.original_side(5), Some((3, false)));
        assert_eq!(result.original_side(13), Some((3, true)));
        assert_eq!(result.original_side(1), None);
        assert!(result.max_true_normal_gap_mm < 1e-12);
        assert!(result.max_thickness_gap_mm < 1e-12);
        let volume = std::f64::consts::PI * 1.25 * 4. * 0.375 * (6. - 0.25 + 0.125);
        let bounds = result.volume_bounds_mm3();
        assert!(bounds[0] <= volume && volume <= bounds[1]);
        assert_eq!(original, snapshot);
        assert!(shell
            .edges()
            .iter()
            .all(|e| e.evidence.lift_gap_bound_mm <= s.position_tolerance_mm));
        println!(
            "passed normal layer: {} stations, gap {}, thickness {}, volume {:?}",
            result.stations, result.max_true_normal_gap_mm, result.max_thickness_gap_mm, bounds
        );
    }
}
#[test]
fn collapse_bad_order_and_inexact_slope_refuse() {
    let source = build_native_right_circular_frustum(spec()).unwrap();
    assert!(matches!(
        thicken_native_frustum_normal(&source, [-2., 0.]),
        Err(FrustumWallError::Collapse)
    ));
    assert!(thicken_native_frustum_normal(&source, [0., 0.]).is_err());
    let other = build_native_right_circular_frustum(NativeFrustumSpec {
        signed_height_mm: 3.,
        ..spec()
    })
    .unwrap();
    assert!(matches!(
        thicken_native_frustum_normal(&other, [0., 0.125]),
        Err(FrustumWallError::InexactArithmetic)
    ));
}
