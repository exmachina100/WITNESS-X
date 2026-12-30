use witness_x::{
    graph_lens::{
        build_native_regular_sphere, thicken_native_sphere_normal, NativeSphereSpec,
        SphereWallError,
    },
    Point,
};
fn spec(center_mm: Point, axes: [usize; 3], radius_mm: f64) -> NativeSphereSpec {
    NativeSphereSpec {
        center_mm,
        axes,
        radius_mm,
        position_tolerance_mm: 1e-4,
        normal_tolerance_deg: 1e-7,
        shape_tolerance_per_mm: 1e-7,
    }
}
#[test]
fn true_nested_native_spherical_wall_preserves_octant_sources() {
    let r = 482205. / 65536.;
    for s in [
        spec([2., -1., 3.], [0, 1, 2], r),
        spec([-2., 4., 1.], [2, 1, 0], r / 2.),
    ] {
        let original = build_native_regular_sphere(s).unwrap();
        let snapshot = original.clone();
        let d = [-s.radius_mm / 4., s.radius_mm / 8.];
        let result = thicken_native_sphere_normal(&original, d).unwrap();
        assert_eq!(result.original(), &snapshot);
        assert_eq!(result.boundary_component_count(), 2);
        assert!(result.enclosure_verified());
        for shell in [result.inner_material_shell(), result.outer_material_shell()] {
            assert_eq!(
                (
                    shell.faces().len(),
                    shell.edges().len(),
                    shell.vertex_count(),
                    shell.genus()
                ),
                (8, 20, 14, 0)
            );
            assert!(shell
                .edges()
                .iter()
                .all(|e| e.evidence.lift_gap_bound_mm <= s.position_tolerance_mm));
        }
        for ((o, i), src) in result
            .outer_material_shell()
            .faces()
            .iter()
            .zip(result.inner_material_shell().faces())
            .zip(original.shell().faces())
        {
            assert_eq!(o.id, i.id);
            assert_eq!(o.id, src.id);
            assert_eq!(o.region.loops(), src.region.loops());
            assert_eq!(i.region.loops(), src.region.loops());
            assert_ne!(i.reversed, src.reversed);
            assert_eq!(o.reversed, src.reversed);
            assert_eq!(i.region.surface().weights(), src.region.surface().weights());
            assert_eq!(o.region.surface().weights(), src.region.surface().weights());
        }
        let ri = s.radius_mm + d[0];
        let ro = s.radius_mm + d[1];
        let volume = 4. * std::f64::consts::PI * (ro.powi(3) - ri.powi(3)) / 3.;
        let area = 4. * std::f64::consts::PI * (ro * ro + ri * ri);
        let v = result.volume_bounds_mm3();
        let a = result.area_bounds_mm2();
        assert!(v[0] <= volume && volume <= v[1]);
        assert!(a[0] <= area && area <= a[1]);
        assert!(result.max_true_normal_gap_mm < 1e-11);
        assert!(result.max_thickness_gap_mm < 1e-11);
        assert!(result.max_material_normal_angle_deg < 1e-8);
        assert_eq!(original, snapshot);
        println!(
            "sphere layer {} original normal stations: gap {}, thickness {}, angle {}, volume {:?}",
            result.stations,
            result.max_true_normal_gap_mm,
            result.max_thickness_gap_mm,
            result.max_material_normal_angle_deg,
            v
        );
    }
}
#[test]
fn collapse_inverted_nonfinite_and_mutated_source_refuse() {
    let source = build_native_regular_sphere(spec([0.; 3], [0, 1, 2], 482205. / 65536.)).unwrap();
    assert!(matches!(
        thicken_native_sphere_normal(&source, [-source.spec.radius_mm, 0.]),
        Err(SphereWallError::Collapse)
    ));
    assert!(thicken_native_sphere_normal(&source, [0., 0.]).is_err());
    assert!(thicken_native_sphere_normal(&source, [f64::NAN, 1.]).is_err());
    let mut invalid = source.clone();
    invalid.spec.center_mm[0] = 1.;
    assert!(thicken_native_sphere_normal(&invalid, [0., invalid.spec.radius_mm / 8.]).is_err());
}
