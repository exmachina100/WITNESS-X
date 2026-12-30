use witness_x::{
    cylinder_boolean::{build_native_cylinder, NativeCylinderSpec},
    native_cylindrical_shell_offset::{thicken_native_cylinder_wall, WallOffsetError},
};
#[test]
fn inward_and_outward_real_closed_radial_layers() {
    let original = build_native_cylinder(
        NativeCylinderSpec {
            center_mm: [3., -2.],
            radius_mm: 2.,
            z_mm: [-1., 4.],
        },
        1e-7,
    )
    .unwrap();
    let old = original.clone();
    for (a, b) in [(-0.125, 0.), (0., 0.25), (-0.25, 0.125)] {
        let r = thicken_native_cylinder_wall(&original, a, b, 1e-7).unwrap();
        assert_eq!(r.original(), &old);
        let shell = r.shell();
        assert_eq!(
            (
                shell.faces().len(),
                shell.edges().len(),
                shell.vertex_count(),
                shell.genus()
            ),
            (10, 24, 16, 1)
        );
        let v = std::f64::consts::PI * 5. * ((2. + b) * (2. + b) - (2. + a) * (2. + a));
        let bounds = r.volume_bounds_mm3();
        assert!(bounds[0] <= v && v <= bounds[1]);
        assert!(r.max_offset_position_gap_mm < 1e-12);
        assert!(r.max_thickness_gap_mm < 1e-12);
        println!(
            "radial offsets {a} {b}, stations {}, normal position {}, thickness {}, bounds {:?}",
            r.stations, r.max_offset_position_gap_mm, r.max_thickness_gap_mm, bounds
        );
    }
    assert_eq!(original, old);
    assert_eq!(
        thicken_native_cylinder_wall(&original, -2., 0., 1e-7).unwrap_err(),
        WallOffsetError::Collapse
    );
    assert!(thicken_native_cylinder_wall(&original, 0., 0., 1e-7).is_err());
}
