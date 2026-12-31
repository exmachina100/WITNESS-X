//! Actual original perpendicular-cylinder native Boolean support fixture.
//! Run release for the finite complete native Boolean; the saddle patch is
//! separately tested and is not a replacement of this closed boundary.
use witness_x::{
    brep_boolean::NativeBooleanOperation::Union,
    cylinder_boolean::{build_native_cylinder, place_native_cylinder_world_x, NativeCylinderSpec},
    sewing::sew_closed_native_region_shell,
    shell_boolean::{boolean_shells_flush, ShellBooleanOptions},
};
fn main() {
    for (r, b, expected) in [
        (3., 3., 252. * std::f64::consts::PI - 144.),
        (2., 3., 500.8337532312076), // Independent analytic section quadrature.
    ] {
        let t = 1e-7;
        let a = build_native_cylinder(
            NativeCylinderSpec {
                center_mm: [0.; 2],
                radius_mm: r,
                z_mm: [-7., 7.],
            },
            t,
        )
        .unwrap();
        let x = place_native_cylinder_world_x(
            &build_native_cylinder(
                NativeCylinderSpec {
                    center_mm: [0.; 2],
                    radius_mm: b,
                    z_mm: [-7., 7.],
                },
                t,
            )
            .unwrap(),
            t,
        )
        .unwrap();
        let sa = sew_closed_native_region_shell(a.shell().faces(), t).unwrap();
        let sb = sew_closed_native_region_shell(x.shell().faces(), t).unwrap();
        let both = [sa, sb];
        let out = boolean_shells_flush(&both[0], &both[1], Union, ShellBooleanOptions::default())
            .unwrap();
        let [solid] = out.shells() else {
            panic!("one closed solid required")
        };
        assert_eq!(solid.genus(), 0);
        assert_eq!(solid.euler_characteristic(), 2);
        let mut side_count = [0, 0];
        for f in solid.faces() {
            let source = out.face_source(0, f.id).unwrap();
            let old = both[source.operand]
                .faces()
                .iter()
                .find(|f| f.id == source.face_id)
                .unwrap();
            assert_eq!(old.region.surface(), f.region.surface());
            side_count[source.operand] += 1;
        }
        assert!(side_count.iter().all(|n| *n > 0));
        let m = out.measure();
        let lift = solid
            .edges()
            .iter()
            .map(|e| e.evidence.lift_gap_bound_mm)
            .fold(0., f64::max);
        assert!(lift <= ShellBooleanOptions::default().tolerance_mm);
        assert!((m.volume_mm3 - expected).abs() < 1e-5);
        if r == b {
            let exact_area = 204. * std::f64::consts::PI - 144.;
            assert!((m.area_mm2 - exact_area).abs() < 1e-5);
        }
        println!(
            "NATIVE_UNION {r} {b} {expected:.17} {:.17} {:.17} {lift:e} {} {} {}",
            m.volume_mm3,
            m.area_mm2,
            solid.faces().len(),
            solid.edges().len(),
            solid.vertex_count()
        );
    }
}
