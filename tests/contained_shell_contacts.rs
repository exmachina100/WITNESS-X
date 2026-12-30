use witness_x::{
    brep_boolean::NativeBooleanOperation::{Difference, Intersection, Union},
    sewing::NativeHoledTrimShell,
    shell_boolean::{boolean_shells, boolean_shells_regularized, ShellBooleanOptions},
};

#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;

fn assert_boss_union(
    a: &NativeHoledTrimShell,
    b: &NativeHoledTrimShell,
    expected_volume: f64,
    expected_area: f64,
) {
    let before = (a.clone(), b.clone());
    let options = ShellBooleanOptions::default();
    let out = boolean_shells_regularized(a, b, Union, options).unwrap();
    assert_eq!(out.shells().len(), 1);
    let shell = &out.shells()[0];
    assert_eq!(shell.genus(), 0);
    assert_eq!(shell.euler_characteristic(), 2);
    assert_eq!(shell.faces().len(), 11);
    assert_eq!(shell.edges().len(), 24);
    assert_eq!(shell.vertex_count(), 16);
    let gap = shell
        .edges()
        .iter()
        .map(|e| e.evidence.lift_gap_bound_mm)
        .fold(0., f64::max);
    assert!(gap <= options.tolerance_mm);
    let m = out.measure();
    println!(
        "boss union volume={:.14} area={:.14} whole-edge={gap:.3e} mm",
        m.volume_mm3, m.area_mm2
    );
    assert!((m.volume_mm3 - expected_volume).abs() < 1e-8);
    assert!((m.area_mm2 - expected_area).abs() < 1e-8);
    let mut cut_count = 0;
    for f in shell.faces() {
        let source = out.face_source(0, f.id).unwrap();
        let original = [a, b][source.operand]
            .faces()
            .iter()
            .find(|g| g.id == source.face_id)
            .unwrap();
        assert_eq!(f.region.surface(), original.region.surface());
        assert_eq!(f.reversed, original.reversed);
        if f.region.loops().len() == 2 {
            cut_count += 1;
            assert_eq!(f.region.loops()[0], original.region.loops()[0]);
            assert_eq!(original.region.loops().len(), 1);
        } else {
            assert_eq!(f.region, original.region);
        }
    }
    assert_eq!(cut_count, 1);
    assert!(boolean_shells_regularized(a, b, Intersection, options)
        .unwrap()
        .shells()
        .is_empty());
    assert_eq!(
        boolean_shells_regularized(a, b, Difference, options)
            .unwrap()
            .shells(),
        std::slice::from_ref(a)
    );
    assert_eq!(&before.0, a);
    assert_eq!(&before.1, b);
}

#[test]
fn off_center_curved_boss_on_larger_cap_creates_a_real_hole_and_solid() {
    for frame in [UNIT, [[0., 1., 0.], [0., 0., 1.], [1., 0., 0.]]] {
        let plate = boxed(&frame, [0., 0., -1.], [4., 3., 0.]);
        let boss = cylinder(&frame, [1.35, 1.1], 0.6, [0., 2.], 0.25);
        let volume = 12. + PI * 0.6_f64.powi(2) * 2.;
        // Two identical disk interfaces disappear from exterior area.
        let area = 38. + 2. * PI * 0.6 * 2.;
        assert_boss_union(&plate, &boss, volume, area);
        assert_boss_union(&boss, &plate, volume, area);
    }
}

#[test]
fn unequal_rectangular_caps_and_strict_refusal() {
    let a = boxed(&UNIT, [0., 0., -1.], [4., 3., 0.]);
    let b = boxed(&UNIT, [1., 0.5, 0.], [2.5, 1.25, 2.]);
    assert_boss_union(&a, &b, 12. + 1.5 * 0.75 * 2., 38. + 2. * (1.5 + 0.75) * 2.);
    let opts = ShellBooleanOptions::default();
    assert!(boolean_shells(&a, &b, Union, opts).is_err());
    // The footprint touches and crosses the large cap's outer boundary:
    // C37 now partitions both remainders in the separate regularized API.
    let partial = boxed(&UNIT, [3., 0.5, 0.], [4.5, 1.25, 2.]);
    assert!(boolean_shells(&a, &partial, Union, opts).is_err());
    let joined = boolean_shells_regularized(&a, &partial, Union, opts).unwrap();
    assert_eq!(joined.shells().len(), 1);
    assert!((joined.measure().volume_mm3 - 14.25).abs() < 1e-8);
    assert!((joined.measure().area_mm2 - 47.75).abs() < 1e-8);
}
