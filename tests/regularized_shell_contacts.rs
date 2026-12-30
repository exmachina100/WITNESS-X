use witness_x::{
    brep_boolean::NativeBooleanOperation::{Difference, Intersection, Union},
    shell_boolean::{boolean_shells, boolean_shells_regularized, ShellBooleanOptions},
};
#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;

#[test]
fn join_two_actual_curved_cylinders_along_a_complete_circular_cap() {
    let a = cylinder(&UNIT, [0.3, -0.7], 1.2, [-2., 0.5], 0.25);
    let b = cylinder(&UNIT, [0.3, -0.7], 1.2, [0.5, 3.], 0.25);
    let before = (a.clone(), b.clone());
    let opts = ShellBooleanOptions::default();
    assert!(boolean_shells(&a, &b, Union, opts).is_err());
    let out = boolean_shells_regularized(&a, &b, Union, opts).unwrap();
    assert_eq!(out.shells().len(), 1);
    let shell = &out.shells()[0];
    assert_eq!(shell.genus(), 0);
    assert_eq!(shell.euler_characteristic(), 2);
    assert_eq!(shell.faces().len(), 10);
    assert!(shell
        .edges()
        .iter()
        .all(|e| e.evidence.lift_gap_bound_mm <= 1e-6));
    let m = out.measure();
    assert!((m.volume_mm3 - PI * 1.2_f64.powi(2) * 5.).abs() < 1e-8);
    assert!((m.area_mm2 - 2. * PI * 1.2 * (1.2 + 5.)).abs() < 1e-8);
    for f in shell.faces() {
        let source = out.face_source(0, f.id).unwrap();
        let original = [&a, &b][source.operand]
            .faces()
            .iter()
            .find(|g| g.id == source.face_id)
            .unwrap();
        assert_eq!(original.region, f.region);
    }
    assert!(boolean_shells_regularized(&a, &b, Intersection, opts)
        .unwrap()
        .shells()
        .is_empty());
    assert_eq!(
        boolean_shells_regularized(&a, &b, Difference, opts)
            .unwrap()
            .shells(),
        std::slice::from_ref(&a)
    );
    assert_eq!(before, (a, b));
}

#[test]
fn coincident_rational_body_and_planar_contact_are_regularized() {
    let opts = ShellBooleanOptions::default();
    let a = block(&skew());
    let mut faces = a.faces().to_vec();
    faces.reverse();
    for f in &mut faces {
        f.id += 100;
        for arc in &mut f.arcs {
            arc.edge_id += 100;
            arc.vertices = arc.vertices.map(|v| v + 100);
        }
    }
    let b = witness_x::sewing::sew_closed_native_region_shell(&faces, 1e-9).unwrap();
    for op in [Union, Intersection] {
        assert_eq!(
            boolean_shells_regularized(&a, &b, op, opts)
                .unwrap()
                .shells(),
            std::slice::from_ref(&a)
        );
    }
    assert!(boolean_shells_regularized(&a, &b, Difference, opts)
        .unwrap()
        .shells()
        .is_empty());

    let a = boxed(&UNIT, [0.; 3], [1.; 3]);
    let b = boxed(&UNIT, [1., 0., 0.], [2., 1., 1.]);
    let out = boolean_shells_regularized(&a, &b, Union, opts).unwrap();
    assert_eq!(out.shells()[0].faces().len(), 10);
    assert!((out.measure().volume_mm3 - 2.).abs() < 1e-10);
    assert!((out.measure().area_mm2 - 10.).abs() < 1e-10);
}

#[test]
fn unsupported_contacts_still_refuse_and_transverse_fallback_works() {
    let opts = ShellBooleanOptions::default();
    let a = boxed(&UNIT, [0.; 3], [1.; 3]);
    let partial = boxed(&UNIT, [1., 0.2, 0.3], [2., 1.4, 0.8]);
    assert!(boolean_shells(&a, &partial, Union, opts).is_err());
    // C37 adds certified cross-perimeter rectangular contact to the
    // separate regularized API while preserving strict refusal.
    let joined = boolean_shells_regularized(&a, &partial, Union, opts).unwrap();
    assert_eq!(joined.shells().len(), 1);
    assert!((joined.measure().volume_mm3 - 1.6).abs() < 1e-8);
    assert!((joined.measure().area_mm2 - 9.8).abs() < 1e-8);
    let grazing = cylinder(&UNIT, [1.25, 0.5], 0.25, [0.3, 1.5], 0.3);
    assert!(boolean_shells_regularized(&a, &grazing, Union, opts).is_err());
    for touching in [
        partial,
        boxed(&UNIT, [1., 1., 0.], [2., 2., 1.]),
        boxed(&UNIT, [1.; 3], [2.; 3]),
    ] {
        assert!(
            boolean_shells_regularized(&a, &touching, Intersection, opts)
                .unwrap()
                .shells()
                .is_empty()
        );
        assert_eq!(
            boolean_shells_regularized(&a, &touching, Difference, opts)
                .unwrap()
                .shells(),
            std::slice::from_ref(&a)
        );
    }
    let far = boxed(&UNIT, [2., 0., 0.], [3., 1., 1.]);
    assert_eq!(
        boolean_shells_regularized(&a, &far, Union, opts)
            .unwrap()
            .shells()
            .len(),
        2
    );
    let invalid = ShellBooleanOptions {
        tolerance_mm: f64::NAN,
        ..opts
    };
    assert!(boolean_shells_regularized(&a, &a, Union, invalid).is_err());
}
