use witness_x::{
    brep_boolean::NativeBooleanOperation::{Difference, Intersection, Union},
    sewing::NativeHoledTrimShell,
    shell_boolean::{boolean_shells, boolean_shells_regularized, ShellBooleanOptions},
};
#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;
#[path = "fixtures/polygon_contacts.rs"]
mod polygon_contacts;
use polygon_contacts::*;

fn verify(a: &NativeHoledTrimShell, b: &NativeHoledTrimShell, v: f64, area: f64) {
    let opts = ShellBooleanOptions::default();
    let before = (a.clone(), b.clone());
    let result = boolean_shells_regularized(a, b, Union, opts).unwrap();
    let [s] = result.shells() else {
        panic!("expected one solid");
    };
    assert_eq!(s.genus(), 0);
    assert_eq!(s.euler_characteristic(), 2);
    let m = result.measure();
    let gap = s
        .edges()
        .iter()
        .map(|e| e.evidence.lift_gap_bound_mm)
        .fold(0., f64::max);
    println!(
        "polygon contact F/E/V {}/{}/{} V={:.14} A={:.14} paired={gap:.3e}",
        s.faces().len(),
        s.edges().len(),
        s.vertex_count(),
        m.volume_mm3,
        m.area_mm2,
    );
    assert!(gap <= opts.tolerance_mm);
    assert!((m.volume_mm3 - v).abs() < 1e-8, "volume {m:?}");
    assert!((m.area_mm2 - area).abs() < 1e-8, "area {m:?}");
    let mut cap_pieces = 0;
    let mut split_sides = 0;
    for f in s.faces() {
        let id = result.face_source(0, f.id).unwrap();
        let original = [a, b][id.operand]
            .faces()
            .iter()
            .find(|x| x.id == id.face_id)
            .unwrap();
        assert_eq!(f.region.surface(), original.region.surface());
        assert_eq!(f.reversed, original.reversed);
        if f.region != original.region {
            if f.region.surface().poles().iter().all(|p| p[2] == 0.) {
                cap_pieces += 1;
            } else {
                assert!(f.arcs.len() > original.arcs.len());
                split_sides += 1;
            }
        }
    }
    assert!(cap_pieces > 0 && split_sides > 0);
    assert!(boolean_shells_regularized(a, b, Intersection, opts)
        .unwrap()
        .shells()
        .is_empty());
    assert_eq!(
        boolean_shells_regularized(a, b, Difference, opts)
            .unwrap()
            .shells(),
        std::slice::from_ref(a)
    );
    assert_eq!(before, (a.clone(), b.clone()));
}

#[test]
fn oblique_diamond_partial_cap_union_splits_actual_original_trims() {
    let a = boxed(&UNIT, [0., 0., -1.], [4., 3., 0.]);
    let b = polygon_prism(&DIAMOND, 2., 0.);
    // Diamond area 8; disjoint removed triangles outside x>4, y<0,
    // y>3 have areas 1, 1/4, 1/4. Shared area is 13/2.
    let shared = 6.5;
    let v = 12. + polygon_area(&DIAMOND) * 2.;
    let area = 38. + polygon_shear_area(&DIAMOND, 2., 0.) - 2. * shared;
    verify(&a, &b, v, area);
    verify(&b, &a, v, area);
    assert!(boolean_shells(&a, &b, Union, ShellBooleanOptions::default()).is_err());
}

#[test]
fn non_dyadic_clip_nodes_and_genuinely_curved_original_sides() {
    let a = boxed(&UNIT, [0., 0., -1.], [4., 3., 0.]);
    let b = polygon_prism(&TRIANGLE, 2., 0.5);
    // Triangle area 13/2. Independent geometric subtraction: x>4
    // gives height 1, base 11/6-3/4 = 13/12; y>3 gives height 1/2,
    // base 13/5-13/7 = 26/35. The triangles are disjoint.
    let shared = 13. / 2. - 13. / 24. - 13. / 70.;
    let v = 12. + polygon_area(&TRIANGLE) * 2.;
    let area = 38. + polygon_shear_area(&TRIANGLE, 2., 0.5) - 2. * shared;
    verify(&a, &b, v, area);
    verify(&b, &a, v, area);
}

#[test]
fn decimal_input_is_exact_and_zero_area_contact_refuses() {
    let opts = ShellBooleanOptions::default();
    let a = boxed(&UNIT, [0., 0., -1.], [4., 3., 0.]);
    // No exact bounded lattice certificate can be given for 0.1, so the
    // convex cap lane declines and the general method answers. Beyond x = 4
    // the triangle has base 11/6 - 0.775, beyond y = 3 base 2.6 - 63/34.
    let points = [[1., 0.1], [5., 1.], [2., 3.5]];
    let decimal = polygon_prism(&points, 2., 0.);
    let shared = 6.35 - (11. / 6. - 0.775) / 2. - (2.6 - 63. / 34.) / 4.;
    let around: f64 = (0..3)
        .map(|i| {
            let (p, q): ([f64; 2], [f64; 2]) = (points[i], points[(i + 1) % 3]);
            (p[0] - q[0]).hypot(p[1] - q[1])
        })
        .sum();
    let area = 38. + 2. * 6.35 + 2. * around - 2. * shared;
    for (x, y) in [(&a, &decimal), (&decimal, &a)] {
        let out = boolean_shells_regularized(x, y, Union, opts).unwrap();
        assert_eq!((out.shells().len(), out.shells()[0].genus()), (1, 0));
        assert!((out.measure().volume_mm3 - 12. - 2. * 6.35).abs() < 1e-9);
        assert!((out.measure().area_mm2 - area).abs() < 1e-9);
    }
    assert!(boolean_shells(&a, &decimal, Union, opts).is_err());
    let touch = polygon_prism(&[[4., 1.], [5., 0.5], [5., 1.5]], 2., 0.);
    assert!(boolean_shells_regularized(&a, &touch, Union, opts).is_err());
    let separate = polygon_prism(&[[5., 1.], [6., 0.5], [6., 1.5]], 2., 0.);
    assert_eq!(
        boolean_shells_regularized(&a, &separate, Union, opts)
            .unwrap()
            .shells()
            .len(),
        2
    );
}
