use witness_x::{
    brep_boolean::NativeBooleanOperation::{Difference, Intersection, Union},
    sewing::NativeHoledTrimShell,
    shell_boolean::{boolean_shells, boolean_shells_regularized, ShellBooleanOptions},
};

#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;
#[path = "fixtures/crossed_contacts.rs"]
mod crossed_contacts;
use crossed_contacts::*;

fn verify(a: &NativeHoledTrimShell, b: &NativeHoledTrimShell, v: f64, area: f64) {
    let options = ShellBooleanOptions::default();
    let before = (a.clone(), b.clone());
    let out = boolean_shells_regularized(a, b, Union, options).unwrap();
    let [shell] = out.shells() else {
        panic!("one solid required");
    };
    assert_eq!(shell.genus(), 0);
    assert_eq!(shell.euler_characteristic(), 2);
    let m = out.measure();
    let gap = shell
        .edges()
        .iter()
        .map(|e| e.evidence.lift_gap_bound_mm)
        .fold(0., f64::max);
    println!(
        "crossed contact F/E/V {}/{}/{} volume={:.14} area={:.14} whole-lift={gap:.3e} mm",
        shell.faces().len(),
        shell.edges().len(),
        shell.vertex_count(),
        m.volume_mm3,
        m.area_mm2
    );
    assert!(gap <= options.tolerance_mm);
    assert!((m.volume_mm3 - v).abs() < 1e-8, "volume: {m:?}");
    assert!((m.area_mm2 - area).abs() < 1e-8, "area: {m:?}");
    let mut split_side = 0;
    let mut split_cap = 0;
    for f in shell.faces() {
        let source = out.face_source(0, f.id).unwrap();
        let s = [a, b][source.operand]
            .faces()
            .iter()
            .find(|g| g.id == source.face_id)
            .unwrap();
        assert_eq!(s.region.surface(), f.region.surface());
        assert_eq!(s.reversed, f.reversed);
        if f.region != s.region {
            let p = f.region.surface().poles();
            if p.iter().all(|q| q[2] == 0.) {
                split_cap += 1;
            } else if f.arcs.len() > s.arcs.len() {
                split_side += 1;
            }
        }
    }
    assert!(split_side > 0, "must split actual original side pcurve");
    assert!(split_cap > 0, "must partition actual original cap");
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
    assert_eq!(before, (a.clone(), b.clone()));
}

#[test]
fn crossed_asymmetric_rectangles_split_native_caps_and_side_edges() {
    let a = boxed(&UNIT, [0., 0., -1.], [4., 3., 0.]);
    let b = boxed(&UNIT, [2.5, 1.4, 0.], [5.5, 3.8, 2.]);
    let v = 12. + 3. * 2.4 * 2.;
    let area = 38. + 2. * (3. * 2.4 + 3. * 2. + 2.4 * 2.) - 2. * 1.5 * 1.6;
    verify(&a, &b, v, area);
    verify(&b, &a, v, area);
    assert!(boolean_shells(&a, &b, Union, ShellBooleanOptions::default()).is_err());
}

#[test]
fn genuinely_curved_sides_remain_exact_and_their_original_uv_edges_split() {
    let a = boxed(&UNIT, [0., 0., -1.], [4., 3., 0.]);
    let b = shear_prism([2.5, 0.7], [5.5, 2.2], 2.2, 0.6);
    let v = 12. + 3. * 1.5 * 2.2;
    let area = 38. + shear_area(3., 1.5, 2.2, 0.6) - 2. * 1.5 * 1.5;
    verify(&a, &b, v, area);
    verify(&b, &a, v, area);
}

#[test]
fn zero_area_contact_refuses_and_crossed_rational_ring_is_exact() {
    let opts = ShellBooleanOptions::default();
    let a = boxed(&UNIT, [0., 0., -1.], [4., 3., 0.]);
    // A shared line is not a regular closed manifold union.
    let edge = boxed(&UNIT, [4., 1., 0.], [5., 2., 1.]);
    assert!(boolean_shells_regularized(&a, &edge, Union, opts).is_err());
    let round = cylinder(&UNIT, [3.8, 1.1], 0.6, [0., 2.], 0.25);
    // The convex cap lane has no rational rings; the general method does. The
    // disc loses the circular segment beyond x = 4 from the shared cap.
    let (r, d) = (0.6_f64, 0.2_f64);
    let disc = std::f64::consts::PI * r * r;
    let shared = disc - (r * r * (d / r).acos() - d * (r * r - d * d).sqrt());
    let area = 38. + 2. * disc + 4. * std::f64::consts::PI * r - 2. * shared;
    for (x, y) in [(&a, &round), (&round, &a)] {
        let out = boolean_shells_regularized(x, y, Union, opts).unwrap();
        assert_eq!((out.shells().len(), out.shells()[0].genus()), (1, 0));
        assert!((out.measure().volume_mm3 - 12. - 2. * disc).abs() < 1e-8);
        assert!((out.measure().area_mm2 - area).abs() < 1e-7);
    }
    assert!(boolean_shells(&a, &round, Union, opts).is_err());
    let separated = boxed(&UNIT, [5., 1., 0.], [6., 2., 1.]);
    assert_eq!(
        boolean_shells_regularized(&a, &separated, Union, opts)
            .unwrap()
            .shells()
            .len(),
        2
    );
}
