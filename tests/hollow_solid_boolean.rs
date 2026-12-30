//! Closed cavity boundaries must remain signed, reusable solid operands.
use witness_x::{
    brep_boolean::NativeBooleanOperation::{Difference, Intersection, Union},
    sewing::NativeHoledTrimShell,
    shell_boolean::{
        boolean_shells_flush, boolean_solids_flush, measure_shell, CompoundBooleanError,
        NativeSolid, ShellBooleanOptions, SolidShellDocument,
    },
};
#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;

fn options() -> ShellBooleanOptions {
    ShellBooleanOptions::default()
}
fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a:.12} != {b:.12}");
}
fn native(shell: NativeHoledTrimShell) -> NativeSolid {
    NativeSolid::from_shell(shell).unwrap()
}
fn hollow() -> NativeSolid {
    let outer = boxed(&UNIT, [0.; 3], [1.; 3]);
    let cavity = cylinder(&UNIT, [0.5, 0.5], 0.2, [0.25, 0.75], 0.3);
    let cut = boolean_shells_flush(&outer, &cavity, Difference, options()).unwrap();
    assert_eq!(cut.shells().len(), 2);
    close(cut.measure().volume_mm3, 1. - PI * 0.04 * 0.5, 1e-10);
    cut
}
fn verify(r: &NativeSolid, v: f64, area: f64, pos: usize, neg: usize) {
    println!(
        "compound shells={} volume={:.12} analytic={:.12} area={:.12} analytic={:.12}",
        r.shells().len(),
        r.measure().volume_mm3,
        v,
        r.measure().area_mm2,
        area
    );
    close(r.measure().volume_mm3, v, 1e-7);
    close(r.measure().area_mm2, area, 1e-7);
    let mut count = [0, 0];
    for (i, s) in r.shells().iter().enumerate() {
        let m = measure_shell(s).unwrap();
        count[usize::from(m.volume_mm3 < 0.)] += 1;
        assert_eq!(s.genus(), 0);
        assert_eq!(s.euler_characteristic(), 2);
        for edge in s.edges() {
            assert!(edge.evidence.lift_gap_bound_mm <= options().tolerance_mm);
        }
        for f in s.faces() {
            assert!(r.face_source(i, f.id).is_some());
            assert!(r.face_source_shell(i, f.id).is_some());
        }
    }
    assert_eq!(count, [pos, neg]);
}
#[test]
fn nested_void_material_and_disconnected_edits_keep_signed_boundaries() {
    let a = hollow();
    let before = a.clone();
    let va = 1. - PI * 0.04 * 0.5;
    let aa = 6. + 2. * PI * 0.2 * (0.5 + 0.2);
    // A tiny cylinder entirely in the hollow is an island, not material overlap.
    let b = native(cylinder(&UNIT, [0.5, 0.5], 0.08, [0.4, 0.6], 0.3));
    let vb = PI * 0.08_f64.powi(2) * 0.2;
    let ab = 2. * PI * 0.08 * (0.2 + 0.08);
    let u = boolean_solids_flush(&a, &b, Union, options()).unwrap();
    verify(&u, va + vb, aa + ab, 2, 1);
    close(u.measure().centroid_mm[0], 0.5, 1e-9);
    verify(
        &boolean_solids_flush(&a, &b, Intersection, options()).unwrap(),
        0.,
        0.,
        0,
        0,
    );
    verify(
        &boolean_solids_flush(&a, &b, Difference, options()).unwrap(),
        va,
        aa,
        1,
        1,
    );
    // Subtracting a distinct volume in material makes another inward shell.
    let t = native(boxed(&UNIT, [0.05, 0.05, 0.1], [0.15, 0.15, 0.2]));
    verify(
        &boolean_solids_flush(&a, &t, Difference, options()).unwrap(),
        va - 0.001,
        aa + 0.06,
        1,
        2,
    );
    verify(
        &boolean_solids_flush(&a, &t, Union, options()).unwrap(),
        va,
        aa,
        1,
        1,
    );
    verify(
        &boolean_solids_flush(&a, &t, Intersection, options()).unwrap(),
        0.001,
        0.06,
        1,
        0,
    );
    // Disconnected component and commuted operands.
    let t = native(boxed(&UNIT, [2., 0., 0.], [3., 1., 1.]));
    verify(
        &boolean_solids_flush(&t, &a, Union, options()).unwrap(),
        va + 1.,
        aa + 6.,
        2,
        1,
    );
    assert_eq!(a, before);
}
#[test]
fn outer_crossing_preserves_cavity_and_cavity_crossing_preserves_outer() {
    let a = hollow();
    let va = 1. - PI * 0.04 * 0.5;
    let aa = 6. + 2. * PI * 0.2 * (0.5 + 0.2);
    // The tool crosses only the original exterior, leaving the cavity intact.
    let r = 0.08_f64;
    let b = native(cylinder(&UNIT, [0.17, 0.17], r, [0.8, 1.2], 0.3));
    verify(
        &boolean_solids_flush(&a, &b, Difference, options()).unwrap(),
        va - PI * r * r * 0.2,
        aa + 2. * PI * r * 0.2,
        1,
        1,
    );
    verify(
        &boolean_solids_flush(&a, &b, Union, options()).unwrap(),
        va + PI * r * r * 0.2,
        aa + 2. * PI * r * 0.2,
        1,
        1,
    );
    verify(
        &boolean_solids_flush(&a, &b, Intersection, options()).unwrap(),
        PI * r * r * 0.2,
        2. * PI * r * (r + 0.2),
        1,
        0,
    );
    // The tool crosses only an inner cap, from void into material.
    let b = native(cylinder(&UNIT, [0.5, 0.5], r, [0.6, 0.9], 0.3));
    verify(
        &boolean_solids_flush(&a, &b, Difference, options()).unwrap(),
        va - PI * r * r * 0.15,
        aa + 2. * PI * r * 0.15,
        1,
        1,
    );
    verify(
        &boolean_solids_flush(&a, &b, Union, options()).unwrap(),
        va + PI * r * r * 0.15,
        aa + 2. * PI * r * 0.15,
        1,
        1,
    );
    verify(
        &boolean_solids_flush(&a, &b, Intersection, options()).unwrap(),
        PI * r * r * 0.15,
        2. * PI * r * (r + 0.15),
        1,
        0,
    );
}
#[test]
fn invalid_nesting_and_multi_boundary_contact_refuse_and_document_is_revision_safe() {
    let a = hollow();
    let cavity = a
        .shells()
        .iter()
        .find(|s| measure_shell(s).unwrap().volume_mm3 < 0.)
        .unwrap();
    assert!(NativeSolid::from_signed_shells(vec![cavity.clone()], options()).is_err());
    let b = native(cylinder(&UNIT, [0.5, 0.5], 0.08, [0.6, 1.2], 0.3));
    assert!(matches!(
        boolean_solids_flush(&a, &b, Difference, options()),
        Err(CompoundBooleanError::CompoundBoundaryInteraction { .. })
    ));
    let mut d = SolidShellDocument::from_solid(a.clone()).unwrap();
    let t = native(boxed(&UNIT, [0.05, 0.05, 0.1], [0.15, 0.15, 0.2]));
    let p = d.preview_solid_flush(&t, Difference, options()).unwrap();
    let q = p.clone();
    let target = p.solid().clone();
    assert_eq!(d.solid(), &a);
    d.commit(p).unwrap();
    assert_eq!(d.solid(), &target);
    assert!(d.commit(q).is_err());
    d.undo().unwrap();
    assert_eq!(d.solid(), &a);
    d.redo().unwrap();
    assert_eq!(d.solid(), &target);
}

#[test]
fn hollow_on_hollow_keeps_a_nested_material_island_and_exact_source_indices() {
    let a = hollow();
    let va = 1. - PI * 0.04 * 0.5;
    let aa = 6. + 2. * PI * 0.2 * (0.5 + 0.2);
    let b_outer = boxed(&UNIT, [0.05, 0.05, 0.1], [0.25, 0.25, 0.3]);
    let b_inner = boxed(&UNIT, [0.1, 0.1, 0.15], [0.2, 0.2, 0.25]);
    let b = boolean_shells_flush(&b_outer, &b_inner, Difference, options()).unwrap();
    let vb = 0.007;
    let ab = 0.30;
    assert_eq!(b.shells().len(), 2);
    let direct = NativeSolid::from_signed_shells(b.shells().to_vec(), options()).unwrap();
    close(direct.measure().volume_mm3, vb, 1e-10);
    assert!(NativeSolid::from_signed_shells(vec![b_outer, b_inner], options()).is_err());
    let r = boolean_solids_flush(&a, &b, Difference, options()).unwrap();
    verify(&r, va - vb, aa + ab, 2, 2);
    let inputs = [&a, &b];
    for (k, shell) in r.shells().iter().enumerate() {
        for f in shell.faces() {
            let origin = r.face_source(k, f.id).unwrap();
            let index = r.face_source_shell(k, f.id).unwrap();
            let from = inputs[origin.operand].shells()[index]
                .faces()
                .iter()
                .find(|s| s.id == origin.face_id)
                .unwrap();
            assert_eq!(f.region, from.region);
            assert_eq!(f.reversed, from.reversed != (origin.operand == 1));
        }
    }
    verify(
        &boolean_solids_flush(&a, &b, Union, options()).unwrap(),
        va,
        aa,
        1,
        1,
    );
    verify(
        &boolean_solids_flush(&a, &b, Intersection, options()).unwrap(),
        vb,
        ab,
        1,
        1,
    );
    let tool = native(boxed(&UNIT, [0.12, 0.12, 0.17], [0.14, 0.14, 0.19]));
    verify(
        &boolean_solids_flush(&r, &tool, Intersection, options()).unwrap(),
        0.000008,
        0.0024,
        1,
        0,
    );
    let empty = NativeSolid::from_signed_shells(vec![], options()).unwrap();
    verify(
        &boolean_solids_flush(&empty, &empty, Union, options()).unwrap(),
        0.,
        0.,
        0,
        0,
    );
    verify(
        &boolean_solids_flush(&empty, &b, Union, options()).unwrap(),
        vb,
        ab,
        1,
        1,
    );
    verify(
        &boolean_solids_flush(&b, &empty, Difference, options()).unwrap(),
        vb,
        ab,
        1,
        1,
    );
}

#[test]
fn two_inward_boundaries_cross_with_correct_material_senses() {
    let a = hollow();
    let va_void = PI * 0.04 * 0.5;
    let aa_void = 2. * PI * 0.2 * (0.5 + 0.2);
    let r = 0.08_f64;
    let b_outer = boxed(&UNIT, [0.15; 3], [0.85; 3]);
    let b_void = cylinder(&UNIT, [0.5, 0.5], r, [0.6, 0.8], 0.3);
    let b = boolean_shells_flush(&b_outer, &b_void, Difference, options()).unwrap();
    let v_overlap = PI * r * r * 0.15;
    let v_excess = PI * r * r * 0.05;
    let area_overlap = 2. * PI * r * (0.15 + r);
    let area_excess = 2. * PI * r * (0.05 + r);
    verify(
        &boolean_solids_flush(&a, &b, Union, options()).unwrap(),
        1. - v_overlap,
        6. + area_overlap,
        1,
        1,
    );
    verify(
        &boolean_solids_flush(&b, &a, Union, options()).unwrap(),
        1. - v_overlap,
        6. + area_overlap,
        1,
        1,
    );
    verify(
        &boolean_solids_flush(&a, &b, Intersection, options()).unwrap(),
        0.343 - va_void - v_excess,
        2.94 + aa_void + 2. * PI * r * 0.05,
        1,
        1,
    );
    verify(
        &boolean_solids_flush(&a, &b, Difference, options()).unwrap(),
        1. - 0.343 + v_excess,
        6. + 2.94 + area_excess,
        2,
        1,
    );
}
