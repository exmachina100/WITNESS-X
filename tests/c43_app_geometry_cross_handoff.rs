#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;
use witness_x::{
    brep_boolean::NativeBooleanOperation::Difference,
    nurbs::Surface,
    sewing::{sew_closed_native_region_shell, NativeHoledTrimShell},
    shell_boolean::{boolean_shells_flush, measure_shell, ShellBooleanOptions},
    step::{export_edited_shell_with_tolerance, StepFile},
    trim::FreeTrimRegion,
};
fn physical(s: NativeHoledTrimShell) -> NativeHoledTrimShell {
    let mut faces = s.faces().to_vec();
    for f in &mut faces {
        let old = f.region.surface();
        let t = Surface::new(
            old.axes().0.clone(),
            old.axes().1.clone(),
            old.poles().iter().map(|p| p.map(|x| 512. * x)).collect(),
            old.weights().to_vec(),
        )
        .unwrap();
        let mut r = f.region.loops().to_vec();
        f.region = FreeTrimRegion::new(t, r.remove(0), r).unwrap();
    }
    sew_closed_native_region_shell(&faces, 1e-6).unwrap()
}
#[test]
fn actual_raw_large_boolean_cut_is_exported_at_explicit_part_budget() {
    let scale = 1. / 512.;
    let a = physical(boxed(
        &UNIT,
        [0.; 3],
        [450. * scale, 200. * scale, 12. * scale],
    ));
    let b = physical(cylinder(
        &UNIT,
        [100. * scale, 100. * scale],
        36. * scale,
        [-12. * scale, 24. * scale],
        0.,
    ));
    let r = boolean_shells_flush(&a, &b, Difference, ShellBooleanOptions::default()).unwrap();
    assert_eq!(r.shells().len(), 1);
    let s = &r.shells()[0];
    assert_eq!(s.genus(), 1);
    let exact = (450. * 200. - PI * 36_f64.powi(2)) * 12.;
    let m = measure_shell(s).unwrap();
    assert!((m.volume_mm3 - exact).abs() / exact < 1e-8);
    for f in s.faces() {
        let src = r.face_source(0, f.id).unwrap();
        assert_eq!(r.face_source_shell(0, f.id), Some(0));
        let orig = if src.operand == 0 { &a } else { &b };
        assert_eq!(
            f.region.surface(),
            orig.faces()
                .iter()
                .find(|o| o.id == src.face_id)
                .unwrap()
                .region
                .surface()
        );
    }
    let tol = 0.0002;
    let out = export_edited_shell_with_tolerance(s, tol).unwrap();
    let read = StepFile::parse(&out.text)
        .unwrap()
        .edited_native_shell_with_tolerance(out.solid_id, tol)
        .unwrap();
    assert_eq!(
        (
            read.genus(),
            read.faces().len(),
            read.edges().len(),
            read.vertex_count()
        ),
        (
            s.genus(),
            s.faces().len(),
            s.edges().len(),
            s.vertex_count()
        )
    );
    assert!((measure_shell(&read).unwrap().volume_mm3 - m.volume_mm3).abs() < 1e-7);
    assert!(out.max_edge_bound_mm <= tol);
    println!(
        "raw scale Difference -> explicit STEP volume residual {:e}, whole edge {:e}",
        (m.volume_mm3 - exact).abs(),
        out.max_edge_bound_mm
    );
}
