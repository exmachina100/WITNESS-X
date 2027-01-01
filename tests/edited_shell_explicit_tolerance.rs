#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;
use witness_x::{
    nurbs::Surface,
    sewing::{sew_closed_native_region_shell, NativeHoledTrimShell},
    shell_boolean::measure_shell,
    step::{export_edited_shell, export_edited_shell_with_tolerance, StepFile},
    trim::FreeTrimRegion,
};
// Actual 72 mm diameter, 120 mm high cylinder, exact original rational
// chart scale from the existing analytic cylinder fixture.
fn part() -> NativeHoledTrimShell {
    let source = cylinder(&UNIT, [0.5, 0.5], 36. / 512., [0., 120. / 512.], 0.);
    let mut faces = source.faces().to_vec();
    for f in &mut faces {
        let s = f.region.surface();
        let t = Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            s.poles().iter().map(|p| p.map(|x| 512. * x)).collect(),
            s.weights().to_vec(),
        )
        .unwrap();
        let mut rings = f.region.loops().to_vec();
        f.region = FreeTrimRegion::new(t, rings.remove(0), rings).unwrap();
    }
    sew_closed_native_region_shell(&faces, 1e-6).unwrap()
}
#[test]
fn explicit_part_size_tolerance_is_certified_and_default_stays_strict() {
    let small = cylinder(&UNIT, [0.5, 0.5], 0.1, [0., 0.2], 0.);
    let old = export_edited_shell(&small).unwrap();
    let explicit_default = export_edited_shell_with_tolerance(&small, 1e-6).unwrap();
    assert_eq!(old.text, explicit_default.text);
    assert_eq!(old.max_edge_bound_mm, explicit_default.max_edge_bound_mm);
    let s = part();
    // The former fixed-budget cubic refusal is now genuinely admitted
    // by an authentic original rational edge, not a tolerance increase.
    let b = export_edited_shell(&s).unwrap();
    let strict = export_edited_shell_with_tolerance(&s, 1e-6).unwrap();
    assert_eq!(b.text, strict.text);
    assert_eq!(b.max_edge_bound_mm, strict.max_edge_bound_mm);
    assert!(b.max_edge_bound_mm <= 1e-6);
    let strict_read = StepFile::parse(&b.text)
        .unwrap()
        .edited_native_shell(b.solid_id)
        .unwrap();
    assert_eq!(
        (
            strict_read.genus(),
            strict_read.faces().len(),
            strict_read.edges().len(),
            strict_read.vertex_count()
        ),
        (0, 6, 12, 8)
    );
    for native in s.faces() {
        let other = strict_read
            .faces()
            .iter()
            .find(|x| x.id == b.faces[&native.id])
            .unwrap();
        assert_eq!(native.region.surface(), other.region.surface());
    }
    // The explicit looser serialized cubic profile still cannot be
    // smuggled through the strict reader; its independent gate remains.
    let tol = 0.00002;
    let e = export_edited_shell_with_tolerance(&s, tol).unwrap();
    assert!(e.max_edge_bound_mm <= tol);
    if let Some(path) = std::env::var_os("WX_EXPLICIT_STEP") {
        std::fs::write(path, &e.text).unwrap();
    }
    let f = StepFile::parse(&e.text).unwrap();
    assert!(f.edited_native_shell(e.solid_id).is_err());
    let r = f
        .edited_native_shell_with_tolerance(e.solid_id, tol)
        .unwrap();
    assert_eq!(r.genus(), 0);
    assert_eq!(
        (r.faces().len(), r.edges().len(), r.vertex_count()),
        (6, 12, 8)
    );
    for native in s.faces() {
        let other = r
            .faces()
            .iter()
            .find(|x| x.id == e.faces[&native.id])
            .unwrap();
        assert_eq!(native.region.surface(), other.region.surface());
    }
    let exact = PI * 36_f64.powi(2) * 120.;
    let m = measure_shell(&r).unwrap();
    assert!((m.volume_mm3 - exact).abs() < 1e-5);
    println!(
        "part-size edited STEP exact native support, certified edge {:e}, volume error {:e}",
        e.max_edge_bound_mm,
        (m.volume_mm3 - exact).abs()
    );
    for bad in [0., -1., f64::NAN, f64::INFINITY, 0.001001] {
        assert!(export_edited_shell_with_tolerance(&s, bad).is_err());
        assert!(f
            .edited_native_shell_with_tolerance(e.solid_id, bad)
            .is_err());
    }
}
