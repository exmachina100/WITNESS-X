use witness_x::{
    brep_boolean::NativeBooleanOperation::Difference,
    shell_boolean::{boolean_shells_flush, measure_shell, ShellBooleanOptions},
    step::{export_edited_solid, StepFile},
};
#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;

#[test]
fn flush_bore_native_solid_round_trips_through_edited_ap242() {
    let a = block(&UNIT);
    let b = cylinder(&UNIT, [0.45, 0.55], 0.27, [0., 2.4], 0.3);
    let before = (a.clone(), b.clone());
    let out = boolean_shells_flush(&a, &b, Difference, ShellBooleanOptions::default()).unwrap();
    let [s] = out.shells() else {
        panic!("one flush-edited native solid required");
    };
    assert_eq!(s.genus(), 1);
    let original = out.measure();
    let exported = export_edited_solid(&out).unwrap();
    let imported = StepFile::parse(&exported.text)
        .unwrap()
        .edited_native_shell(exported.solid_id)
        .unwrap();
    assert_eq!(imported.genus(), 1);
    let readback = measure_shell(&imported).unwrap();
    println!(
        "flush bore STEP bytes={} V={} A={} centroid={:?}",
        exported.text.len(),
        readback.volume_mm3,
        readback.area_mm2,
        readback.centroid_mm
    );
    assert!((original.volume_mm3 - readback.volume_mm3).abs() < 1e-8);
    assert!((original.area_mm2 - readback.area_mm2).abs() < 1e-8);
    assert!(dist(original.centroid_mm, readback.centroid_mm) < 1e-8);
    assert!(exported.max_edge_bound_mm <= 1e-6);
    assert_eq!(exported.source_faces.len(), imported.faces().len());
    assert!(exported.source_faces.values().any(|f| f.operand == 1));
    assert_eq!(exported.edges.len(), imported.edges().len());
    assert_eq!(exported.vertices.len(), imported.vertex_count());
    assert_eq!(exported.pcurves.len(), 2 * imported.edges().len());
    if let Ok(path) = std::env::var("WX_FLUSH_STEP") {
        std::fs::write(
            format!("{path}.metrics"),
            format!(
                "{} {} {} {} {}",
                original.volume_mm3,
                original.area_mm2,
                original.centroid_mm[0],
                original.centroid_mm[1],
                original.centroid_mm[2]
            ),
        )
        .unwrap();
        std::fs::write(path, &exported.text).unwrap();
    }
    assert_eq!(before, (a, b));
}

#[test]
fn flush_preview_is_opt_in_and_revision_safe() {
    use witness_x::shell_boolean::{ShellBooleanError, SolidShellDocument};
    let a = block(&skew());
    let mut d = SolidShellDocument::new(a).unwrap();
    let start = d.solid().clone();
    let tool = boxed(&skew(), [0.2, 0.2, 0.], [0.6, 0.6, 0.5]);
    let opts = ShellBooleanOptions::default();
    assert!(d.preview(&tool, Difference, opts).is_err());
    let p = d.preview_flush(&tool, Difference, opts).unwrap();
    let stale = d.preview_flush(&tool, Difference, opts).unwrap();
    assert_eq!(d.solid(), &start);
    let edited = p.solid().clone();
    assert!((edited.measure().volume_mm3 - start.measure().volume_mm3 + 0.08).abs() < 1e-9);
    d.commit(p).unwrap();
    assert_eq!(d.solid(), &edited);
    assert!(matches!(
        d.commit(stale),
        Err(ShellBooleanError::StaleRevision { .. })
    ));
    d.undo().unwrap();
    assert_eq!(d.solid(), &start);
    d.redo().unwrap();
    assert_eq!(d.solid(), &edited);
}
