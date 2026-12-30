#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;
use witness_x::{
    brep_boolean::NativeBooleanOperation::Difference,
    shell_boolean::{boolean_shells, measure_shell, ShellBooleanOptions},
    step::{export_edited_solid, StepFile},
};
#[test]
fn edited_curved_shell_ap242() {
    let a = block(&UNIT);
    let b = cylinder(&UNIT, [K, K], 0.27, [-0.3, 2.4], 0.3);
    let solid = boolean_shells(&a, &b, Difference, ShellBooleanOptions::default()).unwrap();
    let e = export_edited_solid(&solid).unwrap();
    let s = StepFile::parse(&e.text)
        .unwrap()
        .edited_native_shell(e.solid_id)
        .unwrap();
    let m = measure_shell(&s).unwrap();
    let expected = solid.measure();
    println!(
        "edited STEP {} bytes {} faces genus {} bound {} volume {} area {} centroid {:?}",
        e.text.len(),
        s.faces().len(),
        s.genus(),
        e.max_edge_bound_mm,
        m.volume_mm3,
        m.area_mm2,
        m.centroid_mm
    );
    assert_eq!(s.genus(), 1);
    assert!((m.volume_mm3 - expected.volume_mm3).abs() < 1e-9);
    assert!((m.area_mm2 - expected.area_mm2).abs() < 1e-9);
    assert!(dist(m.centroid_mm, expected.centroid_mm) < 1e-9);
    assert!(e.max_edge_bound_mm <= 1e-6);
    assert_eq!(e.source_faces.len(), s.faces().len());
    assert!(e.source_faces.values().any(|f| f.operand == 1));
    assert_eq!(e.edges.len(), s.edges().len());
    assert_eq!(e.vertices.len(), s.vertex_count());
    assert_eq!(e.pcurves.len(), 2 * s.edges().len());
    let broken = e.text.replacen("PCURVE('',", "UNSUPPORTED_PCURVE('',", 1);
    assert!(StepFile::parse(&broken)
        .unwrap()
        .edited_native_shell(e.solid_id)
        .is_err());
    if let Ok(path) = std::env::var("WX_EDITED_STEP") {
        std::fs::write(
            format!("{path}.metrics"),
            format!(
                "{} {} {} {} {}",
                expected.volume_mm3,
                expected.area_mm2,
                expected.centroid_mm[0],
                expected.centroid_mm[1],
                expected.centroid_mm[2]
            ),
        )
        .unwrap();
        std::fs::write(path, e.text).unwrap();
    }
}
