//! Real native fillet-to-STEP handoff; no reconstructed proxy.
use witness_x::{
    shell_boolean::measure_shell,
    solid_fillet::CylinderRimSolid,
    step::{export_edited_shell, StepFile},
};
#[test]
fn actual_solid_fillet_ap242() {
    let source = CylinderRimSolid::new([-0.5, 1.7], 2., 2.2, 3.7, -0.71).unwrap();
    let rounded = source.fillet_top(0.24).unwrap();
    let shell = rounded.shell();
    let export = export_edited_shell(shell).unwrap();
    let read = StepFile::parse(&export.text)
        .unwrap()
        .edited_native_shell(export.solid_id)
        .unwrap();
    let measured = measure_shell(&read).unwrap();
    let expected = measure_shell(shell).unwrap();
    assert_eq!(read.genus(), shell.genus());
    assert_eq!(read.faces().len(), shell.faces().len());
    assert_eq!(read.edges().len(), shell.edges().len());
    assert_eq!(read.vertex_count(), shell.vertex_count());
    assert!(export.max_edge_bound_mm <= 1e-6);
    assert!((expected.volume_mm3 - measured.volume_mm3).abs() < 1e-8);
    assert!((expected.area_mm2 - measured.area_mm2).abs() < 1e-8);
    assert!(expected
        .centroid_mm
        .iter()
        .zip(measured.centroid_mm)
        .all(|(x, y)| (x - y).abs() < 1e-8));
    println!(
        "fillet STEP {} bytes faces {} genus {} bound {} volume {} area {} centroid {:?}",
        export.text.len(),
        read.faces().len(),
        read.genus(),
        export.max_edge_bound_mm,
        measured.volume_mm3,
        measured.area_mm2,
        measured.centroid_mm
    );
    if let Ok(path) = std::env::var("WX_FILLET_STEP") {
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
        std::fs::write(path, export.text).unwrap();
    }
}
