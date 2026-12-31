//! Exact original physical rounded box handoff, not a constructed proxy.
use witness_x::{
    shell_boolean::measure_shell,
    solid_fillet::OrthogonalBoxSolid,
    step::{export_edited_shell, StepFile},
};

#[test]
fn actual_world_box_roundtrip_at_default_step_tolerance() {
    let source = OrthogonalBoxSolid::new([0.; 3], [400., 300., 80.]).unwrap();
    let fillet = source.fillet_all_edges(10.).unwrap();
    let shell = fillet.shell();
    let m = measure_shell(shell).unwrap();
    let out = export_edited_shell(shell).unwrap();
    let file = StepFile::parse(&out.text).unwrap();
    let read = file.edited_native_shell(out.solid_id).unwrap();
    assert_eq!(
        (
            read.faces().len(),
            read.edges().len(),
            read.vertex_count(),
            read.genus()
        ),
        (26, 56, 32, 0)
    );
    assert_eq!(out.faces.len(), 26);
    assert_eq!(out.edges.len(), 56);
    assert_eq!(out.vertices.len(), 32);
    assert_eq!(out.pcurves.len(), 112);
    assert!(out.max_edge_bound_mm <= 1e-6);
    for f in shell.faces() {
        let other = read
            .faces()
            .iter()
            .find(|x| x.id == out.faces[&f.id])
            .unwrap();
        assert_eq!(f.region.surface(), other.region.surface());
    }
    assert_eq!(measure_shell(&read).unwrap(), m);
    assert_eq!(measure_shell(shell).unwrap(), m);
    assert!(fillet.matches_source(&source));
    println!(
        "RAW_WORLD_BOX_STEP_BYTES {} edge_bound {:.17e} volume {:.17} area {:.17}",
        out.text.len(),
        out.max_edge_bound_mm,
        m.volume_mm3,
        m.area_mm2
    );
    if let Ok(path) = std::env::var("WX_WORLD_BOX_STEP") {
        std::fs::write(path, out.text).unwrap();
    }
}
