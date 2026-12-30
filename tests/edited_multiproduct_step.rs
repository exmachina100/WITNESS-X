#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;
use witness_x::{
    brep_boolean::NativeBooleanOperation::Difference,
    shell_boolean::{boolean_shells, measure_shell, ShellBooleanOptions},
    solid_fillet::CylinderRimSolid,
    step::{export_edited_products, EditedProductSpec, StepFile},
};
#[test]
fn actual_edited_products_share_one_ap242_file() {
    let a = block(&UNIT);
    let b = cylinder(&UNIT, [K, K], 0.27, [-0.3, 2.4], 0.3);
    let cut = boolean_shells(&a, &b, Difference, ShellBooleanOptions::default()).unwrap();
    let rim = CylinderRimSolid::new([-0.5, 1.7], 2., 2.2, 3.7, -0.71)
        .unwrap()
        .fillet_top(0.24)
        .unwrap();
    let specs = [
        EditedProductSpec {
            identifier: "Bore-01",
            name: "Bored housing",
            revision: "C",
            shell: &cut.shells()[0],
        },
        EditedProductSpec {
            identifier: "Rim-02",
            name: "Rim's solid",
            revision: "D",
            shell: rim.shell(),
        },
    ];
    let exported = export_edited_products(&specs).unwrap();
    let read = StepFile::parse(&exported.text)
        .unwrap()
        .edited_native_products()
        .unwrap();
    assert_eq!(read.len(), 2);
    let mut metrics = String::new();
    for ((input, got), ids) in specs.iter().zip(&read).zip(&exported.products) {
        assert_eq!(got.identifier, input.identifier);
        assert_eq!(got.name, input.name);
        assert_eq!(got.revision, input.revision);
        assert_eq!(got.solid_id, ids.solid_id);
        let a = measure_shell(input.shell).unwrap();
        let b = measure_shell(&got.shell).unwrap();
        assert_eq!(input.shell.genus(), got.shell.genus());
        assert_eq!(input.shell.vertex_count(), got.shell.vertex_count());
        assert_eq!(input.shell.edges().len(), got.shell.edges().len());
        assert_eq!(input.shell.faces().len(), got.shell.faces().len());
        for f in input.shell.faces() {
            let r = got
                .shell
                .faces()
                .iter()
                .find(|x| x.id == ids.faces[&f.id])
                .unwrap();
            assert_eq!(r.region.surface(), f.region.surface());
        }
        assert!((a.volume_mm3 - b.volume_mm3).abs() < 1e-8);
        assert!((a.area_mm2 - b.area_mm2).abs() < 1e-8);
        assert!(dist(a.centroid_mm, b.centroid_mm) < 1e-8);
        metrics.push_str(&format!(
            "{} {} {} {} {}\n",
            a.volume_mm3, a.area_mm2, a.centroid_mm[0], a.centroid_mm[1], a.centroid_mm[2]
        ));
    }
    assert_ne!(exported.products[0].solid_id, exported.products[1].solid_id);
    let broken = exported.text.replacen("'Rim-02'", "'Bore-01'", 1);
    assert!(StepFile::parse(&broken)
        .unwrap()
        .edited_native_products()
        .is_err());
    let orphan = exported.text.replacen(
        "ENDSEC;\nEND-ISO",
        "#999999=CARTESIAN_POINT('',(0.,0.,0.));\nENDSEC;\nEND-ISO",
        1,
    );
    assert!(StepFile::parse(&orphan)
        .unwrap()
        .edited_native_products()
        .is_err());
    if let Ok(path) = std::env::var("WX_EDITED_PRODUCTS_STEP") {
        std::fs::write(format!("{path}.metrics"), metrics).unwrap();
        std::fs::write(path, exported.text).unwrap();
    }
}
