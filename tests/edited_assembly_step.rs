#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;
use witness_x::{
    brep_boolean::NativeBooleanOperation::Difference,
    shell_boolean::{boolean_shells, measure_shell, ShellBooleanOptions},
    solid_fillet::CylinderRimSolid,
    step::{
        export_edited_assembly, AssemblyOccurrenceSpec, AssemblyPlacement, EditedProductSpec,
        StepFile,
    },
};

#[test]
fn actual_edited_assembly_instances() {
    let a = block(&UNIT);
    let b = cylinder(&UNIT, [K, K], 0.27, [-0.3, 2.4], 0.3);
    let cut = boolean_shells(&a, &b, Difference, ShellBooleanOptions::default()).unwrap();
    let rim = CylinderRimSolid::new([-0.5, 1.7], 2., 2.2, 3.7, -0.71)
        .unwrap()
        .fillet_top(0.24)
        .unwrap();
    let parts = [
        EditedProductSpec {
            identifier: "Bore",
            name: "Bored part",
            revision: "C",
            shell: &cut.shells()[0],
        },
        EditedProductSpec {
            identifier: "Rim",
            name: "Rounded part",
            revision: "D",
            shell: rim.shell(),
        },
    ];
    let occurrences = [
        AssemblyOccurrenceSpec {
            identifier: "bore-a",
            part: 0,
            placement: AssemblyPlacement {
                translation_mm: [10., 0., 0.],
                quarter_turns: 0,
            },
        },
        AssemblyOccurrenceSpec {
            identifier: "bore-b",
            part: 0,
            placement: AssemblyPlacement {
                translation_mm: [0., 20., 1.],
                quarter_turns: 1,
            },
        },
        AssemblyOccurrenceSpec {
            identifier: "rim",
            part: 1,
            placement: AssemblyPlacement {
                translation_mm: [-20., 0., 0.],
                quarter_turns: 3,
            },
        },
    ];
    let export =
        export_edited_assembly("Frame-1", "Frame assembly", "E", &parts, &occurrences).unwrap();
    let read = StepFile::parse(&export)
        .unwrap()
        .edited_native_assembly()
        .unwrap();
    assert_eq!(read.identifier, "Frame-1");
    assert_eq!(read.name, "Frame assembly");
    assert_eq!(read.revision, "E");
    assert_eq!(read.parts.len(), 2);
    assert_eq!(read.occurrences.len(), 3);
    let mut metrics = String::new();
    for (p, q) in parts.iter().zip(&read.parts) {
        assert_eq!(p.identifier, q.identifier);
        assert_eq!(p.name, q.name);
        assert_eq!(p.revision, q.revision);
        assert_eq!(p.shell.genus(), q.shell.genus());
        assert_eq!(p.shell.vertex_count(), q.shell.vertex_count());
        let a = measure_shell(p.shell).unwrap();
        let b = measure_shell(&q.shell).unwrap();
        assert!((a.volume_mm3 - b.volume_mm3).abs() < 1e-8);
        assert!(dist(a.centroid_mm, b.centroid_mm) < 1e-8);
    }
    for (a, b) in occurrences.iter().zip(&read.occurrences) {
        assert_eq!(a.identifier, b.identifier);
        assert_eq!(a.part, b.part);
        assert_eq!(a.placement, b.placement);
        let m = measure_shell(parts[a.part].shell).unwrap();
        let c = a.placement.world_point(m.centroid_mm).unwrap();
        metrics.push_str(&format!(
            "{} {} {} {} {} {}\n",
            a.part, m.volume_mm3, m.area_mm2, c[0], c[1], c[2]
        ));
    }
    assert_eq!(read.occurrences[0].part, read.occurrences[1].part);
    let bad = export.replacen("'bore-b'", "'bore-a'", 1);
    assert!(StepFile::parse(&bad)
        .unwrap()
        .edited_native_assembly()
        .is_err());
    let orphan = export.replacen(
        "ENDSEC;\nEND-ISO",
        "#999999=CARTESIAN_POINT('',(0.,0.,0.));\nENDSEC;\nEND-ISO",
        1,
    );
    assert!(StepFile::parse(&orphan)
        .unwrap()
        .edited_native_assembly()
        .is_err());
    if let Ok(path) = std::env::var("WX_EDITED_ASSEMBLY_STEP") {
        std::fs::write(format!("{path}.metrics"), metrics).unwrap();
        std::fs::write(path, export).unwrap();
    }
}
