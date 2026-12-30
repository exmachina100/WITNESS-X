#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;
use witness_x::{
    brep_boolean::NativeBooleanOperation::Difference,
    shell_boolean::{boolean_shells, measure_shell, ShellBooleanOptions},
    solid_fillet::CylinderRimSolid,
    step::{
        export_nested_edited_assembly, AssemblyDefinitionSpec, AssemblyPlacement, AssemblyTarget,
        EditedProductSpec, NestedOccurrenceSpec, StepFile,
    },
};

fn p(translation_mm: [f64; 3], quarter_turns: u8) -> AssemblyPlacement {
    AssemblyPlacement {
        translation_mm,
        quarter_turns,
    }
}

#[test]
fn nested_real_part_instances() {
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
    let defs = [
        AssemblyDefinitionSpec {
            identifier: "Frame",
            name: "Frame",
            revision: "E",
        },
        AssemblyDefinitionSpec {
            identifier: "Module",
            name: "Module",
            revision: "F",
        },
        AssemblyDefinitionSpec {
            identifier: "Insert",
            name: "Insert",
            revision: "G",
        },
    ];
    let occurrences = [
        NestedOccurrenceSpec {
            identifier: "left-unit",
            parent: 0,
            target: AssemblyTarget::Assembly(1),
            placement: p([10., 0., 0.], 1),
        },
        NestedOccurrenceSpec {
            identifier: "right-unit",
            parent: 0,
            target: AssemblyTarget::Assembly(1),
            placement: p([-10., 0., 0.], 3),
        },
        NestedOccurrenceSpec {
            identifier: "direct-rim",
            parent: 0,
            target: AssemblyTarget::Part(1),
            placement: p([0., 30., 0.], 0),
        },
        NestedOccurrenceSpec {
            identifier: "nested",
            parent: 1,
            target: AssemblyTarget::Assembly(2),
            placement: p([0., 5., 2.], 1),
        },
        NestedOccurrenceSpec {
            identifier: "rim-local",
            parent: 1,
            target: AssemblyTarget::Part(1),
            placement: p([4., 0., 0.], 0),
        },
        NestedOccurrenceSpec {
            identifier: "bore-local",
            parent: 2,
            target: AssemblyTarget::Part(0),
            placement: p([1., 2., 3.], 3),
        },
    ];
    let exported = export_nested_edited_assembly(&parts, &defs, &occurrences).unwrap();
    let graph = StepFile::parse(&exported)
        .unwrap()
        .nested_edited_assembly()
        .unwrap();
    assert_eq!(graph.root, 0);
    assert_eq!(graph.parts.len(), 2);
    assert_eq!(graph.assemblies.len(), 3);
    assert_eq!(graph.occurrences.len(), 6);
    for (a, b) in defs.iter().zip(&graph.assemblies) {
        assert_eq!(a.identifier, b.identifier);
        assert_eq!(a.name, b.name);
        assert_eq!(a.revision, b.revision);
    }
    for (a, b) in occurrences.iter().zip(&graph.occurrences) {
        assert_eq!(a.identifier, b.identifier);
        assert_eq!(a.parent, b.parent);
        assert_eq!(a.target, b.target);
        assert_eq!(a.placement, b.placement);
    }
    for (a, b) in parts.iter().zip(&graph.parts) {
        assert_eq!(a.identifier, b.identifier);
        assert_eq!(a.shell.genus(), b.shell.genus());
        assert_eq!(a.shell.vertex_count(), b.shell.vertex_count());
        let m = measure_shell(a.shell).unwrap();
        let n = measure_shell(&b.shell).unwrap();
        assert!((m.volume_mm3 - n.volume_mm3).abs() < 1e-8);
        assert!(dist(m.centroid_mm, n.centroid_mm) < 1e-8);
    }
    let leaves = graph.world_instances().unwrap();
    let expected = [
        (0, p([4., -2., 5.], 1)),
        (1, p([10., 4., 0.], 1)),
        (0, p([-4., 2., 5.], 3)),
        (1, p([-10., -4., 0.], 3)),
        (1, p([0., 30., 0.], 0)),
    ];
    assert_eq!(leaves.len(), expected.len());
    let mut metrics = String::new();
    for (leaf, (part, placement)) in leaves.iter().zip(expected) {
        assert_eq!(leaf.part, part);
        assert_eq!(leaf.placement, placement);
        let m = measure_shell(parts[part].shell).unwrap();
        let c = placement.world_point(m.centroid_mm).unwrap();
        metrics.push_str(&format!(
            "{} {} {} {} {} {}\n",
            part, m.volume_mm3, m.area_mm2, c[0], c[1], c[2]
        ));
    }
    assert_eq!(leaves[0].path, ["left-unit", "nested", "bore-local"]);
    assert_eq!(leaves[2].path, ["right-unit", "nested", "bore-local"]);
    // A real reached cycle with every original part still used must refuse.
    let mut cyclic = occurrences
        .iter()
        .map(|o| NestedOccurrenceSpec {
            identifier: o.identifier,
            parent: o.parent,
            target: o.target,
            placement: o.placement,
        })
        .collect::<Vec<_>>();
    cyclic.push(NestedOccurrenceSpec {
        identifier: "cycle-back",
        parent: 2,
        target: AssemblyTarget::Assembly(1),
        placement: p([0., 0., 0.], 0),
    });
    assert!(export_nested_edited_assembly(&parts, &defs, &cyclic).is_err());
    let bad = exported.replacen("'right-unit'", "'left-unit'", 1);
    assert!(StepFile::parse(&bad)
        .unwrap()
        .nested_edited_assembly()
        .is_err());
    let orphan = exported.replacen(
        "ENDSEC;\nEND-ISO",
        "#999999=CARTESIAN_POINT('',(0.,0.,0.));\nENDSEC;\nEND-ISO",
        1,
    );
    assert!(StepFile::parse(&orphan)
        .unwrap()
        .nested_edited_assembly()
        .is_err());
    if let Ok(path) = std::env::var("WX_NESTED_ASSEMBLY_STEP") {
        std::fs::write(format!("{path}.metrics"), metrics).unwrap();
        std::fs::write(path, exported).unwrap();
    }
}
