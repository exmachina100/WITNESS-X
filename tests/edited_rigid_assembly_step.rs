#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;
use witness_x::{
    brep_boolean::NativeBooleanOperation::Difference,
    shell_boolean::{boolean_shells, measure_shell, ShellBooleanOptions},
    solid_fillet::CylinderRimSolid,
    step::{
        export_rigid_nested_edited_assembly, AssemblyDefinitionSpec, AssemblyTarget,
        EditedProductSpec, NestedOccurrenceSpec, RigidAssemblyPlacement, StepFile,
    },
};
type Matrix = [[f64; 3]; 3];
fn quaternion_matrix(axis: [f64; 3], angle: f64) -> Matrix {
    let n = axis.iter().map(|v| v * v).sum::<f64>().sqrt();
    let (s, w) = (angle / 2.).sin_cos();
    let [x, y, z] = axis.map(|v| s * v / n);
    [
        [
            1. - 2. * (y * y + z * z),
            2. * (x * y - z * w),
            2. * (x * z + y * w),
        ],
        [
            2. * (x * y + z * w),
            1. - 2. * (x * x + z * z),
            2. * (y * z - x * w),
        ],
        [
            2. * (x * z - y * w),
            2. * (y * z + x * w),
            1. - 2. * (x * x + y * y),
        ],
    ]
}
fn apply(a: Matrix, b: [f64; 3]) -> [f64; 3] {
    a.map(|r| r.iter().zip(b).map(|(x, y)| x * y).sum())
}
fn multiply(a: Matrix, b: Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum()))
}
fn sum(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| a[i] + b[i])
}
fn compose(a: (Matrix, [f64; 3]), b: (Matrix, [f64; 3])) -> (Matrix, [f64; 3]) {
    (multiply(a.0, b.0), sum(apply(a.0, b.1), a.1))
}
fn rows(p: RigidAssemblyPlacement) -> Matrix {
    let a = p.axes();
    std::array::from_fn(|i| std::array::from_fn(|j| a[j][i]))
}
#[test]
fn arbitrary_rigid_assembly_instances() {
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
    let assemblies = [
        AssemblyDefinitionSpec {
            identifier: "Root",
            name: "Root",
            revision: "E",
        },
        AssemblyDefinitionSpec {
            identifier: "Module",
            name: "Module",
            revision: "F",
        },
    ];
    let inputs = [
        ([10., 0., 1.], [1., 2., 3.], 0.61),
        ([-20., 0., 0.], [-2., 1., 1.], -0.83),
        ([0., 30., 0.], [1., -3., 2.], 1.22),
        ([0., 4., 5.], [1., 0., 0.], 0.49),
        ([3., 0., -2.], [0., 1., 1.], -0.71),
    ];
    let rigid = inputs.map(|(t, a, v)| RigidAssemblyPlacement::from_axis_angle(t, a, v).unwrap());
    let expected = inputs.map(|(t, a, v)| (quaternion_matrix(a, v), t));
    let occurrences = [
        NestedOccurrenceSpec {
            identifier: "left",
            parent: 0,
            target: AssemblyTarget::Assembly(1),
            placement: rigid[0],
        },
        NestedOccurrenceSpec {
            identifier: "right",
            parent: 0,
            target: AssemblyTarget::Assembly(1),
            placement: rigid[1],
        },
        NestedOccurrenceSpec {
            identifier: "direct",
            parent: 0,
            target: AssemblyTarget::Part(1),
            placement: rigid[2],
        },
        NestedOccurrenceSpec {
            identifier: "bore",
            parent: 1,
            target: AssemblyTarget::Part(0),
            placement: rigid[3],
        },
        NestedOccurrenceSpec {
            identifier: "rim",
            parent: 1,
            target: AssemblyTarget::Part(1),
            placement: rigid[4],
        },
    ];
    let exported = export_rigid_nested_edited_assembly(&parts, &assemblies, &occurrences).unwrap();
    let file = StepFile::parse(&exported).unwrap();
    assert!(file.nested_edited_assembly().is_err());
    let graph = file.rigid_nested_edited_assembly().unwrap();
    assert_eq!(graph.parts.len(), 2);
    assert_eq!(graph.assemblies.len(), 2);
    assert_eq!(graph.occurrences.len(), 5);
    for (a, b) in occurrences.iter().zip(&graph.occurrences) {
        assert_eq!(a.identifier, b.identifier);
        assert_eq!(a.target, b.target);
        assert_eq!(a.parent, b.parent);
        assert_eq!(a.placement, b.placement);
    }
    let leaves = graph.rigid_world_instances().unwrap();
    let expected_world = [
        (0, compose(expected[0], expected[3])),
        (1, compose(expected[0], expected[4])),
        (0, compose(expected[1], expected[3])),
        (1, compose(expected[1], expected[4])),
        (1, expected[2]),
    ];
    assert_eq!(leaves.len(), expected_world.len());
    let mut metrics = String::new();
    for (leaf, (part, (matrix, t))) in leaves.iter().zip(expected_world) {
        assert_eq!(leaf.part, part);
        for (a, b) in rows(leaf.placement)
            .iter()
            .flatten()
            .zip(matrix.iter().flatten())
        {
            assert!((a - b).abs() < 1e-12);
        }
        assert!(dist(leaf.placement.translation_mm(), t) < 1e-12);
        let m = measure_shell(parts[part].shell).unwrap();
        let c = sum(apply(matrix, m.centroid_mm), t);
        assert!(dist(leaf.placement.world_point(m.centroid_mm).unwrap(), c) < 1e-12);
        metrics.push_str(&format!(
            "{} {} {} {} {} {}",
            part, m.volume_mm3, m.area_mm2, c[0], c[1], c[2]
        ));
        for x in matrix.into_iter().flatten().chain(t) {
            metrics.push_str(&format!(" {x}"));
        }
        metrics.push('\n');
    }
    // Reject improper/reflected and sheared/scaled frames instead of silently fixing them.
    for bad in [
        [[1., 0., 0.], [0., -1., 0.], [0., 0., 1.]],
        [[1., 0., 0.], [0.1, 1., 0.], [0., 0., 1.]],
        [[2., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
    ] {
        assert!(RigidAssemblyPlacement::from_frame([0.; 3], bad).is_err());
    }
    assert!(RigidAssemblyPlacement::from_axis_angle([0.; 3], [0.; 3], 0.5).is_err());
    assert!(
        RigidAssemblyPlacement::from_axis_angle([f64::INFINITY, 0., 0.], [1., 0., 0.], 0.5)
            .is_err()
    );
    assert!(RigidAssemblyPlacement::from_axis_angle([0.; 3], [1., 0., 0.], f64::NAN).is_err());
    let axes = rigid[0].axes();
    assert_eq!(
        RigidAssemblyPlacement::from_frame(rigid[0].translation_mm(), axes).unwrap(),
        rigid[0]
    );
    let x = axes[0];
    let old = format!("DIRECTION('',({:.17E},{:.17E},{:.17E}))", x[0], x[1], x[2]);
    assert!(exported.contains(&old));
    let scaled = exported.replacen(&old, "DIRECTION('',(2.,0.,0.))", 1);
    assert!(StepFile::parse(&scaled)
        .unwrap()
        .rigid_nested_edited_assembly()
        .is_err());
    let orphan = exported.replacen(
        "ENDSEC;\nEND-ISO",
        "#999999=CARTESIAN_POINT('',(0.,0.,0.));\nENDSEC;\nEND-ISO",
        1,
    );
    assert!(StepFile::parse(&orphan)
        .unwrap()
        .rigid_nested_edited_assembly()
        .is_err());
    if let Ok(path) = std::env::var("WX_RIGID_ASSEMBLY_STEP") {
        std::fs::write(format!("{path}.metrics"), metrics).unwrap();
        std::fs::write(path, exported).unwrap();
    }
}
