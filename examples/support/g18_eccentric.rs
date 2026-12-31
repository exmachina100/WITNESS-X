//! The original immutable G18 input, evaluated through the separate
//! existing eccentric-cylinder API. No kernel or frozen harness changes.
use witness_x::{
    cylinder_boolean::{
        build_native_cylinder, cylinder_boolean, offset_cylinder_through_difference,
        CylinderBooleanError, CylinderBooleanOp, EmbeddedNativeCylinder,
        EmbeddedOffsetCylinderDifference, NativeCylinderSpec,
    },
    trim::TrimLocation,
};

pub const ID: &str = "G18-offset-refused";
pub const TOL: f64 = 1e-7;
pub const TARGET: NativeCylinderSpec = NativeCylinderSpec {
    center_mm: [0., 0.],
    radius_mm: 2.,
    z_mm: [0., 3.],
};
pub const TOOL: NativeCylinderSpec = NativeCylinderSpec {
    center_mm: [0.5, 0.],
    radius_mm: 1.,
    z_mm: [0., 3.],
};
pub fn original_case() -> (
    EmbeddedNativeCylinder,
    EmbeddedNativeCylinder,
    EmbeddedOffsetCylinderDifference,
) {
    let a = build_native_cylinder(TARGET, TOL).unwrap();
    let b = build_native_cylinder(TOOL, TOL).unwrap();
    let original_a = a.clone();
    let original_b = b.clone();
    assert_eq!(
        cylinder_boolean(&a, &b, CylinderBooleanOp::Difference, TOL),
        Err(CylinderBooleanError::AxisMismatch)
    );
    let d = offset_cylinder_through_difference(&a, std::slice::from_ref(&b), TOL).unwrap();
    assert_eq!(a, original_a);
    assert_eq!(b, original_b);
    assert_eq!(d.target_spec(), TARGET);
    assert_eq!(d.tool_specs(), &[TOOL]);
    assert!(d.enclosure_verified());
    let sh = d.shell();
    assert_eq!(
        (
            sh.faces().len(),
            sh.edges().len(),
            sh.vertex_count(),
            sh.euler_characteristic(),
            sh.genus()
        ),
        (10, 24, 16, 0, 1)
    );
    assert_eq!(
        sh.faces()
            .iter()
            .map(|f| f.region.loops().len() - 1)
            .sum::<usize>(),
        2
    );
    let exact = 9. * std::f64::consts::PI;
    let [lo, hi] = d.volume_bounds_mm3();
    assert!(lo <= exact && exact <= hi);
    for f in sh.faces() {
        let src = d.original_face(f.id).unwrap();
        let original = match src.original.operand_index {
            0 => a.shell(),
            1 => b.shell(),
            _ => panic!("unexpected source operand"),
        };
        let old = original
            .faces()
            .iter()
            .find(|x| x.id == src.original.original_id)
            .unwrap();
        assert_eq!(f.region.surface(), old.region.surface());
        assert_eq!(f.reversed, old.reversed ^ src.reversed_from_source);
        if src.retrimmed {
            assert_eq!(src.original.operand_index, 0);
            assert_eq!(f.region.loops()[0], old.region.loops()[0]);
            let inner = b
                .shell()
                .faces()
                .iter()
                .find(|x| x.id == src.original.original_id)
                .unwrap();
            let hole = inner.region.loops()[0]
                .iter()
                .rev()
                .map(|c| c.reversed_bezier().unwrap())
                .collect::<Vec<_>>();
            assert_eq!(f.region.loops()[1], hole);
            assert_eq!(f.region.classify([-1.5, 0.]).unwrap(), TrimLocation::Inside);
            assert_eq!(
                f.region.classify(TOOL.center_mm).unwrap(),
                TrimLocation::Outside
            );
            assert_eq!(
                f.region.classify([1.5, 0.]).unwrap(),
                TrimLocation::Boundary
            );
            assert_eq!(f.region.classify([2.5, 0.]).unwrap(), TrimLocation::Outside);
        } else {
            assert_eq!(f.region, old.region);
        }
    }
    for e in sh.edges() {
        let src = d.original_edge(e.id).unwrap();
        let old = match src.operand_index {
            0 => a.shell(),
            1 => b.shell(),
            _ => panic!("unexpected source operand"),
        };
        assert!(old.edges().iter().any(|x| x.id == src.original_id));
        assert_eq!(
            e.uses[0].vertices,
            [e.uses[1].vertices[1], e.uses[1].vertices[0]]
        );
        assert!(e.evidence.lift_gap_bound_mm <= TOL);
        for v in e.uses[0].vertices {
            let id = d.original_vertex(v).unwrap();
            let old = match id.operand_index {
                0 => a.shell(),
                1 => b.shell(),
                _ => panic!("unexpected source operand"),
            };
            assert!(old
                .edges()
                .iter()
                .any(|x| x.uses[0].vertices.contains(&id.original_id)));
        }
    }
    (a, b, d)
}
