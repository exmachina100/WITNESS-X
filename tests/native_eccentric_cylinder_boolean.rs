use witness_x::{
    cylinder_boolean::{
        build_native_cylinder, offset_cylinder_through_difference, EmbeddedNativeCylinder,
        MultiCylinderDifferenceError, NativeCylinderSpec,
    },
    sewing::sew_closed_native_circular_annulus_shell,
    trim::TrimLocation,
};
fn cyl(center: [f64; 2], r: f64, z: [f64; 2]) -> EmbeddedNativeCylinder {
    build_native_cylinder(
        NativeCylinderSpec {
            center_mm: center,
            radius_mm: r,
            z_mm: z,
        },
        1e-7,
    )
    .unwrap()
}
#[test]
fn actual_eccentric_one_and_two_hole_native_solids_preserve_all_original_geometry() {
    let target = cyl([0., 0.], 5., [0., 3.]);
    let single = vec![cyl([1., 1.], 1., [0., 3.])];
    let multi = vec![cyl([1.5, 0.], 1., [0., 3.]), cyl([-2., 1.], 0.75, [0., 3.])];
    for tools in [single, multi] {
        let imm = tools.clone();
        let n = tools.len();
        let d = offset_cylinder_through_difference(&target, &tools, 1e-7).unwrap();
        let shell = d.shell();
        assert!(d.enclosure_verified());
        assert!(!shell.enclosure_verified());
        assert_eq!(
            (
                shell.faces().len(),
                shell.edges().len(),
                shell.vertex_count(),
                shell.euler_characteristic(),
                shell.genus()
            ),
            (
                4 * (n + 1) + 2,
                12 * (n + 1),
                8 * (n + 1),
                2 - 2 * n as isize,
                n
            )
        );
        let analytic = std::f64::consts::PI
            * (25.
                - tools
                    .iter()
                    .map(|t| t.spec().radius_mm.powi(2))
                    .sum::<f64>())
            * 3.;
        let bounds = d.volume_bounds_mm3();
        assert!(bounds[0] <= analytic && analytic <= bounds[1]);
        assert!(shell
            .edges()
            .iter()
            .all(|e| d.original_edge(e.id).is_some()));
        let vertices = shell
            .edges()
            .iter()
            .flat_map(|e| e.uses[0].vertices)
            .collect::<std::collections::BTreeSet<_>>();
        assert_eq!(vertices.len(), 8 * (n + 1));
        assert!(vertices.iter().all(|v| d.original_vertex(*v).is_some()));
        let mut radial = 0.0_f64;
        let mut count = 0;
        for f in shell.faces() {
            let src = d.original_face(f.id).unwrap();
            let s = if src.original.operand_index == 0 {
                &target
            } else {
                &tools[src.original.operand_index - 1]
            };
            let original = s
                .shell()
                .faces()
                .iter()
                .find(|o| o.id == src.original.original_id)
                .unwrap();
            assert_eq!(f.region.surface(), original.region.surface());
            assert_eq!(f.reversed, original.reversed ^ src.reversed_from_source);
            if src.retrimmed {
                assert_eq!(src.original.operand_index, 0);
                assert_eq!(f.region.loops().len(), n + 1);
                assert_eq!(f.region.loops()[0], original.region.loops()[0]);
                for (i, t) in tools.iter().enumerate() {
                    let cap = t
                        .shell()
                        .faces()
                        .iter()
                        .find(|p| p.id == src.original.original_id)
                        .unwrap();
                    let hole = cap.region.loops()[0]
                        .iter()
                        .rev()
                        .map(|c| c.reversed_bezier().unwrap())
                        .collect::<Vec<_>>();
                    assert_eq!(f.region.loops()[i + 1], hole);
                    assert_eq!(
                        f.region.classify(t.spec().center_mm).unwrap(),
                        TrimLocation::Outside
                    );
                }
                assert_eq!(f.region.classify([0., 0.]).unwrap(), TrimLocation::Inside);
                assert_eq!(f.region.classify([5.5, 0.]).unwrap(), TrimLocation::Outside);
            } else {
                assert_eq!(f.region, original.region);
                for i in 0..13 {
                    for j in 0..5 {
                        let u = (i as f64 + 0.31) / 13.;
                        let v = (j as f64 + 0.47) / 5.;
                        let p = f.region.surface().jet_ordered(u, v, 0).unwrap()[0][0];
                        let sp = s.spec();
                        radial = radial.max(
                            ((p[0] - sp.center_mm[0]).hypot(p[1] - sp.center_mm[1]) - sp.radius_mm)
                                .abs(),
                        );
                        assert!((p[2] - 3. * v).abs() < 1e-12);
                        count += 1;
                    }
                }
            }
        }
        let mut gap = 0.0_f64;
        let mut stations = 0;
        for edge in shell.edges() {
            assert_eq!(
                edge.uses[0].vertices,
                [edge.uses[1].vertices[1], edge.uses[1].vertices[0]]
            );
            let uses = edge.uses.map(|u| {
                let f = shell.faces().iter().find(|f| f.id == u.face_id).unwrap();
                (f, u.arc_index)
            });
            let reverse = uses[0].0.arcs[uses[0].1].vertices != uses[1].0.arcs[uses[1].1].vertices;
            for i in 0..17 {
                let t = (i as f64 + 0.43) / 17.;
                let p = std::array::from_fn::<_, 2, _>(|i| {
                    let (f, j) = uses[i];
                    let c = f.region.loops().iter().flatten().nth(j).unwrap();
                    let [lo, hi] = c.axis().domain();
                    let t = if i == 1 && reverse { 1. - t } else { t };
                    let uv = c.jet(lo + (hi - lo) * t).unwrap()[0];
                    f.region.surface().jet_ordered(uv[0], uv[1], 0).unwrap()[0][0]
                });
                let g = p[0]
                    .into_iter()
                    .zip(p[1])
                    .fold(0.0_f64, |m, (a, b)| m.hypot(a - b));
                assert!(g <= edge.evidence.lift_gap_bound_mm);
                gap = gap.max(g);
                stations += 1;
            }
        }
        assert!(radial < 1e-12 && gap < 1e-11);
        assert_eq!(tools, imm);
        assert!(sew_closed_native_circular_annulus_shell(shell.faces(), 1e-7).is_err()); // old concentric gate remains strict
        println!("ECCENTRIC CYLINDER {n} actual holes: native genus{} volume {bounds:?}, original curved stations {count} gap {radial:e}, paired seam stations {stations} gap {gap:e}",shell.genus());
    }
}
#[test]
fn overlapping_unproved_containment_partial_height_and_excess_tool_count_refuse() {
    let target = cyl([0., 0.], 5., [0., 3.]);
    let outside = cyl([4.5, 0.], 1., [0., 3.]);
    assert_eq!(
        offset_cylinder_through_difference(&target, &[outside], 1e-7),
        Err(MultiCylinderDifferenceError::ContainmentUnproved { tool: 0 })
    );
    // Euclidean containment could hold, but exact conservative L1
    // certificate does not admit it: no fabricated broad acceptance.
    let unproved = cyl([3., 3.], 0.5, [0., 3.]);
    assert_eq!(
        offset_cylinder_through_difference(&target, &[unproved], 1e-7),
        Err(MultiCylinderDifferenceError::ContainmentUnproved { tool: 0 })
    );
    let a = cyl([0., 0.], 0.75, [0., 3.]);
    let b = cyl([0.5, 0.], 0.75, [0., 3.]);
    assert_eq!(
        offset_cylinder_through_difference(&target, &[a, b], 1e-7),
        Err(MultiCylinderDifferenceError::SeparationUnproved {
            first: 0,
            second: 1
        })
    );
    let a = cyl([0., 0.], 0.75, [0., 3.]);
    let b = cyl([1.125, 1.125], 0.75, [0., 3.]);
    assert_eq!(
        offset_cylinder_through_difference(&target, &[a, b], 1e-7),
        Err(MultiCylinderDifferenceError::SeparationUnproved {
            first: 0,
            second: 1
        })
    );
    let partial = cyl([0., 0.], 1., [1., 3.]);
    assert_eq!(
        offset_cylinder_through_difference(&target, &[partial], 1e-7),
        Err(MultiCylinderDifferenceError::HeightMismatch)
    );
    assert_eq!(
        offset_cylinder_through_difference(&target, &[], 1e-7),
        Err(MultiCylinderDifferenceError::UnsupportedToolCount)
    );
}
