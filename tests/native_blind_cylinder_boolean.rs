use witness_x::{
    cylinder_boolean::{
        build_native_cylinder, offset_cylinder_blind_difference, BlindCylinderEdgeSource,
        BlindCylinderVertexSource, CylinderBooleanError, EmbeddedNativeCylinder,
        MultiCylinderDifferenceError, NativeCylinderSpec,
    },
    sewing::{
        sew_closed_native_offset_blind_holes_shell, sew_closed_native_offset_circular_holes_shell,
    },
    trim::TrimLocation,
};
fn cyl(center: [f64; 2], radius: f64, z: [f64; 2]) -> EmbeddedNativeCylinder {
    build_native_cylinder(
        NativeCylinderSpec {
            center_mm: center,
            radius_mm: radius,
            z_mm: z,
        },
        1e-7,
    )
    .unwrap()
}
#[test]
fn actual_blind_offset_cavities_retain_original_floors_and_trimmed_source_sides() {
    let target = cyl([0., 0.], 5., [0., 4.]);
    let single = vec![cyl([1., 1.], 1., [2., 6.])];
    let multi = vec![cyl([1.5, 0.], 1., [1., 7.]), cyl([-2., 1.], 0.75, [3., 5.])];
    for tools in [single, multi] {
        let imm = (target.clone(), tools.clone());
        let d = offset_cylinder_blind_difference(&target, &tools, 1e-7).unwrap();
        let n = tools.len();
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
            (6 + 5 * n, 12 * (n + 1), 8 * (n + 1), 2, 0)
        );
        let analytic = std::f64::consts::PI
            * (25. * 4.
                - tools
                    .iter()
                    .map(|t| t.spec().radius_mm.powi(2) * (4. - t.spec().z_mm[0]))
                    .sum::<f64>());
        let bounds = d.volume_bounds_mm3();
        assert!(bounds[0] <= analytic && analytic <= bounds[1]);
        let mut curved = 0;
        let mut radial = 0.0_f64;
        let mut height = 0.0_f64;
        let mut floor_count = 0;
        for f in shell.faces() {
            let src = d.original_face(f.id).unwrap();
            let i = src.original.operand_index;
            let s = if i == 0 { &target } else { &tools[i - 1] };
            let id = src.original.original_id;
            let orig = s.shell().faces().iter().find(|x| x.id == id).unwrap();
            assert_eq!(f.region.surface(), orig.region.surface());
            assert_eq!(f.reversed, orig.reversed ^ src.reversed_from_source);
            if i == 0 && id == 6 {
                assert!(src.retrimmed);
                assert_eq!(f.region.loops()[0], orig.region.loops()[0]);
                assert_eq!(f.region.loops().len(), n + 1);
                for (j, t) in tools.iter().enumerate() {
                    let cap = t.shell().faces().iter().find(|o| o.id == 5).unwrap();
                    let reversed = cap.region.loops()[0]
                        .iter()
                        .rev()
                        .map(|c| c.reversed_bezier().unwrap())
                        .collect::<Vec<_>>();
                    assert_eq!(f.region.loops()[j + 1], reversed);
                    assert_eq!(
                        f.region.classify(t.spec().center_mm).unwrap(),
                        TrimLocation::Outside
                    );
                }
                assert_eq!(f.region.classify([0., 0.]).unwrap(), TrimLocation::Inside);
            } else if id <= 4 {
                let q = if i == 0 {
                    1.
                } else {
                    d.native_cut_parameters()[i - 1]
                };
                assert_eq!(src.retrimmed, i != 0);
                let z = s.spec().z_mm;
                for j in 0..13 {
                    for k in 0..5 {
                        let u = (j as f64 + 0.31) / 13.;
                        let v = q * (k as f64 + 0.47) / 5.;
                        let p = f.region.surface().jet_ordered(u, v, 0).unwrap()[0][0];
                        assert_eq!(f.region.classify([u, v]).unwrap(), TrimLocation::Inside);
                        let sp = s.spec();
                        radial = radial.max(
                            ((p[0] - sp.center_mm[0]).hypot(p[1] - sp.center_mm[1]) - sp.radius_mm)
                                .abs(),
                        );
                        height = height.max((p[2] - (z[0] + (z[1] - z[0]) * v)).abs());
                        curved += 1;
                    }
                }
                if i != 0 {
                    assert_eq!(
                        f.region.classify([0.5, (q + 1.) / 2.]).unwrap(),
                        TrimLocation::Outside
                    );
                    let p = f.region.surface().jet_ordered(0.37, q, 0).unwrap()[0][0];
                    assert!((p[2] - 4.).abs() < 1e-12);
                }
            } else {
                assert_eq!(id, 5);
                assert_eq!(f.region, orig.region);
                if i != 0 {
                    assert!(!f.reversed && src.reversed_from_source);
                    let [u, v] = s.spec().center_mm;
                    let p = f.region.surface().jet_ordered(u, v, 0).unwrap()[0][0];
                    assert!((p[2] - s.spec().z_mm[0]).abs() < 1e-12);
                    floor_count += 1;
                }
            }
        }
        assert_eq!(floor_count, n);
        let mut gap = 0.0_f64;
        let mut stations = 0;
        let mut section_count = 0;
        for edge in shell.edges() {
            let source = d.edge_source(edge.id).unwrap();
            match source {
                BlindCylinderEdgeSource::Section {
                    original_side,
                    native_v,
                } => {
                    assert_eq!(
                        native_v,
                        d.native_cut_parameters()[original_side.operand_index - 1]
                    );
                    assert!((1..=4).contains(&original_side.original_id));
                    section_count += 1;
                }
                BlindCylinderEdgeSource::Original {
                    original,
                    retained_height_fraction,
                } => {
                    if original.operand_index != 0 && original.original_id >= 30 {
                        assert_eq!(
                            retained_height_fraction,
                            Some([0., d.native_cut_parameters()[original.operand_index - 1]])
                        );
                    }
                }
            }
            assert_eq!(
                edge.uses[0].vertices,
                [edge.uses[1].vertices[1], edge.uses[1].vertices[0]]
            );
            let uses = edge.uses.map(|u| {
                let f = shell.faces().iter().find(|f| f.id == u.face_id).unwrap();
                (f, u.arc_index)
            });
            let reverse = uses[0].0.arcs[uses[0].1].vertices != uses[1].0.arcs[uses[1].1].vertices;
            for j in 0..17 {
                let t = (j as f64 + 0.43) / 17.;
                let p = std::array::from_fn::<_, 2, _>(|i| {
                    let (f, k) = uses[i];
                    let c = f.region.loops().iter().flatten().nth(k).unwrap();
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
        let vertices = shell
            .edges()
            .iter()
            .flat_map(|e| e.uses[0].vertices)
            .collect::<std::collections::BTreeSet<_>>();
        let new_vertices = vertices
            .iter()
            .filter(|v| {
                matches!(
                    d.vertex_source(**v).unwrap(),
                    BlindCylinderVertexSource::Section { .. }
                )
            })
            .count();
        assert_eq!((section_count, new_vertices), (4 * n, 4 * n));
        assert!(radial < 1e-12 && height < 1e-12 && gap < 1e-11);
        assert_eq!((target.clone(), tools.clone()), imm);
        assert!(sew_closed_native_offset_circular_holes_shell(shell.faces(), 1e-7).is_err());
        let mut damaged = shell.faces().to_vec();
        damaged.iter_mut().find(|f| f.id == 1005).unwrap().reversed = true;
        assert!(sew_closed_native_offset_blind_holes_shell(&damaged, 1e-7).is_err());
        println!("BLIND {n} cavities: {:?} mm³; {curved} original curved points radial {radial:e} height {height:e}; {stations} actual original seam points gap {gap:e}; {section_count} new arcs, {new_vertices} new vertices",bounds);
    }
}
#[test]
fn actual_bad_depth_nonbinary_cut_lateral_and_overlapping_tools_refuse() {
    let t = cyl([0., 0.], 5., [0., 4.]);
    for z in [[0., 6.], [1., 4.], [1., 3.], [5., 7.]] {
        assert_eq!(
            offset_cylinder_blind_difference(&t, &[cyl([1., 1.], 1., z)], 1e-7),
            Err(MultiCylinderDifferenceError::HeightMismatch)
        );
    }
    assert_eq!(
        offset_cylinder_blind_difference(&t, &[cyl([1., 1.], 1., [2., 5.])], 1e-7),
        Err(MultiCylinderDifferenceError::Native(
            CylinderBooleanError::InexactCoordinates
        ))
    );
    assert_eq!(
        offset_cylinder_blind_difference(&t, &[cyl([4.5, 0.], 1., [2., 6.])], 1e-7),
        Err(MultiCylinderDifferenceError::ContainmentUnproved { tool: 0 })
    );
    assert_eq!(
        offset_cylinder_blind_difference(
            &t,
            &[cyl([1., 1.], 1., [2., 6.]), cyl([1.5, 1.], 1., [2., 6.])],
            1e-7
        ),
        Err(MultiCylinderDifferenceError::SeparationUnproved {
            first: 0,
            second: 1
        })
    );
}
