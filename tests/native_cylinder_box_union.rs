use witness_x::{
    cylinder_boolean::{
        build_native_cylinder, union_cylinder_box_bisect, CylinderBoxError, CylinderBoxOperand,
        NativeCylinderSpec,
    },
    graph_lens::{build_graph_slab, EmbeddedGraphSlab},
    nurbs::{Axis, Surface},
    sewing::{
        sew_closed_native_holed_trim_shell, sew_closed_native_rectangular_hole_shell,
        NativeSewError,
    },
    trim::{FreeTrimRegion, TrimLocation},
};
fn source_box(x: [f64; 2], y: [f64; 2], z: [f64; 2]) -> EmbeddedGraphSlab {
    let axis = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let x = [x[0], (x[0] + x[1]) * 0.5, x[1]];
    let y = [y[0], (y[0] + y[1]) * 0.5, y[1]];
    let make = |z| {
        Surface::new(
            axis.clone(),
            axis.clone(),
            y.iter()
                .flat_map(|y| x.iter().map(move |x| [*x, *y, z]))
                .collect(),
            vec![1.; 9],
        )
        .unwrap()
    };
    build_graph_slab(&make(z[0]), &make(z[1]), [0, 1, 2], 1e-7).unwrap()
}
#[test]
fn actual_mixed_native_cylinder_box_union_removes_internal_face_and_sews_original_opening() {
    for (center, z) in [([0., 0.], [0., 4.]), ([3., -2.], [-1., 3.])] {
        let r = 2.;
        let c = build_native_cylinder(
            NativeCylinderSpec {
                center_mm: center,
                radius_mm: r,
                z_mm: z,
            },
            1e-7,
        )
        .unwrap();
        let b = source_box(
            [center[0], center[0] + 2. * r],
            [center[1] - 2. * r, center[1] + 2. * r],
            [z[0] - 2., z[1] + 2.],
        );
        let imm = (c.clone(), b.clone());
        let d = union_cylinder_box_bisect(&c, &b, 1e-7).unwrap();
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
            (10, 21, 14, 2, 0)
        );
        let expected = 4. * 8. * 8. + std::f64::consts::PI * r * r * 4. * 0.5;
        let volume = d.volume_bounds_mm3();
        assert!(volume[0] <= expected && expected <= volume[1]);
        assert_eq!(
            sh.edges()
                .iter()
                .filter(|e| d.original_edge(e.id).is_some())
                .count(),
            19
        );
        let vertices = sh
            .edges()
            .iter()
            .flat_map(|e| e.uses[0].vertices)
            .collect::<std::collections::BTreeSet<_>>();
        assert_eq!(vertices.len(), 14);
        assert!(vertices.iter().all(|v| d.original_vertex(*v).is_some()));
        let mut count = 0;
        let mut radial = 0.0_f64;
        for f in sh.faces() {
            let s = d.original_face(f.id).unwrap();
            let original = if s.operand == CylinderBoxOperand::Cylinder {
                c.shell()
                    .faces()
                    .iter()
                    .find(|p| p.id == s.original_face_id)
                    .unwrap()
            } else {
                b.shell()
                    .faces()
                    .iter()
                    .find(|p| p.id == s.original_face_id)
                    .unwrap()
            };
            assert_eq!(f.region.surface(), original.region.surface());
            if !s.retrimmed {
                assert_eq!(f.region, original.region);
            }
            if s.operand == CylinderBoxOperand::Box && s.retrimmed {
                assert_eq!(s.original_face_id, 6);
                assert_eq!(f.region.loops().len(), 2);
                assert_eq!(f.region.loops()[0], original.region.loops()[0]);
                assert_eq!(
                    f.region.classify([0.5, 0.5]).unwrap(),
                    TrimLocation::Outside
                );
                assert_eq!(f.region.classify([0.1, 0.1]).unwrap(), TrimLocation::Inside);
            }
            if s.operand == CylinderBoxOperand::Cylinder && !s.retrimmed {
                for i in 0..13 {
                    for j in 0..5 {
                        let u = (i as f64 + 0.31) / 13.;
                        let v = (j as f64 + 0.43) / 5.;
                        let p = f.region.surface().jet_ordered(u, v, 0).unwrap()[0][0];
                        radial = radial.max(((p[0] - center[0]).hypot(p[1] - center[1]) - r).abs());
                        assert!(p[0] <= center[0] + 1e-12);
                        count += 1;
                    }
                }
            }
        }
        assert!(radial < 1e-12);
        let mut gap = 0.0_f64;
        let mut stations = 0;
        for e in sh.edges() {
            assert_eq!(
                e.uses[0].vertices,
                [e.uses[1].vertices[1], e.uses[1].vertices[0]]
            );
            let uses = e.uses.map(|u| {
                let f = sh.faces().iter().find(|f| f.id == u.face_id).unwrap();
                (f, u.arc_index)
            });
            let reverse = uses[0].0.arcs[uses[0].1].vertices != uses[1].0.arcs[uses[1].1].vertices;
            for i in 0..17 {
                let t = (i as f64 + 0.37) / 17.;
                let p = std::array::from_fn::<_, 2, _>(|i| {
                    let (f, j) = uses[i];
                    let c = f.region.loops().iter().flatten().nth(j).unwrap();
                    let [l, h] = c.axis().domain();
                    let t = if i == 1 && reverse { 1. - t } else { t };
                    let uv = c.jet(l + (h - l) * t).unwrap()[0];
                    f.region.surface().jet_ordered(uv[0], uv[1], 0).unwrap()[0][0]
                });
                let g = p[0]
                    .into_iter()
                    .zip(p[1])
                    .fold(0.0_f64, |m, (a, b)| m.hypot(a - b));
                assert!(g <= e.evidence.lift_gap_bound_mm);
                gap = gap.max(g);
                stations += 1;
            }
        }
        assert!(gap < 1e-11);
        assert!(sew_closed_native_holed_trim_shell(sh.faces(), 1e-7).is_err()); // old narrow profile remains
        let mut wrong = sh.faces().to_vec();
        let wall = wrong.iter_mut().find(|f| f.id == 1006).unwrap();
        let rings = wall.region.loops();
        let hole = rings[1]
            .iter()
            .rev()
            .map(|q| q.reversed_bezier().unwrap())
            .collect();
        wall.region =
            FreeTrimRegion::new(wall.region.surface().clone(), rings[0].clone(), vec![hole])
                .unwrap();
        assert!(matches!(
            sew_closed_native_rectangular_hole_shell(&wrong, 1e-7),
            Err(NativeSewError::InvalidInput)
        ));
        assert_eq!((c, b), imm);
        println!("MIXED CYLINDER BOX UNION {center:?} volume {volume:?}, original cylinder {count} stations gap {radial:e}; actual native seams {stations} gap {gap:e}");
    }
}
#[test]
fn invalid_mixed_union_placement_and_inexact_original_cut_refuse() {
    let c = build_native_cylinder(
        NativeCylinderSpec {
            center_mm: [0., 0.],
            radius_mm: 2.,
            z_mm: [0., 4.],
        },
        1e-7,
    )
    .unwrap();
    let wrong = source_box([0.5, 4.], [-4., 4.], [-2., 6.]);
    assert!(matches!(
        union_cylinder_box_bisect(&c, &wrong, 1e-7),
        Err(CylinderBoxError::UnsupportedPlacement)
    ));
    let bad = source_box([0., 4.], [-4., 4.], [-1., 6.]);
    assert!(matches!(
        union_cylinder_box_bisect(&c, &bad, 1e-7),
        Err(CylinderBoxError::InexactNativeCut)
    ));
}
