use witness_x::{
    cylinder_boolean::{
        build_native_cylinder, cylinder_box_bisect_boolean, CylinderBooleanOp, CylinderBoxError,
        CylinderBoxOperand, NativeCylinderSpec,
    },
    graph_lens::{build_graph_slab, EmbeddedGraphSlab},
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, TrimLocation, UvCurve},
};
fn cylinder(
    center: [f64; 2],
    r: f64,
    z: [f64; 2],
) -> witness_x::cylinder_boolean::EmbeddedNativeCylinder {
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
fn actual_cylindrical_planar_native_boolean_preserves_original_half_disk_and_box_wall() {
    for (center, r, z) in [([0., 0.], 2., [0., 4.]), ([3., -2.], 2., [-1., 3.])] {
        let c = cylinder(center, r, z);
        let b = source_box(
            [center[0], center[0] + 2. * r],
            [center[1] - 2. * r, center[1] + 2. * r],
            [z[0] - 2., z[1] + 2.],
        );
        let imm = (c.clone(), b.clone());
        for op in [
            CylinderBooleanOp::Intersection,
            CylinderBooleanOp::Difference,
        ] {
            let d = cylinder_box_bisect_boolean(&c, &b, op, 1e-7).unwrap();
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
                (5, 9, 6, 2, 0)
            );
            let right = op == CylinderBooleanOp::Intersection;
            let sign = if right { 1. } else { -1. };
            let volume = std::f64::consts::PI * r * r * (z[1] - z[0]) * 0.5;
            let bound = d.volume_bounds_mm3();
            assert!(bound[0] <= volume && volume <= bound[1]);
            assert_eq!(
                sh.edges()
                    .iter()
                    .filter(|e| d.is_new_diameter_edge(e.id))
                    .count(),
                2
            );
            let mut radial = 0.0_f64;
            let mut count = 0;
            for f in sh.faces() {
                let src = d.original_face(f.id).unwrap();
                let original = if src.operand == CylinderBoxOperand::Cylinder {
                    c.shell()
                        .faces()
                        .iter()
                        .find(|f| f.id == src.original_face_id)
                        .unwrap()
                } else {
                    b.shell()
                        .faces()
                        .iter()
                        .find(|f| f.id == src.original_face_id)
                        .unwrap()
                };
                assert_eq!(f.region.surface(), original.region.surface());
                assert_eq!(f.reversed, original.reversed ^ src.reversed_from_source);
                if !src.retrimmed {
                    assert_eq!(f.region, original.region);
                    for i in 0..13 {
                        for j in 0..5 {
                            let u = (i as f64 + 0.37) / 13.;
                            let v = (j as f64 + 0.31) / 5.;
                            let p = f.region.surface().jet_ordered(u, v, 0).unwrap()[0][0];
                            radial =
                                radial.max(((p[0] - center[0]).hypot(p[1] - center[1]) - r).abs());
                            assert!(sign * (p[0] - center[0]) >= -1e-12);
                            assert!((p[2] - z[0] - (z[1] - z[0]) * v).abs() < 1e-12);
                            count += 1;
                        }
                    }
                } else if src.operand == CylinderBoxOperand::Cylinder {
                    assert_eq!(f.region.loops()[0].len(), 3);
                    assert_eq!(
                        f.region
                            .classify([center[0] + sign * r / 2., center[1]])
                            .unwrap(),
                        TrimLocation::Inside
                    );
                    assert_eq!(
                        f.region
                            .classify([center[0] - sign * r / 2., center[1]])
                            .unwrap(),
                        TrimLocation::Outside
                    );
                    for q in &f.region.loops()[0][..2] {
                        assert!(original.region.loops()[0].contains(q));
                    }
                    // A modified quarter control that crosses the diameter
                    // is NOT the exact semicircle profile and still refuses.
                    let mut bad = f.region.loops()[0].clone();
                    let q = &bad[0];
                    let mut poles = q.poles().to_vec();
                    poles[1][0] = center[0] - sign * r;
                    bad[0] = UvCurve::new(q.axis().clone(), poles, q.weights().to_vec()).unwrap();
                    assert!(FreeTrimRegion::new(f.region.surface().clone(), bad, vec![]).is_err());
                } else {
                    assert_eq!(src.original_face_id, 6);
                    assert_eq!(f.region.classify([0.5, 0.5]).unwrap(), TrimLocation::Inside);
                    let p = f.region.surface().jet_ordered(0.5, 0.5, 0).unwrap()[0][0];
                    assert_eq!(p[0], center[0]);
                }
            }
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
                let reverse =
                    uses[0].0.arcs[uses[0].1].vertices != uses[1].0.arcs[uses[1].1].vertices;
                for i in 0..19 {
                    let t = (i as f64 + 0.41) / 19.;
                    let p = std::array::from_fn::<_, 2, _>(|i| {
                        let (f, j) = uses[i];
                        let q = &f.region.loops()[0][j];
                        let [l, h] = q.axis().domain();
                        let t = if i == 1 && reverse { 1. - t } else { t };
                        let uv = q.jet(l + (h - l) * t).unwrap()[0];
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
            assert!(radial < 1e-12 && gap < 1e-11);
            assert_eq!((c.clone(), b.clone()), imm);
            println!("CYLINDER BOX {op:?} source center {center:?} volume {bound:?}, original curved {count} radial gap {radial:e}, actual paired seams {stations} gap {gap:e}");
        }
    }
}
#[test]
fn unsupported_box_order_nonexact_cut_and_other_boolean_refuse() {
    let c = cylinder([0., 0.], 2., [0., 4.]);
    let off = source_box([0.5, 4.], [-4., 4.], [-2., 6.]);
    assert!(matches!(
        cylinder_box_bisect_boolean(&c, &off, CylinderBooleanOp::Intersection, 1e-7),
        Err(CylinderBoxError::UnsupportedPlacement)
    ));
    let short = source_box([0., 4.], [-1., 4.], [-2., 6.]);
    assert!(matches!(
        cylinder_box_bisect_boolean(&c, &short, CylinderBooleanOp::Difference, 1e-7),
        Err(CylinderBoxError::UnsupportedPlacement)
    ));
    let nonexact = source_box([0., 4.], [-4., 4.], [-1., 6.]);
    assert!(matches!(
        cylinder_box_bisect_boolean(&c, &nonexact, CylinderBooleanOp::Difference, 1e-7),
        Err(CylinderBoxError::InexactNativeCut)
    ));
    let good = source_box([0., 4.], [-4., 4.], [-2., 6.]);
    assert!(matches!(
        cylinder_box_bisect_boolean(&c, &good, CylinderBooleanOp::Union, 1e-7),
        Err(CylinderBoxError::UnsupportedOperation)
    ));
}
