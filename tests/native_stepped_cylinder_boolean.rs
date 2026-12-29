use witness_x::{
    cylinder_boolean::{
        build_native_cylinder, stepped_cylinder_boolean, CylinderBooleanError, CylinderBooleanOp,
        CylinderOperand, NativeCylinderSpec, SteppedCylinderShell,
    },
    trim::TrimLocation,
};
fn spec(center: [f64; 2], radius: f64, z: [f64; 2]) -> NativeCylinderSpec {
    NativeCylinderSpec {
        center_mm: center,
        radius_mm: radius,
        z_mm: z,
    }
}
fn seam(s: &SteppedCylinderShell) -> (usize, f64) {
    let mut max = 0.0_f64;
    let mut count = 0;
    for e in s.edges() {
        let uses = e.uses.map(|u| {
            let f = s.faces().iter().find(|f| f.id == u.face_id).unwrap();
            (f, u.arc_index)
        });
        let reverse = uses[0].0.arcs[uses[0].1].vertices != uses[1].0.arcs[uses[1].1].vertices;
        assert_eq!(
            e.uses[0].vertices,
            [e.uses[1].vertices[1], e.uses[1].vertices[0]]
        );
        for i in 0..19 {
            let t = (i as f64 + 0.37) / 19.;
            let p = std::array::from_fn::<_, 2, _>(|i| {
                let (f, j) = uses[i];
                let c = f.region.loops().iter().flatten().nth(j).unwrap();
                let [l, h] = c.axis().domain();
                let t = if i == 1 && reverse { 1. - t } else { t };
                let uv = c.jet(l + (h - l) * t).unwrap()[0];
                f.region.surface().jet_ordered(uv[0], uv[1], 0).unwrap()[0][0]
            });
            let gap = p[0]
                .into_iter()
                .zip(p[1])
                .fold(0.0_f64, |m, (a, b)| m.hypot(a - b));
            assert!(gap <= e.evidence.lift_gap_bound_mm);
            max = max.max(gap);
            count += 1;
        }
    }
    (count, max)
}
#[test]
fn actual_stepped_union_and_intersection_keep_original_curved_supports_and_nonshared_caps() {
    for (large, small, swap) in [
        (
            spec([0., 0.], 2., [0., 3.]),
            spec([0., 0.], 1., [2., 4.]),
            false,
        ),
        (
            spec([2., -1.], 3., [-2., 2.]),
            spec([2., -1.], 1.5, [0., 4.]),
            true,
        ),
    ] {
        let a = build_native_cylinder(if swap { small } else { large }, 1e-7).unwrap();
        let b = build_native_cylinder(if swap { large } else { small }, 1e-7).unwrap();
        let imm = [a.clone(), b.clone()];
        for op in [CylinderBooleanOp::Union, CylinderBooleanOp::Intersection] {
            let d = stepped_cylinder_boolean(&a, &b, op, 1e-7).unwrap();
            assert!(d.enclosure_verified());
            let sh = d.shell();
            let union = op == CylinderBooleanOp::Union;
            assert_eq!(
                (
                    sh.faces().len(),
                    sh.edges().len(),
                    sh.vertex_count(),
                    sh.euler_characteristic(),
                    sh.genus()
                ),
                if union {
                    (11, 24, 16, 2, 0)
                } else {
                    (6, 12, 8, 2, 0)
                }
            );
            assert_eq!(d.section_z_mm(), large.z_mm[1]);
            assert_eq!(d.smaller_native_cut(), 0.5);
            let analytic = if union {
                std::f64::consts::PI
                    * (large.radius_mm.powi(2) * (large.z_mm[1] - large.z_mm[0])
                        + small.radius_mm.powi(2) * (small.z_mm[1] - large.z_mm[1]))
            } else {
                std::f64::consts::PI * small.radius_mm.powi(2) * (large.z_mm[1] - small.z_mm[0])
            };
            let v = d.volume_bounds_mm3();
            assert!(v[0] <= analytic && analytic <= v[1]);
            let mut radial_gap = 0.0_f64;
            let mut count = 0;
            for f in sh.faces() {
                let src = d.original_face(f.id).unwrap();
                let operand = if src.operand == CylinderOperand::Target {
                    &a
                } else {
                    &b
                };
                let orig = operand
                    .shell()
                    .faces()
                    .iter()
                    .find(|o| o.id == src.original_face_id)
                    .unwrap();
                assert_eq!(f.region.surface(), orig.region.surface());
                if src.original_face_id <= 4 {
                    let domain = if src.retrimmed {
                        if union {
                            [0.5, 1.]
                        } else {
                            [0., 0.5]
                        }
                    } else {
                        [0., 1.]
                    };
                    let r = operand.spec().radius_mm;
                    for i in 0..9 {
                        for j in 0..7 {
                            let u = (i as f64 + 0.37) / 9.;
                            let v = domain[0] + (domain[1] - domain[0]) * (j as f64 + 0.61) / 7.;
                            let p = f.region.surface().jet_ordered(u, v, 0).unwrap()[0][0];
                            radial_gap = radial_gap.max(
                                ((p[0] - large.center_mm[0]).hypot(p[1] - large.center_mm[1]) - r)
                                    .abs(),
                            );
                            let z = operand.spec().z_mm;
                            assert!((p[2] - (z[0] + (z[1] - z[0]) * v)).abs() < 1e-12);
                            assert_eq!(f.region.classify([u, v]).unwrap(), TrimLocation::Inside);
                            count += 1;
                        }
                    }
                    if src.retrimmed {
                        let outside = if union { 0.25 } else { 0.75 };
                        assert_eq!(
                            f.region.classify([0.5, outside]).unwrap(),
                            TrimLocation::Outside
                        );
                    }
                } else if src.retrimmed {
                    assert_eq!(src.original_face_id, 6);
                    assert_eq!(operand.spec(), large);
                    let p = f
                        .region
                        .surface()
                        .jet_ordered(large.center_mm[0], large.center_mm[1], 0)
                        .unwrap()[0][0];
                    assert_eq!(p[2], large.z_mm[1]);
                    assert_eq!(
                        f.region.classify(large.center_mm).unwrap(),
                        if union {
                            TrimLocation::Outside
                        } else {
                            TrimLocation::Inside
                        }
                    );
                    assert_eq!(f.region.loops().len(), if union { 2 } else { 1 });
                    let exterior = [
                        large.center_mm[0] + (large.radius_mm + small.radius_mm) * 0.5,
                        large.center_mm[1],
                    ];
                    assert_eq!(
                        f.region.classify(exterior).unwrap(),
                        if union {
                            TrimLocation::Inside
                        } else {
                            TrimLocation::Outside
                        }
                    );
                }
            }
            assert!(radial_gap < 1e-12);
            let (n, gap) = seam(sh);
            assert!(gap < 1e-11);
            assert_eq!(
                sh.edges()
                    .iter()
                    .filter(|e| d.original_edge(e.id).is_some())
                    .count(),
                if union { 20 } else { 8 }
            );
            for i in 0..4 {
                assert_eq!(
                    d.original_edge(1030 + i).unwrap().retained_height_fraction,
                    Some(if union { [0.5, 1.] } else { [0., 0.5] })
                );
            }
            assert_eq!([a.clone(), b.clone()], imm);
            println!("STEPPED CYLINDER {op:?} volume {v:?}, original curved stations {count} radial gap {radial_gap:e}, paired seam stations {n} gap {gap:e}");
        }
    }
}
#[test]
fn unsupported_overlap_order_offset_equal_radius_and_inexact_cut_refuse() {
    let a = build_native_cylinder(spec([0., 0.], 2., [0., 3.]), 1e-7).unwrap();
    for (s, expected) in [
        (
            spec([0.5, 0.], 1., [2., 4.]),
            CylinderBooleanError::AxisMismatch,
        ),
        (
            spec([0., 0.], 1., [3., 4.]),
            CylinderBooleanError::HeightMismatch,
        ),
        (
            spec([0., 0.], 1., [-1., 4.]),
            CylinderBooleanError::HeightMismatch,
        ),
        (
            spec([0., 0.], 2., [2., 4.]),
            CylinderBooleanError::NotStrictlyContained,
        ),
        (
            spec([0., 0.], 1., [1., 4.]),
            CylinderBooleanError::InexactCoordinates,
        ),
    ] {
        let b = build_native_cylinder(s, 1e-7).unwrap();
        for op in [CylinderBooleanOp::Union, CylinderBooleanOp::Intersection] {
            assert_eq!(
                stepped_cylinder_boolean(&a, &b, op, 1e-7),
                Err(expected.clone())
            );
        }
    }
    let b = build_native_cylinder(spec([0., 0.], 1., [2., 4.]), 1e-7).unwrap();
    assert_eq!(
        stepped_cylinder_boolean(&a, &b, CylinderBooleanOp::Difference, 1e-7),
        Err(CylinderBooleanError::UnsupportedOperation)
    );
}
