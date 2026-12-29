use witness_x::{
    cylinder_boolean::{
        build_native_cylinder, cylinder_boolean, CylinderBooleanError, CylinderBooleanOp,
        CylinderOperand, EmbeddedNativeCylinder, NativeCylinderSpec,
    },
    sewing::{
        sew_closed_native_circular_annulus_shell, sew_closed_native_holed_trim_shell,
        NativeSewEdge, NativeSewError, NativeSewFace,
    },
    trim::{FreeTrimRegion, TrimLocation},
};
fn spec(center: [f64; 2], radius: f64, z: [f64; 2]) -> NativeCylinderSpec {
    NativeCylinderSpec {
        center_mm: center,
        radius_mm: radius,
        z_mm: z,
    }
}
fn seam(faces: &[NativeSewFace], edges: &[NativeSewEdge]) -> (usize, f64) {
    let mut max = 0.0_f64;
    let mut count = 0;
    for e in edges {
        let uses = e.uses.map(|u| {
            let f = faces.iter().find(|f| f.id == u.face_id).unwrap();
            (f, u.arc_index)
        });
        let reverse = uses[0].0.arcs[uses[0].1].vertices != uses[1].0.arcs[uses[1].1].vertices;
        assert_eq!(
            e.uses[0].vertices,
            [e.uses[1].vertices[1], e.uses[1].vertices[0]]
        );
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
fn validate_operand(c: &EmbeddedNativeCylinder) {
    let shell = c.shell();
    assert!(c.enclosure_verified());
    assert_eq!(
        (
            shell.faces().len(),
            shell.edges().len(),
            shell.vertex_count(),
            shell.euler_characteristic(),
            shell.genus()
        ),
        (6, 12, 8, 2, 0)
    );
    let s = c.spec();
    let volume = std::f64::consts::PI * s.radius_mm * s.radius_mm * (s.z_mm[1] - s.z_mm[0]);
    let v = c.volume_bounds_mm3();
    assert!(v[0] <= volume && volume <= v[1]);
}
#[test]
fn actual_rational_cylinder_through_cut_is_genus_one_and_preserves_original_surfaces() {
    for (center, outer, inner, z) in [
        ([0., 0.], 2., 1., [0., 3.]),
        ([3., -2.], 3., 1.25, [-1., 4.]),
    ] {
        let a = build_native_cylinder(spec(center, outer, z), 1e-7).unwrap();
        let b = build_native_cylinder(spec(center, inner, z), 1e-7).unwrap();
        validate_operand(&a);
        validate_operand(&b);
        let imm = [a.clone(), b.clone()];
        let d = cylinder_boolean(&a, &b, CylinderBooleanOp::Difference, 1e-7).unwrap();
        let sh = d.shell();
        assert!(d.enclosure_verified());
        assert!(!sh.enclosure_verified());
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
        let analytic = std::f64::consts::PI * (outer * outer - inner * inner) * (z[1] - z[0]);
        let v = d.volume_bounds_mm3();
        assert!(v[0] <= analytic && analytic <= v[1]);
        assert_eq!(
            sh.edges()
                .iter()
                .filter(|e| d.original_edge(e.id).is_some())
                .count(),
            24
        );
        let ids = sh
            .edges()
            .iter()
            .flat_map(|e| e.uses[0].vertices)
            .collect::<std::collections::BTreeSet<_>>();
        assert_eq!(ids.len(), 16);
        assert!(ids.iter().all(|id| d.original_vertex(*id).is_some()));
        let mut radial_gap = 0.0_f64;
        let mut count = 0;
        for f in sh.faces() {
            let src = d.original_face(f.id).unwrap();
            let src_shell = if src.operand == CylinderOperand::Target {
                a.shell()
            } else {
                b.shell()
            };
            let orig = src_shell
                .faces()
                .iter()
                .find(|p| p.id == src.original_face_id)
                .unwrap();
            assert_eq!(f.region.surface(), orig.region.surface());
            assert_eq!(f.reversed, orig.reversed ^ src.reversed_from_source);
            if !src.retrimmed {
                assert_eq!(f.region, orig.region);
                let r = if src.operand == CylinderOperand::Target {
                    outer
                } else {
                    inner
                };
                for i in 0..13 {
                    for j in 0..5 {
                        let u = (i as f64 + 0.47) / 13.;
                        let v = (j as f64 + 0.31) / 5.;
                        let jet = f.region.surface().jet_ordered(u, v, 1).unwrap();
                        let p = jet[0][0];
                        let x = p[0] - center[0];
                        let y = p[1] - center[1];
                        radial_gap = radial_gap.max((x.hypot(y) - r).abs());
                        assert!((z[0] + v * (z[1] - z[0]) - p[2]).abs() < 1e-12);
                        let du = jet[1][0];
                        let dv = jet[0][1];
                        let dot = x * (du[1] * dv[2] - du[2] * dv[1])
                            + y * (du[2] * dv[0] - du[0] * dv[2]);
                        let oriented = if f.reversed { -dot } else { dot };
                        if src.operand == CylinderOperand::Target {
                            assert!(oriented > 0.);
                        } else {
                            assert!(oriented < 0.);
                        }
                        count += 1;
                    }
                }
            } else {
                // Actual original planar annulus with one native circular hole,
                // no fabricated radial sector or collapsed center patch.
                let tool_cap = b
                    .shell()
                    .faces()
                    .iter()
                    .find(|p| p.id == src.original_face_id)
                    .unwrap();
                assert_eq!(f.region.loops().len(), 2);
                assert_eq!(f.region.loops()[0], orig.region.loops()[0]);
                let inner = tool_cap.region.loops()[0]
                    .iter()
                    .rev()
                    .map(|c| c.reversed_bezier().unwrap())
                    .collect::<Vec<_>>();
                assert_eq!(f.region.loops()[1], inner);
                assert_eq!(f.region.classify(center).unwrap(), TrimLocation::Outside);
                let q = (outer + b.spec().radius_mm) * 0.5;
                for sign in [[1., 0.], [-1., 0.], [0., 1.], [0., -1.]] {
                    assert_eq!(
                        f.region
                            .classify([center[0] + q * sign[0], center[1] + q * sign[1]])
                            .unwrap(),
                        TrimLocation::Inside
                    );
                }
            }
        }
        assert!(radial_gap < 1e-12);
        let (seam_count, gap) = seam(sh.faces(), sh.edges());
        assert_eq!(seam_count, 408);
        assert!(gap < 1e-11);
        let (ca, ga) = seam(a.shell().faces(), a.shell().edges());
        let (cb, gb) = seam(b.shell().faces(), b.shell().edges());
        assert_eq!(ca + cb, 408);
        assert!(ga.max(gb) < 1e-11);
        assert_eq!([a.clone(), b.clone()], imm);
        assert!(sew_closed_native_holed_trim_shell(sh.faces(), 1e-7).is_err());
        let mut wrong_hole = sh.faces().to_vec();
        let cap = wrong_hole.iter_mut().find(|f| f.id == 5).unwrap();
        let rings = cap.region.loops();
        let reversed = rings[1]
            .iter()
            .rev()
            .map(|c| c.reversed_bezier().unwrap())
            .collect();
        cap.region = FreeTrimRegion::new(
            cap.region.surface().clone(),
            rings[0].clone(),
            vec![reversed],
        )
        .unwrap();
        assert!(matches!(
            sew_closed_native_circular_annulus_shell(&wrong_hole, 1e-7),
            Err(NativeSewError::InvalidInput)
        ));
        let mut wrong = sh.faces().to_vec();
        wrong.iter_mut().find(|f| f.id == 1001).unwrap().reversed = false;
        assert!(matches!(
            sew_closed_native_circular_annulus_shell(&wrong, 1e-7),
            Err(NativeSewError::Orientation { .. })
        ));
        println!("CYLINDER BOOL {center:?} radius {outer}/{inner}: volume {v:?}, {count} original cylindrical stations radial_gap {radial_gap:e}, original input seams {} gap {:e}, output seams {seam_count} gap {gap:e}",ca+cb,ga.max(gb));
    }
}
#[test]
fn partial_height_offset_axes_touching_or_wrong_operation_explicitly_refuse() {
    let a = build_native_cylinder(spec([0., 0.], 2., [0., 3.]), 1e-7).unwrap();
    for (s, expected) in [
        (
            spec([0.5, 0.], 1., [0., 3.]),
            CylinderBooleanError::AxisMismatch,
        ),
        (
            spec([0., 0.], 1., [1., 3.]),
            CylinderBooleanError::HeightMismatch,
        ),
        (
            spec([0., 0.], 2., [0., 3.]),
            CylinderBooleanError::NotStrictlyContained,
        ),
        (
            spec([0., 0.], 3., [0., 3.]),
            CylinderBooleanError::NotStrictlyContained,
        ),
    ] {
        let b = build_native_cylinder(s, 1e-7).unwrap();
        assert_eq!(
            cylinder_boolean(&a, &b, CylinderBooleanOp::Difference, 1e-7),
            Err(expected)
        );
    }
    let b = build_native_cylinder(spec([0., 0.], 1., [0., 3.]), 1e-7).unwrap();
    for op in [CylinderBooleanOp::Union, CylinderBooleanOp::Intersection] {
        assert_eq!(
            cylinder_boolean(&a, &b, op, 1e-7),
            Err(CylinderBooleanError::UnsupportedOperation)
        );
    }
    assert_eq!(
        build_native_cylinder(spec([0.1, 0.], 1., [0., 3.]), 1e-7),
        Err(CylinderBooleanError::InexactCoordinates)
    );
}
