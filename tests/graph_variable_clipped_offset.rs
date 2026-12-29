use witness_x::{
    graph_lens::{
        build_graph_slab, build_variable_clipped_offset_shell, ClippedOffsetError,
        VariableClippedOffsetSpec,
    },
    nurbs::{Axis, Surface},
    trim::TrimLocation,
};
fn original_graph() -> Surface {
    let q = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let p = [0., 0.5, 1.];
    let sq = [0., 0., 1.];
    Surface::new(
        q.clone(),
        q,
        (0..3)
            .flat_map(|j| (0..3).map(move |i| [p[i], p[j], 0.25 * sq[i] + 0.125 * sq[j]]))
            .collect(),
        vec![1.; 9],
    )
    .unwrap()
}
fn original_side(c: f64) -> Surface {
    Surface::new(
        Axis::new(1, vec![0., 0., 1., 1.]).unwrap(),
        Axis::new(1, vec![-1., -1., 2., 2.]).unwrap(),
        vec![[1., c, -1.], [c, 1., -1.], [1., c, 2.], [c, 1., 2.]],
        vec![1.; 4],
    )
    .unwrap()
}
fn request(c: f64, sign: f64) -> VariableClippedOffsetSpec {
    VariableClippedOffsetSpec {
        cut: c,
        displacement_u_mm: [0.0625, 0.09375, 0.1875].map(|x| x * sign),
        displacement_v_mm: [0.0625, 0.0625, 0.1875].map(|x| x * sign),
        tolerance_mm: 1e-6,
    }
}
fn h(u: f64, v: f64) -> f64 {
    0.125 + 0.0625 * u + 0.0625 * u * u + 0.125 * v * v
}
#[test]
fn nonconstant_directional_offset_has_actual_original_side_and_positive_volume() {
    let g = original_graph();
    // Independent monomial integral over the retained x+y<=1+c square:
    // integral x^k = c^(k+1)/(k+1)+(1+c)(1-c^(k+1))/(k+1)
    //                -(1-c^(k+2))/(k+2). Exact rational values below.
    for (c, sign, volume) in [(0.5, 1., 553. / 3072.), (0.75, -1., 10229. / 49152.)] {
        let side = original_side(c);
        let immutable = (g.clone(), side.clone());
        let spec = request(c, sign);
        let r = build_variable_clipped_offset_shell(&g, &side, spec).unwrap();
        assert!(r.enclosure_verified());
        let shell = r.shell();
        assert_eq!(
            (
                shell.faces().len(),
                shell.edges().len(),
                shell.vertex_count(),
                shell.euler_characteristic(),
                shell.genus()
            ),
            (7, 15, 10, 2, 0)
        );
        let face = |id| shell.faces().iter().find(|f| f.id == id).unwrap();
        assert_eq!(face(r.original_graph_face_id()).region.surface(), &g);
        assert_eq!(face(r.original_cut_side_face_id()).region.surface(), &side);
        let displaced = face(r.offset_graph_face_id()).region.surface();
        assert_eq!(displaced.axes(), g.axes());
        let control = r.signed_displacement_coefficients_mm();
        for (j, row) in control.iter().enumerate() {
            for (i, &d) in row.iter().enumerate() {
                let k = 3 * j + i;
                assert_eq!(d, spec.displacement_u_mm[i] + spec.displacement_v_mm[j]);
                assert_eq!(displaced.poles()[k][2] - g.poles()[k][2], d);
                assert_eq!(&displaced.poles()[k][..2], &g.poles()[k][..2]);
            }
        }
        assert_eq!(r.thickness_bounds_mm(), [0.125, 0.375]);
        let bounds = r.volume_bounds_mm3();
        assert!(bounds[0] <= volume && volume <= bounds[1] && bounds[0] > 0.);
        assert!(bounds[1] - bounds[0] < 1e-12);
        let area = 1. - 0.5 * (1. - c) * (1. - c);
        assert_eq!(r.projected_area_mm2(), area);
        let (lower, upper) = if sign > 0. {
            (&g, displaced)
        } else {
            (displaced, &g)
        };
        let base = build_graph_slab(lower, upper, [0, 1, 2], 1e-6).unwrap();
        for (new_id, old_id) in [(3, 3), (4, 4), (6, 5), (7, 6)] {
            let old = base
                .shell()
                .faces()
                .iter()
                .find(|f| f.id == old_id)
                .unwrap();
            assert_eq!(face(new_id).region.surface(), old.region.surface());
        }
        // Actual off-grid source and displaced evaluation at retained points.
        let mut gap = 0.0_f64;
        let mut count = 0;
        let mut min = f64::INFINITY;
        let mut max = 0.0_f64;
        for i in 0..15 {
            for j in 0..11 {
                let u = (i as f64 + 0.37) / 15.;
                let v = (j as f64 + 0.61) / 11.;
                if u + v >= 1. + c {
                    continue;
                }
                let a = g.jet_ordered(u, v, 0).unwrap()[0][0];
                let b = displaced.jet_ordered(u, v, 0).unwrap()[0][0];
                let d = b[2] - a[2];
                gap = gap.max((d - sign * h(u, v)).abs());
                min = min.min(d.abs());
                max = max.max(d.abs());
                count += 1;
            }
        }
        assert!(gap < 1e-12);
        assert!(max - min > 0.1);
        let cut = face(r.original_cut_side_face_id());
        let mut seam_gap = 0.0_f64;
        for k in 0..19 {
            let t = (k as f64 + 0.31) / 19.;
            let uv = r.cut_seams[0].a.jet(t).unwrap()[0];
            let z0 = r.cut_seams[0].b.jet(t).unwrap()[0];
            let z1 = r.cut_seams[1].b.jet(t).unwrap()[0];
            seam_gap = seam_gap.max(((z1[1] - z0[1]) - h(uv[0], uv[1])).abs());
            assert_eq!(
                cut.region.classify([t, (z0[1] + z1[1]) * 0.5]).unwrap(),
                TrimLocation::Inside
            );
        }
        assert!(seam_gap < 1e-12);
        assert_eq!(cut.region.loops()[0][0], r.cut_seams[0].b);
        assert_eq!(
            cut.region.loops()[0][2],
            r.cut_seams[1].b.reversed_bezier().unwrap()
        );
        assert!(r.max_trace_correspondence_gap < 1e-8);
        assert_eq!(face(1).region.loops()[0][2], r.cut_seams[0].a);
        assert_eq!(face(2).region.loops()[0][2], r.cut_seams[1].a);
        let full_bound = shell
            .edges()
            .iter()
            .map(|e| e.evidence.lift_gap_bound_mm)
            .fold(0., f64::max);
        assert!(full_bound < 1e-6);
        eprintln!("cut {c} sign {sign}: volume {:?} expected {volume:.15}, thickness {:?}, {count} physical offgrid gap {gap:.6e} mm, variable cut thickness gap {seam_gap:.6e} mm, seam hull {full_bound:.6e} mm, traced UV {:.6e}",bounds,r.thickness_bounds_mm(),r.max_trace_correspondence_gap);
        assert_eq!((g.clone(), side), immutable);
    }
}
#[test]
fn sign_crossing_zero_constant_and_wrong_source_side_refuse() {
    let g = original_graph();
    let side = original_side(0.5);
    let mut s = request(0.5, 1.);
    s.displacement_u_mm[1] = -0.25;
    assert!(matches!(
        build_variable_clipped_offset_shell(&g, &side, s),
        Err(ClippedOffsetError::DisplacementSign { pole: 1, .. })
    ));
    s = request(0.5, 1.);
    s.displacement_u_mm[0] = -0.0625;
    assert!(matches!(
        build_variable_clipped_offset_shell(&g, &side, s),
        Err(ClippedOffsetError::DisplacementSign { pole: 0, .. })
    ));
    s = request(0.5, 1.);
    s.displacement_u_mm = [0.125; 3];
    s.displacement_v_mm = [0.125; 3];
    assert!(matches!(
        build_variable_clipped_offset_shell(&g, &side, s),
        Err(ClippedOffsetError::ConstantDisplacement)
    ));
    assert!(matches!(
        build_variable_clipped_offset_shell(&g, &original_side(0.75), request(0.5, 1.)),
        Err(ClippedOffsetError::UnsupportedOriginalSide)
    ));
}
