use witness_x::{
    graph_lens::{
        build_ellipse_graph_lens, build_graph_slab, graph_slab_ellipse_difference,
        GraphEllipseLensError, GraphEllipseSpec,
    },
    nurbs::{Axis, Surface},
    refine::{reparameterize, UvAffineMap},
};
fn pair(axes: [usize; 3], spec: GraphEllipseSpec, swapped: bool) -> (Surface, Surface) {
    let axis = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let x = [-2., 0., 2.];
    let xx = [4., -4., 4.];
    let qx = [
        (-2. - spec.center[0]) / spec.radii[0],
        (2. - spec.center[0]) / spec.radii[0],
    ];
    let qy = [
        (-2. - spec.center[1]) / spec.radii[1],
        (2. - spec.center[1]) / spec.radii[1],
    ];
    let qxx = [qx[0] * qx[0], qx[0] * qx[1], qx[1] * qx[1]];
    let qyy = [qy[0] * qy[0], qy[0] * qy[1], qy[1] * qy[1]];
    let make = |b: bool| {
        Surface::new(
            axis.clone(),
            axis.clone(),
            (0..3)
                .flat_map(|j| {
                    (0..3).map(move |i| {
                        let mut p = [0.; 3];
                        p[axes[0]] = x[i];
                        p[axes[1]] = x[j];
                        p[axes[2]] = xx[i] / 8. + xx[j] / 8. + x[i] * x[j] / 16.;
                        if b {
                            p[axes[2]] -= spec.height_scale_mm * (qxx[i] + qyy[j] - 1.);
                        }
                        p
                    })
                })
                .collect(),
            vec![1.; 9],
        )
        .unwrap()
    };
    let a = make(false);
    let b = if swapped {
        reparameterize(
            &make(true),
            &UvAffineMap::new([[0., 1.]; 2], [[2., 6.], [-4., 4.]], true, [true, false]).unwrap(),
        )
        .unwrap()
    } else {
        make(true)
    };
    (a, b)
}
fn check(
    w: &witness_x::graph_lens::EmbeddedEllipseGraphLens,
    source: [&Surface; 2],
    axes: [usize; 3],
    spec: GraphEllipseSpec,
    source_ids: [u64; 2],
    swapped: bool,
) {
    assert!(w.enclosure_verified());
    let s = w.shell();
    assert_eq!(
        (s.faces().len(), s.edges().len(), s.vertex_count()),
        (2, 4, 4)
    );
    assert_eq!((s.euler_characteristic(), s.genus()), (2, 0));
    let expected =
        std::f64::consts::PI * spec.radii[0] * spec.radii[1] * spec.height_scale_mm.abs() / 2.;
    let [lo, hi] = w.volume_bounds_mm3();
    assert!(lo <= expected && expected <= hi && hi - lo < 1e-12);
    for (id, origin) in [
        (w.lower_face_id(), w.lower_source()),
        (w.upper_face_id(), w.upper_source()),
    ] {
        assert_eq!(origin.face_id, source_ids[origin.operand]);
        let f = s.faces().iter().find(|f| f.id == id).unwrap();
        assert_eq!(f.region.surface(), source[origin.operand]);
        assert_eq!(f.region.loops()[0].len(), 4);
        for (i, c) in f.region.loops()[0].iter().enumerate() {
            let native = if origin.operand == 0 {
                &w.paired().segments[i].a
            } else {
                &w.paired().segments[i].b
            };
            assert_eq!(c, native);
        }
    }
    // Independent radial two-point Gauss quadrature on the actual
    // source supports over the ellipse. Height difference is quadratic
    // in r, so integrand times Jacobian is cubic, exact in this profile.
    let mut volume = 0.;
    let mut min_thickness = f64::INFINITY;
    let uv = |world: [f64; 2], operand: usize| {
        let u = (world[0] + 2.) / 4.;
        let v = (world[1] + 2.) / 4.;
        if operand == 1 && swapped {
            [2. + 4. * (1. - v), -4. + 8. * u]
        } else {
            [u, v]
        }
    };
    for i in 0..24 {
        let theta = std::f64::consts::TAU * (i as f64 + 0.37) / 24.;
        for r in [0.5 - 3_f64.sqrt() / 6., 0.5 + 3_f64.sqrt() / 6.] {
            let p = [
                spec.center[0] + spec.radii[0] * r * theta.cos(),
                spec.center[1] + spec.radii[1] * r * theta.sin(),
            ];
            let l = w.lower_source().operand;
            let h = w.upper_source().operand;
            let lu = uv(p, l);
            let hu = uv(p, h);
            let pl = source[l].jet_ordered(lu[0], lu[1], 0).unwrap()[0][0];
            let ph = source[h].jet_ordered(hu[0], hu[1], 0).unwrap()[0][0];
            let height = ph[axes[2]] - pl[axes[2]];
            assert!(height > 0.);
            min_thickness = min_thickness.min(height);
            volume += height * r * spec.radii[0] * spec.radii[1] * std::f64::consts::TAU / 48.;
        }
    }
    assert!((volume - expected).abs() < 1e-12);
    let mut seam_gap = 0.0_f64;
    for edge in s.edges() {
        let [a, b] = edge.uses;
        let fa = s.faces().iter().find(|f| f.id == a.face_id).unwrap();
        let fb = s.faces().iter().find(|f| f.id == b.face_id).unwrap();
        let ca = &fa.region.loops()[0][a.arc_index];
        let cb = &fb.region.loops()[0][b.arc_index];
        let [al, ah] = ca.axis().domain();
        let [bl, bh] = cb.axis().domain();
        let rev = fa.arcs[a.arc_index].vertices != fb.arcs[b.arc_index].vertices;
        for i in 0..17 {
            let t = (i as f64 + 0.41) / 17.;
            let p = fa
                .region
                .boundary_jet(0, a.arc_index, al + (ah - al) * t)
                .unwrap()[0];
            let q = fb
                .region
                .boundary_jet(
                    0,
                    b.arc_index,
                    bl + (bh - bl) * if rev { 1. - t } else { t },
                )
                .unwrap()[0];
            seam_gap = seam_gap.max(
                p.into_iter()
                    .zip(q)
                    .fold(0.0_f64, |m, (a, b)| m.hypot(a - b)),
            );
        }
        assert!(edge.evidence.lift_gap_bound_mm <= 1e-6);
    }
    assert!(seam_gap < 1e-12);
    println!("ELLIPSE-LENS faces=2 edges=4 vertices=4 volume={expected:.12e} quadrature_gap={:.12e} width={:.12e} seam_gap={seam_gap:.12e} min_sample_thickness={min_thickness:.12e}",(volume-expected).abs(),hi-lo);
}
#[test]
fn exact_curved_lens_and_actual_regularized_difference() {
    let spec = GraphEllipseSpec {
        center: [0., 0.],
        radii: [1., 0.5],
        height_scale_mm: -0.125,
    };
    let axes = [1, 0, 2];
    let direct_spec = GraphEllipseSpec {
        height_scale_mm: 0.125,
        ..spec
    };
    let (a, b) = pair(axes, direct_spec, true);
    let lens = build_ellipse_graph_lens(&a, &b, [101, 202], axes, direct_spec, 1e-6).unwrap();
    check(&lens, [&a, &b], axes, direct_spec, [101, 202], true);
    let (a, b) = pair([0, 1, 2], spec, false);
    let mut poles = a.poles().to_vec();
    for p in &mut poles {
        p[2] = -8.;
    }
    let low = Surface::new(
        a.axes().0.clone(),
        a.axes().1.clone(),
        poles,
        a.weights().to_vec(),
    )
    .unwrap();
    let sa = build_graph_slab(&low, &a, [0, 1, 2], 1e-8).unwrap();
    let sb = build_graph_slab(&low, &b, [0, 1, 2], 1e-8).unwrap();
    let r = graph_slab_ellipse_difference(&sa, &sb, spec, 1e-6).unwrap();
    assert_eq!((r.lower_source().operand, r.upper_source().operand), (1, 0));
    check(&r, [&a, &b], [0, 1, 2], spec, [2, 2], false);
    assert!(matches!(
        graph_slab_ellipse_difference(
            &sb,
            &sa,
            GraphEllipseSpec {
                height_scale_mm: 0.125,
                ..spec
            },
            1e-6
        ),
        Err(GraphEllipseLensError::NonLensDifference)
    ));
    let mut p = low.poles().to_vec();
    for q in &mut p {
        q[2] -= 0.25;
    }
    let moved = Surface::new(
        low.axes().0.clone(),
        low.axes().1.clone(),
        p,
        low.weights().to_vec(),
    )
    .unwrap();
    let sb2 = build_graph_slab(&moved, &b, [0, 1, 2], 1e-8).unwrap();
    assert!(matches!(
        graph_slab_ellipse_difference(&sa, &sb2, spec, 1e-6),
        Err(GraphEllipseLensError::CommonLower)
    ));
}
