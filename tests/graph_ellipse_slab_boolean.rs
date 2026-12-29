use witness_x::{
    graph_lens::{
        build_graph_slab, graph_slab_ellipse_boolean, GraphEllipseSpec, GraphLensBooleanOp,
        GraphLensPointLocation,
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
#[test]
fn closed_ellipse_union_and_intersection_actual_annular_native_manifold() {
    for (axes, reverse, sign) in [([0, 1, 2], false, 1.), ([1, 0, 2], true, -1.)] {
        let spec = GraphEllipseSpec {
            center: [0., 0.],
            radii: [1., 0.5],
            height_scale_mm: sign * 0.125,
        };
        let (mut a, mut b) = pair(axes, spec, false);
        if reverse {
            let map = UvAffineMap::new([[0., 1.]; 2], [[2., 6.], [-4., 4.]], false, [true, false])
                .unwrap();
            a = reparameterize(&a, &map).unwrap();
            b = reparameterize(&b, &map).unwrap();
        }
        let mut poles = a.poles().to_vec();
        for p in &mut poles {
            p[axes[2]] = -8.;
        }
        let low = Surface::new(a.axes().0.clone(), a.axes().1.clone(), poles, vec![1.; 9]).unwrap();
        let sa = build_graph_slab(&low, &a, axes, 1e-8).unwrap();
        let sb = build_graph_slab(&low, &b, axes, 1e-8).unwrap();
        let mut shifted = low.poles().to_vec();
        for p in &mut shifted {
            p[axes[2]] -= 1.;
        }
        let shifted_lower = Surface::new(
            low.axes().0.clone(),
            low.axes().1.clone(),
            shifted,
            vec![1.; 9],
        )
        .unwrap();
        let unequal = build_graph_slab(&shifted_lower, &b, axes, 1e-8).unwrap();
        assert!(
            graph_slab_ellipse_boolean(&sa, &unequal, GraphLensBooleanOp::Union, spec, 1e-6)
                .is_err()
        );

        for op in [GraphLensBooleanOp::Union, GraphLensBooleanOp::Intersection] {
            let r = graph_slab_ellipse_boolean(&sa, &sb, op, spec, 1e-6).unwrap();
            assert!(r.enclosure_verified());
            assert_eq!(r.projection_axes(), axes);
            let sh = r.shell();
            assert_eq!(
                (
                    sh.faces().len(),
                    sh.edges().len(),
                    sh.vertex_count(),
                    sh.euler_characteristic(),
                    sh.genus()
                ),
                (7, 16, 12, 2, 0)
            );
            let ann = sh
                .faces()
                .iter()
                .find(|f| f.id == r.outside_face_id())
                .unwrap();
            let inner = sh
                .faces()
                .iter()
                .find(|f| f.id == r.inside_face_id())
                .unwrap();
            assert_eq!(ann.region.loops().len(), 2);
            assert_eq!(inner.region.loops().len(), 1);
            assert_eq!((ann.arcs.len(), inner.arcs.len()), (8, 4));
            assert_eq!(sh.ring_arc(ann.id, 4), Some((1, 0)));
            assert_eq!(sh.ring_arc(ann.id, 7), Some((1, 3)));
            assert_eq!(sh.ring_arc(ann.id, 8), None);
            assert!(witness_x::sewing::sew_closed_native_trim_shell(sh.faces(), 1e-6).is_err());
            let s = ann.region.surface();
            let center = [s.axes().0.domain(), s.axes().1.domain()].map(|[lo, hi]| (lo + hi) * 0.5);
            assert_eq!(
                ann.region.classify(center).unwrap(),
                witness_x::trim::TrimLocation::Outside
            );
            assert_eq!(
                inner.region.classify(center).unwrap(),
                witness_x::trim::TrimLocation::Inside
            );
            // A flipped hole with internally coherent reversed arc IDs
            // must be refused by the bounded holed sewer's winding gate.
            let mut invalid = sh.faces().to_vec();
            let face = invalid.iter_mut().find(|f| f.id == ann.id).unwrap();
            let hole = face.region.loops()[1]
                .iter()
                .rev()
                .map(|c| c.reversed_bezier().unwrap())
                .collect();
            face.region = witness_x::trim::FreeTrimRegion::new(
                face.region.surface().clone(),
                face.region.loops()[0].clone(),
                vec![hole],
            )
            .unwrap();
            face.arcs[4..].reverse();
            for arc in &mut face.arcs[4..] {
                arc.vertices.reverse();
            }
            assert!(witness_x::sewing::sew_closed_native_holed_trim_shell(&invalid, 1e-6).is_err());

            let outside = usize::from((op == GraphLensBooleanOp::Union) != (sign > 0.));
            let src = [&sa, &sb];
            let orig = [&a, &b];
            assert_eq!(ann.region.surface(), orig[outside]);
            assert_eq!(inner.region.surface(), orig[1 - outside]);
            assert_eq!(r.source_face(ann.id).unwrap().operand, outside);
            assert_eq!(r.source_face(inner.id).unwrap().operand, 1 - outside);
            for face in sh
                .faces()
                .iter()
                .filter(|f| f.id != ann.id && f.id != inner.id)
            {
                assert_eq!(
                    face,
                    src[outside]
                        .shell()
                        .faces()
                        .iter()
                        .find(|p| p.id == face.id)
                        .unwrap()
                );
                assert_eq!(r.source_face(face.id).unwrap().operand, outside);
            }
            for f in [ann, inner] {
                let ring = if f.id == ann.id { 1 } else { 0 };
                let operand = r.source_face(f.id).unwrap().operand;
                for c in &f.region.loops()[ring] {
                    assert!(r.paired().segments.iter().any(|s| {
                        let p = if operand == 0 { &s.a } else { &s.b };
                        c == p || *c == p.reversed_bezier().unwrap()
                    }));
                }
            }
            // Independent analytic integration over the entire rectangle,
            // plus/minus analytic ellipse height-difference integral.
            let va = 400. / 3.;
            let vb = va - (272. / 3.) * spec.height_scale_mm;
            let volumes = [va, vb];
            let lens =
                std::f64::consts::PI * spec.radii[0] * spec.radii[1] * spec.height_scale_mm.abs()
                    / 2.;
            let expected = volumes[outside]
                + if op == GraphLensBooleanOp::Union {
                    lens
                } else {
                    -lens
                };
            let [lo, hi] = r.volume_bounds_mm3();
            assert!(lo <= expected && expected <= hi && hi - lo < 1e-10);
            let mut max_gap = 0.0_f64;
            for e in sh.edges() {
                let [u, v] = e.uses;
                let fa = sh.faces().iter().find(|f| f.id == u.face_id).unwrap();
                let fb = sh.faces().iter().find(|f| f.id == v.face_id).unwrap();
                let (ra, ia) = sh.ring_arc(u.face_id, u.arc_index).unwrap();
                let (rb, ib) = sh.ring_arc(v.face_id, v.arc_index).unwrap();
                let ca = &fa.region.loops()[ra][ia];
                let cb = &fb.region.loops()[rb][ib];
                let [al, ah] = ca.axis().domain();
                let [bl, bh] = cb.axis().domain();
                let reverse = fa.arcs[u.arc_index].vertices != fb.arcs[v.arc_index].vertices;
                for k in 0..11 {
                    let t = (k as f64 + 0.37) / 11.;
                    let p = fa.region.boundary_jet(ra, ia, al + (ah - al) * t).unwrap()[0];
                    let q = fb
                        .region
                        .boundary_jet(rb, ib, bl + (bh - bl) * if reverse { 1. - t } else { t })
                        .unwrap()[0];
                    max_gap = max_gap.max(
                        p.into_iter()
                            .zip(q)
                            .fold(0.0_f64, |m, (a, b)| m.hypot(a - b)),
                    );
                }
            }
            assert!(max_gap < 1e-12);
            for (x, y) in [(0., 0.), (0.4, 0.12), (1.5, 0.3), (-1.5, -1.25)] {
                let za = x * x / 8. + y * y / 8. + x * y / 16.;
                let zb = za - spec.height_scale_mm * (x * x + 4. * y * y - 1.);
                let upper = if op == GraphLensBooleanOp::Union {
                    f64::max(za, zb)
                } else {
                    f64::min(za, zb)
                };
                for (z, expected) in [
                    (upper - 0.05, GraphLensPointLocation::Inside),
                    (upper + 0.05, GraphLensPointLocation::Outside),
                    (-8.2, GraphLensPointLocation::Outside),
                ] {
                    let mut p = [0.; 3];
                    p[axes[0]] = x;
                    p[axes[1]] = y;
                    p[axes[2]] = z;
                    assert_eq!(r.classify_point(p, 1e-8).unwrap(), expected);
                }
            }
            println!("ELLIPSE SLAB {op:?} {axes:?}: actual 7/16/12 annular manifold, volume {expected:.12e}, bound width {:.12e}, seam max {max_gap:.12e}",hi-lo);
            assert!(graph_slab_ellipse_boolean(
                &sa,
                &sb,
                op,
                GraphEllipseSpec {
                    radii: [0.5, 0.5],
                    ..spec
                },
                1e-6
            )
            .is_err());
            assert!(graph_slab_ellipse_boolean(
                &sa,
                &sb,
                GraphLensBooleanOp::Difference,
                spec,
                1e-6
            )
            .is_err());
        }
    }
}
