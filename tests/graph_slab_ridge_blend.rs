use witness_x::{
    differential::{compare_ordered, NormalAlignment},
    graph_lens::{
        blend_graph_slab_ridge, build_graph_slab, EmbeddedGraphSlab, GraphLensBooleanOp,
        GraphSlabRidgeBlendError, RidgeBlendContinuity,
    },
    nurbs::{Axis, Surface},
};
fn pair(axis: usize, axes: [usize; 3]) -> (EmbeddedGraphSlab, EmbeddedGraphSlab) {
    let k = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let x = [0., 1., 2.];
    let sq = [0., 0., 4.];
    let make = |h: f64, dir: f64| {
        Surface::new(
            k.clone(),
            k.clone(),
            (0..3)
                .flat_map(|j| {
                    (0..3).map(move |i| {
                        let mut p = [0.; 3];
                        p[axes[0]] = x[i];
                        p[axes[1]] = x[j];
                        p[axes[2]] = h + if axis == 0 {
                            sq[j] / 8. + dir * 0.5 * (x[i] - 1.)
                        } else {
                            sq[i] / 8. + dir * 0.5 * (x[j] - 1.)
                        };
                        p
                    })
                })
                .collect(),
            vec![1.; 9],
        )
        .unwrap()
    };
    let l = make(0., 0.);
    (
        build_graph_slab(&l, &make(2., 1.), axes, 1e-8).unwrap(),
        build_graph_slab(&l, &make(2., -1.), axes, 1e-8).unwrap(),
    )
}
fn face(s: &EmbeddedGraphSlab, upper: bool) -> &Surface {
    s.shell()
        .faces()
        .iter()
        .find(|f| f.id == if upper { 2 } else { 1 })
        .unwrap()
        .region
        .surface()
}

#[test]
fn g1_and_g2_real_closed_curved_ridge_blends() {
    use GraphLensBooleanOp::*;
    use RidgeBlendContinuity::*;
    for (axis, axes) in [(0, [0, 1, 2]), (1, [2, 0, 1])] {
        let (a, b) = pair(axis, axes);
        for (op, continuity, expected) in [
            (Union, G1, 9. + 1. / 12.),
            (Intersection, G2, 7. - 1. / 20.),
        ] {
            let r = blend_graph_slab_ridge(&a, &b, op, axis, 1., 0.5, continuity, 1e-8).unwrap();
            assert!(r.fused.enclosure_verified());
            let s = r.fused.shell();
            assert_eq!(
                (s.faces().len(), s.edges().len(), s.vertex_count()),
                (14, 28, 16)
            );
            assert_eq!((s.euler_characteristic(), s.genus()), (2, 0));
            let [lo, hi] = r.fused.volume_bounds_mm3();
            assert!(lo <= expected && expected <= hi && hi - lo < 1e-8);
            assert_eq!(r.fused.removed_wall_pairs().len(), 2);
            let bridge = face(&r.cells[1], true);
            let d = [bridge.axes().0.degree(), bridge.axes().1.degree()];
            assert_eq!(d[axis], if continuity == G1 { 2 } else { 4 });
            let mut max_normal = 0.0_f64;
            let mut max_shape = 0.0_f64;
            let mut max_gap = 0.0_f64;
            for k in 0..2 {
                let outer = face(&r.cells[k * 2], true);
                for j in 0..11 {
                    let mut uv = [(j as f64 + 0.37) / 11.; 2];
                    uv[axis] = if k == 0 { 0.25 } else { 0.75 };
                    let m = compare_ordered(
                        &outer.jet_ordered(uv[0], uv[1], 2).unwrap(),
                        &bridge.jet_ordered(uv[0], uv[1], 2).unwrap(),
                        NormalAlignment::Same,
                        2,
                    )
                    .unwrap();
                    max_gap = max_gap.max(m.position_gap_mm);
                    max_normal = max_normal.max(m.normal_angle_deg.unwrap());
                    max_shape = max_shape.max(m.shape_operator_gap.unwrap());
                }
            }
            // Independent analytic blend and unchanged bottom from the
            // original support across the actual constructed strip.
            let bottom = face(&r.cells[1], false);
            let old_bottom = face(&a, false);
            let [u0, u1] = bridge.axes().0.domain();
            let [v0, v1] = bridge.axes().1.domain();
            let mut max_bottom_gap = 0.0_f64;
            let mut max_analytic_gap = 0.0_f64;
            for i in 0..9 {
                for j in 0..9 {
                    let u = u0 + (u1 - u0) * (i as f64 + 0.27) / 9.;
                    let v = v0 + (v1 - v0) * (j as f64 + 0.63) / 9.;
                    let p = bottom.jet_ordered(u, v, 0).unwrap()[0][0];
                    let q = old_bottom.jet_ordered(u, v, 0).unwrap()[0][0];
                    max_bottom_gap = max_bottom_gap.max(
                        p.into_iter()
                            .zip(q)
                            .fold(0.0_f64, |m, (a, b)| m.hypot(a - b)),
                    );
                    let t = bridge.jet_ordered(u, v, 0).unwrap()[0][0];
                    let x = (t[axes[axis]] - 1.) / 0.5;
                    let f = if continuity == G1 {
                        (1. + x * x) * 0.5
                    } else {
                        0.375 + 0.75 * x * x - 0.125 * x.powi(4)
                    };
                    let expected = 2.
                        + t[axes[1 - axis]].powi(2) / 8.
                        + if op == Union { 0.25 * f } else { -0.25 * f };
                    max_analytic_gap = max_analytic_gap.max((t[axes[2]] - expected).abs());
                }
            }
            assert!(max_bottom_gap < 1e-12 && max_analytic_gap < 1e-12);
            assert!(max_gap < 1e-12 && max_normal < 1e-8);
            if continuity == G2 {
                assert!(max_shape < 1e-8);
            } else {
                assert!(max_shape > 0.01);
            }
            let orig = [&a, &b];
            for (k, idx) in [0, 2].into_iter().enumerate() {
                let s = face(&r.cells[idx], true);
                let o = face(orig[r.upper_operands[k]], true);
                let [u0, u1] = s.axes().0.domain();
                let [v0, v1] = s.axes().1.domain();
                for i in 0..5 {
                    for j in 0..5 {
                        let u = u0 + (u1 - u0) * (i as f64 + 0.3) / 5.;
                        let v = v0 + (v1 - v0) * (j as f64 + 0.7) / 5.;
                        let p = s.jet_ordered(u, v, 0).unwrap()[0][0];
                        let q = o.jet_ordered(u, v, 0).unwrap()[0][0];
                        assert!(
                            p.into_iter()
                                .zip(q)
                                .fold(0.0_f64, |m, (p, q)| m.hypot(p - q))
                                < 1e-12
                        );
                    }
                }
            }
            println!("RIDGE-BLEND axis={axis} op={op:?} continuity={continuity:?} volume={expected:.12} width={:.12e} gap={max_gap:.12e} normal={max_normal:.12e} shape_gap={max_shape:.12e} bottom_gap={max_bottom_gap:.12e} analytic_gap={max_analytic_gap:.12e}",hi-lo);
        }
    }
}
#[test]
fn refuses_invalid_width_and_nonlinear_cross_profile() {
    let (a, b) = pair(0, [0, 1, 2]);
    assert!(matches!(
        blend_graph_slab_ridge(
            &a,
            &b,
            GraphLensBooleanOp::Union,
            0,
            1.,
            1.,
            RidgeBlendContinuity::G1,
            1e-8
        ),
        Err(GraphSlabRidgeBlendError::InvalidInput)
    ));
    // Add the same quadratic-in-crossing-coordinate term to both
    // lower and upper graphs of both operands. The exact #36 crossing
    // remains valid, but this blend's affine-height profile must refuse.
    let curve = |s: &Surface| {
        let mut p = s.poles().to_vec();
        for row in p.as_chunks_mut::<3>().0 {
            row[2][2] += 0.5;
        }
        Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            p,
            s.weights().to_vec(),
        )
        .unwrap()
    };
    let c = build_graph_slab(
        &curve(face(&a, false)),
        &curve(face(&a, true)),
        [0, 1, 2],
        1e-8,
    )
    .unwrap();
    let d = build_graph_slab(
        &curve(face(&b, false)),
        &curve(face(&b, true)),
        [0, 1, 2],
        1e-8,
    )
    .unwrap();
    assert!(matches!(
        blend_graph_slab_ridge(
            &c,
            &d,
            GraphLensBooleanOp::Union,
            0,
            1.,
            0.5,
            RidgeBlendContinuity::G2,
            1e-8
        ),
        Err(GraphSlabRidgeBlendError::UnsupportedProfile)
    ));
}
