use witness_x::{
    differential::{compare_ordered, NormalAlignment},
    graph_lens::{intersect_graph_ellipse, GraphEllipseError, GraphEllipseSpec},
    nurbs::{Axis, Surface},
    refine::{reparameterize, UvAffineMap},
};
fn pair(axes: [usize; 3], spec: GraphEllipseSpec) -> (Surface, Surface) {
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
    let b = reparameterize(
        &make(true),
        &UvAffineMap::new([[0., 1.]; 2], [[2., 6.], [-4., 4.]], true, [true, false]).unwrap(),
    )
    .unwrap();
    (a, b)
}
#[test]
fn exact_closed_nonplanar_ellipse_on_two_curved_native_supports() {
    for (axes, spec) in [
        (
            [0, 1, 2],
            GraphEllipseSpec {
                center: [0., 0.],
                radii: [1., 0.5],
                height_scale_mm: 0.125,
            },
        ),
        (
            [2, 0, 1],
            GraphEllipseSpec {
                center: [0.5, -0.25],
                radii: [0.5, 1.],
                height_scale_mm: -0.125,
            },
        ),
    ] {
        let (a, b) = pair(axes, spec);
        let original = (a.clone(), b.clone());
        let r = intersect_graph_ellipse(&a, &b, axes, spec, 1e-6).unwrap();
        assert!(
            r.transverse_gradient_lower_bound > 0. && r.transverse_gradient_lower_bound <= 0.25
        );
        assert_eq!(r.paired.segments.len(), 4);
        assert_eq!(r.paired.closure_adjustment_mm, 0.);
        assert_eq!(r.paired.normalized_closure_adjustment, 0.);
        assert!(r.paired.max_join_derivative_gap < 1e-12);
        assert_eq!(r.partition.a.inside.surface(), &a);
        assert_eq!(r.partition.b.inside.surface(), &b);
        assert_eq!(r.partition.a.inside.loops()[0].len(), 4);
        assert_eq!(r.partition.b.inside.loops()[0].len(), 4);
        let mut max_gap = 0.0_f64;
        let mut max_conic = 0.0_f64;
        let mut min_angle = 180.0_f64;
        let mut endpoints = Vec::new();
        for (i, s) in r.paired.segments.iter().enumerate() {
            let next = &r.paired.segments[(i + 1) % 4];
            assert_eq!(s.a.poles().last(), next.a.poles().first());
            assert_eq!(s.b.poles().last(), next.b.poles().first());
            assert_eq!(
                s.a.weights(),
                if i % 2 == 0 {
                    &[0.5, 0.5, 1.]
                } else {
                    &[1., 0.5, 0.5]
                }
            );
            assert_eq!(s.a.weights(), s.b.weights());
            let uv = s.a.jet(i as f64).unwrap()[0];
            endpoints.push(a.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0]);
            for k in 0..23 {
                let t = i as f64 + (k as f64 + 0.37) / 23.;
                let pa = s.a.jet(t).unwrap()[0];
                let pb = s.b.jet(t).unwrap()[0];
                let aj = a.jet_ordered(pa[0], pa[1], 1).unwrap();
                let bj = b.jet_ordered(pb[0], pb[1], 1).unwrap();
                let p = aj[0][0];
                let q = bj[0][0];
                let g = p
                    .into_iter()
                    .zip(q)
                    .fold(0.0_f64, |m, (a, b)| m.hypot(a - b));
                assert!(g <= s.evidence.lift_gap_bound_mm);
                max_gap = max_gap.max(g);
                for p in [p, q] {
                    let v = ((p[axes[0]] - spec.center[0]) / spec.radii[0]).powi(2)
                        + ((p[axes[1]] - spec.center[1]) / spec.radii[1]).powi(2)
                        - 1.;
                    max_conic = max_conic.max(v.abs());
                }
                let m = compare_ordered(&aj, &bj, NormalAlignment::Same, 1)
                    .unwrap()
                    .normal_angle_deg
                    .unwrap();
                min_angle = min_angle.min(m.min(180. - m));
            }
        }
        assert!(max_gap < 1e-12 && max_conic < 1e-12 && min_angle > 1.);
        let diagonal1 =
            std::array::from_fn::<_, 3, _>(|k| (endpoints[0][k] + endpoints[2][k]) * 0.5);
        let diagonal2 =
            std::array::from_fn::<_, 3, _>(|k| (endpoints[1][k] + endpoints[3][k]) * 0.5);
        assert!((diagonal1[axes[2]] - diagonal2[axes[2]]).abs() > 0.01);
        assert_eq!((a, b), original);
        println!("EXACT-ELLIPSE offgrid_pairs=92 max_lift_mm={max_gap:.12e} conic_residual={max_conic:.12e} min_transverse_angle_deg={min_angle:.9} bound_mm={:.12e} join={:.12e}",r.paired.max_lift_gap_bound_mm,r.paired.max_join_derivative_gap);
    }
}
#[test]
fn wrong_branch_boundary_and_coincident_supports_refuse() {
    let spec = GraphEllipseSpec {
        center: [0., 0.],
        radii: [1., 0.5],
        height_scale_mm: 0.125,
    };
    let (a, b) = pair([0, 1, 2], spec);
    // An exact analytic curve can still be refused at a requested
    // tolerance tighter than the independent floating-point guard.
    assert!(matches!(
        intersect_graph_ellipse(&a, &b, [0, 1, 2], spec, 1e-7),
        Err(GraphEllipseError::Pcurve(
            witness_x::intersection::PcurveError::Tolerance { .. }
        ))
    ));

    assert!(matches!(
        intersect_graph_ellipse(
            &a,
            &b,
            [0, 1, 2],
            GraphEllipseSpec {
                radii: [0.5, 0.5],
                ..spec
            },
            1e-7
        ),
        Err(GraphEllipseError::CoefficientMismatch { .. })
    ));
    assert!(matches!(
        intersect_graph_ellipse(
            &a,
            &b,
            [0, 1, 2],
            GraphEllipseSpec {
                radii: [2., 0.5],
                ..spec
            },
            1e-7
        ),
        Err(GraphEllipseError::BoundaryContact)
    ));
    assert!(matches!(
        intersect_graph_ellipse(&a, &a, [0, 1, 2], spec, 1e-7),
        Err(GraphEllipseError::CoefficientMismatch { .. })
    ));
}
