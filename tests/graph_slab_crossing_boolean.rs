use witness_x::{
    graph_lens::{
        build_graph_slab, graph_slab_crossing_boolean, EmbeddedGraphSlab, GraphLensBooleanOp,
        GraphSlabCrossingError,
    },
    nurbs::{Axis, Surface},
};
fn pair(axis: usize, axes: [usize; 3], offset: f64) -> (EmbeddedGraphSlab, EmbeddedGraphSlab) {
    let k = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let x = [0., 1., 2.];
    let sq = [0., 0., 4.];
    let make = |height: f64, dir: f64| {
        Surface::new(
            k.clone(),
            k.clone(),
            (0..3)
                .flat_map(|j| {
                    (0..3).map(move |i| {
                        let mut p = [0.; 3];
                        p[axes[0]] = x[i];
                        p[axes[1]] = x[j];
                        p[axes[2]] = height
                            + sq[i] / 8.
                            + sq[j] / 16.
                            + dir * 0.5 * (if axis == 0 { x[i] } else { x[j] } - 1.)
                            + offset * dir;
                        p
                    })
                })
                .collect(),
            vec![1.; 9],
        )
        .unwrap()
    };
    let lower = make(0., 0.);
    (
        build_graph_slab(&lower, &make(2., 1.), axes, 1e-8).unwrap(),
        build_graph_slab(&lower, &make(2., -1.), axes, 1e-8).unwrap(),
    )
}

#[test]
fn true_curved_crossing_union_and_intersection_are_closed_manifolds() {
    use GraphLensBooleanOp::*;
    for (axis, axes) in [(0, [0, 1, 2]), (1, [2, 0, 1])] {
        let (a, b) = pair(axis, axes, 0.);
        for (op, expected_volume) in [(Union, 9.), (Intersection, 7.)] {
            let r = graph_slab_crossing_boolean(&a, &b, op, axis, 1., 1e-8).unwrap();
            assert!(r.fused.enclosure_verified());
            let shell = r.fused.shell();
            assert_eq!(
                (
                    shell.faces().len(),
                    shell.edges().len(),
                    shell.vertex_count()
                ),
                (10, 20, 12)
            );
            assert_eq!((shell.euler_characteristic(), shell.genus()), (2, 0));
            assert_eq!(r.fused.removed_wall_pairs().len(), 1);
            let [lo, hi] = r.fused.volume_bounds_mm3();
            assert!(lo <= expected_volume && hi >= expected_volume && hi - lo < 1e-8);
            assert_eq!(r.cells.len(), 2);
            assert_ne!(r.cells[0].upper.operand, r.cells[1].upper.operand);
            let exact = &r.exact_upper_section;
            assert_eq!(exact.a, exact.b);
            assert!(exact.a.poles().iter().all(|p| p[axis] == 0.5));
            assert_eq!(r.upper_partitions.evidence.len(), 1);
            let originals = [&a, &b];
            let mut max_gap = 0.0_f64;
            let mut stations = 0;
            let mut integrated_volume = 0.0_f64;
            for c in &r.cells {
                let upper = c
                    .solid
                    .shell()
                    .faces()
                    .iter()
                    .find(|f| f.id == 2)
                    .unwrap()
                    .region
                    .surface();
                let source = originals[c.upper.operand]
                    .shell()
                    .faces()
                    .iter()
                    .find(|f| f.id == c.upper.face_id)
                    .unwrap()
                    .region
                    .surface();
                let [u0, u1] = upper.axes().0.domain();
                let [v0, v1] = upper.axes().1.domain();
                let bottom = c
                    .solid
                    .shell()
                    .faces()
                    .iter()
                    .find(|f| f.id == 1)
                    .unwrap()
                    .region
                    .surface();
                // Mean thickness is affine in each proved child rectangle;
                // midpoint quadrature is independently exact here.
                let u = (u0 + u1) * 0.5;
                let v = (v0 + v1) * 0.5;
                let top = upper.jet_ordered(u, v, 0).unwrap()[0][0];
                let bot = bottom.jet_ordered(u, v, 0).unwrap()[0][0];
                integrated_volume += (top[axes[2]] - bot[axes[2]]) * 4. * (u1 - u0) * (v1 - v0);
                for i in 0..7 {
                    for j in 0..7 {
                        let u = u0 + (u1 - u0) * (i as f64 + 0.37) / 7.;
                        let v = v0 + (v1 - v0) * (j as f64 + 0.29) / 7.;
                        let p = upper.jet_ordered(u, v, 0).unwrap()[0][0];
                        let q = source.jet_ordered(u, v, 0).unwrap()[0][0];
                        max_gap = max_gap.max(
                            p.into_iter()
                                .zip(q)
                                .fold(0.0_f64, |m, (a, b)| m.hypot(a - b)),
                        );
                        let x = p[axes[0]];
                        let y = p[axes[1]];
                        let s = if axis == 0 { x } else { y };
                        let height = 2.
                            + x * x / 8.
                            + y * y / 16.
                            + if op == Union {
                                0.5 * (s - 1.).abs()
                            } else {
                                -0.5 * (s - 1.).abs()
                            };
                        assert!((p[axes[2]] - height).abs() < 1e-12);
                        stations += 1;
                    }
                }
            }
            assert!(max_gap < 1e-12);
            assert!((integrated_volume - expected_volume).abs() < 1e-12);
            let mut max_edge_gap = 0.0_f64;
            for e in shell.edges() {
                assert!(e.evidence.lift_gap_bound_mm <= 1e-8);
                assert_eq!(
                    e.uses[0].vertices,
                    [e.uses[1].vertices[1], e.uses[1].vertices[0]]
                );
                let [u, v] = e.uses;
                let a = shell.faces().iter().find(|f| f.id == u.face_id).unwrap();
                let b = shell.faces().iter().find(|f| f.id == v.face_id).unwrap();
                let ca = &a.region.loops()[0][u.arc_index];
                let cb = &b.region.loops()[0][v.arc_index];
                let reverse = a.arcs[u.arc_index].vertices != b.arcs[v.arc_index].vertices;
                let [a0, a1] = ca.axis().domain();
                let [b0, b1] = cb.axis().domain();
                for k in 0..7 {
                    let t = (k as f64 + 0.43) / 7.;
                    let p = a
                        .region
                        .boundary_jet(0, u.arc_index, a0 + (a1 - a0) * t)
                        .unwrap()[0];
                    let q = b
                        .region
                        .boundary_jet(
                            0,
                            v.arc_index,
                            b0 + (b1 - b0) * if reverse { 1. - t } else { t },
                        )
                        .unwrap()[0];
                    max_edge_gap = max_edge_gap.max(
                        p.into_iter()
                            .zip(q)
                            .fold(0.0_f64, |m, (a, b)| m.hypot(a - b)),
                    );
                }
            }
            assert!(max_edge_gap < 1e-8);
            println!("CURVED-CROSSING-BOOLEAN axis={axis} op={op:?} faces={} volume={expected_volume} volume_width={:.12e} stations={stations} source_gap={max_gap:.12e} edge_stations=140 max_edge_gap={max_edge_gap:.12e} exact_seam_bound={:.12e}",shell.faces().len(),hi-lo,exact.evidence.lift_gap_bound_mm);
        }
    }
}
#[test]
fn refuses_wrong_section_noncoincident_and_difference() {
    let (a, b) = pair(0, [0, 1, 2], 0.);
    assert!(graph_slab_crossing_boolean(&a, &b, GraphLensBooleanOp::Union, 0, 0.5, 1e-8).is_err());
    assert!(matches!(
        graph_slab_crossing_boolean(&a, &b, GraphLensBooleanOp::Difference, 0, 1., 1e-8),
        Err(GraphSlabCrossingError::InvalidInput)
    ));
    let (a, b) = pair(0, [0, 1, 2], 2_f64.powi(-40));
    assert!(matches!(
        graph_slab_crossing_boolean(&a, &b, GraphLensBooleanOp::Intersection, 0, 1., 1e-8),
        Err(GraphSlabCrossingError::SectionMismatch { .. })
    ));
}
