#[path = "support/slab_boolean.rs"]
mod fixture;
use fixture::{area, layers, point, quadrature, reference, side_uv, slab, surface};
use witness_x::{
    graph_lens::{
        build_graph_slab, graph_slab_boolean, GraphLensBooleanOp, GraphLensPointLocation,
        GraphSlabBooleanError,
    },
    nurbs::Surface,
};
#[test]
fn forty_six_face_slab_pairs_regularized_operations() {
    use GraphLensBooleanOp::*;
    for case in 0..40 {
        let (la, lb) = layers(case);
        let a = slab(case, la);
        let b = slab(case, lb);
        let axes = a.projection_axes();
        for op in [Union, Intersection, Difference] {
            let result = graph_slab_boolean(&a, &b, op, 0.001)
                .unwrap_or_else(|e| panic!("case {case} {op:?}: {e:?}"));
            let spans = reference(la, lb, op);
            assert_eq!(result.components.len(), spans.len());
            assert!(!result.boundary_contact_possible);
            let v = spans.iter().map(|s| s[1] - s[0]).sum::<f64>() * area(&a);
            let [lo, hi] = result.volume_bounds_mm3;
            assert!(lo <= v + 1e-10 && hi >= v - 1e-10);
            if spans.is_empty() {
                assert_eq!([lo, hi], [0., 0.]);
            }
            for (c, span) in result.components.iter().zip(spans) {
                let solid = &c.solid;
                assert!(solid.enclosure_verified());
                let shell = solid.shell();
                assert_eq!(
                    (
                        shell.faces().len(),
                        shell.edges().len(),
                        shell.vertex_count()
                    ),
                    (6, 12, 8)
                );
                let l = surface(solid, solid.lower_face_id());
                let u = surface(solid, solid.upper_face_id());
                for (source, target) in [(c.lower, l), (c.upper, u)] {
                    assert_eq!(
                        target,
                        surface(if source.operand == 0 { &a } else { &b }, source.face_id)
                    );
                }
                let expected = (span[1] - span[0]) * area(&a);
                let [lo, hi] = solid.volume_bounds_mm3();
                let integrated = quadrature(l, u, axes);
                assert!(lo <= expected + 1e-10 && hi >= expected - 1e-10);
                assert!((integrated - expected).abs() < 1e-10);
                let p = point(l, 0.5, 0.5);
                let q = point(u, 0.5, 0.5);
                let mut mid = p;
                mid[axes[2]] = 0.5 * (p[axes[2]] + q[axes[2]]);
                assert_eq!(
                    solid.classify_point(mid, 1e-6).unwrap().location,
                    GraphLensPointLocation::Inside
                );
                for (k, id) in solid.side_face_ids().into_iter().enumerate() {
                    let wall = surface(solid, id);
                    for j in 0..=4 {
                        for i in 0..=4 {
                            let t = i as f64 / 4.;
                            let w = j as f64 / 4.;
                            let [x, y] = side_uv(k, t);
                            let p = point(l, x, y);
                            let q = point(u, x, y);
                            let expected: [f64; 3] =
                                std::array::from_fn(|d| p[d] + w * (q[d] - p[d]));
                            let actual = wall.jet_ordered(t, w, 0).unwrap()[0][0];
                            assert!(
                                (expected[0] - actual[0])
                                    .hypot(expected[1] - actual[1])
                                    .hypot(expected[2] - actual[2])
                                    < 1e-10
                            );
                        }
                    }
                }
            }
        }
    }
}
fn alter_lower(
    s: &witness_x::graph_lens::EmbeddedGraphSlab,
    z: f64,
) -> witness_x::graph_lens::EmbeddedGraphSlab {
    let l = surface(s, s.lower_face_id());
    let u = surface(s, s.upper_face_id());
    let mut p = l.poles().to_vec();
    p[0][s.projection_axes()[2]] += z;
    let l = Surface::new(
        l.axes().0.clone(),
        l.axes().1.clone(),
        p,
        l.weights().to_vec(),
    )
    .unwrap();
    build_graph_slab(&l, u, s.projection_axes(), 0.001).unwrap()
}
#[test]
fn partial_boundary_contact_remains_distinct_and_zero_thickness_intersection_refuses() {
    use GraphLensBooleanOp::*;
    let a = slab(0, [0., 1.]);
    let b = alter_lower(&slab(0, [1.5, 3.]), -0.5);
    let union = graph_slab_boolean(&a, &b, Union, 0.001).unwrap();
    assert_eq!(union.components.len(), 2);
    assert!(union.boundary_contact_possible);
    assert!(graph_slab_boolean(&a, &b, Intersection, 0.001)
        .unwrap()
        .components
        .is_empty());
    let a = slab(0, [0., 2.]);
    let b = alter_lower(&slab(0, [1., 3.]), 1.);
    assert!(matches!(
        graph_slab_boolean(&a, &b, Intersection, 0.001),
        Err(GraphSlabBooleanError::Output(_))
    ));
}
#[test]
fn crossing_and_mismatched_projection_fail_without_partial_results() {
    use GraphLensBooleanOp::*;
    let a = slab(0, [0., 2.]);
    let b = alter_lower(&slab(0, [1., 4.]), 1.5);
    assert!(matches!(
        graph_slab_boolean(&a, &b, Union, 0.001),
        Err(GraphSlabBooleanError::IndeterminateOrder { .. })
    ));
    let b = slab(1, [0., 3.]);
    assert!(matches!(
        graph_slab_boolean(&a, &b, Difference, 0.001),
        Err(GraphSlabBooleanError::IncompatibleProjection)
    ));
    assert!(graph_slab_boolean(&a, &a, Union, f64::NAN).is_err());
}
