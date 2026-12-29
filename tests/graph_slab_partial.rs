#[path = "support/slab_partial.rs"]
mod fixture;
use fixture::{at_world, fixture, reference, surface};
use witness_x::graph_lens::{
    graph_slab_partial_boolean, GraphLensBooleanOp, GraphLensPointLocation, GraphSlabPartialError,
};
fn gap(a: [f64; 3], b: [f64; 3]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2])
}
#[test]
fn forty_partial_projection_slab_pairs_all_regularized_operations() {
    use GraphLensBooleanOp::*;
    for case in 0..40 {
        let (a, b, ar, br) = fixture(case);
        for op in [Intersection, Union, Difference] {
            let result = graph_slab_partial_boolean(&a, &b, op, 0.001)
                .unwrap_or_else(|e| panic!("case {case} {op:?}: {e:?}"));
            let expected = reference(&a, &b, ar, br, op);
            let [lo, hi] = result.volume_bounds_mm3;
            let actual = lo + (hi - lo) * 0.5;
            assert!((actual - expected).abs() <= 1e-7 * expected.max(1.));
            if expected == 0. {
                assert!(result.components.is_empty());
                assert_eq!([lo, hi], [0., 0.]);
            }
            for cell in &result.components {
                assert!(cell.solid.enclosure_verified());
                let s = cell.solid.shell();
                assert_eq!(
                    (s.faces().len(), s.edges().len(), s.vertex_count()),
                    (6, 12, 8)
                );
                assert!(cell.max_source_fidelity_bound_mm <= 1e-8);
                let rect = cell.footprint;
                let axes = cell.solid.projection_axes();
                for (src, id) in [
                    (cell.lower, cell.solid.lower_face_id()),
                    (cell.upper, cell.solid.upper_face_id()),
                ] {
                    let original = if src.operand == 0 { &a } else { &b };
                    let out = surface(&cell.solid, id);
                    let [u0, u1] = out.axes().0.domain();
                    let [v0, v1] = out.axes().1.domain();
                    for j in 0..=4 {
                        for i in 0..=4 {
                            let u = if i == 4 {
                                u1
                            } else {
                                u0 + (u1 - u0) * i as f64 / 4.
                            };
                            let v = if j == 4 {
                                v1
                            } else {
                                v0 + (v1 - v0) * j as f64 / 4.
                            };
                            let p = out.jet_ordered(u, v, 0).unwrap()[0][0];
                            let xy = [
                                p[axes[0]].clamp(rect[0][0], rect[0][1]),
                                p[axes[1]].clamp(rect[1][0], rect[1][1]),
                            ];
                            let q = at_world(original, src.face_id, xy);
                            assert!(gap(p, q) < 1e-8);
                        }
                    }
                }
                let xy = [
                    (rect[0][0] + rect[0][1]) * 0.5,
                    (rect[1][0] + rect[1][1]) * 0.5,
                ];
                let l = at_world(&cell.solid, cell.solid.lower_face_id(), xy);
                let u = at_world(&cell.solid, cell.solid.upper_face_id(), xy);
                let mut mid = l;
                mid[axes[2]] = 0.5 * (l[axes[2]] + u[axes[2]]);
                assert_eq!(
                    cell.solid.classify_point(mid, 1e-6).unwrap().location,
                    GraphLensPointLocation::Inside
                );
            }
        }
    }
}
#[test]
fn non_affine_projection_refused_without_silent_fitting() {
    let (a, b, _, _) = fixture(0);
    let ax = a.projection_axes();
    let nonlinear = |id| {
        let s = surface(&a, id);
        let n = s.axes().0.pole_count();
        let mut p = s.poles().to_vec();
        for row in p.chunks_exact_mut(n) {
            row[1][ax[0]] += 0.125;
        }
        witness_x::nurbs::Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            p,
            s.weights().to_vec(),
        )
        .unwrap()
    };
    let l = nonlinear(a.lower_face_id());
    let u = nonlinear(a.upper_face_id());
    let non_affine = witness_x::graph_lens::build_graph_slab(&l, &u, ax, 0.001).unwrap();
    assert!(matches!(
        graph_slab_partial_boolean(&a, &non_affine, GraphLensBooleanOp::Intersection, 0.001),
        Err(GraphSlabPartialError::UnsupportedProjection)
    ));
    assert!(graph_slab_partial_boolean(&a, &b, GraphLensBooleanOp::Union, f64::NAN).is_err());
}

#[test]
fn non_dyadic_cuts_and_crossing_order_refuse_atomically() {
    use witness_x::graph_lens::build_graph_slab;
    let (a, b, _, _) = fixture(1);
    let axes = a.projection_axes();
    let translate = |id| {
        let s = surface(&b, id);
        let mut p = s.poles().to_vec();
        for q in &mut p {
            q[axes[0]] += 13.;
        }
        witness_x::nurbs::Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            p,
            s.weights().to_vec(),
        )
        .unwrap()
    };
    let shifted = build_graph_slab(
        &translate(b.lower_face_id()),
        &translate(b.upper_face_id()),
        axes,
        0.001,
    )
    .unwrap();
    assert!(matches!(
        graph_slab_partial_boolean(&a, &shifted, GraphLensBooleanOp::Intersection, 0.001),
        Err(GraphSlabPartialError::UnsupportedCut)
    ));
    let (a, b, _, _) = fixture(0);
    let axes = a.projection_axes();
    let l = surface(&b, b.lower_face_id());
    let u = surface(&b, b.upper_face_id());
    let mut p = l.poles().to_vec();
    // Cross A's upper graph over their shared footprint; raise all of B's
    // first corner controls enough to make the partial-order proof fail.
    let last = p.len() - 1;
    p[last][axes[2]] += 3.;
    let altered = witness_x::nurbs::Surface::new(
        l.axes().0.clone(),
        l.axes().1.clone(),
        p,
        l.weights().to_vec(),
    )
    .unwrap();
    let crossed = build_graph_slab(&altered, u, axes, 0.001).unwrap();
    let result = graph_slab_partial_boolean(&a, &crossed, GraphLensBooleanOp::Intersection, 0.001);
    assert!(matches!(
        result,
        Err(GraphSlabPartialError::UnresolvedOrder) | Err(GraphSlabPartialError::Boolean(_))
    ));
}
