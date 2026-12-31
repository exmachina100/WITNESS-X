//! Original frozen C36 synthetic operands, now no caller crossing hint.
use witness_x::{
    graph_lens::{
        build_graph_slab, graph_slab_crossing_auto, graph_slab_crossing_boolean,
        graph_slab_crossing_difference, AutoCrossingGraphSlabResult, EmbeddedGraphSlab,
        GraphLensBooleanOp,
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

#[test]
fn original_six_curved_c36_operations_discover_crossing_without_hint() {
    use GraphLensBooleanOp::*;
    let mut failures = vec![];
    for (axis, axes) in [(0, [0, 1, 2]), (1, [2, 0, 1])] {
        let (a, b) = pair(axis, axes);
        let before = (a.clone(), b.clone());
        for (op, volume) in [(Union, 9.), (Intersection, 7.), (Difference, 1.)] {
            match graph_slab_crossing_auto(&a, &b, op, 1e-8) {
                Ok(r) => {
                    assert_eq!((r.projection_axis, r.world_cut), (axis, 1.));
                    match r.result {
                        AutoCrossingGraphSlabResult::Fused(f) => {
                            assert_ne!(op, Difference);
                            let hinted =
                                graph_slab_crossing_boolean(&a, &b, op, axis, 1., 1e-8).unwrap();
                            assert_eq!(*f, hinted);
                            let bounds = f.fused.volume_bounds_mm3();
                            assert!(bounds[0] <= volume && volume <= bounds[1]);
                            let s = f.fused.shell();
                            assert_eq!(
                                (
                                    s.faces().len(),
                                    s.edges().len(),
                                    s.vertex_count(),
                                    s.genus()
                                ),
                                (10, 20, 12, 0)
                            );
                        }
                        AutoCrossingGraphSlabResult::Difference(f) => {
                            assert_eq!(op, Difference);
                            let hinted =
                                graph_slab_crossing_difference(&a, &b, axis, 1., 1e-8).unwrap();
                            assert_eq!(*f, hinted);
                            let bounds = f.solid.volume_bounds_mm3();
                            assert!(bounds[0] <= volume && volume <= bounds[1]);
                            let s = f.solid.shell();
                            assert_eq!(
                                (
                                    s.faces().len(),
                                    s.edges().len(),
                                    s.vertex_count(),
                                    s.genus()
                                ),
                                (5, 9, 6, 0)
                            );
                        }
                    }
                    println!("AUTO_C36 axis={axis} op={op:?} cut=1 volume={volume}");
                }
                Err(e) => {
                    println!("AUTO_C36_REFUSED axis={axis} op={op:?} {e:?}");
                    failures.push((axis, op, e));
                }
            }
        }
        assert_eq!(before, (a, b));
    }
    assert!(failures.is_empty(), "{failures:?}");
}
