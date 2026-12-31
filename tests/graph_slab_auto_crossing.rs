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

fn custom_pair(
    diff: [f64; 9],
    reversed: bool,
    lower_offset: f64,
) -> (EmbeddedGraphSlab, EmbeddedGraphSlab) {
    let axis = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let xs = if reversed { [2., 1., 0.] } else { [0., 1., 2.] };
    let mk = |h: f64, d: [f64; 9]| {
        Surface::new(
            axis.clone(),
            axis.clone(),
            (0..3)
                .flat_map(|j| {
                    (0..3).map(move |i| [xs[i], j as f64, h + [0., 0., 0.5][j] + d[j * 3 + i]])
                })
                .collect(),
            vec![1.; 9],
        )
        .unwrap()
    };
    let lower = mk(0., [0.; 9]);
    let b_lower = mk(lower_offset, [0.; 9]);
    let a = mk(4., diff);
    let b = mk(4., [0.; 9]);
    (
        build_graph_slab(&lower, &a, [0, 1, 2], 1e-8).unwrap(),
        build_graph_slab(&b_lower, &b, [0, 1, 2], 1e-8).unwrap(),
    )
}

#[test]
fn exact_off_midpoint_and_reversed_world_projection_keep_hinted_provenance() {
    use GraphLensBooleanOp::*;
    for (reversed, cut) in [(false, 1.5), (true, 0.5)] {
        let (a, b) = custom_pair(
            [-1.5, -0.5, 0.5, -1.5, -0.5, 0.5, -1.5, -0.5, 0.5],
            reversed,
            0.,
        );
        let before = (a.clone(), b.clone());
        for (a, b) in [(&a, &b), (&b, &a)] {
            for op in [Union, Intersection, Difference] {
                let r = graph_slab_crossing_auto(a, b, op, 1e-8).unwrap();
                assert_eq!((r.projection_axis, r.world_cut), (0, cut));
                match r.result {
                    AutoCrossingGraphSlabResult::Fused(s) => assert_eq!(
                        *s,
                        graph_slab_crossing_boolean(a, b, op, 0, cut, 1e-8).unwrap()
                    ),
                    AutoCrossingGraphSlabResult::Difference(s) => assert_eq!(
                        *s,
                        graph_slab_crossing_difference(a, b, 0, cut, 1e-8).unwrap()
                    ),
                }
            }
        }
        assert_eq!(before, (a, b));
    }
}

#[test]
fn refuses_nonaffine_transverse_tangent_endpoint_coincident_and_nondyadic_crossings() {
    use witness_x::graph_lens::GraphSlabAutoCrossingError as E;
    use GraphLensBooleanOp::*;
    let rows = |x: [f64; 3]| [x[0], x[1], x[2], x[0], x[1], x[2], x[0], x[1], x[2]];
    let profiles = [
        rows([-1., 0.25, 1.]),
        rows([1., -1., 1.]),
        rows([0., 1., 2.]),
        rows([0., 0., 0.]),
        rows([-1., 0.5, 2.]),
        rows([-1. / 131072., 0.5 - 1. / 131072., 1. - 1. / 131072.]),
        [-1., 0., 1., -0.75, 0.25, 1.25, -0.5, 0.5, 1.5],
    ];
    for d in profiles {
        let (a, b) = custom_pair(d, false, 0.);
        for op in [Union, Intersection, Difference] {
            assert_eq!(
                graph_slab_crossing_auto(&a, &b, op, 1e-8),
                Err(E::UnprovedCrossing),
                "{d:?}"
            );
        }
    }
    let (a, b) = custom_pair(rows([-1., 0., 1.]), false, 0.125);
    assert_eq!(
        graph_slab_crossing_auto(&a, &b, Union, 1e-8),
        Err(E::IncompatibleSources)
    );
    assert_eq!(
        graph_slab_crossing_auto(&a, &b, Union, 0.),
        Err(E::InvalidInput)
    );
}
