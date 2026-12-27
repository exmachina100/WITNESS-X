use witness_x::nurbs::Axis;
use witness_x::trim::UvCurve;

fn curve(ys: [f64; 3], weights: Vec<f64>, domain: [f64; 2]) -> UvCurve {
    UvCurve::new(
        Axis::new(
            2,
            vec![domain[0]; 3]
                .into_iter()
                .chain(vec![domain[1]; 3])
                .collect(),
        )
        .unwrap(),
        vec![[0.0, ys[0]], [0.5, ys[1]], [1.0, ys[2]]],
        weights,
    )
    .unwrap()
}

#[test]
fn matched_rational_graphs_cross_twice_on_different_native_domains() {
    let a = curve([0.84375, 0.6875, 1.09375], vec![1.0, 0.5, 1.0], [2.0, 4.0]);
    let b = curve([0.75, 1.0, 1.0], vec![1.0, 0.5, 1.0], [-3.0, 5.0]);
    let roots = a.isolate_matched_graph_crossings(&b).unwrap();
    assert_eq!(roots.len(), 2);
    for (r, t) in roots.iter().zip([0.25, 0.75]) {
        assert!(r[0] <= t && t <= r[1]);
        assert!(r[1] - r[0] <= 1e-10);
        let p = a.bezier_point(2.0 + 2.0 * t).unwrap();
        let q = b.bezier_point(-3.0 + 8.0 * t).unwrap();
        assert!((p[0] - q[0]).abs() <= 1e-12 && (p[1] - q[1]).abs() <= 1e-12);
    }
    assert_eq!(roots, b.isolate_matched_graph_crossings(&a).unwrap());
}

#[test]
fn matched_graph_rejects_incompatible_parameterization_and_coincidence() {
    let a = curve([0.0, 1.0, 0.0], vec![1.0, 0.5, 1.0], [0.0, 1.0]);
    let b = curve([0.5; 3], vec![1.0; 3], [0.0, 1.0]);
    assert!(a.isolate_matched_graph_crossings(&b).is_err());
    assert!(a.isolate_matched_graph_crossings(&a).is_err());
    let c = curve([2.0; 3], vec![1.0, 0.5, 1.0], [0.0, 1.0]);
    assert!(a.isolate_matched_graph_crossings(&c).unwrap().is_empty());
}
