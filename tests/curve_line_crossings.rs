use witness_x::nurbs::Axis;
use witness_x::trim::UvCurve;

fn quadratic(y: [f64; 3], weights: Vec<f64>) -> UvCurve {
    UvCurve::new(
        Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, y[0]], [0.5, y[1]], [1.0, y[2]]],
        weights,
    )
    .unwrap()
}

#[test]
fn isolate_two_nonmonotone_rational_line_crossings() {
    let c = quadratic([0.59375, 0.1875, 0.59375], vec![1.0, 0.5, 1.0]);
    let roots = c
        .isolate_bezier_line_crossings([0.0, 0.5], [1.0, 0.5])
        .unwrap();
    assert_eq!(roots.len(), 2);
    for (r, expected) in roots.iter().zip([0.25, 0.75]) {
        assert!(r[0] <= expected && expected <= r[1]);
        assert!(r[1] - r[0] <= 1e-10);
        let a = c.bezier_point(r[0]).unwrap()[1] - 0.5;
        let b = c.bezier_point(r[1]).unwrap()[1] - 0.5;
        assert!(a * b <= 0.0);
    }
}

#[test]
fn reject_tangency_coincidence_and_endpoint_ambiguity() {
    let line = ([0.0, 0.5], [1.0, 0.5]);
    for y in [[0.75, 0.25, 0.75], [0.5; 3], [0.5, 0.75, 0.9]] {
        assert!(quadratic(y, vec![1.0; 3])
            .isolate_bezier_line_crossings(line.0, line.1)
            .is_err());
    }
    assert!(quadratic([0.6; 3], vec![1.0; 3])
        .isolate_bezier_line_crossings(line.0, line.1)
        .unwrap()
        .is_empty());
}
