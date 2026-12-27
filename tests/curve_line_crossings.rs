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

#[test]
fn finite_segment_filters_supporting_line_crossings_and_bounds_both_parameters() {
    let c = quadratic([0.59375, 0.1875, 0.59375], vec![1.0, 0.5, 1.0]);
    let hits = c
        .isolate_bezier_segment_crossings([0.125, 0.5], [0.375, 0.5])
        .unwrap();
    assert_eq!(hits.len(), 1);
    let hit = &hits[0];
    assert!(hit.curve_parameter[0] <= 0.25 && 0.25 <= hit.curve_parameter[1]);
    let s = (5.0 / 26.0 - 0.125) / 0.25;
    assert!(hit.segment_parameter[0] <= s && s <= hit.segment_parameter[1]);
    assert!(hit.segment_parameter[1] - hit.segment_parameter[0] <= 1e-8);
    assert!(c
        .isolate_bezier_segment_crossings([0.375, 0.5], [0.625, 0.5])
        .unwrap()
        .is_empty());
    assert!(c
        .isolate_bezier_segment_crossings([5.0 / 26.0, 0.5], [0.375, 0.5])
        .is_err());
}
