//! WX-K100 INT-002: matched rational graphs and finite edge intersections.
use std::time::Instant;
use witness_x::nurbs::Axis;
use witness_x::trim::UvCurve;

fn curve(y: [f64; 3]) -> UvCurve {
    UvCurve::new(
        Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, y[0]], [0.5, y[1]], [1.0, y[2]]],
        vec![1.0, 0.5, 1.0],
    )
    .unwrap()
}

fn main() {
    let a = curve([0.71875, 0.4375, 0.96875]);
    let arc = curve([0.59375, 0.1875, 0.59375]);
    let mut graph_times = Vec::new();
    let mut edge_times = Vec::new();
    let mut graph_width = 0.0_f64;
    let mut edge_width = 0.0_f64;
    for trial in 0..13 {
        let start = Instant::now();
        for i in 0..64 {
            let h = 0.46875 + i as f64 / 1024.0;
            let b = curve([0.125 + h, 0.25 + h, 0.375 + h]);
            let roots = a.isolate_matched_graph_crossings(&b).unwrap();
            assert_eq!(roots.len(), 2);
            let d = (1.0 - 4.0 * (0.59375 - h) / (1.0 - h)).sqrt();
            for (r, t) in roots.iter().zip([(1.0 - d) * 0.5, (1.0 + d) * 0.5]) {
                assert!(r[0] <= t && t <= r[1] && r[1] - r[0] <= 1e-10);
                graph_width = graph_width.max(r[1] - r[0]);
            }
        }
        let graph = start.elapsed().as_secs_f64() * 1000.0;
        let start = Instant::now();
        for i in 0..64 {
            let shift = i as f64 / 4096.0;
            let lo = 0.0625 + shift;
            let hi = 0.375 + shift;
            let hits = arc
                .isolate_bezier_segment_crossings([lo, 0.5], [hi, 0.5])
                .unwrap();
            assert_eq!(hits.len(), 1);
            let r = hits[0];
            assert!(r.curve_parameter[0] <= 0.25 && 0.25 <= r.curve_parameter[1]);
            let s = (5.0 / 26.0 - lo) / (hi - lo);
            assert!(r.segment_parameter[0] <= s && s <= r.segment_parameter[1]);
            let width = r.segment_parameter[1] - r.segment_parameter[0];
            assert!(width <= 1e-8);
            edge_width = edge_width.max(width);
        }
        let edge = start.elapsed().as_secs_f64() * 1000.0;
        if trial >= 3 {
            graph_times.push(graph);
            edge_times.push(edge);
        }
    }
    graph_times.sort_by(f64::total_cmp);
    edge_times.sort_by(f64::total_cmp);
    println!("fixture=WX-K100-INT-002 status=pass graph_pairs=64 graph_roots=128 edge_pairs=64 edge_hits=64 warmups=3 trials=10");
    println!("graph_max_bracket_width={graph_width:.12e} edge_max_segment_width={edge_width:.12e}");
    println!(
        "graph_median_ms={:.6} graph_p95_ms={:.6} edge_median_ms={:.6} edge_p95_ms={:.6} competitor_comparison=untested",
        (graph_times[4]+graph_times[5])*0.5, graph_times[9],
        (edge_times[4]+edge_times[5])*0.5, edge_times[9]
    );
}
