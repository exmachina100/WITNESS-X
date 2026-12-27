//! WX-K100 INT-001: analytic rational quadratic versus a family of UV lines.
use std::time::Instant;
use witness_x::nurbs::Axis;
use witness_x::trim::UvCurve;

fn main() {
    let curve = UvCurve::new(
        Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 0.59375], [0.5, 0.1875], [1.0, 0.59375]],
        vec![1.0, 0.5, 1.0],
    )
    .unwrap();
    let mut times = Vec::new();
    let mut max_width = 0.0_f64;
    let mut max_error = 0.0_f64;
    for trial in 0..13 {
        let start = Instant::now();
        for i in 0..64 {
            let h = 0.475 + 0.09 * i as f64 / 63.0;
            let roots = curve
                .isolate_bezier_line_crossings([0.0, h], [1.0, h])
                .unwrap();
            assert_eq!(roots.len(), 2);
            let d = (1.0 - 4.0 * (0.59375 - h) / (1.0 - h)).sqrt();
            for (r, t) in roots.iter().zip([(1.0 - d) * 0.5, (1.0 + d) * 0.5]) {
                assert!(r[0] <= t && t <= r[1]);
                let width = r[1] - r[0];
                assert!(width <= 1e-10);
                max_width = max_width.max(width);
                max_error = max_error.max(((r[0] + r[1]) * 0.5 - t).abs());
            }
        }
        if trial >= 3 {
            times.push(start.elapsed().as_secs_f64() * 1000.0);
        }
    }
    times.sort_by(f64::total_cmp);
    println!("fixture=WX-K100-INT-001 status=pass lines_per_trial=64 roots_per_trial=128 warmups=3 trials=10");
    println!("max_bracket_width={max_width:.12e} max_midpoint_error={max_error:.12e}");
    println!(
        "median_ms={:.6} p95_ms={:.6} competitor_comparison=untested",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
}
