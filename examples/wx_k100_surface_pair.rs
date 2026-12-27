//! WX-K100 INT-005: continuous matched nonplanar surface intersections.
use std::time::Instant;
use witness_x::nurbs::{Axis, Surface};
use witness_x::refine::Direction;
use witness_x::section::MatchedSurfaceSection;

fn main() {
    let axis = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let a = Surface::new(
        axis.clone(),
        axis.clone(),
        vec![
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 10.0],
            [0.0, 10.0, 5.0],
            [10.0, 10.0, 20.0],
        ],
        vec![1.0; 4],
    )
    .unwrap();
    let b = Surface::new(
        axis.clone(),
        axis,
        vec![
            [0.0, 0.0, 8.0],
            [10.0, 0.0, 8.0],
            [0.0, 10.0, 10.0],
            [10.0, 10.0, 12.0],
        ],
        vec![1.0; 4],
    )
    .unwrap();
    let section = MatchedSurfaceSection::new(&a, &b, Direction::U).unwrap();
    let mut times = Vec::new();
    let mut position = 0.0_f64;
    let mut jet = 0.0_f64;
    let mut analytic = 0.0_f64;
    for trial in 0..13 {
        let start = Instant::now();
        for i in 0..=128 {
            let v = i as f64 / 128.0;
            let d = 10.0 + 3.0 * v;
            let u = (8.0 - 3.0 * v) / d;
            let expected = [u, -54.0 / d.powi(2), 324.0 / d.powi(3), -2916.0 / d.powi(4)];
            let j = section.jet(v).unwrap();
            for (k, e) in expected.into_iter().enumerate() {
                analytic = analytic.max((j.xyz[k][0] - 10.0 * e).abs());
            }
            analytic = analytic.max((j.xyz[0][2] - (8.0 + 2.0 * v + 2.0 * u * v)).abs());
            position = position.max(j.max_position_gap_mm);
            jet = jet.max(j.max_jet_gap);
            assert!(analytic <= 1e-8 && position <= 1e-8 && jet <= 1e-8);
        }
        if trial >= 3 {
            times.push(start.elapsed().as_secs_f64() * 1000.0);
        }
    }
    times.sort_by(f64::total_cmp);
    println!("fixture=WX-K100-INT-005 status=pass samples_per_trial=129 warmups=3 trials=10");
    println!("max_position_gap_mm={position:.12e} max_pair_jet_gap={jet:.12e} max_analytic_error={analytic:.12e}");
    println!(
        "median_ms={:.6} p95_ms={:.6} competitor_comparison=untested",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
}
