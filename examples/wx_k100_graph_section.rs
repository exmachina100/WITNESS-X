//! WX-K100 INT-006: nonlinear rational world graph sections.
use std::time::Instant;
use witness_x::correspondence::GraphIntersection;
use witness_x::nurbs::{Axis, Surface};
use witness_x::refine::Direction;

fn main() {
    let a = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let mut pa = Vec::new();
    let mut pb = Vec::new();
    for y in [0.0, 10.0] {
        for x in [0.0, 10.0] {
            pa.push([x, y, x + 0.1 * y + 0.05 * x * y]);
            pb.push([x, y, 4.0 + 0.2 * y]);
        }
    }
    let a_s = Surface::new(a.clone(), a.clone(), pa, vec![1.0; 4]).unwrap();
    let b_s = Surface::new(a.clone(), a, pb, vec![0.5, 1.0, 0.5, 1.0]).unwrap();
    let section = GraphIntersection::new(&a_s, &b_s, Direction::U).unwrap();
    let mut times = Vec::new();
    let mut analytic = 0.0_f64;
    let mut gap = 0.0_f64;
    for trial in 0..13 {
        let start = Instant::now();
        for i in 0..=16 {
            let y = 10.0 * i as f64 / 16.0;
            let d = 1.0 + 0.05 * y;
            let expected = [
                [(4.0 + 0.1 * y) / d, y, 4.0 + 0.2 * y],
                [-0.1 / d.powi(2), 1.0, 0.2],
                [0.01 / d.powi(3), 0.0, 0.0],
                [-0.0015 / d.powi(4), 0.0, 0.0],
            ];
            let j = section.jet(y, 3).unwrap();
            for (p, q) in j.xyz.iter().zip(expected) {
                for (&x, y) in p.iter().zip(q) {
                    analytic = analytic.max((x - y).abs());
                }
            }
            gap = gap.max(j.max_jet_gap);
            assert!(analytic <= 1e-8 && gap <= 1e-8);
        }
        if trial >= 3 {
            times.push(start.elapsed().as_secs_f64() * 1000.0);
        }
    }
    times.sort_by(f64::total_cmp);
    println!("fixture=WX-K100-INT-006 status=pass samples=17 order=3 warmups=3 trials=10");
    println!("max_analytic_jet_error={analytic:.12e} max_pair_jet_gap={gap:.12e}");
    println!(
        "median_ms={:.6} p95_ms={:.6} competitor_comparison=untested",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
}
