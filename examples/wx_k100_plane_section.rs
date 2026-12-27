//! WX-K100 INT-004: continuous implicit plane section and derivative accuracy.
use std::time::Instant;
use witness_x::nurbs::{Axis, Surface};
use witness_x::refine::Direction;
use witness_x::section::PlaneSection;

fn main() {
    let a = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let surface = Surface::new(
        a.clone(),
        a,
        vec![
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 10.0],
            [0.0, 10.0, 5.0],
            [10.0, 10.0, 20.0],
        ],
        vec![1.0; 4],
    )
    .unwrap();
    let section = PlaneSection::new(
        &surface,
        Direction::U,
        [0.0, 0.0, 8.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, 1.0],
    )
    .unwrap();
    let mut times = Vec::new();
    let mut residual = 0.0_f64;
    let mut errors = [0.0_f64; 4];
    for trial in 0..13 {
        let start = Instant::now();
        for i in 0..=128 {
            let v = i as f64 / 128.0;
            let d = 10.0 + 5.0 * v;
            let expected = [
                10.0 * (8.0 - 5.0 * v) / d,
                -900.0 / d.powi(2),
                9000.0 / d.powi(3),
                -135000.0 / d.powi(4),
            ];
            let j = section.jet(v).unwrap();
            for (k, x) in expected.into_iter().enumerate() {
                let y = if k == 0 {
                    10.0 * v
                } else if k == 1 {
                    10.0
                } else {
                    0.0
                };
                let z = if k == 0 { 8.0 } else { 0.0 };
                let e = (j.xyz[k][0] - x)
                    .abs()
                    .max((j.xyz[k][1] - y).abs())
                    .max((j.xyz[k][2] - z).abs());
                assert!(e <= 1e-8);
                errors[k] = errors[k].max(e);
            }
            residual = residual.max(j.plane_residual_mm);
        }
        if trial >= 3 {
            times.push(start.elapsed().as_secs_f64() * 1000.0);
        }
    }
    times.sort_by(f64::total_cmp);
    println!("fixture=WX-K100-INT-004 status=pass samples_per_trial=129 warmups=3 trials=10");
    println!("max_plane_residual_mm={residual:.12e} max_xyz_jet_errors={errors:?}");
    println!(
        "median_ms={:.6} p95_ms={:.6} competitor_comparison=untested",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
}
