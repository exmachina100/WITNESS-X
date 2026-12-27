//! WX-K100 INT-003: rational NURBS isoparametric curves against planes.
use std::time::Instant;
use witness_x::nurbs::{Axis, Surface};
use witness_x::refine::{insert_knot, Direction};

fn main() {
    let u = Axis::new(2, vec![2.0, 2.0, 2.0, 4.0, 4.0, 4.0]).unwrap();
    let v = Axis::new(1, vec![-3.0, -3.0, 5.0, 5.0]).unwrap();
    let mut poles = Vec::new();
    for z in [0.0, 200.0] {
        poles.extend([[100.0, 0.0, z], [100.0, 100.0, z], [0.0, 100.0, z]]);
    }
    let s = Surface::new(
        u,
        v,
        poles,
        [1.0, std::f64::consts::FRAC_1_SQRT_2, 1.0].repeat(2),
    )
    .unwrap();
    let refined = insert_knot(&s, Direction::U, 2.5).unwrap();
    let mut times = Vec::new();
    let mut max_residual = 0.0_f64;
    let mut max_width = 0.0_f64;
    for trial in 0..13 {
        let start = Instant::now();
        for i in 0..64 {
            let x = 10.0 + 70.0 * i as f64 / 63.0;
            let v = -3.0 + 8.0 * (i as f64 + 0.5) / 64.0;
            let hits = refined
                .isolate_iso_plane_crossings(
                    Direction::U,
                    v,
                    [x, 0.0, 0.0],
                    [1.0, 0.0, 0.0],
                )
                .unwrap();
            assert_eq!(hits.len(), 1);
            let [lo, hi] = hits[0];
            let p = s.jet((lo + hi) * 0.5, v).unwrap()[0][0];
            let expected_y = (10000.0 - x * x).sqrt();
            let expected_z = 25.0 * (v + 3.0);
            let residual = (p[0] - x).abs().max((p[1] - expected_y).abs()).max((p[2] - expected_z).abs());
            assert!(residual <= 1e-8 && hi - lo <= 2e-10);
            max_residual = max_residual.max(residual);
            max_width = max_width.max(hi - lo);
        }
        if trial >= 3 {
            times.push(start.elapsed().as_secs_f64() * 1000.0);
        }
    }
    times.sort_by(f64::total_cmp);
    println!("fixture=WX-K100-INT-003 status=pass planes_per_trial=64 hits_per_trial=64 warmups=3 trials=10");
    println!("max_residual_mm={max_residual:.12e} max_native_bracket_width={max_width:.12e}");
    println!(
        "median_ms={:.6} p95_ms={:.6} competitor_comparison=untested",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
}
