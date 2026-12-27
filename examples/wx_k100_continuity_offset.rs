//! WX-K100 CONT-001: requested-order local continuity and analytic offsets.
use std::time::Instant;
use witness_x::differential::{compare_ordered, offset_sample, NormalAlignment};
use witness_x::nurbs::{Axis, Surface};

fn main() {
    let u = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let v = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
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
    let mut times = Vec::new();
    let mut residual = 0.0_f64;
    for trial in 0..13 {
        let start = Instant::now();
        for i in 0..128 {
            let t = i as f64 / 127.0;
            let j = s.jet(t, 0.5).unwrap();
            for order in 0..=3 {
                let r = compare_ordered(&j, &j, NormalAlignment::Same, order).unwrap();
                assert_eq!(r.position_gap_mm, 0.0);
                assert_eq!(r.normal_angle_deg, (order >= 1).then_some(0.0));
                assert_eq!(r.shape_operator_gap, (order >= 2).then_some(0.0));
                assert_eq!(r.curvature_gradient_gap, (order >= 3).then_some(0.0));
            }
            for d in [-20.0, 25.0] {
                let o = offset_sample(&j, d).unwrap();
                let radius = 100.0 + d;
                let e = (o.point[0].hypot(o.point[1]) - radius).abs();
                residual = residual.max(e);
                assert!(e <= 1e-8);
                assert!((o.principal[0] + 1.0 / radius).abs() <= 1e-12);
                assert!(o.principal[1].abs() <= 1e-12);
                assert!((o.point[2] - 100.0).abs() <= 1e-8);
            }
        }
        if trial >= 3 {
            times.push(start.elapsed().as_secs_f64() * 1000.0);
        }
    }
    times.sort_by(f64::total_cmp);
    println!("fixture=WX-K100-CONT-001 status=pass samples=128 continuity_checks=512 offset_samples=256 warmups=3 trials=10");
    println!("max_radial_residual_mm={residual:.12e}");
    println!(
        "median_ms={:.6} p95_ms={:.6} competitor_comparison=untested",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
}
