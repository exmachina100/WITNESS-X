//! PHOTON-002: restricted inverse optical recovery on a rational patch.
use std::hint::black_box;
use std::time::Instant;
use witness_x::nurbs::{Axis, Surface};
use witness_x::photon::{evaluate_reflection_sample, preview_interior_pole, OpticalTarget};

fn patch(crown: f64) -> Surface {
    let axis = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let poles = (0..9)
        .map(|i| {
            [
                100.0 * (i % 3) as f64,
                100.0 * (i / 3) as f64,
                if i == 4 { crown } else { 0.0 },
            ]
        })
        .collect();
    let weights = vec![1.0, 0.9, 1.0, 0.8, 0.75, 0.8, 1.0, 0.9, 1.0];
    Surface::new(axis.clone(), axis, poles, weights).unwrap()
}

fn main() {
    let baseline = patch(0.0);
    let desired = patch(30.0);
    let light = [50.0, 100.0, 400.0];
    let targets: Vec<_> = [[0.25, 0.5], [0.6, 0.3], [0.7, 0.7]]
        .into_iter()
        .map(|uv| {
            let s = evaluate_reflection_sample(&desired, uv, light, [50.0, 100.0, 500.0])
                .unwrap();
            let camera = std::array::from_fn(|k| s.point_mm[k] + 400.0 * s.reflected[k]);
            OpticalTarget::new(uv, light, camera, 1.0).unwrap()
        })
        .collect();
    let solve = || preview_interior_pole(black_box(&baseline), &targets, 4, 2, 50.0).unwrap();
    let result = solve();
    let reduction = 1.0 - result.after.rms_chord / result.before.rms_chord;
    let mut perimeter_mm = 0.0_f64;
    for i in 0..=20 {
        let t = i as f64 / 20.0;
        for [u, v] in [[0.0, t], [1.0, t], [t, 0.0], [t, 1.0]] {
            let a = baseline.jet_ordered(u, v, 0).unwrap()[0][0];
            let b = result.surface.jet_ordered(u, v, 0).unwrap()[0][0];
            let d = (a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2]);
            perimeter_mm = perimeter_mm.max(d);
        }
    }
    assert!(reduction >= 0.95);
    assert!(perimeter_mm <= 1e-8);
    assert!((result.displacement_mm - 30.0).abs() <= 1e-5);
    for _ in 0..3 {
        black_box(solve());
    }
    let mut ms = [0.0_f64; 10];
    for elapsed in &mut ms {
        let start = Instant::now();
        let trial = black_box(solve());
        *elapsed = start.elapsed().as_secs_f64() * 1000.0;
        assert_eq!(trial, result);
    }
    ms.sort_by(f64::total_cmp);
    println!("PHOTON-002 targets=3 trials=10 warmups=3");
    println!(
        "before_rms={:.12e} after_rms={:.12e} reduction_percent={:.9}",
        result.before.rms_chord,
        result.after.rms_chord,
        reduction * 100.0
    );
    println!(
        "displacement_mm={:.9} perimeter_error_mm={:.12e} accepted_steps={}",
        result.displacement_mm, perimeter_mm, result.accepted_steps
    );
    println!(
        "median_ms={:.6} p95_nearest_rank_ms={:.6}",
        (ms[4] + ms[5]) / 2.0,
        ms[9]
    );
}
