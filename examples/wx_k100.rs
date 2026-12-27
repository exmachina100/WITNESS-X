//! WX-K100 starter fixture: exact rational quarter-cylinder.
//! Public synthetic geometry, mm; no competitor scores.
use std::time::Instant;
use witness_x::differential::analyze;
use witness_x::nurbs::{Axis, Surface};

const RADIUS: f64 = 100.0;
const LENGTH: f64 = 200.0;
const SAMPLES: usize = 1024;
const TRIALS: usize = 10;

fn fixture() -> Surface {
    let u = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let v = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let mut poles = Vec::new();
    for z in [0.0, LENGTH] {
        poles.extend([[RADIUS, 0.0, z], [RADIUS, RADIUS, z], [0.0, RADIUS, z]]);
    }
    let weights = [1.0, std::f64::consts::FRAC_1_SQRT_2, 1.0].repeat(2);
    Surface::new(u, v, poles, weights).unwrap()
}

fn main() {
    let s = fixture();
    let mut times = Vec::new();
    let mut radial = 0.0_f64;
    let mut axial = 0.0_f64;
    let mut tangent = 0.0_f64;
    let mut curvature = 0.0_f64;
    for trial in 0..TRIALS + 3 {
        let start = Instant::now();
        for i in 0..SAMPLES {
            let u = (i % 32) as f64 / 31.0;
            let v = (i / 32) as f64 / 31.0;
            let j = s.jet(u, v).unwrap();
            let p = j[0][0];
            radial = radial.max((p[0].hypot(p[1]) - RADIUS).abs());
            axial = axial.max((p[2] - LENGTH * v).abs());
            tangent = tangent.max((p[0] * j[1][0][0] + p[1] * j[1][0][1]).abs());
            let d = analyze(&j).unwrap();
            let expected = 1.0 / RADIUS;
            let k = d.principal;
            curvature = curvature.max(k[0].abs().min(k[1].abs()));
            curvature = curvature.max((k[0].abs().max(k[1].abs()) - expected).abs());
            std::hint::black_box(d);
        }
        if trial >= 3 {
            times.push(start.elapsed().as_secs_f64() * 1000.0);
        }
    }
    assert!(radial <= 1e-8 && axial <= 1e-8);
    assert!(tangent <= 1e-8 && curvature <= 1e-8);
    times.sort_by(f64::total_cmp);
    let median = (times[4] + times[5]) * 0.5;
    println!("fixture=WX-K100-ACC-001 radius_mm={RADIUS} length_mm={LENGTH}");
    println!("kernel=WITNESS-X status=pass samples_per_trial={SAMPLES} warmups=3 trials={TRIALS}");
    println!("radial_mm={radial:.12e} axial_mm={axial:.12e} tangency_mm2={tangent:.12e} curvature_inv_mm={curvature:.12e}");
    println!(
        "median_ms={median:.6} p95_ms={:.6} min_ms={:.6} max_ms={:.6}",
        times[9], times[0], times[9]
    );
    println!(
        "timed_operation=jet_plus_differential_plus_validation competitor_comparison=untested"
    );
}
