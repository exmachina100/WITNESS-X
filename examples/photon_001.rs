//! PHOTON-001: release-mode synthetic optical reference and throughput.
use std::hint::black_box;
use std::time::Instant;
use witness_x::nurbs::{Axis, Surface};
use witness_x::photon::sample_reflection_grid;

fn main() {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let surface = Surface::new(
        Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![
            [100.0, 0.0, 0.0],
            [100.0, 100.0, 0.0],
            [0.0, 100.0, 0.0],
            [100.0, 0.0, 250.0],
            [100.0, 100.0, 250.0],
            [0.0, 100.0, 250.0],
        ],
        vec![1.0, w, 1.0, 1.0, w, 1.0],
    )
    .unwrap();
    let sample = || {
        sample_reflection_grid(
            black_box(&surface),
            [350.0, 150.0, 500.0],
            [400.0, 400.0, 300.0],
            [65, 33],
        )
        .unwrap()
    };
    let reference = sample();
    let mut max_radius = 0.0_f64;
    let mut max_normal = 0.0_f64;
    let mut max_reflection = 0.0_f64;
    for p in &reference {
        let [x, y, _] = p.point_mm;
        let radial = [x / 100.0, y / 100.0, 0.0];
        let projection = p.incident[0] * radial[0] + p.incident[1] * radial[1];
        let expected = [
            p.incident[0] - 2.0 * projection * radial[0],
            p.incident[1] - 2.0 * projection * radial[1],
            p.incident[2],
        ];
        max_radius = max_radius.max((x.hypot(y) - 100.0).abs());
        max_normal = max_normal.max(distance(p.normal, radial));
        max_reflection = max_reflection.max(distance(p.reflected, expected));
    }
    assert!(max_radius <= 1e-10 && max_normal <= 1e-12 && max_reflection <= 1e-12);
    for _ in 0..3 {
        black_box(sample());
    }
    let mut ms = [0.0_f64; 10];
    for elapsed in &mut ms {
        let start = Instant::now();
        let result = black_box(sample());
        *elapsed = start.elapsed().as_secs_f64() * 1000.0;
        assert_eq!(result, reference);
    }
    ms.sort_by(f64::total_cmp);
    println!("PHOTON-001 samples={} trials=10 warmups=3", reference.len());
    println!("radius_error_mm={max_radius:.12e}");
    println!("normal_error={max_normal:.12e} reflection_error={max_reflection:.12e}");
    println!(
        "median_ms={:.6} p95_nearest_rank_ms={:.6}",
        (ms[4] + ms[5]) / 2.0,
        ms[9]
    );
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2])
}
