use std::time::Instant;
use witness_x::{
    intersection::{trace_surface_pair, TraceAxis, TraceOptions, TraceStatus},
    nurbs::{Axis, Surface},
    refine::{reparameterize, UvAffineMap},
};

fn surfaces(i: usize) -> (Surface, Surface, [f64; 4], [f64; 2]) {
    let u = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let v = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    let l = 8. + i as f64 * 0.2;
    let y = 2. + (i % 7) as f64 * 0.4;
    let height = 1. + i as f64 * 0.06;
    let rotate = |p: [f64; 3]| {
        let mut q = match i % 3 {
            0 => p,
            1 => [p[2], p[0], p[1]],
            _ => [p[1], p[2], p[0]],
        };
        q[0] += i as f64 * 0.3;
        q[1] -= i as f64 * 0.2;
        q
    };
    let a = Surface::new(
        u,
        v.clone(),
        [0., 10.]
            .into_iter()
            .flat_map(|b| [[0., b, 0.], [l * 0.5, b, height], [l, b, 0.]].map(rotate))
            .collect(),
        vec![
            1.,
            0.7 + (i % 4) as f64 * 0.08,
            1.,
            1.,
            0.7 + (i % 4) as f64 * 0.08,
            1.,
        ],
    )
    .unwrap();
    let b = Surface::new(
        v.clone(),
        v,
        [[0., y, -2.], [l, y, -2.], [0., y, 5.], [l, y, 5.]]
            .map(rotate)
            .to_vec(),
        vec![1.; 4],
    )
    .unwrap();
    let swapped = i % 2 == 1;
    let rev = [i % 4 >= 2, i % 5 == 0];
    let map = UvAffineMap::new([[0., 1.]; 2], [[2., 7.], [-4., 3.]], swapped, rev).unwrap();
    let b = reparameterize(&b, &map).unwrap();
    let p = a.jet_ordered(0.1, y / 10., 0).unwrap()[0][0];
    // Native B guess intentionally approximate; corrector must recover exact crossing.
    let seed = [0.1, y / 10. + 0.025, 4.5, -0.5];
    let expected = [y / 10., p[0]];
    (a, b, seed, expected)
}

fn trial() -> (usize, f64, f64) {
    let mut stations = 0;
    let mut gap = 0.0_f64;
    let mut determinant = 1.0_f64;
    for i in 0..40 {
        let (a, b, mut seed, expected) = surfaces(i);
        let u = 0.1;
        let h = 1. + i as f64 * 0.06;
        let w = 0.7 + (i % 4) as f64 * 0.08;
        let den = (1.0 - u) * (1.0 - u) + 2.0 * w * u * (1.0 - u) + u * u;
        let native = [
            (w * u * (1.0 - u) + u * u) / den,
            (2.0 * w * u * (1.0 - u) * h / den + 2.) / 7.,
        ];
        let swapped = i % 2 == 1;
        let rev = [i % 4 >= 2, i % 5 == 0];
        for k in 0..2 {
            let j = if swapped { 1 - k } else { k };
            let f = if rev[k] { 1. - native[j] } else { native[j] };
            let r = [[2., 7.], [-4., 3.]][k];
            seed[k + 2] = r[0] + (r[1] - r[0]) * f;
        }
        let result =
            trace_surface_pair(&a, &b, seed, TraceAxis::AU, 0.9, TraceOptions::default()).unwrap();
        assert_eq!(result.status, TraceStatus::ReachedTarget);
        for s in result.samples {
            let p = a.jet_ordered(s.a_uv[0], s.a_uv[1], 0).unwrap()[0][0];
            let q = b.jet_ordered(s.b_uv[0], s.b_uv[1], 0).unwrap()[0][0];
            let residual = p
                .into_iter()
                .zip(q)
                .map(|(x, y)| (x - y).powi(2))
                .sum::<f64>()
                .sqrt();
            assert!(residual <= 1e-8);
            assert!((s.a_uv[1] - expected[0]).abs() < 1e-8);
            gap = gap.max(residual);
            determinant = determinant.min(s.gauge_determinant);
            stations += 1;
        }
    }
    (stations, gap, determinant)
}
fn main() {
    for _ in 0..3 {
        trial();
    }
    let mut times = Vec::new();
    let mut max_gap = 0.0_f64;
    let mut min_det = 1.0_f64;
    let mut n = 0;
    for _ in 0..10 {
        let t = Instant::now();
        let (stations, gap, det) = trial();
        n = stations;
        max_gap = max_gap.max(gap);
        min_det = min_det.min(det);
        times.push(t.elapsed().as_secs_f64() * 1000.);
    }
    times.sort_by(f64::total_cmp);
    println!("INT-TRACE001 native_surface_pairs=40 paired_uv_stations={n} warmups=3 trials=10");
    println!("max_gap_mm={max_gap:.12e} min_normalized_gauge_determinant={min_det:.12e} median_ms={:.6} p95_nearest_rank_ms={:.6}",(times[4]+times[5])*0.5,times[9]);
}
