use std::time::Instant;
use witness_x::{
    intersection::{discover_surface_pair_seeds, SeedSearchOptions, SeedSearchStatus},
    nurbs::{Axis, Surface},
};

fn bowl_plane(r: f64, variant: usize) -> (Surface, Surface) {
    let u = Axis::new(2, vec![-2., -2., -2., 3., 3., 3.]).unwrap();
    let v = Axis::new(2, vec![1., 1., 1., 5., 5., 5.]).unwrap();
    let pu = Axis::new(1, vec![0., 0., 2., 2.]).unwrap();
    let pv = Axis::new(1, vec![-1., -1., 3., 3.]).unwrap();
    let q = [1., -1., 1.];
    let shift = [variant as f64 * 0.01, -(variant as f64) * 0.02, 0.3];
    let tf = |p: [f64; 3]| {
        let b = match variant % 3 {
            0 => p,
            1 => [p[2], p[0], p[1]],
            _ => [p[1], p[2], p[0]],
        };
        std::array::from_fn(|k| b[k] + shift[k])
    };
    let a = Surface::new(
        u,
        v,
        (0..3)
            .flat_map(|j| (0..3).map(move |i| tf([i as f64 - 1., j as f64 - 1., q[i] + q[j]])))
            .collect(),
        vec![1.; 9],
    )
    .unwrap();
    let b = Surface::new(
        pu,
        pv,
        [
            [-1., -1., r * r],
            [1., -1., r * r],
            [-1., 1., r * r],
            [1., 1., r * r],
        ]
        .map(tf)
        .to_vec(),
        vec![1.; 4],
    )
    .unwrap();
    (a, b)
}

#[derive(Default)]
struct Evidence {
    seeds: usize,
    leaves: usize,
    unresolved: usize,
    corrections: usize,
    max_gap: f64,
    angle: f64,
}
fn trial() -> Evidence {
    let mut e = Evidence {
        angle: 90.,
        ..Evidence::default()
    };
    for i in 0..40 {
        let radius = 0.35 + (i % 20) as f64 * 0.025;
        let (a, b) = bowl_plane(radius, i);
        let r = discover_surface_pair_seeds(&a, &b, SeedSearchOptions::default()).unwrap();
        assert_eq!(r.status, SeedSearchStatus::SeedsFound);
        let mut signs = [false; 4];
        for seed in &r.seeds {
            let s = seed.sample;
            let x = (s.a_uv[0] + 2.) / 5. * 2. - 1.;
            let y = (s.a_uv[1] - 1.) / 4. * 2. - 1.;
            signs[usize::from(x >= 0.) + 2 * usize::from(y >= 0.)] = true;
            assert!((x * x + y * y - radius * radius).abs() < 1e-8);
            let p = a.jet_ordered(s.a_uv[0], s.a_uv[1], 0).unwrap()[0][0];
            let q = b.jet_ordered(s.b_uv[0], s.b_uv[1], 0).unwrap()[0][0];
            let gap = p
                .into_iter()
                .zip(q)
                .map(|(x, y)| (x - y).powi(2))
                .sum::<f64>()
                .sqrt();
            assert!(gap <= 1e-8);
            e.max_gap = e.max_gap.max(gap);
            e.angle = e.angle.min(seed.crossing_angle_deg);
        }
        assert!(signs.into_iter().all(|x| x));
        e.seeds += r.seeds.len();
        e.leaves += r.candidate_leaves;
        e.unresolved += r.unresolved_leaves;
        e.corrections += r.correction_attempts;
    }
    e
}
fn main() {
    for _ in 0..3 {
        trial();
    }
    let mut times = Vec::new();
    let mut e = Evidence::default();
    for _ in 0..10 {
        let t = Instant::now();
        e = trial();
        times.push(t.elapsed().as_secs_f64() * 1000.);
    }
    times.sort_by(f64::total_cmp);
    println!("INT-SEED001 native_pairs=40 regular_seeds={} candidate_leaves={} unresolved_leaves={} corrections={} warmups=3 trials=10",e.seeds,e.leaves,e.unresolved,e.corrections);
    println!("max_gap_mm={:.12e} min_crossing_angle_deg={:.12e} median_ms={:.6} p95_nearest_rank_ms={:.6}",e.max_gap,e.angle,(times[4]+times[5])*0.5,times[9]);
}
