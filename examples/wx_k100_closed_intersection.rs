use std::time::Instant;
use witness_x::{
    intersection::{
        discover_surface_pair_seeds, trace_regular_closed_intersection, LoopTraceOptions,
        LoopTraceStatus, SeedSearchOptions,
    },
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

fn polar(uv: [f64; 2]) -> [f64; 2] {
    [(uv[0] + 2.) / 5. * 2. - 1., (uv[1] - 1.) / 4. * 2. - 1.]
}
fn winding(samples: &[witness_x::intersection::LoopTraceSample]) -> f64 {
    samples
        .windows(2)
        .map(|w| {
            let a = polar(w[0].sample.a_uv);
            let b = polar(w[1].sample.a_uv);
            (a[0] * b[1] - a[1] * b[0]).atan2(a[0] * b[0] + a[1] * b[1])
        })
        .sum()
}

#[derive(Default)]
struct Evidence {
    loops: usize,
    samples: usize,
    max_gap: f64,
    max_world_closure: f64,
    max_uv_closure: f64,
    min_alignment: f64,
}
fn trial() -> Evidence {
    let mut e = Evidence {
        min_alignment: 1.,
        ..Evidence::default()
    };
    for i in 0..40 {
        let radius = 0.35 + (i % 20) as f64 * 0.025;
        let (a, b) = bowl_plane(radius, i);
        let seeds = discover_surface_pair_seeds(&a, &b, SeedSearchOptions::default()).unwrap();
        let chosen = &seeds.seeds[i % seeds.seeds.len()];
        let s = chosen.sample;
        let p = [s.a_uv[0], s.a_uv[1], s.b_uv[0], s.b_uv[1]];
        let r =
            trace_regular_closed_intersection(&a, &b, p, chosen.gauge, LoopTraceOptions::default())
                .unwrap();
        assert_eq!(r.status, LoopTraceStatus::Closed);
        assert!((winding(&r.samples).abs() - 2. * std::f64::consts::PI).abs() < 0.01);
        e.max_world_closure = e.max_world_closure.max(r.closure_world_gap_mm.unwrap());
        e.max_uv_closure = e.max_uv_closure.max(r.closure_normalized_gap.unwrap());
        e.min_alignment = e.min_alignment.min(r.closure_tangent_alignment.unwrap());
        assert!(e.max_world_closure <= 1e-8 && e.max_uv_closure <= 1e-7);
        for sample in r.samples {
            let s = sample.sample;
            let [x, y] = polar(s.a_uv);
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
            e.samples += 1;
        }
        e.loops += 1;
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
    println!(
        "INT-LOOP001 native_closed_loops={} paired_uv_stations={} warmups=3 trials=10",
        e.loops, e.samples
    );
    println!("max_gap_mm={:.12e} max_world_closure_mm={:.12e} max_normalized_uv_closure={:.12e} min_tangent_alignment={:.12e} median_ms={:.6} p95_nearest_rank_ms={:.6}",e.max_gap,e.max_world_closure,e.max_uv_closure,e.min_alignment,(times[4]+times[5])*0.5,times[9]);
}
