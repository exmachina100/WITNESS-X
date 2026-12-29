use std::time::Instant;
use witness_x::{
    intersection::{
        construct_paired_closed_pcurves, discover_surface_pair_seeds,
        partition_surface_pair_by_pcurves, trace_regular_closed_intersection, LoopTraceOptions,
        LoopTraceStatus, PcurveOptions, SeedSearchOptions,
    },
    nurbs::{Axis, Surface},
    trim::{TrimLocation, UvCurve},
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

fn source_gap(a: &Surface, b: &Surface, ca: &UvCurve, cb: &UvCurve, f: f64) -> f64 {
    let [x, y] = ca.axis().domain();
    let [u, v] = cb.axis().domain();
    let p = ca.jet(if f == 1. { y } else { x + (y - x) * f }).unwrap()[0];
    let q = cb.jet(if f == 1. { v } else { u + (v - u) * f }).unwrap()[0];
    let p = a.jet_ordered(p[0], p[1], 0).unwrap()[0][0];
    let q = b.jet_ordered(q[0], q[1], 0).unwrap()[0][0];
    p.into_iter()
        .zip(q)
        .map(|(x, y)| (x - y).powi(2))
        .sum::<f64>()
        .sqrt()
}

#[derive(Default)]
struct Evidence {
    loops: usize,
    segments: usize,
    stations: usize,
    bound: f64,
    gap: f64,
    regions: usize,
    classifications: usize,
}
fn trial() -> Evidence {
    let mut e = Evidence::default();
    for i in 0..40 {
        let radius = 0.35 + (i % 20) as f64 * 0.025;
        let (a, b) = bowl_plane(radius, i);
        let seeds = discover_surface_pair_seeds(&a, &b, SeedSearchOptions::default()).unwrap();
        let chosen = &seeds.seeds[i % seeds.seeds.len()];
        let s = chosen.sample;
        let trace = trace_regular_closed_intersection(
            &a,
            &b,
            [s.a_uv[0], s.a_uv[1], s.b_uv[0], s.b_uv[1]],
            chosen.gauge,
            LoopTraceOptions::default(),
        )
        .unwrap();
        assert_eq!(trace.status, LoopTraceStatus::Closed);
        let paired =
            construct_paired_closed_pcurves(&a, &b, &trace, PcurveOptions::default()).unwrap();
        assert!(paired.max_lift_gap_bound_mm <= 0.01);
        let partition = partition_surface_pair_by_pcurves(&a, &b, &paired, 0.01).unwrap();
        assert_eq!(partition.a.inside.surface(), &a);
        assert_eq!(partition.a.outside.surface(), &a);
        assert_eq!(partition.b.inside.surface(), &b);
        assert_eq!(partition.b.outside.surface(), &b);
        e.regions += 4;
        for x in -9..=9 {
            for y in -9..=9 {
                let x = x as f64 / 10.;
                let y = y as f64 / 10.;
                if (x.hypot(y) - radius).abs() < 1e-4 {
                    continue;
                }
                let inside = x.hypot(y) < radius;
                for (faces, p) in [
                    (&partition.a, [0.5 + 2.5 * x, 3. + 2. * y]),
                    (&partition.b, [1. + x, 1. + 2. * y]),
                ] {
                    let expected = if inside {
                        TrimLocation::Inside
                    } else {
                        TrimLocation::Outside
                    };
                    let opposite = if inside {
                        TrimLocation::Outside
                    } else {
                        TrimLocation::Inside
                    };
                    assert_eq!(faces.inside.classify(p).unwrap(), expected);
                    assert_eq!(faces.outside.classify(p).unwrap(), opposite);
                    e.classifications += 2;
                }
            }
        }
        let n = paired.segments.len();
        for (j, s) in paired.segments.iter().enumerate() {
            let next = &paired.segments[(j + 1) % n];
            assert_eq!(s.a.poles().last(), next.a.poles().first());
            assert_eq!(s.b.poles().last(), next.b.poles().first());
            for k in 0..=20 {
                let gap = source_gap(&a, &b, &s.a, &s.b, k as f64 / 20.);
                assert!(gap <= partition.evidence[j].lift_gap_bound_mm);
                let [lo, hi] = s.a.axis().domain();
                let f = k as f64 / 20.;
                let t = if k == 20 { hi } else { lo + (hi - lo) * f };
                assert_eq!(
                    partition.a.inside.boundary_jet(0, j, t).unwrap(),
                    partition.a.outside.boundary_jet(1, j, t).unwrap()
                );
                let [lo, hi] = s.b.axis().domain();
                let t = if k == 20 { hi } else { lo + (hi - lo) * f };
                assert_eq!(
                    partition.b.inside.boundary_jet(0, j, t).unwrap(),
                    partition.b.outside.boundary_jet(1, j, t).unwrap()
                );
                e.gap = e.gap.max(gap);
                e.stations += 1;
            }
        }
        e.loops += 1;
        e.segments += n;
        e.bound = partition
            .evidence
            .iter()
            .fold(e.bound, |m, p| m.max(p.lift_gap_bound_mm));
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
    println!("INT-PARTITION001 native_loops={} native_regions={} paired_bezier_spans={} independent_stations={} classification_checks={} warmups=3 trials=10",e.loops,e.regions,e.segments,e.stations,e.classifications);
    println!("max_lift_gap_bound_mm={:.12e} max_sample_gap_mm={:.12e} median_ms={:.6} p95_nearest_rank_ms={:.6}",e.bound,e.gap,(times[4]+times[5])*0.5,times[9]);
}
