use std::time::Instant;
use witness_x::{
    intersection::{
        construct_paired_closed_pcurves, discover_surface_pair_seeds,
        partition_surface_pair_by_pcurves, trace_regular_closed_intersection, LoopTraceOptions,
        LoopTraceStatus, PcurveOptions, SeedSearchOptions,
    },
    nurbs::{Axis, Surface},
    sewing::{sew_closed_native_trim_shell, NativeSewArc, NativeSewFace},
    trim::UvCurve,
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
    faces: usize,
    vertices: usize,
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
        let n = paired.segments.len();
        let p = partition_surface_pair_by_pcurves(&a, &b, &paired, 0.01).unwrap();
        let arcs = (0..n)
            .map(|i| NativeSewArc {
                edge_id: i as u64 + 1,
                vertices: [i as u64 + 1, ((i + 1) % n) as u64 + 1],
            })
            .collect::<Vec<_>>();
        let faces = vec![
            NativeSewFace {
                id: 1,
                region: p.a.inside,
                reversed: false,
                arcs: arcs.clone(),
            },
            NativeSewFace {
                id: 2,
                region: p.b.inside,
                reversed: true,
                arcs,
            },
        ];
        let shell = sew_closed_native_trim_shell(&faces, 0.00001).unwrap();
        assert_eq!(shell.faces(), faces);
        assert_eq!(shell.euler_characteristic(), 2);
        assert_eq!(shell.genus(), 0);
        assert!(!shell.enclosure_verified());
        assert_eq!(shell.edges().len(), n);
        assert_eq!(shell.vertex_count(), n);
        e.faces += shell.faces().len();
        e.vertices += shell.vertex_count();
        for (j, s) in paired.segments.iter().enumerate() {
            let next = &paired.segments[(j + 1) % n];
            assert_eq!(s.a.poles().last(), next.a.poles().first());
            assert_eq!(s.b.poles().last(), next.b.poles().first());
            for k in 0..=20 {
                let gap = source_gap(&a, &b, &s.a, &s.b, k as f64 / 20.);
                let edge = &shell.edges()[j];
                assert_eq!(edge.id, j as u64 + 1);
                assert_eq!(
                    edge.uses[0].vertices,
                    [edge.uses[1].vertices[1], edge.uses[1].vertices[0]]
                );
                assert!(gap <= edge.evidence.lift_gap_bound_mm);
                e.bound = e.bound.max(edge.evidence.lift_gap_bound_mm);
                e.gap = e.gap.max(gap);
                e.stations += 1;
            }
        }
        e.loops += 1;
        e.segments += n;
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
    println!("INT-SEW001 closed_topological_shells={} native_faces={} vertices={} shared_edges={} independent_stations={} warmups=3 trials=10",e.loops,e.faces,e.vertices,e.segments,e.stations);
    println!("max_lift_gap_bound_mm={:.12e} max_sample_gap_mm={:.12e} median_ms={:.6} p95_nearest_rank_ms={:.6}",e.bound,e.gap,(times[4]+times[5])*0.5,times[9]);
}
