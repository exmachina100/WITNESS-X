#[path = "../tests/support/graph_lens_step.rs"]
mod fixture;
use fixture::{curved_lens, layers};
use std::time::Instant;
use witness_x::{
    graph_lens::{graph_lens_boolean, GraphLensBooleanOp},
    step::{export_graph_lens, StepFile},
};
#[derive(Default)]
struct Evidence {
    pairs: usize,
    operations: usize,
    components: usize,
    stations: usize,
    max_surface_gap: f64,
    max_pcurve_bound: f64,
    max_step_bytes: usize,
}
fn trial() -> Evidence {
    let mut e = Evidence::default();
    for i in 0..40 {
        let (la, lb) = layers(i);
        let a = curved_lens(i, la);
        let b = curved_lens(i, lb);
        for op in [
            GraphLensBooleanOp::Union,
            GraphLensBooleanOp::Intersection,
            GraphLensBooleanOp::Difference,
        ] {
            let result = graph_lens_boolean(&a, &b, op, 0.001).unwrap();
            e.operations += 1;
            for component in result.components {
                let source = &component.solid;
                let out = export_graph_lens(source).unwrap();
                let parsed = StepFile::parse(&out.text).unwrap();
                let round = parsed
                    .graph_lens_solid(out.solid_id, source.projection_axes())
                    .unwrap();
                assert_eq!(round.volume_bounds_mm3(), source.volume_bounds_mm3());
                assert_eq!(
                    (
                        round.shell().faces().len(),
                        round.shell().edges().len(),
                        round.shell().vertex_count()
                    ),
                    (2, 4, 4)
                );
                assert_eq!(parsed.length_scale_mm().unwrap(), 1.);
                for f in source.shell().faces() {
                    let s = f.region.surface();
                    let target = round
                        .shell()
                        .faces()
                        .iter()
                        .find(|q| q.id == out.faces[&f.id])
                        .unwrap()
                        .region
                        .surface();
                    assert_eq!(s, target);
                    for j in 0..=8 {
                        for i in 0..=8 {
                            let [u0, u1] = s.axes().0.domain();
                            let [v0, v1] = s.axes().1.domain();
                            let u = if i == 8 {
                                u1
                            } else {
                                u0 + (u1 - u0) * i as f64 / 8.
                            };
                            let v = if j == 8 {
                                v1
                            } else {
                                v0 + (v1 - v0) * j as f64 / 8.
                            };
                            let a = s.jet_ordered(u, v, 0).unwrap()[0][0];
                            let b = target.jet_ordered(u, v, 0).unwrap()[0][0];
                            e.max_surface_gap = e
                                .max_surface_gap
                                .max((a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2]));
                            e.stations += 1;
                        }
                    }
                    for a in &f.arcs {
                        let pc = parsed
                            .nurbs_pcurve(out.pcurves[&(f.id, a.edge_id)], out.edges[&a.edge_id])
                            .unwrap();
                        e.max_pcurve_bound = e.max_pcurve_bound.max(pc.position_bound_mm());
                    }
                }
                e.max_step_bytes = e.max_step_bytes.max(out.text.len());
                e.components += 1;
            }
        }
        e.pairs += 1;
    }
    assert!(e.max_surface_gap <= 0.001 && e.max_pcurve_bound <= 0.001);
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
    println!("STEP-LENS001 native_pairs={} operations={} independently_read_bodies={} sampled_surface_stations={} max_surface_gap_mm={:.12e} max_pcurve_bound_mm={:.12e} max_step_bytes={} warmups=3 trials=10 median_ms={:.6} p95_nearest_rank_ms={:.6} external_cad_roundtrip=untested",e.pairs,e.operations,e.components,e.stations,e.max_surface_gap,e.max_pcurve_bound,e.max_step_bytes,(times[4]+times[5])*0.5,times[9]);
}
