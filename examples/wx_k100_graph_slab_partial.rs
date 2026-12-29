#[path = "../tests/support/slab_partial.rs"]
mod fixture;
use fixture::{at_world, fixture, reference, surface};
use std::time::Instant;
use witness_x::graph_lens::{
    graph_slab_partial_boolean, GraphLensBooleanOp, GraphLensPointLocation,
};
#[derive(Default)]
struct Evidence {
    pairs: usize,
    ops: usize,
    cells: usize,
    faces: usize,
    edges: usize,
    vertices: usize,
    empty: usize,
    contact: usize,
    stations: usize,
    inside: usize,
    max_fidelity: f64,
    max_sample: f64,
    max_volume_error: f64,
    max_relative_volume_error: f64,
}
fn trial() -> Evidence {
    use GraphLensBooleanOp::*;
    let mut e = Evidence::default();
    for case in 0..40 {
        let (a, b, ar, br) = fixture(case);
        e.pairs += 1;
        for op in [Intersection, Union, Difference] {
            let r = graph_slab_partial_boolean(&a, &b, op, 0.001).unwrap();
            e.ops += 1;
            e.contact += usize::from(r.boundary_contact_possible);
            let expected = reference(&a, &b, ar, br, op);
            let [lo, hi] = r.volume_bounds_mm3;
            let err = (lo + (hi - lo) * 0.5 - expected).abs();
            e.max_volume_error = e.max_volume_error.max(err);
            e.max_relative_volume_error = e.max_relative_volume_error.max(err / expected.max(1.));
            assert!(err < 1e-7 * expected.max(1.));
            if expected == 0. {
                assert!(r.components.is_empty());
                e.empty += 1;
                assert_eq!([lo, hi], [0., 0.]);
            }
            for c in r.components {
                assert!(c.solid.enclosure_verified());
                let shell = c.solid.shell();
                assert_eq!(
                    (
                        shell.faces().len(),
                        shell.edges().len(),
                        shell.vertex_count()
                    ),
                    (6, 12, 8)
                );
                e.max_fidelity = e.max_fidelity.max(c.max_source_fidelity_bound_mm);
                let rect = c.footprint;
                let axes = c.solid.projection_axes();
                for (p, id) in [
                    (c.lower, c.solid.lower_face_id()),
                    (c.upper, c.solid.upper_face_id()),
                ] {
                    let original = if p.operand == 0 { &a } else { &b };
                    let s = surface(&c.solid, id);
                    let [u0, u1] = s.axes().0.domain();
                    let [v0, v1] = s.axes().1.domain();
                    for j in 0..=4 {
                        for i in 0..=4 {
                            let u = if i == 4 {
                                u1
                            } else {
                                u0 + (u1 - u0) * i as f64 / 4.
                            };
                            let v = if j == 4 {
                                v1
                            } else {
                                v0 + (v1 - v0) * j as f64 / 4.
                            };
                            let p0 = s.jet_ordered(u, v, 0).unwrap()[0][0];
                            let xy = [
                                p0[axes[0]].clamp(rect[0][0], rect[0][1]),
                                p0[axes[1]].clamp(rect[1][0], rect[1][1]),
                            ];
                            let q = at_world(original, p.face_id, xy);
                            e.max_sample = e
                                .max_sample
                                .max((p0[0] - q[0]).hypot(p0[1] - q[1]).hypot(p0[2] - q[2]));
                            e.stations += 1;
                        }
                    }
                }
                let xy = [
                    (rect[0][0] + rect[0][1]) * 0.5,
                    (rect[1][0] + rect[1][1]) * 0.5,
                ];
                let l = at_world(&c.solid, c.solid.lower_face_id(), xy);
                let h = at_world(&c.solid, c.solid.upper_face_id(), xy);
                let mut center = l;
                center[axes[2]] = 0.5 * (l[axes[2]] + h[axes[2]]);
                assert_eq!(
                    c.solid.classify_point(center, 1e-6).unwrap().location,
                    GraphLensPointLocation::Inside
                );
                e.inside += 1;
                e.cells += 1;
                e.faces += 6;
                e.edges += 12;
                e.vertices += 8;
            }
        }
    }
    assert!(e.max_fidelity <= 1e-8 && e.max_sample <= 1e-8 && e.max_relative_volume_error < 1e-7);
    e
}
fn main() {
    for _ in 0..3 {
        trial();
    }
    let mut e = Evidence::default();
    let mut times = Vec::new();
    for _ in 0..10 {
        let t = Instant::now();
        e = trial();
        times.push(t.elapsed().as_secs_f64() * 1000.);
    }
    times.sort_by(f64::total_cmp);
    println!("SOLID-PARTIAL001 pairs={} operations={} certified_cells={} faces={} edges={} vertices={} empty={} contact_collections={} source_stations={} interior_checks={} max_source_fidelity_bound_mm={:.12e} max_independent_source_gap_mm={:.12e} max_original_volume_quadrature_gap_mm3={:.12e} max_relative_volume_gap={:.12e} warmups=3 trials=10 median_ms={:.6} p95_nearest_rank_ms={:.6}",e.pairs,e.ops,e.cells,e.faces,e.edges,e.vertices,e.empty,e.contact,e.stations,e.inside,e.max_fidelity,e.max_sample,e.max_volume_error,e.max_relative_volume_error,(times[4]+times[5])*0.5,times[9]);
}
