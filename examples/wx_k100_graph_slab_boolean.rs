#[path = "../tests/support/slab_boolean.rs"]
mod fixture;
use fixture::{area, layers, point, quadrature, reference, side_uv, slab, surface};
use std::time::Instant;
use witness_x::graph_lens::{graph_slab_boolean, GraphLensBooleanOp, GraphLensPointLocation};
#[derive(Default)]
struct Evidence {
    pairs: usize,
    ops: usize,
    components: usize,
    faces: usize,
    edges: usize,
    empty: usize,
    inside: usize,
    wall_stations: usize,
    contact: usize,
    max_wall_gap: f64,
    max_volume_error: f64,
    max_quadrature_gap: f64,
    max_relative_interval: f64,
}
fn trial() -> Evidence {
    use GraphLensBooleanOp::*;
    let mut e = Evidence::default();
    for case in 0..40 {
        let (la, lb) = layers(case);
        let a = slab(case, la);
        let b = slab(case, lb);
        let axes = a.projection_axes();
        e.pairs += 1;
        for op in [Union, Intersection, Difference] {
            let r = graph_slab_boolean(&a, &b, op, 0.001).unwrap();
            let spans = reference(la, lb, op);
            e.ops += 1;
            assert_eq!(r.components.len(), spans.len());
            assert!(!r.boundary_contact_possible);
            e.contact += usize::from(r.boundary_contact_possible);
            let expected = spans.iter().map(|s| s[1] - s[0]).sum::<f64>() * area(&a);
            let [lo, hi] = r.volume_bounds_mm3;
            assert!(lo <= expected + 1e-10 && hi >= expected - 1e-10);
            e.max_volume_error = e
                .max_volume_error
                .max((lo + (hi - lo) * 0.5 - expected).abs());
            if expected > 0. {
                e.max_relative_interval = e.max_relative_interval.max((hi - lo) / expected);
            } else {
                e.empty += 1;
                assert_eq!([lo, hi], [0., 0.]);
            }
            for (c, span) in r.components.iter().zip(spans) {
                let solid = &c.solid;
                let shell = solid.shell();
                assert!(solid.enclosure_verified());
                assert_eq!(
                    (
                        shell.faces().len(),
                        shell.edges().len(),
                        shell.vertex_count()
                    ),
                    (6, 12, 8)
                );
                let l = surface(solid, solid.lower_face_id());
                let u = surface(solid, solid.upper_face_id());
                for (src, s) in [(c.lower, l), (c.upper, u)] {
                    assert_eq!(
                        s,
                        surface(if src.operand == 0 { &a } else { &b }, src.face_id)
                    );
                }
                let expected = (span[1] - span[0]) * area(&a);
                let q = quadrature(l, u, axes);
                e.max_quadrature_gap = e.max_quadrature_gap.max((q - expected).abs());
                assert!((q - expected).abs() < 1e-10);
                let p = point(l, 0.5, 0.5);
                let q = point(u, 0.5, 0.5);
                let mut center = p;
                center[axes[2]] = 0.5 * (p[axes[2]] + q[axes[2]]);
                assert_eq!(
                    solid.classify_point(center, 1e-6).unwrap().location,
                    GraphLensPointLocation::Inside
                );
                e.inside += 1;
                for (k, id) in solid.side_face_ids().into_iter().enumerate() {
                    let wall = surface(solid, id);
                    for j in 0..=4 {
                        for i in 0..=4 {
                            let t = i as f64 / 4.;
                            let w = j as f64 / 4.;
                            let [a, b] = side_uv(k, t);
                            let l = point(l, a, b);
                            let h = point(u, a, b);
                            let target: [f64; 3] =
                                std::array::from_fn(|d| l[d] + w * (h[d] - l[d]));
                            let p = wall.jet_ordered(t, w, 0).unwrap()[0][0];
                            e.max_wall_gap = e.max_wall_gap.max(
                                (p[0] - target[0])
                                    .hypot(p[1] - target[1])
                                    .hypot(p[2] - target[2]),
                            );
                            e.wall_stations += 1;
                        }
                    }
                }
                e.components += 1;
                e.faces += 6;
                e.edges += 12;
            }
        }
    }
    assert!(
        e.max_wall_gap < 1e-10 && e.max_relative_interval < 1e-12 && e.max_volume_error < 1e-10
    );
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
    println!("SOLID-SLABBOOL001 pairs={} operations={} certified_components={} faces={} edges={} empty={} contact_collections={} inside={} wall_stations={} max_wall_gap_mm={:.12e} max_analytic_volume_error_mm3={:.12e} max_quadrature_error_mm3={:.12e} max_relative_volume_interval={:.12e} warmups=3 trials=10 median_ms={:.6} p95_nearest_rank_ms={:.6}",e.pairs,e.ops,e.components,e.faces,e.edges,e.empty,e.contact,e.inside,e.wall_stations,e.max_wall_gap,e.max_volume_error,e.max_quadrature_gap,e.max_relative_interval,(times[4]+times[5])*0.5,times[9]);
}
