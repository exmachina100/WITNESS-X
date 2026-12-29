#[path = "../tests/support/graph_slab.rs"]
mod fixture;
use fixture::{fixture, point, quadrature, side_uv};
use std::time::Instant;
use witness_x::graph_lens::{build_graph_slab, GraphLensPointLocation};
#[derive(Default)]
struct Evidence {
    solids: usize,
    faces: usize,
    edges: usize,
    vertices: usize,
    stations: usize,
    inside: usize,
    outside: usize,
    wall: usize,
    max_wall_gap: f64,
    max_volume_error: f64,
    max_relative_interval: f64,
    min_thickness: f64,
}
fn trial() -> Evidence {
    let mut e = Evidence {
        min_thickness: f64::INFINITY,
        ..Evidence::default()
    };
    for case in 0..40 {
        let (lower, upper, axes) = fixture(case);
        let solid = build_graph_slab(&lower, &upper, axes, 0.001).unwrap();
        let shell = solid.shell();
        assert!(solid.enclosure_verified());
        assert_eq!(
            (
                shell.faces().len(),
                shell.edges().len(),
                shell.vertex_count(),
                shell.euler_characteristic(),
                shell.genus()
            ),
            (6, 12, 8, 2, 0)
        );
        assert_eq!(
            shell
                .faces()
                .iter()
                .find(|f| f.id == solid.lower_face_id())
                .unwrap()
                .region
                .surface(),
            &lower
        );
        assert_eq!(
            shell
                .faces()
                .iter()
                .find(|f| f.id == solid.upper_face_id())
                .unwrap()
                .region
                .surface(),
            &upper
        );
        let [lo, hi] = solid.volume_bounds_mm3();
        let reference = quadrature(&lower, &upper, axes);
        assert!(lo <= reference + 1e-10 && hi >= reference - 1e-10);
        e.max_volume_error = e
            .max_volume_error
            .max((lo + (hi - lo) * 0.5 - reference).abs());
        e.max_relative_interval = e.max_relative_interval.max((hi - lo) / reference);
        e.min_thickness = e.min_thickness.min(solid.minimum_height_gap_mm());
        let l = point(&lower, 0.5, 0.5);
        let h = point(&upper, 0.5, 0.5);
        let mut p = l;
        p[axes[2]] = 0.5 * (l[axes[2]] + h[axes[2]]);
        assert_eq!(
            solid.classify_point(p, 1e-6).unwrap().location,
            GraphLensPointLocation::Inside
        );
        e.inside += 1;
        p[axes[2]] = h[axes[2]] + 1.;
        assert_eq!(
            solid.classify_point(p, 1e-6).unwrap().location,
            GraphLensPointLocation::Outside
        );
        e.outside += 1;
        for (k, id) in solid.side_face_ids().into_iter().enumerate() {
            let f = shell.faces().iter().find(|f| f.id == id).unwrap();
            let s = f.region.surface();
            let [u, v] = side_uv(k, 0.5);
            let l = point(&lower, u, v);
            let h = point(&upper, u, v);
            let nu = lower.axes().0.pole_count();
            let nv = lower.axes().1.pole_count();
            let fixed = match k {
                0 => (axes[1], 0),
                1 => (axes[0], nu - 1),
                2 => (axes[1], (nv - 1) * nu),
                _ => (axes[0], 0),
            };
            let mut wall = l;
            wall[fixed.0] = lower.poles()[fixed.1][fixed.0];
            wall[axes[2]] = 0.5 * (l[axes[2]] + h[axes[2]]);
            assert_eq!(
                solid.classify_point(wall, 1e-6).unwrap().location,
                GraphLensPointLocation::Boundary
            );
            e.wall += 1;
            for i in 0..=8 {
                for j in 0..=8 {
                    let t = i as f64 / 8.;
                    let w = j as f64 / 8.;
                    let [a, b] = side_uv(k, t);
                    let l = point(&lower, a, b);
                    let h = point(&upper, a, b);
                    let expected: [f64; 3] = std::array::from_fn(|d| l[d] + w * (h[d] - l[d]));
                    let p = s.jet_ordered(t, w, 0).unwrap()[0][0];
                    e.max_wall_gap = e.max_wall_gap.max(
                        (expected[0] - p[0])
                            .hypot(expected[1] - p[1])
                            .hypot(expected[2] - p[2]),
                    );
                    e.stations += 1;
                }
            }
        }
        e.solids += 1;
        e.faces += shell.faces().len();
        e.edges += shell.edges().len();
        e.vertices += shell.vertex_count();
    }
    assert!(e.max_wall_gap < 1e-10 && e.max_relative_interval < 1e-12);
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
    println!("SOLID-SLAB001 native_slabs={} faces={} edges={} vertices={} wall_stations={} inside={} outside={} wall_boundary={} min_positive_height_gap_mm={:.12e} max_wall_gap_mm={:.12e} max_quadrature_volume_error_mm3={:.12e} max_relative_volume_interval={:.12e} warmups=3 trials=10 median_ms={:.6} p95_nearest_rank_ms={:.6}",e.solids,e.faces,e.edges,e.vertices,e.stations,e.inside,e.outside,e.wall,e.min_thickness,e.max_wall_gap,e.max_volume_error,e.max_relative_interval,(times[4]+times[5])*0.5,times[9]);
}
