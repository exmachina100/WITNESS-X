#[path = "../tests/support/graph_slab.rs"]
#[allow(dead_code)]
mod fixture;
use std::{fmt::Write, path::Path, time::Instant};
use witness_x::{
    graph_lens::build_graph_slab,
    step::{export_graph_slab, StepFile},
};

#[derive(Default)]
struct Evidence {
    solids: usize,
    faces: usize,
    edges: usize,
    vertices: usize,
    pcurves: usize,
    stations: usize,
    max_gap: f64,
    max_pcurve_bound: f64,
    max_volume_error: f64,
}
fn trial(emit: Option<&Path>) -> Evidence {
    let mut e = Evidence::default();
    let mut manifest = String::from("case,file,volume_min_mm3,volume_max_mm3\n");
    let mut samples = String::from("file,face,x,y,z\n");
    for case in 0..40 {
        let (a, b, axes) = fixture::step_fixture(case);
        let slab = build_graph_slab(&a, &b, axes, 0.001).unwrap();
        let out = export_graph_slab(&slab).unwrap();
        let parsed = StepFile::parse(&out.text).unwrap();
        let round = parsed.graph_slab_solid(out.solid_id, axes).unwrap();
        assert_eq!(round, slab);
        let [lo, hi] = round.volume_bounds_mm3();
        let reference = if case < 2 {
            10. / 9.
        } else {
            fixture::quadrature(&a, &b, axes)
        };
        assert!(lo <= reference + 1e-10 && hi >= reference - 1e-10);
        e.max_volume_error = e.max_volume_error.max((0.5 * (lo + hi) - reference).abs());
        let file = format!("slab-{case:02}.stp");
        if let Some(dir) = emit {
            std::fs::write(dir.join(&file), &out.text).unwrap();
            writeln!(manifest, "{case},{file},{lo:.17e},{hi:.17e}").unwrap();
        }
        for f in slab.shell().faces() {
            let imported = parsed.nurbs_face(out.faces[&f.id]).unwrap();
            let s = f.region.surface();
            for i in 0..7 {
                for j in 0..7 {
                    let (u, v) = (i as f64 / 6., j as f64 / 6.);
                    let p = fixture::point(s, u, v);
                    let q = fixture::point(imported.surface(), u, v);
                    e.max_gap = e
                        .max_gap
                        .max((p[0] - q[0]).hypot(p[1] - q[1]).hypot(p[2] - q[2]));
                    if emit.is_some() {
                        writeln!(
                            samples,
                            "{file},{},{:.17e},{:.17e},{:.17e}",
                            f.id, p[0], p[1], p[2]
                        )
                        .unwrap();
                    }
                    e.stations += 1;
                }
            }
        }
        for (&(_, edge), &pc) in &out.pcurves {
            e.max_pcurve_bound = e.max_pcurve_bound.max(
                parsed
                    .nurbs_pcurve(pc, out.edges[&edge])
                    .unwrap()
                    .position_bound_mm(),
            );
        }
        e.solids += 1;
        e.faces += out.faces.len();
        e.edges += out.edges.len();
        e.vertices += out.vertices.len();
        e.pcurves += out.pcurves.len();
    }
    assert_eq!(
        (e.solids, e.faces, e.edges, e.vertices, e.pcurves, e.stations),
        (40, 240, 480, 320, 960, 11760)
    );
    assert!(e.max_gap <= 0.001 && e.max_pcurve_bound <= 0.001 && e.max_volume_error <= 1e-9);
    if let Some(dir) = emit {
        std::fs::write(dir.join("manifest.csv"), manifest).unwrap();
        std::fs::write(dir.join("samples.csv"), samples).unwrap();
    }
    e
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    if args.len() == 3 && args[1] == "--emit" {
        let dir = Path::new(&args[2]);
        std::fs::create_dir_all(dir).unwrap();
        trial(Some(dir));
        return;
    }
    assert_eq!(args.len(), 1);
    for _ in 0..3 {
        trial(None);
    }
    let mut times = Vec::new();
    let mut e = Evidence::default();
    for _ in 0..10 {
        let t = Instant::now();
        e = trial(None);
        times.push(t.elapsed().as_secs_f64() * 1000.);
    }
    times.sort_by(f64::total_cmp);
    println!("STEP-SLAB001 solids={} faces={} edges={} vertices={} paired_pcurves={} stations={} max_roundtrip_gap_mm={:.12e} max_pcurve_bound_mm={:.12e} max_reference_volume_gap_mm3={:.12e} warmups=3 trials=10 median_ms={:.6} p95_nearest_rank_ms={:.6}",e.solids,e.faces,e.edges,e.vertices,e.pcurves,e.stations,e.max_gap,e.max_pcurve_bound,e.max_volume_error,(times[4]+times[5])*0.5,times[9]);
}
