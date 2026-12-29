#[path = "../tests/support/high_degree_step.rs"]
mod fixture;
use fixture::lens;
use std::{fmt::Write as _, path::Path, time::Instant};
use witness_x::step::{export_graph_lens, StepFile};
#[derive(Default)]
struct Evidence {
    solids: usize,
    stations: usize,
    max_gap: f64,
    max_pcurve: f64,
    max_bytes: usize,
    degree_six: usize,
}
fn trial(emit: Option<&Path>) -> Evidence {
    let mut e = Evidence::default();
    let mut manifest =
        String::from("case,operation,component,file,volume_min_mm3,volume_max_mm3\n");
    let mut samples = String::from("file,face,u,v,x,y,z\n");
    if let Some(dir) = emit {
        std::fs::create_dir_all(dir).unwrap();
    }
    for i in 0..40 {
        let source = lens(i);
        let output = export_graph_lens(&source).unwrap();
        let parsed = StepFile::parse(&output.text).unwrap();
        let round = parsed
            .graph_lens_solid(output.solid_id, source.projection_axes())
            .unwrap();
        assert_eq!(round.volume_bounds_mm3(), source.volume_bounds_mm3());
        assert_eq!(parsed.length_scale_mm().unwrap(), 1.);
        assert_eq!(
            (
                round.shell().faces().len(),
                round.shell().edges().len(),
                round.shell().vertex_count()
            ),
            (2, 4, 4)
        );
        let filename = format!("{i:02}-high-degree-0.stp");
        if let Some(dir) = emit {
            std::fs::write(dir.join(&filename), &output.text).unwrap();
            let [lo, hi] = source.volume_bounds_mm3();
            writeln!(manifest, "{i},high-degree,0,{filename},{lo:.17e},{hi:.17e}").unwrap();
        }
        let mut six = false;
        for f in source.shell().faces() {
            let s = f.region.surface();
            six |= s.axes().0.degree() == 6 || s.axes().1.degree() == 6;
            let t = round
                .shell()
                .faces()
                .iter()
                .find(|q| q.id == output.faces[&f.id])
                .unwrap()
                .region
                .surface();
            assert_eq!(s, t);
            for j in 0..=6 {
                for k in 0..=6 {
                    let [u0, u1] = s.axes().0.domain();
                    let [v0, v1] = s.axes().1.domain();
                    let u = if k == 6 {
                        u1
                    } else {
                        u0 + (u1 - u0) * k as f64 / 6.
                    };
                    let v = if j == 6 {
                        v1
                    } else {
                        v0 + (v1 - v0) * j as f64 / 6.
                    };
                    let [x, y, z] = s.jet_ordered(u, v, 0).unwrap()[0][0];
                    let b = t.jet_ordered(u, v, 0).unwrap()[0][0];
                    e.max_gap = e.max_gap.max((x - b[0]).hypot(y - b[1]).hypot(z - b[2]));
                    e.stations += 1;
                    if emit.is_some() {
                        writeln!(
                            samples,
                            "{filename},{},{u:.17e},{v:.17e},{x:.17e},{y:.17e},{z:.17e}",
                            f.id
                        )
                        .unwrap();
                    }
                }
            }
            for a in &f.arcs {
                let pc = parsed
                    .nurbs_pcurve(output.pcurves[&(f.id, a.edge_id)], output.edges[&a.edge_id])
                    .unwrap();
                e.max_pcurve = e.max_pcurve.max(pc.position_bound_mm());
            }
        }
        e.degree_six += usize::from(six);
        e.solids += 1;
        e.max_bytes = e.max_bytes.max(output.text.len());
    }
    if let Some(dir) = emit {
        std::fs::write(dir.join("manifest.csv"), manifest).unwrap();
        std::fs::write(dir.join("samples.csv"), samples).unwrap();
    }
    assert!(e.max_gap <= 0.001 && e.max_pcurve <= 0.001);
    e
}
fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let (warmups, trials, emit) = match args.as_slice() {
        [] => (3, 10, None),
        [flag, path] if flag == "--emit" => (0, 1, Some(Path::new(path))),
        _ => panic!("usage: wx_k100_step_high_degree [--emit DIRECTORY]"),
    };
    for _ in 0..warmups {
        trial(None);
    }
    let mut times = Vec::new();
    let mut e = Evidence::default();
    for _ in 0..trials {
        let start = Instant::now();
        e = trial(emit);
        times.push(start.elapsed().as_secs_f64() * 1000.);
    }
    times.sort_by(f64::total_cmp);
    let median = (times[(trials - 1) / 2] + times[trials / 2]) * 0.5;
    println!("STEP-DEG001 native_solids={} degree_six_solids={} surface_stations={} max_gap_mm={:.12e} max_pcurve_bound_mm={:.12e} max_step_bytes={} warmups={warmups} trials={trials} median_ms={median:.6} p95_nearest_rank_ms={:.6}",e.solids,e.degree_six,e.stations,e.max_gap,e.max_pcurve,e.max_bytes,times[trials-1]);
}
