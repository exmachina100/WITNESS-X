#[path = "../tests/support/height_edit.rs"]
mod fixture;
use fixture::fixture;
use std::{fmt::Write as _, path::Path, time::Instant};
use witness_x::{
    graph_lens::{GraphLensDocument, GraphLensDocumentHeightEdit},
    step::{export_graph_lens, StepFile},
};
#[derive(Default)]
struct Evidence {
    cases: usize,
    protected_order_two: usize,
    boundary_stations: usize,
    reimport_stations: usize,
    max_boundary: f64,
    max_volume_error: f64,
    max_step_gap: f64,
    preview_ms: Vec<f64>,
    commit_ms: Vec<f64>,
}
fn mid([a, b]: [f64; 2]) -> f64 {
    a + (b - a) * 0.5
}
fn gap(a: [f64; 3], b: [f64; 3]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2])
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
        let (source, edit, expected) = fixture(i);
        let mut doc = GraphLensDocument::new(vec![source.clone(), source.clone()], &[2]).unwrap();
        let before = doc.bodies().clone();
        let target = doc
            .face_ref(doc.body_ref(1).unwrap(), edit.face_id)
            .unwrap();
        let request = GraphLensDocumentHeightEdit {
            target,
            geometry: edit,
        };
        let start = Instant::now();
        let proposal = doc.preview_height(request).unwrap();
        e.preview_ms.push(start.elapsed().as_secs_f64() * 1000.);
        assert_eq!(doc.bodies(), &before);
        let candidate = proposal.candidate().clone();
        let start = Instant::now();
        let report = doc.commit_height(proposal).unwrap();
        e.commit_ms.push(start.elapsed().as_secs_f64() * 1000.);
        assert!(report.geometry.changed);
        assert_eq!(doc.bodies(), &candidate);
        assert_eq!(doc.bodies()[&2], before[&2]);
        let solid = doc.bodies()[&1].solid();
        assert_eq!(solid.lower_face_id(), source.lower_face_id());
        assert_eq!(solid.upper_face_id(), source.upper_face_id());
        let error =
            (mid(solid.volume_bounds_mm3()) - mid(source.volume_bounds_mm3()) - expected).abs();
        e.max_volume_error = e.max_volume_error.max(error);
        assert!(error < 1e-10);
        let out = export_graph_lens(solid).unwrap();
        let parsed = StepFile::parse(&out.text).unwrap();
        let round = parsed
            .graph_lens_solid(out.solid_id, source.projection_axes())
            .unwrap();
        assert_eq!(round.volume_bounds_mm3(), solid.volume_bounds_mm3());
        let filename = format!("{i:02}-height-edit-0.stp");
        if let Some(dir) = emit {
            std::fs::write(dir.join(&filename), &out.text).unwrap();
            let [lo, hi] = solid.volume_bounds_mm3();
            writeln!(manifest, "{i},height-edit,0,{filename},{lo:.17e},{hi:.17e}").unwrap();
        }
        for f in source.shell().faces() {
            let t = solid.shell().faces().iter().find(|q| q.id == f.id).unwrap();
            let r = round
                .shell()
                .faces()
                .iter()
                .find(|q| q.id == out.faces[&f.id])
                .unwrap();
            assert_eq!(t.region.surface(), r.region.surface());
            assert_eq!(f.arcs, t.arcs);
            assert_eq!(f.region.loops(), t.region.loops());
            if f.id != edit.face_id {
                assert_eq!(f, t);
            }
            let a = f.region.surface();
            let b = t.region.surface();
            let [u0, u1] = a.axes().0.domain();
            let [v0, v1] = a.axes().1.domain();
            if f.id == edit.face_id {
                for k in 0..=8 {
                    let u = if k == 8 {
                        u1
                    } else {
                        u0 + (u1 - u0) * k as f64 / 8.
                    };
                    let v = if k == 8 {
                        v1
                    } else {
                        v0 + (v1 - v0) * k as f64 / 8.
                    };
                    for [u, v] in [[u0, v], [u1, v], [u, v0], [u, v1]] {
                        let x = a.jet_ordered(u, v, edit.locked_order).unwrap();
                        let y = b.jet_ordered(u, v, edit.locked_order).unwrap();
                        for (x, y) in x
                            .iter()
                            .flatten()
                            .flatten()
                            .zip(y.iter().flatten().flatten())
                        {
                            e.max_boundary = e.max_boundary.max((x - y).abs());
                        }
                        e.boundary_stations += 1;
                    }
                }
            }
            for j in 0..=6 {
                for k in 0..=6 {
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
                    let [x, y, z] = b.jet_ordered(u, v, 0).unwrap()[0][0];
                    let q = r.region.surface().jet_ordered(u, v, 0).unwrap()[0][0];
                    e.max_step_gap = e.max_step_gap.max(gap([x, y, z], q));
                    e.reimport_stations += 1;
                    if emit.is_some() {
                        writeln!(
                            samples,
                            "{filename},{},{u:.17e},{v:.17e},{x:.17e},{y:.17e},{z:.17e}",
                            t.id
                        )
                        .unwrap();
                    }
                }
            }
        }
        doc.undo().unwrap();
        assert_eq!(doc.bodies(), &before);
        doc.redo().unwrap();
        assert_eq!(doc.bodies(), &candidate);
        e.cases += 1;
        e.protected_order_two += usize::from(edit.locked_order == 2);
    }
    if let Some(dir) = emit {
        std::fs::write(dir.join("manifest.csv"), manifest).unwrap();
        std::fs::write(dir.join("samples.csv"), samples).unwrap();
    }
    assert_eq!(e.max_boundary, 0.);
    assert!(e.max_step_gap <= 0.001);
    e
}
fn percentile(a: &mut [f64]) -> (f64, f64) {
    a.sort_by(f64::total_cmp);
    let n = a.len();
    (
        (a[(n - 1) / 2] + a[n / 2]) * 0.5,
        a[(n * 95).div_ceil(100) - 1],
    )
}
fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let (warmups, trials, emit) = match args.as_slice() {
        [] => (3, 10, None),
        [flag, path] if flag == "--emit" => (0, 1, Some(Path::new(path))),
        _ => panic!("usage: wx_k100_graph_lens_height [--emit DIRECTORY]"),
    };
    for _ in 0..warmups {
        trial(None);
    }
    let mut e = Evidence::default();
    let mut times = Vec::new();
    let mut preview = Vec::new();
    let mut commit = Vec::new();
    for _ in 0..trials {
        let t = Instant::now();
        e = trial(emit);
        times.push(t.elapsed().as_secs_f64() * 1000.);
        preview.extend(&e.preview_ms);
        commit.extend(&e.commit_ms);
    }
    let (m, p) = percentile(&mut times);
    let (pm, pp) = percentile(&mut preview);
    let (cm, cp) = percentile(&mut commit);
    println!("SOLID-EDIT001 cases={} order_two={} boundary_stations={} native_step_stations={} max_boundary_jet_delta={:.12e} max_analytic_volume_delta_error_mm3={:.12e} max_step_gap_mm={:.12e} warmups={warmups} trials={trials} batch_median_ms={m:.6} batch_p95_ms={p:.6} preview_median_ms={pm:.6} preview_p95_ms={pp:.6} commit_median_ms={cm:.6} commit_p95_ms={cp:.6}",e.cases,e.protected_order_two,e.boundary_stations,e.reimport_stations,e.max_boundary,e.max_volume_error,e.max_step_gap);
}
