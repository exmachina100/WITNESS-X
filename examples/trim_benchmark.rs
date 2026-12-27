//! Bounded release-mode evidence, not a production or realtime benchmark.
use std::time::{Duration, Instant};
use witness_x::differential::NormalAlignment;
use witness_x::network::Edit;
use witness_x::nurbs::{Axis, Surface};
use witness_x::refine::{insert_knot, Direction};
use witness_x::trim::{
    TrimDocument, TrimDomain, TrimJoin, TrimNetwork, TrimSeam, TrimSegment, TrimmedSurface,
};

fn fixture() -> TrimNetwork {
    let axis = Axis::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    for j in 0..4 {
        for i in 0..4 {
            poles.push([100.0 * i as f64 / 3.0, 100.0 * j as f64 / 3.0, 0.0]);
            weights.push(0.8 + 0.02 * (i + j) as f64);
        }
    }
    let surface = Surface::new(axis.clone(), axis, poles, weights).unwrap();
    let faces = [(0.1, 0.5, 0.37), (0.5, 0.9, 0.68)]
        .into_iter()
        .map(|(lo, hi, knot)| {
            let support = insert_knot(&surface, Direction::U, knot).unwrap();
            let domain = TrimDomain::new(
                [[0.0, 1.0]; 2],
                vec![[0.2, lo], [0.8, lo], [0.8, hi], [0.2, hi]],
                vec![],
            )
            .unwrap();
            TrimmedSurface::new(support, domain).unwrap()
        })
        .collect();
    let seam = TrimSeam {
        a: TrimSegment {
            loop_index: 0,
            segment_index: 2,
        },
        b: TrimSegment {
            loop_index: 0,
            segment_index: 0,
        },
        reverse: true,
        alignment: NormalAlignment::Same,
    };
    TrimNetwork::new(faces, vec![TrimJoin { a: 0, b: 1, seam }]).unwrap()
}

fn report(name: &str, times: &mut [Duration]) {
    times.sort_unstable();
    let ms = |d: Duration| d.as_secs_f64() * 1000.0;
    let n = times.len();
    let median = (ms(times[(n - 1) / 2]) + ms(times[n / 2])) * 0.5;
    let p95 = (95 * n).div_ceil(100) - 1;
    println!(
        "{name}: n={n} min_ms={:.4} median_ms={median:.4} p95_ms={:.4} max_ms={:.4}",
        ms(times[0]),
        ms(times[p95]),
        ms(times[n - 1])
    );
}

fn main() {
    if std::env::args().nth(1).as_deref() == Some("--guarded-graph") {
        println!("fixture=WX-K100-PERF-001 projected_normal_guard=true");
        graph_benchmark(true);
        return;
    }
    const WARMUP: usize = 3;
    const SAMPLES: usize = 20;
    let start = Instant::now();
    let network = fixture();
    println!(
        "fixture_setup_ms={:.4}",
        start.elapsed().as_secs_f64() * 1000.0
    );
    println!(
        "fixture=2 rational bicubic supports, 40 poles, unequal internal U knots, G0 trimmed join"
    );
    let original = network.faces().to_vec();
    let mut preview = Vec::new();
    let mut commit = Vec::new();
    let mut undo = Vec::new();
    let mut max_gap = 0.0_f64;
    let mut max_edit = 0.0_f64;
    for i in 0..WARMUP + SAMPLES {
        let mut doc = TrimDocument::new(network.clone()).unwrap();
        let mut target = original[0].jet(0.5, 0.5).unwrap()[0][0];
        target[2] += 1.0 + (i % 5) as f64;
        let edits = [
            Edit::Pole {
                patch: 0,
                u: 0,
                v: 0,
                target: original[0].surface().poles()[0],
            },
            Edit::Point {
                patch: 0,
                uv: [0.5, 0.5],
                target,
            },
        ];
        let start = Instant::now();
        let proposal = doc.preview(&edits).unwrap();
        let p = start.elapsed();
        max_gap = max_gap.max(proposal.candidate().max_position_gap_mm);
        max_edit = max_edit.max(proposal.candidate().max_edit_residual);
        assert_eq!(doc.network().faces(), original);
        let start = Instant::now();
        doc.commit(proposal).unwrap();
        let c = start.elapsed();
        let transferred = doc.network().faces()[1].jet(0.5, 0.5).unwrap()[0][0];
        assert!(transferred
            .iter()
            .zip(target)
            .all(|(a, b)| (a - b).abs() <= 1e-8));
        let start = Instant::now();
        doc.undo().unwrap();
        let u = start.elapsed();
        assert_eq!(doc.network().faces(), original);
        if i >= WARMUP {
            preview.push(p);
            commit.push(c);
            undo.push(u);
        }
    }
    assert!(max_gap <= 1e-8 && max_edit <= 1e-8);
    report("preview", &mut preview);
    report("commit", &mut commit);
    report("undo", &mut undo);
    println!("max_gap_mm={max_gap:.12e} max_edit_mm={max_edit:.12e}");
    graph_benchmark(false);
}

// A larger connected 5 x 4 automotive-scale patch graph. The same
// analytical plane is represented on separate bicubic supports.
fn graph_benchmark(guarded: bool) {
    use witness_x::network::{Edge, EdgeRef, Seam};
    use witness_x::spline_network::{SplineDocument, SplineNetwork};
    const NX: usize = 5;
    const NY: usize = 4;
    const WIDTH: f64 = 100.0;
    let axis = Axis::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut surfaces = Vec::new();
    let mut seams = Vec::new();
    let mut locks = Vec::new();
    for y in 0..NY {
        for x in 0..NX {
            let patch = y * NX + x;
            let mut poles = Vec::new();
            for v in 0..4 {
                for u in 0..4 {
                    let point = [
                        WIDTH * (x as f64 + u as f64 / 3.0),
                        WIDTH * (y as f64 + v as f64 / 3.0),
                        0.0,
                    ];
                    poles.push(point);
                    if (x == 0 && u == 0)
                        || (x == NX - 1 && u == 3)
                        || (y == 0 && v == 0)
                        || (y == NY - 1 && v == 3)
                    {
                        locks.push(Edit::Pole {
                            patch,
                            u,
                            v,
                            target: point,
                        });
                    }
                }
            }
            surfaces.push(Surface::new(axis.clone(), axis.clone(), poles, vec![1.0; 16]).unwrap());
            for (exists, other, a, b) in [
                (x > 0, patch.saturating_sub(1), Edge::UMax, Edge::UMin),
                (y > 0, patch.saturating_sub(NX), Edge::VMax, Edge::VMin),
            ] {
                if exists {
                    seams.push(Seam {
                        a: EdgeRef {
                            patch: other,
                            edge: a,
                        },
                        b: EdgeRef { patch, edge: b },
                        reverse: false,
                        order: 2,
                        widths: [WIDTH; 2],
                    });
                }
            }
        }
    }
    let start = Instant::now();
    let network = SplineNetwork::new_sparse(surfaces.clone(), seams.clone()).unwrap();
    let network = if guarded {
        network
            .with_projected_normals(vec![[0.0, 0.0, 1.0]; surfaces.len()])
            .unwrap()
    } else {
        network
    };
    println!(
        "graph_setup_ms={:.4}",
        start.elapsed().as_secs_f64() * 1000.0
    );
    println!(
        "graph_fixture={} bicubic supports, {} poles, {} C2 edge joins, {} perimeter pole locks",
        surfaces.len(),
        16 * surfaces.len(),
        seams.len(),
        locks.len()
    );
    let mut previews = Vec::new();
    let mut commits = Vec::new();
    let mut undos = Vec::new();
    let mut max_gap = 0.0_f64;
    let mut max_edit = 0.0_f64;
    for i in 0..13 {
        let mut doc = SplineDocument::new(network.clone()).unwrap();
        let patch = NX + 2;
        let mut target = surfaces[patch].jet(1.0, 0.5).unwrap()[0][0];
        target[2] += 2.0 + (i % 3) as f64;
        let mut edits = locks.clone();
        edits.push(Edit::Point {
            patch,
            uv: [1.0, 0.5],
            target,
        });
        let start = Instant::now();
        let p = doc.preview(&edits).unwrap();
        let preview = start.elapsed();
        max_gap = max_gap.max(p.candidate().max_seam_residual);
        max_edit = max_edit.max(p.candidate().max_edit_residual);
        assert_eq!(doc.network().surfaces(), surfaces);
        let start = Instant::now();
        doc.commit(p).unwrap();
        let commit = start.elapsed();
        let actual = doc.network().surfaces()[patch + 1].jet(0.0, 0.5).unwrap()[0][0];
        assert!(actual
            .iter()
            .zip(target)
            .all(|(a, b)| (a - b).abs() <= 1e-8));
        for edit in &locks {
            if let Edit::Pole {
                patch,
                u,
                v,
                target,
            } = *edit
            {
                let actual = doc.network().surfaces()[patch].poles()[v * 4 + u];
                assert!(actual
                    .iter()
                    .zip(target)
                    .all(|(a, b)| (a - b).abs() <= 1e-8));
            }
        }
        let start = Instant::now();
        doc.undo().unwrap();
        let undo = start.elapsed();
        assert_eq!(doc.network().surfaces(), surfaces);
        if i >= 3 {
            previews.push(preview);
            commits.push(commit);
            undos.push(undo);
        }
    }
    assert!(max_gap <= 1e-8 && max_edit <= 1e-8);
    report("graph_preview", &mut previews);
    report("graph_commit", &mut commits);
    report("graph_undo", &mut undos);
    println!("graph_max_seam_residual={max_gap:.12e} graph_max_edit_mm={max_edit:.12e}");

    // Measure the same protected graph without rebuilding factors per drag sample.
    let mut doc = SplineDocument::new(network).unwrap();
    let patch = NX + 2;
    let base = surfaces[patch].jet(1.0, 0.5).unwrap()[0][0];
    let mut edits = locks.clone();
    edits.push(Edit::Point {
        patch,
        uv: [1.0, 0.5],
        target: base,
    });
    let start = Instant::now();
    let drag = doc.prepare_drag(&edits).unwrap();
    println!(
        "graph_drag_prepare_ms={:.4}",
        start.elapsed().as_secs_f64() * 1000.0
    );
    let mut targets: Vec<_> = edits
        .iter()
        .map(|edit| match *edit {
            Edit::Pole { target, .. } | Edit::Point { target, .. } => target,
        })
        .collect();
    let mut times = Vec::new();
    let mut warm_gap = 0.0_f64;
    let mut warm_edit = 0.0_f64;
    for i in 0..13 {
        let mut target = base;
        target[2] += 2.0 + (i % 3) as f64;
        *targets.last_mut().unwrap() = target;
        *edits.last_mut().unwrap() = Edit::Point {
            patch,
            uv: [1.0, 0.5],
            target,
        };
        let start = Instant::now();
        let proposal = drag.preview(&targets).unwrap();
        let elapsed = start.elapsed();
        let cold = doc.preview(&edits).unwrap();
        assert_eq!(proposal.candidate(), cold.candidate());
        warm_gap = warm_gap.max(proposal.candidate().max_seam_residual);
        warm_edit = warm_edit.max(proposal.candidate().max_edit_residual);
        assert_eq!(doc.network().surfaces(), surfaces);
        if i >= 3 {
            times.push(elapsed);
        }
    }
    let proposal = drag.preview(&targets).unwrap();
    drop(drag);
    doc.commit(proposal).unwrap();
    doc.undo().unwrap();
    assert_eq!(doc.network().surfaces(), surfaces);
    assert!(warm_gap <= 1e-8 && warm_edit <= 1e-8);
    let mut preparation = Vec::new();
    for i in 0..13 {
        let start = Instant::now();
        let session = doc.prepare_drag(&edits).unwrap();
        let elapsed = start.elapsed();
        assert!(session.reused_factors());
        let proposal = session.preview(&targets).unwrap();
        assert_eq!(
            proposal.candidate(),
            doc.preview(&edits).unwrap().candidate()
        );
        if i >= 3 {
            preparation.push(elapsed);
        }
    }
    report("graph_drag_reprepare", &mut preparation);
    report("graph_drag_preview", &mut times);
    println!(
        "graph_drag_max_seam_residual={warm_gap:.12e} graph_drag_max_edit_mm={warm_edit:.12e}"
    );
}
