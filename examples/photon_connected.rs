#[path = "../tests/support/photon_connected.rs"]
mod fixture;
use fixture::fixture;
use std::time::Instant;
use witness_x::{network::Edge, photon::preview_connected_panels};
#[derive(Default)]
struct Evidence {
    cases: usize,
    panels: usize,
    seams: usize,
    stations: usize,
    min_reduction: f64,
    max_after: f64,
    max_seam: f64,
    max_boundary: f64,
    max_hardpoint: f64,
}
fn trial() -> Evidence {
    let mut e = Evidence {
        min_reduction: 1.,
        ..Evidence::default()
    };
    for i in 0..40 {
        let (surfaces, seams, edits) = fixture(i);
        let p = preview_connected_panels(&surfaces, &seams, &edits).unwrap();
        assert!(p.before_rms > 1e-7 && p.after_rms <= p.before_rms * 0.05);
        e.min_reduction = e.min_reduction.min(1. - p.after_rms / p.before_rms);
        e.max_after = e.max_after.max(p.after_rms);
        assert_eq!(p.seams_before, p.seams_after);
        for gap in p.seams_after.iter().flatten() {
            e.max_seam = e.max_seam.max(*gap)
        }
        for (index, panel) in p.panels.iter().enumerate() {
            let source = &surfaces[index];
            let target = &panel.surface;
            let order = edits[index].edit.boundary_order;
            let [u0, u1] = source.axes().0.domain();
            let [v0, v1] = source.axes().1.domain();
            for edge in [Edge::UMin, Edge::UMax, Edge::VMin, Edge::VMax] {
                for j in 0..=10 {
                    let f = j as f64 / 10.;
                    let u = if j == 10 { u1 } else { u0 + (u1 - u0) * f };
                    let v = if j == 10 { v1 } else { v0 + (v1 - v0) * f };
                    let uv = match edge {
                        Edge::UMin => [u0, v],
                        Edge::UMax => [u1, v],
                        Edge::VMin => [u, v0],
                        Edge::VMax => [u, v1],
                    };
                    let a = source.jet_ordered(uv[0], uv[1], order).unwrap();
                    let b = target.jet_ordered(uv[0], uv[1], order).unwrap();
                    for (x, y) in a
                        .iter()
                        .flatten()
                        .flatten()
                        .zip(b.iter().flatten().flatten())
                    {
                        e.max_boundary = e.max_boundary.max((x - y).abs());
                    }
                    e.stations += 1;
                }
            }
            for uv in &edits[index].edit.hardpoints {
                let a = source.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                let b = target.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                e.max_hardpoint = e
                    .max_hardpoint
                    .max((a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2]));
            }
        }
        e.panels += p.panels.len();
        e.seams += seams.len();
        e.cases += 1;
    }
    assert_eq!(e.max_boundary, 0.);
    assert_eq!(e.max_hardpoint, 0.);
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
    println!("PHOTON-003 connected_cases={} optimized_panels={} seams={} boundary_stations={} min_joint_rms_reduction={:.12e} max_final_joint_rms={:.12e} max_seam_coefficient_gap={:.12e} max_boundary_jet_component_delta={:.12e} max_protected_point_gap_mm={:.12e} warmups=3 trials=10 median_ms={:.6} p95_nearest_rank_ms={:.6}",e.cases,e.panels,e.seams,e.stations,e.min_reduction,e.max_after,e.max_seam,e.max_boundary,e.max_hardpoint,(times[4]+times[5])*0.5,times[9]);
}
