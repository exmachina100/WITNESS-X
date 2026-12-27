//! WX-K100 EXCHANGE-007: independently defined mixed planar/NURBS shell.
use std::time::Instant;
use witness_x::step::StepFile;

const FIXTURE: &str = include_str!("../tests/fixtures/mixed_shell.stp");

fn main() {
    let mut times = Vec::new();
    let mut position_error = 0.0_f64;
    let mut jet_error = 0.0_f64;
    let mut angle_error = 0.0_f64;
    let mut position_bound = 0.0_f64;
    for trial in 0..13 {
        let start = Instant::now();
        for _ in 0..16 {
            let d = StepFile::parse(FIXTURE).unwrap();
            let s = d.topological_shell(122).unwrap();
            assert_eq!(
                (s.faces().len(), s.edges().len(), s.vertices().len()),
                (3, 8, 6)
            );
            assert_eq!(s.euler_characteristic(), 1);
            assert_eq!(s.genus(), 0);
            assert_eq!(s.boundary_cycles().len(), 1);
            assert_eq!(s.boundary_cycles()[0].len(), 6);
            assert!(!s.enclosure_verified());
            for id in [38, 65] {
                position_bound =
                    position_bound.max(s.edge(id).unwrap().position_bound_mm().unwrap());
                for i in 0..=32 {
                    let t = i as f64 / 32.0;
                    let r = s.seam_report(id, t, 3).unwrap();
                    position_error = position_error.max(r.jet_gaps()[0]);
                    jet_error = jet_error.max(r.jet_gaps().iter().copied().fold(0.0, f64::max));
                    let expected = if id == 38 {
                        (0.4 * t).atan().to_degrees()
                    } else {
                        let u = 2.0 * t / (1.0 + t);
                        let n = [-4.0 * u, -4.0 * u, 10.0];
                        let z = [-4.0 * u - 2.0, -4.0 * u + 2.0, 10.0];
                        let dot = n[0] * z[0] + n[1] * z[1] + n[2] * z[2];
                        let lens = n[0].hypot(n[1]).hypot(n[2]) * z[0].hypot(z[1]).hypot(z[2]);
                        (dot / lens).clamp(-1.0, 1.0).acos().to_degrees()
                    };
                    angle_error = angle_error.max((r.normal_angle_degrees() - expected).abs());
                }
            }
            assert!(
                position_bound <= 2e-8
                    && position_error <= 2e-8
                    && jet_error <= 2e-8
                    && angle_error <= 1e-8
            );
        }
        if trial >= 3 {
            times.push(start.elapsed().as_secs_f64() * 1000.0);
        }
    }
    times.sort_by(f64::total_cmp);
    println!("fixture=WX-K100-EXCHANGE-007 status=pass imports=16 faces=48 shared_edges=32 seam_reports=1056 order=3 warmups=3 trials=10");
    println!("max_position_bound_mm={position_bound:.12e} max_position_gap_mm={position_error:.12e} max_jet_gap={jet_error:.12e} max_normal_angle_error_deg={angle_error:.12e}");
    println!(
        "median_ms={:.6} p95_ms={:.6} external_cad_comparison=untested",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
}
