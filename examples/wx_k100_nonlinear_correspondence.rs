//! WX-K100 MAP-001: nonlinear rational graph correspondence.
use std::time::Instant;
use witness_x::correspondence::GraphCorrespondence;
use witness_x::nurbs::{Axis, Surface};

fn graph(rational: bool) -> Surface {
    let a = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let mut p = Vec::new();
    let mut w = Vec::new();
    for j in 0..2 {
        for i in 0..2 {
            let x = 10.0 * i as f64;
            let y = 10.0 * j as f64;
            p.push([x, y, x + 2.0 * y]);
            w.push(if rational && i == 0 { 0.5 } else { 1.0 });
        }
    }
    Surface::new(a.clone(), a, p, w).unwrap()
}

fn main() {
    let a = graph(false);
    let b = graph(true);
    let m = GraphCorrespondence::new(&a, &b).unwrap();
    let mut times = Vec::new();
    let mut map_error = 0.0_f64;
    let mut jet_error = 0.0_f64;
    let mut projection = 0.0_f64;
    for trial in 0..13 {
        let start = Instant::now();
        for i in 0..64 {
            let u = (i as f64 + 0.5) / 64.0;
            let v = ((i * 37 % 64) as f64 + 0.5) / 64.0;
            let j = m.jet([u, v], 3).unwrap();
            let d = 2.0 - u;
            let expected = [u / d, 2.0 / d.powi(2), 4.0 / d.powi(3), 12.0 / d.powi(4)];
            for (k, x) in expected.into_iter().enumerate() {
                let e = (j.derivatives[k][0][0] - x).abs();
                assert!(e <= 1e-8);
                map_error = map_error.max(e);
            }
            assert!((j.target_uv[1] - v).abs() <= 1e-8);
            let original = a.jet(u, v).unwrap();
            for (du, row) in original.iter().enumerate() {
                for (dv, p) in row.iter().enumerate().take(4 - du) {
                    for (x, y) in p.iter().zip(j.mapped_jet[du][dv]) {
                        let e = (x - y).abs();
                        assert!(e <= 1e-8);
                        jet_error = jet_error.max(e);
                    }
                }
            }
            projection = projection.max(j.projected_residual_mm);
        }
        if trial >= 3 {
            times.push(start.elapsed().as_secs_f64() * 1000.0);
        }
    }
    times.sort_by(f64::total_cmp);
    println!("fixture=WX-K100-MAP-001 status=pass samples=64 order=3 warmups=3 trials=10");
    println!("max_analytic_map_error={map_error:.12e} max_xyz_jet_error={jet_error:.12e} max_projection_residual_mm={projection:.12e}");
    println!(
        "median_ms={:.6} p95_ms={:.6} competitor_comparison=untested",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
}
