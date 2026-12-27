//! WX-K100 EXCHANGE-001: native geometry-level STEP round-trip.
use std::time::Instant;
use witness_x::differential::analyze;
use witness_x::nurbs::{Axis, Surface};
use witness_x::step::{export_surface, Schema, StepFile};

fn cylinder(radius: f64) -> Surface {
    let u = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let v = Axis::new(1, vec![-3.0, -3.0, 5.0, 5.0]).unwrap();
    let mut poles = Vec::new();
    for z in [0.0, 200.0] {
        poles.extend([[radius, 0.0, z], [radius, radius, z], [0.0, radius, z]]);
    }
    Surface::new(
        u,
        v,
        poles,
        [1.0, std::f64::consts::FRAC_1_SQRT_2, 1.0].repeat(2),
    )
    .unwrap()
}

fn main() {
    let mut times = Vec::new();
    let mut max_radial_error = 0.0_f64;
    let mut max_curvature_error = 0.0_f64;
    let mut bytes = 0;
    for trial in 0..13 {
        let start = Instant::now();
        bytes = 0;
        for i in 0..32 {
            let radius = 100.0 + i as f64;
            let s = cylinder(radius);
            let data = export_surface(&s);
            bytes += data.len();
            let parsed = StepFile::parse(&data).unwrap();
            assert_eq!(parsed.schema(), Schema::Ap242);
            assert_eq!(parsed.length_scale_mm().unwrap(), 1.0);
            let ids = parsed.surface_ids();
            assert_eq!(ids.len(), 1);
            parsed.validate_dependencies(ids[0]).unwrap();
            let t = parsed.surface(ids[0]).unwrap();
            assert_eq!(s, t);
            assert_eq!(data, export_surface(&t));
            for j in 0..=32 {
                let u = j as f64 / 32.0;
                let jet = t.jet(u, 1.0).unwrap();
                assert_eq!(jet, s.jet(u, 1.0).unwrap());
                let p = jet[0][0];
                let error = (p[0].hypot(p[1]) - radius).abs();
                let c = analyze(&jet).unwrap().principal;
                let k = (c[0] + 1.0 / radius).abs().max(c[1].abs());
                max_radial_error = max_radial_error.max(error);
                max_curvature_error = max_curvature_error.max(k);
                assert!(error <= 1e-8 && k <= 1e-12 && (p[2] - 100.0).abs() <= 1e-8);
            }
        }
        if trial >= 3 {
            times.push(start.elapsed().as_secs_f64() * 1000.0);
        }
    }
    times.sort_by(f64::total_cmp);
    println!(
        "fixture=WX-K100-EXCHANGE-001 status=pass surfaces=32 samples=1056 warmups=3 trials=10"
    );
    println!("roundtrip_mismatches=0 total_step_bytes={bytes} max_radial_error_mm={max_radial_error:.12e} max_curvature_error={max_curvature_error:.12e}");
    println!(
        "median_ms={:.6} p95_ms={:.6} external_cad_roundtrip=untested",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
}
