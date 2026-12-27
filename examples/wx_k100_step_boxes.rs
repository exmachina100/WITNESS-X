//! WX-K100 EXCHANGE-003: exact planar box B-rep round-trip.
use std::time::Instant;
use witness_x::orthogonal::{Box3, OrthogonalSolid, PointLocation};
use witness_x::step::{export_box, StepFile};

fn main() {
    let mut times = Vec::new();
    let mut bytes = 0;
    let mut area_error = 0.0_f64;
    let mut volume_error = 0.0_f64;
    for trial in 0..13 {
        let start = Instant::now();
        bytes = 0;
        for i in 0..32 {
            let x = 4.0 * i as f64;
            let native =
                OrthogonalSolid::from_boxes(&[
                    Box3::new([x, -1.0, 2.0], [x + 2.0, 2.0, 6.0]).unwrap()
                ])
                .unwrap();
            let data = export_box(&native).unwrap();
            bytes += data.len();
            let f = StepFile::parse(&data).unwrap();
            let shell = f.shell(f.shell_ids()[0]).unwrap();
            assert_eq!(
                (
                    shell.faces().len(),
                    shell.edge_count(),
                    shell.vertex_count()
                ),
                (6, 12, 8)
            );
            let s = f.solid(f.solid_ids()[0]).unwrap();
            assert_eq!(s, native);
            assert_eq!(data, export_box(&s).unwrap());
            area_error = area_error.max((s.area_mm2() - 52.0).abs());
            volume_error = volume_error.max((s.volume_mm3() - 24.0).abs());
            assert!(area_error <= 1e-8 && volume_error <= 1e-8);
            assert_eq!(
                s.classify([x + 1.0, 0.0, 3.0]).unwrap(),
                PointLocation::Inside
            );
            assert_eq!(
                s.classify([x - 0.5, 0.0, 3.0]).unwrap(),
                PointLocation::Outside
            );
        }
        if trial >= 3 {
            times.push(start.elapsed().as_secs_f64() * 1000.0);
        }
    }
    times.sort_by(f64::total_cmp);
    println!("fixture=WX-K100-EXCHANGE-003 status=pass boxes=32 faces=192 edges=384 vertices=256 warmups=3 trials=10");
    println!("roundtrip_mismatches=0 total_step_bytes={bytes} max_area_error_mm2={area_error:.12e} max_volume_error_mm3={volume_error:.12e}");
    println!(
        "median_ms={:.6} p95_ms={:.6} external_cad_roundtrip=untested",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
}
