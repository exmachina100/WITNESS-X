//! WX-K100 TOP-003: compact solids, indexed shells and exact exchange.
use std::time::Instant;
use witness_x::orthogonal::{BooleanOp, Box3, OrthogonalSolid};

fn solid(min: [f64; 3], max: [f64; 3]) -> OrthogonalSolid {
    OrthogonalSolid::from_boxes(&[Box3::new(min, max).unwrap()]).unwrap()
}

fn main() {
    let mut times = Vec::new();
    let mut bytes_total = 0;
    for trial in 0..13 {
        bytes_total = 0;
        let start = Instant::now();
        for i in 0..64 {
            let x = 4.0 * i as f64;
            let p = |v| [x + v, v, v];
            let outer = solid(p(0.0), p(3.0));
            let cavity = outer
                .boolean(&solid(p(1.0), p(2.0)), BooleanOp::Difference)
                .unwrap();
            let compact = cavity.compact().unwrap();
            let t = compact.topology().unwrap();
            assert_eq!(t.shells.len(), 2);
            assert!(t
                .shells
                .iter()
                .all(|s| s.genus == 0 && s.euler_characteristic == 2));
            let mut volumes: Vec<_> = t.shells.iter().map(|s| s.signed_volume_mm3).collect();
            volumes.sort_by(f64::total_cmp);
            assert_eq!(volumes, vec![-1.0, 27.0]);
            assert_eq!(compact.volume_mm3(), 26.0);
            assert_eq!(compact.area_mm2(), 60.0);
            let centroid = compact.centroid_mm().unwrap().unwrap();
            assert!(centroid
                .iter()
                .zip(p(1.5))
                .all(|(a, b)| (a - b).abs() <= 1e-12));
            let bounds = compact.bounds().unwrap();
            assert_eq!(bounds.min(), p(0.0));
            assert_eq!(bounds.max(), p(3.0));
            let bytes = compact.encode_wxos();
            bytes_total += bytes.len();
            let decoded = OrthogonalSolid::decode_wxos(&bytes).unwrap();
            assert_eq!(decoded, compact);
            assert_eq!(decoded.encode_wxos(), bytes);
            assert_eq!(decoded.topology().unwrap(), t);
            let redundant = outer
                .boolean(&solid(p(0.5), p(2.5)), BooleanOp::Union)
                .unwrap();
            assert_eq!(redundant.compact().unwrap(), outer);
        }
        if trial >= 3 {
            times.push(start.elapsed().as_secs_f64() * 1000.0);
        }
    }
    times.sort_by(f64::total_cmp);
    println!("fixture=WX-K100-TOP-003 status=pass solids_per_trial=64 warmups=3 trials=10");
    println!("mismatches=0 exchange_bytes_total={bytes_total}");
    println!(
        "median_ms={:.6} p95_ms={:.6} competitor_comparison=untested",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
}
