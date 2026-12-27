//! WX-K100 BOOL-001: regularized orthogonal Booleans, analytic volumes/areas.
use std::time::Instant;
use witness_x::orthogonal::{BooleanOp, Box3, OrthogonalSolid, PointLocation};

fn solid(min: [f64; 3], max: [f64; 3]) -> OrthogonalSolid {
    OrthogonalSolid::from_boxes(&[Box3::new(min, max).unwrap()]).unwrap()
}

fn main() {
    let mut times = Vec::new();
    for trial in 0..13 {
        let start = Instant::now();
        for i in 0..64 {
            let shift = 4.0 * i as f64;
            let p = |x| [shift + x, x, x];
            let a = solid(p(0.0), p(2.0));
            let b = solid(p(1.0), p(3.0));
            for (op, volume, area) in [
                (BooleanOp::Union, 15.0, 42.0),
                (BooleanOp::Intersection, 1.0, 6.0),
                (BooleanOp::Difference, 7.0, 24.0),
            ] {
                let result = a.boolean(&b, op).unwrap();
                assert_eq!(result.volume_mm3(), volume);
                assert_eq!(result.area_mm2(), area);
                assert_eq!(result.body_count(), 1);
                assert_eq!(result.shell_count(), 1);
                assert_eq!(
                    result.classify(p(1.5)).unwrap(),
                    if op == BooleanOp::Difference {
                        PointLocation::Outside
                    } else {
                        PointLocation::Inside
                    }
                );
            }
            let outer = solid(p(0.0), p(3.0));
            let hole = solid(p(1.0), p(2.0));
            let cavity = outer.boolean(&hole, BooleanOp::Difference).unwrap();
            assert_eq!(cavity.volume_mm3(), 26.0);
            assert_eq!(cavity.area_mm2(), 60.0);
            assert_eq!(cavity.body_count(), 1);
            assert_eq!(cavity.shell_count(), 2);
            assert_eq!(cavity.classify(p(1.5)).unwrap(), PointLocation::Outside);
        }
        if trial >= 3 {
            times.push(start.elapsed().as_secs_f64() * 1000.0);
        }
    }
    times.sort_by(f64::total_cmp);
    println!("fixture=WX-K100-BOOL-001 status=pass boolean_operations=256 warmups=3 trials=10");
    println!("volume_area_mismatches=0 topology_mismatches=0");
    println!(
        "median_ms={:.6} p95_ms={:.6} competitor_comparison=untested",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
}
