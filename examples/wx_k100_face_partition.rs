//! WX-K100 TOP-002: logical face partition on affine-matched NURBS supports.
use std::time::Instant;
use witness_x::nurbs::{Axis, Surface};
use witness_x::refine::Direction;
use witness_x::section::{MatchedSurfaceSection, SectionSide};

fn main() {
    let axis = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let a = Surface::new(
        axis.clone(),
        axis,
        vec![
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 10.0],
            [0.0, 10.0, 5.0],
            [10.0, 10.0, 20.0],
        ],
        vec![1.0; 4],
    )
    .unwrap();
    let b = Surface::new(
        Axis::new(1, vec![-3.0, -3.0, 5.0, 5.0]).unwrap(),
        Axis::new(1, vec![2.0, 2.0, 4.0, 4.0]).unwrap(),
        vec![
            [0.0, 10.0, 10.0],
            [0.0, 0.0, 8.0],
            [10.0, 10.0, 12.0],
            [10.0, 0.0, 8.0],
        ],
        vec![1.0; 4],
    )
    .unwrap();
    let section =
        MatchedSurfaceSection::new_affine(&a, &b, Direction::U, true, [true, false]).unwrap();
    let mut times = Vec::new();
    let mut counts = [0_usize; 3];
    let mut max_boundary_gap = 0.0_f64;
    for trial in 0..13 {
        counts = [0; 3];
        let start = Instant::now();
        for i in 0..1024 {
            let u = (i % 32) as f64 / 32.0 + 1.0 / 64.0;
            let v = (i / 32) as f64 / 32.0 + 1.0 / 64.0;
            let root = (8.0 - 3.0 * v) / (10.0 + 3.0 * v);
            let expected = if (u - root).abs() <= 1e-12 {
                SectionSide::Boundary
            } else if u < root {
                SectionSide::LowerParameter
            } else {
                SectionSide::UpperParameter
            };
            assert_eq!(section.classify_a([u, v]).unwrap(), expected);
            assert_eq!(
                section.classify_b([5.0 - 8.0 * v, 2.0 + 2.0 * u]).unwrap(),
                expected
            );
            counts[match expected {
                SectionSide::LowerParameter => 0,
                SectionSide::Boundary => 1,
                SectionSide::UpperParameter => 2,
            }] += 1;
        }
        let elapsed = start.elapsed().as_secs_f64() * 1000.0;
        for i in 0..=32 {
            let v = i as f64 / 32.0;
            let j = section.jet(v).unwrap();
            let uv_b = section.other_uv_jet(&j.uv).unwrap()[0];
            assert_eq!(section.classify_a(j.uv[0]).unwrap(), SectionSide::Boundary);
            assert_eq!(section.classify_b(uv_b).unwrap(), SectionSide::Boundary);
            let u = j.uv[0][0];
            assert!(section
                .face_a_jet(SectionSide::LowerParameter, u * 0.5, v)
                .is_ok());
            assert!(section
                .face_a_jet(SectionSide::UpperParameter, u * 0.5, v)
                .is_err());
            assert!(section
                .face_b_jet(SectionSide::UpperParameter, uv_b[0], (uv_b[1] + 4.0) * 0.5)
                .is_ok());
            max_boundary_gap = max_boundary_gap.max(j.max_position_gap_mm);
        }
        if trial >= 3 {
            times.push(elapsed);
        }
    }
    times.sort_by(f64::total_cmp);
    println!("fixture=WX-K100-TOP-002 status=pass paired_queries=1024 classifications=2048 warmups=3 trials=10");
    println!(
        "lower={} boundary={} upper={} mismatches=0 max_boundary_gap_mm={max_boundary_gap:.12e}",
        counts[0], counts[1], counts[2]
    );
    println!(
        "median_ms={:.6} p95_ms={:.6} competitor_comparison=untested",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
}
