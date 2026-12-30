//! Complete native multi-body planar-solid Boolean workload, matched inputs.
use std::{hint::black_box, time::Instant};
use witness_x::orthogonal::{BooleanOp, Box3, OrthogonalSolid};

fn cell(i: usize) -> Box3 {
    let x = i % 16;
    let y = (i / 16 + x * 3) % 16;
    let z = (i / 16 * 5 + x * 7) % 16;
    let lo = [x, y, z].map(|x| 2.0 * x as f64 - 20.0);
    Box3::new(lo, lo.map(|x| x + 1.0)).unwrap()
}
fn workload(boxes: &[Box3]) -> [OrthogonalSolid; 4] {
    let n = boxes.len();
    let full = OrthogonalSolid::from_boxes(boxes).unwrap();
    let a = OrthogonalSolid::from_boxes(&boxes[..3 * n / 4]).unwrap();
    let b = OrthogonalSolid::from_boxes(&boxes[n / 4..]).unwrap();
    [
        full,
        a.boolean(&b, BooleanOp::Union).unwrap(),
        a.boolean(&b, BooleanOp::Intersection).unwrap(),
        a.boolean(&b, BooleanOp::Difference).unwrap(),
    ]
}
fn signature(results: &[OrthogonalSolid; 4], n: usize) -> u64 {
    let mut h = 0xcbf29ce484222325u64;
    for (s, count) in results.iter().zip([n, n, n / 2, n / 4]) {
        assert_eq!(s.body_count(), count);
        assert_eq!(s.shell_count(), count);
        assert_eq!(s.volume_mm3(), count as f64);
        assert_eq!(s.area_mm2(), 6. * count as f64);
        assert_eq!(s.faces().len(), 6 * count);
        for byte in s.encode_wxos() {
            h = (h ^ u64::from(byte)).wrapping_mul(0x100000001b3);
        }
        for face in s.faces() {
            for v in face.vertices().iter().flatten() {
                h = (h ^ v.to_bits()).wrapping_mul(0x100000001b3);
            }
        }
    }
    h
}
fn main() {
    for n in [4, 32, 128] {
        let boxes: Vec<_> = (0..n).map(cell).collect();
        let mut elapsed = Vec::new();
        let expected = signature(&workload(&boxes), n);
        for trial in 0..13 {
            let start = Instant::now();
            let results = black_box(workload(black_box(&boxes)));
            let ms = start.elapsed().as_secs_f64() * 1000.0;
            assert_eq!(signature(&results, n), expected);
            if trial >= 3 {
                elapsed.push(ms);
            }
        }
        elapsed.sort_by(f64::total_cmp);
        println!(
            "boxes={n} median_ms={:.6} p95_ms={:.6} signature={expected:016x}",
            (elapsed[4] + elapsed[5]) / 2.,
            elapsed[9]
        );
    }
}
