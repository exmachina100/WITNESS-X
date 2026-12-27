//! WX-K100 EXCHANGE-008: round trip a shell and a two-face selection.
use std::time::Instant;
use witness_x::step::StepFile;

const FIXTURE: &str = include_str!("../tests/fixtures/mixed_shell.stp");

fn round_trip(source: &StepFile, roots: &[u64]) -> (StepFile, usize) {
    let part = source.export_selection(roots).unwrap();
    let copy = StepFile::parse(&part.text).unwrap();
    for id in part.included_ids {
        assert_eq!(source.entity(id).unwrap(), copy.entity(id).unwrap());
    }
    let reverse: Vec<_> = roots.iter().rev().copied().collect();
    assert_eq!(copy.export_selection(&reverse).unwrap().text, part.text);
    (copy, part.text.len())
}

fn main() {
    let mut times = Vec::new();
    let mut max_gap = 0.0_f64;
    let mut bytes = 0;
    for trial in 0..13 {
        let start = Instant::now();
        bytes = 0;
        for _ in 0..16 {
            let source = StepFile::parse(FIXTURE).unwrap();
            let (full, full_size) = round_trip(&source, &[122]);
            let (subset, subset_size) = round_trip(&source, &[121, 108]);
            bytes += full_size + subset_size;
            assert!(subset.entity(122).is_err());
            assert!(subset.entity(114).is_err());
            let plane = source.advanced_face(121).unwrap();
            let curved = source.nurbs_face(108).unwrap();
            assert_eq!(subset.advanced_face(121).unwrap(), plane);
            assert_eq!(subset.nurbs_face(108).unwrap(), curved);
            let before = source.topological_shell(122).unwrap();
            let after = full.topological_shell(122).unwrap();
            assert_eq!(before, after);
            for id in [38, 65] {
                for i in 0..=32 {
                    let t = i as f64 / 32.0;
                    let report = after.seam_report(id, t, 3).unwrap();
                    assert_eq!(before.seam_report(id, t, 3).unwrap(), report);
                    max_gap = max_gap.max(report.jet_gaps()[0]);
                }
            }
            assert!(max_gap <= 2e-8);
        }
        if trial >= 3 {
            times.push(start.elapsed().as_secs_f64() * 1000.0);
        }
    }
    times.sort_by(f64::total_cmp);
    println!("fixture=WX-K100-EXCHANGE-008 status=pass selections=32 bytes={bytes}");
    println!(
        "max_position_gap_mm={max_gap:.12e} seam_reports=1056 mismatches=0 warmups=3 trials=10"
    );
    println!(
        "median_ms={:.6} p95_ms={:.6} external_cad_comparison=untested",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
}
