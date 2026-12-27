//! WX-K100 EXCHANGE-004: orthogonal STEP boundary reconstruction.
use std::time::Instant;
use witness_x::orthogonal::{BooleanOp, Box3, OrthogonalSolid, PointLocation};
use witness_x::step::{export_orthogonal, StepFile};

fn box_at(lo: [f64; 3], hi: [f64; 3]) -> OrthogonalSolid {
    OrthogonalSolid::from_boxes(&[Box3::new(lo, hi).unwrap()]).unwrap()
}

fn main() {
    let mut times = Vec::new();
    let mut bytes = 0;
    let mut faces = 0;
    let mut area_error = 0.0_f64;
    let mut volume_error = 0.0_f64;
    for trial in 0..13 {
        let start = Instant::now();
        bytes = 0;
        faces = 0;
        for i in 0..8 {
            let x = 10.0 * i as f64;
            let outer = box_at([x, 0., 0.], [x + 4., 4., 4.]);
            let l = box_at([x, 0., 0.], [x + 4., 2., 2.])
                .boolean(&box_at([x, 2., 0.], [x + 2., 4., 2.]), BooleanOp::Union)
                .unwrap();
            let hole = outer
                .boolean(
                    &box_at([x + 1., 1., -1.], [x + 3., 3., 5.]),
                    BooleanOp::Difference,
                )
                .unwrap();
            let cavity = outer
                .boolean(
                    &box_at([x + 1., 1., 1.], [x + 3., 3., 3.]),
                    BooleanOp::Difference,
                )
                .unwrap();
            for (s, area, volume, shells, genus) in [
                (l, 56., 24., 1, 0),
                (hole, 120., 48., 1, 1),
                (cavity, 120., 56., 2, 0),
            ] {
                let expected = s.compact().unwrap();
                let data = export_orthogonal(&s).unwrap();
                bytes += data.len();
                let f = StepFile::parse(&data).unwrap();
                let t = f.solid(f.solid_ids()[0]).unwrap();
                assert_eq!(expected, t);
                assert_eq!(data, export_orthogonal(&t).unwrap());
                let topology = t.topology().unwrap();
                assert_eq!(topology.shells.len(), shells);
                assert_eq!(
                    topology.shells.iter().map(|s| s.genus).sum::<usize>(),
                    genus
                );
                faces += topology.faces.len();
                area_error = area_error.max((t.area_mm2() - area).abs());
                volume_error = volume_error.max((t.volume_mm3() - volume).abs());
                assert!(area_error <= 1e-8 && volume_error <= 1e-8);
                assert_eq!(
                    t.classify([x + 0.5, 0.5, 0.5]).unwrap(),
                    PointLocation::Inside
                );
                assert_eq!(
                    t.classify([x - 0.5, 0.5, 0.5]).unwrap(),
                    PointLocation::Outside
                );
            }
        }
        if trial >= 3 {
            times.push(start.elapsed().as_secs_f64() * 1000.0);
        }
    }
    times.sort_by(f64::total_cmp);
    println!(
        "fixture=WX-K100-EXCHANGE-004 status=pass solids=24 faces={faces} warmups=3 trials=10"
    );
    println!("roundtrip_mismatches=0 total_step_bytes={bytes} max_area_error_mm2={area_error:.12e} max_volume_error_mm3={volume_error:.12e}");
    println!(
        "median_ms={:.6} p95_ms={:.6} external_cad_roundtrip=untested",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
}
