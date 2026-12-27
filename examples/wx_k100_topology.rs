//! WX-K100 TOP-001: concave planar region with exact rational circular hole.
use std::time::Instant;
use witness_x::nurbs::Axis;
use witness_x::trim::{MonotoneTrimLoop, MonotoneTrimRegion, TrimLocation, UvCurve};

const BOUNDS: [[f64; 2]; 2] = [[0.0, 1.0]; 2];
const CENTER: [f64; 2] = [0.25, 0.5625];
const RADIUS: f64 = 0.0625;
const SAMPLES: usize = 4096;

fn fixture() -> MonotoneTrimRegion {
    let points = [
        [0.125, 0.125],
        [0.875, 0.125],
        [0.875, 0.875],
        [0.625, 0.875],
        [0.625, 0.375],
        [0.375, 0.375],
        [0.375, 0.875],
        [0.125, 0.875],
    ];
    let axis = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let arcs = (0..points.len())
        .map(|i| {
            UvCurve::new(
                axis.clone(),
                vec![points[i], points[(i + 1) % points.len()]],
                vec![1.0; 2],
            )
            .unwrap()
        })
        .collect();
    let outer = MonotoneTrimLoop::new(BOUNDS, arcs).unwrap();
    let axis = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let directions = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]];
    let point = |d: [f64; 2]| [CENTER[0] + RADIUS * d[0], CENTER[1] + RADIUS * d[1]];
    let circle = (0..4)
        .map(|i| {
            let a = directions[i];
            let b = directions[(i + 1) % 4];
            UvCurve::new(
                axis.clone(),
                vec![point(a), point([a[0] + b[0], a[1] + b[1]]), point(b)],
                vec![1.0, std::f64::consts::FRAC_1_SQRT_2, 1.0],
            )
            .unwrap()
        })
        .collect();
    let hole = MonotoneTrimLoop::new(BOUNDS, circle).unwrap();
    MonotoneTrimRegion::new(outer, vec![hole]).unwrap()
}

fn expected(p: [f64; 2]) -> TrimLocation {
    let [x, y] = p;
    let outer = (0.125..0.875).contains(&x) && (0.125..0.875).contains(&y);
    let notch = (0.375..0.625).contains(&x) && y > 0.375;
    let hole = (x - CENTER[0]).hypot(y - CENTER[1]) < RADIUS;
    if outer && !notch && !hole {
        TrimLocation::Inside
    } else {
        TrimLocation::Outside
    }
}

fn main() {
    let mut admission = Vec::new();
    let mut classification = Vec::new();
    let mut count = 0;
    for trial in 0..13 {
        let start = Instant::now();
        let region = fixture();
        let setup = start.elapsed().as_secs_f64() * 1000.0;
        let start = Instant::now();
        count = 0;
        for i in 0..SAMPLES {
            let p = [
                (i % 64) as f64 / 64.0 + 1.0 / 128.0,
                (i / 64) as f64 / 64.0 + 1.0 / 128.0,
            ];
            let actual = region.classify(p).unwrap();
            assert_eq!(actual, expected(p));
            count += usize::from(actual == TrimLocation::Inside);
        }
        let elapsed = start.elapsed().as_secs_f64() * 1000.0;
        // Independent exact cardinal boundary points.
        for p in [
            [CENTER[0] + RADIUS, CENTER[1]],
            [CENTER[0], CENTER[1] + RADIUS],
            [CENTER[0] - RADIUS, CENTER[1]],
            [CENTER[0], CENTER[1] - RADIUS],
        ] {
            assert_eq!(region.classify(p).unwrap(), TrimLocation::Boundary);
        }
        if trial >= 3 {
            admission.push(setup);
            classification.push(elapsed);
        }
    }
    admission.sort_by(f64::total_cmp);
    classification.sort_by(f64::total_cmp);
    println!("fixture=WX-K100-TOP-001 status=pass samples_per_trial={SAMPLES} inside={count} warmups=3 trials=10");
    println!(
        "admission_median_ms={:.6} admission_p95_ms={:.6}",
        (admission[4] + admission[5]) * 0.5,
        admission[9]
    );
    println!(
        "classification_median_ms={:.6} classification_p95_ms={:.6}",
        (classification[4] + classification[5]) * 0.5,
        classification[9]
    );
    println!("mismatches=0 competitor_comparison=untested");
}
