//! Native rational four-edge construction, bounded admitted fixture.
use std::time::Instant;
use witness_x::{
    boundary::coons_patch,
    nurbs::{Axis, IsoCurve},
};

fn trial() -> Result<(f64, f64), Box<dyn std::error::Error>> {
    let axis = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).map_err(|e| format!("{e:?}"))?;
    let mut max_gap = 0.0_f64;
    let mut min_normal = f64::INFINITY;
    for k in 0..40 {
        let w = 0.8 + (k % 5) as f64 * 0.05;
        let s = 1. + (k / 5) as f64 * 0.25;
        let p = |x: f64, y: f64, z: f64| [x * s, y * s, z * s];
        let c = |p: [[f64; 3]; 3]| {
            IsoCurve::new(axis.clone(), p.to_vec(), vec![1., w, 1.]).map_err(|e| format!("{e:?}"))
        };
        let b = c([p(0., 0., 0.), p(5., 0., 1.), p(10., 0., 0.)])?;
        let t = c([p(0., 8., 0.), p(5., 8., 2.), p(10., 8., 0.)])?;
        let l = c([p(0., 0., 0.), p(0., 4., 0.5), p(0., 8., 0.)])?;
        let r = c([p(10., 0., 0.), p(10., 4., 1.5), p(10., 8., 0.)])?;
        let patch = coons_patch(&b, &t, &l, &r, [0., 0., 1.]).map_err(|e| format!("{e:?}"))?;
        min_normal = min_normal.min(patch.projected_normal_lower_bound);
        let surf = patch.surface;
        for i in 0..=20 {
            let f = i as f64 / 20.;
            for (uv, curve) in [([f, 0.], &b), ([f, 1.], &t), ([0., f], &l), ([1., f], &r)] {
                let p = surf
                    .jet_ordered(uv[0], uv[1], 0)
                    .map_err(|e| format!("{e:?}"))?[0][0];
                let q = curve.jet_ordered(f, 0).map_err(|e| format!("{e:?}"))?[0];
                let gap = p
                    .iter()
                    .zip(q)
                    .map(|(a, b)| (a - b) * (a - b))
                    .sum::<f64>()
                    .sqrt();
                max_gap = max_gap.max(gap);
            }
        }
    }
    assert!(max_gap <= 1e-8 && min_normal > 0.);
    Ok((max_gap, min_normal))
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    for _ in 0..3 {
        trial()?;
    }
    let mut times = Vec::new();
    let mut gap = 0.0_f64;
    let mut normal = f64::INFINITY;
    for _ in 0..10 {
        let start = Instant::now();
        let (g, n) = trial()?;
        times.push(start.elapsed().as_secs_f64() * 1000.);
        gap = gap.max(g);
        normal = normal.min(n);
    }
    times.sort_by(f64::total_cmp);
    println!("BOUNDARY-001 patches_per_trial=40 boundary_samples=3360 warmups=3 trials=10");
    println!("max_boundary_gap_mm={gap:.12e} min_projected_normal_bound={normal:.12e}");
    println!(
        "median_ms={:.6} p95_nearest_rank_ms={:.6}",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
    Ok(())
}
