//! Bounded N-sided rational corner-fan fixture, not arbitrary Class-A fill.
use std::time::Instant;
use witness_x::{
    boundary::fill_n_sided,
    nurbs::{Axis, IsoCurve},
};
fn trial() -> Result<(usize, f64, f64), Box<dyn std::error::Error>> {
    let a = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).map_err(|e| format!("{e:?}"))?;
    let mut patches = 0;
    let mut gap = 0.0_f64;
    let mut min_normal = f64::INFINITY;
    for count in [3, 5, 6, 8, 12] {
        for k in 0..8 {
            let s = 1. + k as f64 * 0.1;
            let pts: Vec<_> = (0..count)
                .map(|i| {
                    let t = 2. * std::f64::consts::PI * i as f64 / count as f64;
                    [
                        10. * s * t.cos(),
                        10. * s * t.sin(),
                        0.5 * s * (2. * t).sin(),
                    ]
                })
                .collect();
            let e: Vec<_> = (0..count)
                .map(|i| {
                    let p = pts[i];
                    let q = pts[(i + 1) % count];
                    let m = [
                        (p[0] + q[0]) * 0.5,
                        (p[1] + q[1]) * 0.5,
                        (p[2] + q[2]) * 0.5 + 0.75 * s,
                    ];
                    IsoCurve::new(
                        a.clone(),
                        vec![p, m, q],
                        vec![1., 0.86 + k as f64 * 0.02, 1.],
                    )
                    .map_err(|e| format!("{e:?}"))
                })
                .collect::<Result<_, _>>()?;
            let f = fill_n_sided(&e, [0., 0., 1.]).map_err(|e| format!("{e:?}"))?;
            patches += f.patches.len();
            for i in 0..count {
                let cur = &f.patches[i];
                min_normal = min_normal.min(cur.projected_normal_lower_bound);
                let p = &cur.surface;
                let next = &f.patches[(i + 1) % count].surface;
                for j in 0..=20 {
                    let x = j as f64 / 20.;
                    let u = 0.5 * x;
                    let v = 0.5 + 0.5 * x;
                    let pair = [
                        (
                            p.jet_ordered(u, 0.5, 0),
                            e[i].jet_ordered(u, 0).map(|j| {
                                let mut r = [[[0.; 3]; 4]; 4];
                                r[0][0] = j[0];
                                r
                            }),
                        ),
                        (
                            p.jet_ordered(0., v, 0),
                            e[(i + count - 1) % count]
                                .jet_ordered(1. - 0.5 * x, 0)
                                .map(|j| {
                                    let mut r = [[[0.; 3]; 4]; 4];
                                    r[0][0] = j[0];
                                    r
                                }),
                        ),
                        (p.jet_ordered(0.5, v, 0), next.jet_ordered(u, 1., 0)),
                    ];
                    for (p, q) in pair {
                        let p = p.map_err(|e| format!("{e:?}"))?[0][0];
                        let q = q.map_err(|e| format!("{e:?}"))?[0][0];
                        gap = gap.max(
                            p.iter()
                                .zip(q)
                                .map(|(a, b)| (a - b) * (a - b))
                                .sum::<f64>()
                                .sqrt(),
                        );
                    }
                }
            }
        }
    }
    assert!(gap <= 1e-8 && min_normal > 0.);
    Ok((patches, gap, min_normal))
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    for _ in 0..3 {
        trial()?;
    }
    let mut times = Vec::new();
    let mut count = 0;
    let mut gap = 0.0_f64;
    let mut normal = f64::INFINITY;
    for _ in 0..10 {
        let start = Instant::now();
        let (n, g, m) = trial()?;
        count = n;
        gap = gap.max(g);
        normal = normal.min(m);
        times.push(start.elapsed().as_secs_f64() * 1000.);
    }
    times.sort_by(f64::total_cmp);
    println!(
        "BOUNDARY-N001 loops=40 patches={count} edge_spoke_samples={} warmups=3 trials=10",
        count * 63
    );
    println!("max_boundary_spoke_gap_mm={gap:.12e} min_projected_normal_bound={normal:.12e}");
    println!(
        "median_ms={:.6} p95_nearest_rank_ms={:.6}",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
    Ok(())
}
