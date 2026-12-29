use std::time::Instant;
use witness_x::{
    boundary::{fill_planar_closed_curve, PlaneFrame},
    nurbs::{Axis, IsoCurve},
    trim::TrimLocation,
};
fn trial() -> Result<f64, String> {
    let mut gap = 0.0_f64;
    for i in 0..40 {
        let rx = 2. + i as f64 * 0.2;
        let ry = 1. + i as f64 * 0.13;
        let f = if i % 2 == 0 {
            PlaneFrame {
                origin_mm: [3., 5., 8.],
                u_direction: [1., 0., 0.],
                v_direction: [0., 1., 0.],
            }
        } else {
            PlaneFrame {
                origin_mm: [3., 5., 8.],
                u_direction: [0., 1., 0.],
                v_direction: [0., 0., 1.],
            }
        };
        let q = [
            [rx, 0.],
            [rx, ry],
            [0., ry],
            [-rx, ry],
            [-rx, 0.],
            [-rx, -ry],
            [0., -ry],
            [rx, -ry],
            [rx, 0.],
        ];
        let p = q
            .iter()
            .map(|[u, v]| {
                std::array::from_fn(|k| {
                    f.origin_mm[k] + u * f.u_direction[k] + v * f.v_direction[k]
                })
            })
            .collect();
        let w = 1. / 2.0_f64.sqrt();
        let c = IsoCurve::new(
            Axis::new(2, vec![0., 0., 0., 1., 1., 2., 2., 3., 3., 4., 4., 4.])
                .map_err(|e| format!("{e:?}"))?,
            p,
            vec![1., w, 1., w, 1., w, 1., w, 1.],
        )
        .map_err(|e| format!("{e:?}"))?;
        let r = fill_planar_closed_curve(&c, f).map_err(|e| format!("{e:?}"))?;
        assert_eq!(
            r.classify([0., 0.]).map_err(|e| format!("{e:?}"))?,
            TrimLocation::Inside
        );
        assert_eq!(
            r.classify([rx * 1.2, 0.]).map_err(|e| format!("{e:?}"))?,
            TrimLocation::Outside
        );
        for k in 0..4 {
            for j in 0..=20 {
                let t = k as f64 + j as f64 / 20.;
                let p = r.boundary_jet(k, t).map_err(|e| format!("{e:?}"))?[0];
                let q = c.jet_ordered(t, 0).map_err(|e| format!("{e:?}"))?[0];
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
    assert!(gap <= 1e-8);
    Ok(gap)
}
fn main() -> Result<(), String> {
    for _ in 0..3 {
        trial()?;
    }
    let mut times = Vec::new();
    let mut gap = 0.0_f64;
    for _ in 0..10 {
        let t = Instant::now();
        gap = gap.max(trial()?);
        times.push(t.elapsed().as_secs_f64() * 1000.);
    }
    times.sort_by(f64::total_cmp);
    println!(
        "BOUNDARY-C001 closed_rational_loops=40 native_boundary_samples=3360 warmups=3 trials=10"
    );
    println!(
        "max_boundary_gap_mm={gap:.12e} median_ms={:.6} p95_nearest_rank_ms={:.6}",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
    Ok(())
}
