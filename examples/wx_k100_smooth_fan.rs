use std::time::Instant;
use witness_x::{
    boundary::{fill_n_sided, smooth_corner_fan},
    nurbs::{Axis, IsoCurve},
};
type Metrics = (f64, f64, f64, f64);
fn fan(n: usize, scale: f64, bulge: f64) -> Result<Vec<IsoCurve>, String> {
    let a = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).map_err(|e| format!("{e:?}"))?;
    let v: Vec<_> = (0..n)
        .map(|i| {
            let t = 2. * std::f64::consts::PI * i as f64 / n as f64;
            [10. * scale * t.cos(), 10. * scale * t.sin(), 0.]
        })
        .collect();
    (0..n)
        .map(|i| {
            let p = v[i];
            let q = v[(i + 1) % n];
            let m = [
                (p[0] + q[0]) * 0.5,
                (p[1] + q[1]) * 0.5,
                bulge * (1. + i as f64 * 0.1),
            ];
            IsoCurve::new(a.clone(), vec![p, m, q], vec![1.; 3]).map_err(|e| format!("{e:?}"))
        })
        .collect()
}
fn trial() -> Result<Metrics, String> {
    let mut before = 0.0_f64;
    let mut gap = 0.0_f64;
    let mut normal = 0.0_f64;
    let mut curve = 0.0_f64;
    for n in [4, 5, 6, 8] {
        for k in 0..2 {
            let base = fill_n_sided(
                &fan(n, 1. + k as f64 * 0.2, 0.1 + k as f64 * 0.03)?,
                [0., 0., 1.],
            )
            .map_err(|e| format!("{e:?}"))?;
            for order in [1, 2] {
                let s =
                    smooth_corner_fan(&base, order, [0., 0., 1.]).map_err(|e| format!("{e:?}"))?;
                before = before.max(s.worst_input_normal_angle_deg);
                gap = gap
                    .max(s.max_boundary_gap_mm)
                    .max(s.max_seam_position_gap_mm);
                normal = normal.max(s.max_normal_angle_deg);
                if let Some(q) = s.max_shape_operator_gap {
                    curve = curve.max(q);
                }
            }
        }
    }
    assert!(before > 0.01 && gap <= 1e-8 && normal <= 0.1 && curve <= 1e-7);
    Ok((before, gap, normal, curve))
}
fn main() -> Result<(), String> {
    for _ in 0..3 {
        trial()?;
    }
    let mut t = Vec::new();
    let mut m = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    for _ in 0..10 {
        let now = Instant::now();
        let (b, g, n, c) = trial()?;
        m = (m.0.max(b), m.1.max(g), m.2.max(n), m.3.max(c));
        t.push(now.elapsed().as_secs_f64() * 1000.);
    }
    t.sort_by(f64::total_cmp);
    println!("BOUNDARY-S001 fans_per_trial=16 G1=8 G2=8 warmups=3 trials=10");
    println!("max_input_crease_deg={:.12e} max_boundary_seam_gap_mm={:.12e} max_normal_angle_deg={:.12e} max_shape_operator_gap={:.12e}",m.0,m.1,m.2,m.3);
    println!(
        "median_ms={:.6} p95_nearest_rank_ms={:.6}",
        (t[4] + t[5]) * 0.5,
        t[9]
    );
    Ok(())
}
