use std::time::Instant;
use witness_x::{
    boundary::{bridge_g1, bridge_g2},
    network::Edge,
    nurbs::{Axis, Surface},
};
fn panel(y: f64, s: f64, w: f64, flip: bool) -> Result<Surface, String> {
    let u = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).map_err(|e| format!("{e:?}"))?;
    let v = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).map_err(|e| format!("{e:?}"))?;
    let p = (0..3)
        .flat_map(|j| {
            (0..3).map(move |i| {
                let x = if flip { 2 - i } else { i };
                let dy = j as f64 * 0.5;
                [
                    x as f64 * 5. * s,
                    (y + dy) * s,
                    (0.2 * (y + dy) + 0.04 * (j * j) as f64 + if x == 1 { 0.4 } else { 0. }) * s,
                ]
            })
        })
        .collect();
    Surface::new(u, v, p, vec![1., w, 1., 1., w, 1., 1., w, 1.]).map_err(|e| format!("{e:?}"))
}
fn trial() -> Result<(f64, f64, f64), String> {
    let mut gap = 0.0_f64;
    let mut angle = 0.0_f64;
    let mut curvature = 0.0_f64;
    for w in [0.8, 0.85, 0.9, 0.95, 1.] {
        for i in 0..8 {
            let scale = 1. + i as f64 * 0.2;
            let a = panel(0., scale, w, false)?;
            let b = panel(3., scale, w, i % 2 == 1)?;
            let g = bridge_g1(
                &a,
                Edge::VMax,
                &b,
                Edge::VMin,
                i % 2 == 1,
                [2., 2.],
                [0., 0., 1.],
            )
            .map_err(|e| format!("{e:?}"))?;
            let h = bridge_g2(
                &a,
                Edge::VMax,
                &b,
                Edge::VMin,
                i % 2 == 1,
                [2., 2.],
                [0., 0., 1.],
            )
            .map_err(|e| format!("{e:?}"))?;
            gap = gap.max(g.max_position_gap_mm).max(h.max_position_gap_mm);
            angle = angle
                .max(g.max_normal_angle_deg)
                .max(h.max_normal_angle_deg);
            curvature = curvature.max(h.max_shape_operator_gap);
        }
    }
    assert!(gap <= 1e-8 && angle <= 0.1 && curvature <= 1e-7);
    Ok((gap, angle, curvature))
}
fn main() -> Result<(), String> {
    for _ in 0..3 {
        trial()?;
    }
    let mut times = Vec::new();
    let mut gap = 0.0_f64;
    let mut angle = 0.0_f64;
    let mut curve = 0.0_f64;
    for _ in 0..10 {
        let time = Instant::now();
        let (g, a, c) = trial()?;
        gap = gap.max(g);
        angle = angle.max(a);
        curve = curve.max(c);
        times.push(time.elapsed().as_secs_f64() * 1000.);
    }
    times.sort_by(f64::total_cmp);
    println!("BOUNDARY-G12 bridges_per_trial=80 seam_stations_per_trial=5280 warmups=3 trials=10");
    println!("max_position_gap_mm={gap:.12e} max_normal_angle_deg={angle:.12e} max_shape_operator_gap={curve:.12e}");
    println!(
        "median_ms={:.6} p95_nearest_rank_ms={:.6}",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
    Ok(())
}
