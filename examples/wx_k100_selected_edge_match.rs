use std::time::Instant;
use witness_x::{
    boundary::{match_boundary_neighbors, EdgeMatch},
    network::Edge,
    nurbs::{Axis, Surface},
};
fn panel(
    [x0, dx]: [f64; 2],
    y0: f64,
    [du, dv]: [usize; 2],
    ur: [f64; 2],
    bump: bool,
) -> Result<Surface, String> {
    let u = Axis::new(
        du,
        vec![ur[0]; du + 1]
            .into_iter()
            .chain(vec![ur[1]; du + 1])
            .collect(),
    )
    .map_err(|e| format!("{e:?}"))?;
    let v = Axis::new(
        dv,
        vec![0.; dv + 1]
            .into_iter()
            .chain(vec![1.; dv + 1])
            .collect(),
    )
    .map_err(|e| format!("{e:?}"))?;
    let d = du as f64;
    let e = dv as f64;
    let mut p = Vec::new();
    for j in 0..=dv {
        for i in 0..=du {
            let x = x0 + dx * i as f64 / d;
            let y = y0 + j as f64 / e;
            let y2 = y0 * y0
                + 2. * y0 * j as f64 / e
                + (j * j.saturating_sub(1)) as f64 / (e * (e - 1.));
            let x2 = x0 * x0
                + 2. * x0 * dx * i as f64 / d
                + dx * dx * (i * i.saturating_sub(1)) as f64 / (d * (d - 1.));
            let z = 0.1 * y
                + 0.03 * y2
                + 0.01 * x2
                + if bump && i > 0 && i < du && (j == 1 || j == 2) {
                    0.3
                } else {
                    0.
                };
            p.push([x, y, z]);
        }
    }
    Surface::new(u, v, p, vec![1.; (du + 1) * (dv + 1)]).map_err(|e| format!("{e:?}"))
}
fn trial() -> Result<[f64; 4], String> {
    let mut m = [0.0_f64; 4];
    for order in [1, 2] {
        for i in 0..20 {
            let shift = i as f64 * 0.05;
            let reverse = i % 2 == 1;
            let a = panel([2. + shift, 4.], 0., [3, 5], [0., 1.], true)?;
            let b = if reverse {
                panel([10., -10.], -1., [2, 2], [0., 10.], false)?
            } else {
                panel([0., 10.], -1., [2, 2], [0., 10.], false)?
            };
            let range = if reverse {
                [4. - shift, 8. - shift]
            } else {
                [2. + shift, 6. + shift]
            };
            let r = match_boundary_neighbors(
                &a,
                &[EdgeMatch::new(
                    Edge::VMin,
                    &b,
                    Edge::VMax,
                    range,
                    reverse,
                    order,
                )],
                [0., 0., 1.],
            )
            .map_err(|e| format!("{e:?}"))?;
            let q = &r.edges[0];
            m[0] = m[0].max(q.max_gap_mm);
            m[1] = m[1].max(q.max_normal_angle_deg.unwrap_or(0.));
            m[2] = m[2].max(q.max_shape_operator_gap.unwrap_or(0.));
            m[3] = m[3].max(r.max_protected_edge_gap_mm);
        }
    }
    assert!(m[0] <= 1e-8 && m[1] <= 0.1 && m[2] <= 1e-7 && m[3] <= 1e-8);
    Ok(m)
}
fn main() -> Result<(), String> {
    for _ in 0..3 {
        trial()?;
    }
    let mut times = Vec::new();
    let mut m = [0.0_f64; 4];
    for _ in 0..10 {
        let now = Instant::now();
        let r = trial()?;
        for (a, b) in m.iter_mut().zip(r) {
            *a = a.max(b);
        }
        times.push(now.elapsed().as_secs_f64() * 1000.);
    }
    times.sort_by(f64::total_cmp);
    println!("BOUNDARY-M001 partial_matches_per_trial=40 G1=20 G2=20 seam_stations=1320 warmups=3 trials=10");
    println!("max_gap_mm={:.12e} max_normal_angle_deg={:.12e} max_shape_operator_gap={:.12e} max_protected_edge_gap_mm={:.12e}",m[0],m[1],m[2],m[3]);
    println!(
        "median_ms={:.6} p95_nearest_rank_ms={:.6}",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
    Ok(())
}
