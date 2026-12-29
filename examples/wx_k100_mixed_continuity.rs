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
fn trial() -> Result<[f64; 3], String> {
    let mut maxima = [0.0_f64; 3];
    for i in 0..40 {
        let x = 2. + 0.05 * i as f64;
        let a = panel([x, 4.], 0., [3, 5], [0., 1.], true)?;
        let b = panel([x, 4.], -1., [2, 2], [0., 1.], false)?;
        let t = panel([x, 4.], 1., [2, 2], [0., 1.], false)?;
        let l = panel([x - 4., 4.], 0., [2, 2], [0., 1.], false)?;
        let r = panel([x + 4., 4.], 0., [2, 2], [0., 1.], false)?;
        let order = [2, 1, 0, 1];
        let orders = std::array::from_fn::<_, 4, _>(|j| order[(j + i) % 4]);
        let matches = [
            EdgeMatch::new(Edge::VMin, &b, Edge::VMax, [0., 1.], false, orders[0]),
            EdgeMatch::new(Edge::VMax, &t, Edge::VMin, [0., 1.], false, orders[1]),
            EdgeMatch::new(Edge::UMin, &l, Edge::UMax, [0., 1.], false, orders[2]),
            EdgeMatch::new(Edge::UMax, &r, Edge::UMin, [0., 1.], false, orders[3]),
        ];
        let result = match_boundary_neighbors(&a, &matches, [0., 0., 1.])
            .map_err(|e| format!("case {i}: {e:?}"))?;
        for (edge, expected) in result.edges.iter().zip(orders) {
            assert_eq!(edge.requested_order, expected);
            assert_eq!(edge.max_normal_angle_deg.is_some(), expected >= 1);
            assert_eq!(edge.max_shape_operator_gap.is_some(), expected >= 2);
            maxima[0] = maxima[0].max(edge.max_gap_mm);
            maxima[1] = maxima[1].max(edge.max_normal_angle_deg.unwrap_or(0.));
            maxima[2] = maxima[2].max(edge.max_shape_operator_gap.unwrap_or(0.));
        }
    }
    assert!(maxima[0] <= 1e-8 && maxima[1] <= 0.1 && maxima[2] <= 1e-7);
    Ok(maxima)
}

fn main() -> Result<(), String> {
    for _ in 0..3 {
        trial()?;
    }
    let mut times = Vec::new();
    let mut maxima = [0.0_f64; 3];
    for _ in 0..10 {
        let t = Instant::now();
        for (a, b) in maxima.iter_mut().zip(trial()?) {
            *a = a.max(b);
        }
        times.push(t.elapsed().as_secs_f64() * 1000.);
    }
    times.sort_by(f64::total_cmp);
    println!("BOUNDARY-MIX001 mixed_fills=40 edges=160 G0=40 G1=80 G2=40 seam_stations=5280 warmups=3 trials=10");
    println!(
        "max_gap_mm={:.12e} max_normal_angle_deg={:.12e} max_shape_operator_gap={:.12e}",
        maxima[0], maxima[1], maxima[2]
    );
    println!(
        "median_ms={:.6} p95_nearest_rank_ms={:.6}",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
    Ok(())
}
