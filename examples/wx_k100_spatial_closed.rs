use std::time::Instant;
use witness_x::{
    boundary::{fill_spatial_closed_curve, PlaneFrame},
    nurbs::{Axis, IsoCurve},
    trim::TrimLocation,
};
#[derive(Default)]
struct Evidence {
    patches: usize,
    samples: usize,
    boundary_gap: f64,
    internal_gap: f64,
    center_angle: f64,
    center_shape_gap: f64,
}
fn trial() -> Result<Evidence, String> {
    let mut e = Evidence::default();
    let f = PlaneFrame {
        origin_mm: [2., 4., 8.],
        u_direction: [1., 0., 0.],
        v_direction: [0., 1., 0.],
    };
    for i in 0..40 {
        let rx = 3. + i as f64 * 0.13;
        let ry = 2. + i as f64 * 0.11;
        let h = 0.3 + i as f64 * 0.04;
        let mut p = vec![
            [rx, 0., h],
            [rx, ry, 0.4 * h],
            [0., ry, -h],
            [-rx, ry, 0.2 * h],
            [-rx, 0., h],
            [-rx, -ry, 0.3 * h],
            [0., -ry, -h],
            [rx, -ry, -0.6 * h],
            [rx, 0., h],
        ];
        for point in &mut p {
            for (k, v) in point.iter_mut().enumerate() {
                *v += f.origin_mm[k];
            }
        }
        if i % 2 == 1 {
            p.reverse();
        }
        let w = 1. / 2.0_f64.sqrt();
        let c = IsoCurve::new(
            Axis::new(2, vec![-2., -2., -2., 0., 0., 2., 2., 5., 5., 9., 9., 9.])
                .map_err(|e| format!("{e:?}"))?,
            p,
            vec![1., w, 1., w, 1., w, 1., w, 1.],
        )
        .map_err(|e| format!("{e:?}"))?;
        let fill = fill_spatial_closed_curve(&c, f, [0., 0.], 0.4).map_err(|e| e.to_string())?;
        assert_eq!(
            fill.center
                .domain()
                .classify([0., 0.])
                .map_err(|e| format!("{e:?}"))?,
            TrimLocation::Inside
        );
        e.patches += fill.ring.len();
        e.internal_gap = e.internal_gap.max(fill.max_internal_gap_mm);
        e.center_angle = e.center_angle.max(fill.max_center_normal_angle_deg);
        e.center_shape_gap = e.center_shape_gap.max(fill.max_center_shape_operator_gap);
        for r in &fill.ring {
            let [a, b] = r.source_range;
            for j in 0..=20 {
                let t = if j == 20 {
                    b
                } else {
                    a + (b - a) * j as f64 / 20.
                };
                let x = c.jet_ordered(t, 0).map_err(|e| format!("{e:?}"))?[0];
                let y = r
                    .patch
                    .surface
                    .jet_ordered(t, 0., 0)
                    .map_err(|e| format!("{e:?}"))?[0][0];
                e.boundary_gap = e.boundary_gap.max(
                    x.iter()
                        .zip(y)
                        .map(|(a, b)| (a - b).powi(2))
                        .sum::<f64>()
                        .sqrt(),
                );
                e.samples += 1;
            }
        }
    }
    assert!(
        e.boundary_gap <= 1e-8
            && e.internal_gap <= 1e-8
            && e.center_angle <= 0.1
            && e.center_shape_gap <= 1e-7
    );
    Ok(e)
}
fn main() -> Result<(), String> {
    for _ in 0..3 {
        trial()?;
    }
    let mut times = Vec::new();
    let mut e = Evidence::default();
    for _ in 0..10 {
        let t = Instant::now();
        e = trial()?;
        times.push(t.elapsed().as_secs_f64() * 1000.);
    }
    times.sort_by(f64::total_cmp);
    println!(
        "BOUNDARY-SP001 spatial_loops=40 ring_patches={} boundary_samples={} warmups=3 trials=10",
        e.patches, e.samples
    );
    println!("max_boundary_gap_mm={:.12e} max_internal_gap_mm={:.12e} max_center_angle_deg={:.12e} max_center_shape_operator_gap={:.12e} median_ms={:.6} p95_nearest_rank_ms={:.6}",
        e.boundary_gap,e.internal_gap,e.center_angle,e.center_shape_gap,(times[4]+times[5])*0.5,times[9]);
    Ok(())
}
