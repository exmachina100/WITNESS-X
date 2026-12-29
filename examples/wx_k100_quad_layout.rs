use std::time::Instant;
use witness_x::{
    boundary::{close_boundary_loop, QuadLayoutKind},
    nurbs::{Axis, IsoCurve},
};

fn edges(v: &[[f64; 3]], w: f64) -> Result<Vec<IsoCurve>, String> {
    let a = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).map_err(|e| format!("{e:?}"))?;
    (0..v.len())
        .map(|i| {
            let p = v[i];
            let q = v[(i + 1) % v.len()];
            let m = [
                (p[0] + q[0]) * 0.5,
                (p[1] + q[1]) * 0.5,
                (p[2] + q[2]) * 0.5 + 0.2,
            ];
            IsoCurve::new(a.clone(), vec![p, m, q], vec![1., w, 1.]).map_err(|e| format!("{e:?}"))
        })
        .collect()
}

fn trial() -> Result<(usize, usize, usize, f64), String> {
    let mut original = 0;
    let mut reduced = 0;
    let mut concave = 0;
    let mut gap = 0.0_f64;
    for n in [4, 6, 8, 10] {
        for i in 0..10 {
            let v: Vec<_> = (0..n)
                .map(|k| {
                    let t = 2. * std::f64::consts::PI * k as f64 / n as f64;
                    [10. * t.cos(), 10. * t.sin(), 0.2 * (2. * t).sin()]
                })
                .collect();
            let e = edges(&v, 0.9 + i as f64 * 0.01)?;
            let f = close_boundary_loop(&e, [0., 0., 1.]).map_err(|e| format!("{e:?}"))?;
            original += f.base.patches.len();
            let q = f.alternatives.first().ok_or("missing reduced layout")?;
            assert_eq!(q.kind, QuadLayoutKind::DiagonalQuads);
            assert_eq!(q.patches.len(), n / 2 - 1);
            reduced += q.patches.len();
            for r in &q.regions {
                let s = &q.patches[r.first_patch].surface;
                for j in 0..4 {
                    let a = r.vertices[j];
                    let b = r.vertices[(j + 1) % 4];
                    for k in 0..=20 {
                        let t = k as f64 / 20.;
                        let uv = match j {
                            0 => [t, 0.],
                            1 => [1., t],
                            2 => [1. - t, 1.],
                            _ => [0., 1. - t],
                        };
                        let p = s
                            .jet_ordered(uv[0], uv[1], 0)
                            .map_err(|e| format!("{e:?}"))?[0][0];
                        let q = if b == (a + 1) % n {
                            e[a].jet_ordered(t, 0).map_err(|e| format!("{e:?}"))?[0]
                        } else {
                            std::array::from_fn(|k| (1. - t) * v[a][k] + t * v[b][k])
                        };
                        gap = gap.max(
                            p.iter()
                                .zip(q)
                                .map(|(x, y)| (x - y) * (x - y))
                                .sum::<f64>()
                                .sqrt(),
                        );
                    }
                }
            }
        }
    }
    for i in 0..8 {
        let scale = 1. + i as f64 * 0.1;
        let v: Vec<_> = [[0., 0.], [6., 0.], [6., 2.], [2., 2.], [2., 6.], [0., 6.]]
            .into_iter()
            .map(|p| [scale * p[0], scale * p[1], p[0] * 0.1])
            .collect();
        let e = edges(&v, 0.9 + i as f64 * 0.01)?;
        let f = close_boundary_loop(&e, [0., 0., 1.]).map_err(|e| format!("{e:?}"))?;
        assert_eq!(f.base.kind, QuadLayoutKind::EarCornerFan);
        assert_eq!(f.base.patches.len(), 12);
        concave += f.base.patches.len();
    }
    assert!(gap <= 1e-8);
    Ok((original, reduced, concave, gap))
}
fn main() -> Result<(), String> {
    for _ in 0..3 {
        trial()?;
    }
    let mut times = Vec::new();
    let mut max_gap = 0.0_f64;
    let mut counts = (0, 0, 0);
    for _ in 0..10 {
        let now = Instant::now();
        let (o, r, c, g) = trial()?;
        counts = (o, r, c);
        max_gap = max_gap.max(g);
        times.push(now.elapsed().as_secs_f64() * 1000.);
    }
    times.sort_by(f64::total_cmp);
    println!("BOUNDARY-Q001 convex_loops=40 concave_loops=8 base_convex_patches={} reduced_patches={} concave_patches={} warmups=3 trials=10",counts.0,counts.1,counts.2);
    println!("max_reduced_boundary_diagonal_gap_mm={max_gap:.12e} median_ms={:.6} p95_nearest_rank_ms={:.6}",(times[4]+times[5])*0.5,times[9]);
    Ok(())
}
