//! Bounded native trimmed-edge G1/G2 benchmark. Independent source-space
//! validation is performed by the kernel, against the original trim pcurve.
use std::time::Instant;
use witness_x::{
    boundary::{match_trimmed_neighbors, trim_edge_strip, TrimEdgeMatch},
    network::Edge,
    nurbs::{Axis, Surface},
    refine::{elevate_degree, reparameterize, Direction, UvAffineMap},
    trim::{FreeTrimRegion, UvCurve},
};

fn axis(degree: usize, [lo, hi]: [f64; 2]) -> Axis {
    Axis::new(
        degree,
        [vec![lo; degree + 1], vec![hi; degree + 1]].concat(),
    )
    .unwrap()
}
fn face(rational: bool) -> FreeTrimRegion {
    let mut p = vec![];
    for j in 0..3 {
        for i in 0..3 {
            p.push([
                2. + 3. * i as f64,
                10. + 5. * j as f64,
                0.25 * (i * j) as f64 + if j == 2 { 0.2 } else { 0. },
            ]);
        }
    }
    let support = Surface::new(axis(2, [2., 8.]), axis(2, [10., 20.]), p, vec![1.; 9]).unwrap();
    let points = [[3., 13.], [7., 13.], [7., 18.], [3., 18.]];
    let mut outer: Vec<_> = (0..4)
        .map(|i| {
            UvCurve::new(
                axis(1, [-2., 4.]),
                vec![points[i], points[(i + 1) % 4]],
                vec![1.; 2],
            )
            .unwrap()
        })
        .collect();
    outer[0] = UvCurve::new(
        axis(2, [-2., 4.]),
        vec![points[0], [5., 12.], points[1]],
        vec![1., if rational { 0.65 } else { 1. }, 1.],
    )
    .unwrap();
    FreeTrimRegion::new(support, outer, vec![]).unwrap()
}
fn trial() -> [f64; 4] {
    let mut max = [0.0_f64; 4];
    for order in [1, 2] {
        for i in 0..20 {
            let reverse = i % 2 == 1;
            let rational = i % 4 >= 2;
            let neighbor = face(rational);
            let span = [-1.75 + i as f64 * 0.015, 3.25 - i as f64 * 0.01];
            let offset = 0.5 + i as f64 * 0.005;
            let mut candidate = trim_edge_strip(&neighbor, 0, 0, span, [0., -offset]).unwrap();
            while candidate.axes().1.degree() < 5 {
                candidate = elevate_degree(&candidate, Direction::V).unwrap();
            }
            let mut poles = candidate.poles().to_vec();
            let nu = candidate.axes().0.pole_count();
            poles[2 * nu + 2][2] += 0.03;
            poles[nu + 2][2] -= 0.025;
            candidate = Surface::new(
                candidate.axes().0.clone(),
                candidate.axes().1.clone(),
                poles,
                candidate.weights().to_vec(),
            )
            .unwrap();
            if reverse {
                let map = UvAffineMap::new(
                    [span, [0., 1.]],
                    [[5., 12.], [0., 1.]],
                    false,
                    [true, false],
                )
                .unwrap();
                candidate = reparameterize(&candidate, &map).unwrap();
            }
            let direction = if reverse { [0., 0., 1.] } else { [0., 0., -1.] };
            let m = TrimEdgeMatch::new(
                Edge::VMin,
                &neighbor,
                0,
                0,
                span,
                reverse,
                order,
                [0., offset],
            );
            let r = match_trimmed_neighbors(&candidate, &[m], direction)
                .unwrap_or_else(|e| panic!("order={order} case={i}: {e:?}"));
            let q = &r.edges[0];
            max[0] = max[0].max(q.max_gap_mm);
            max[1] = max[1].max(q.max_normal_angle_deg.unwrap_or(0.));
            max[2] = max[2].max(q.max_shape_operator_gap.unwrap_or(0.));
            max[3] = max[3].max(r.max_protected_edge_gap_mm);
        }
    }
    assert!(max[0] <= 1e-8 && max[1] <= 0.1 && max[2] <= 1e-7 && max[3] <= 1e-8);
    max
}
fn main() {
    for _ in 0..3 {
        trial();
    }
    let mut max = [0.0_f64; 4];
    let mut times = vec![];
    for _ in 0..10 {
        let now = Instant::now();
        let r = trial();
        times.push(now.elapsed().as_secs_f64() * 1000.);
        for (a, b) in max.iter_mut().zip(r) {
            *a = a.max(b);
        }
    }
    times.sort_by(f64::total_cmp);
    println!("BOUNDARY-T001 trim_matches_per_trial=40 G1=20 G2=20 seam_stations=1320 warmups=3 trials=10");
    println!("max_gap_mm={:.12e} max_normal_angle_deg={:.12e} max_shape_operator_gap={:.12e} max_protected_edge_gap_mm={:.12e}",max[0],max[1],max[2],max[3]);
    println!(
        "median_ms={:.6} p95_nearest_rank_ms={:.6}",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
}
