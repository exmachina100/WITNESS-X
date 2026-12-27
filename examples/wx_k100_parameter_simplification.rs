//! WX-K100 REFINE-001: signed affine maps and reconstructible rational simplification.
use std::time::Instant;
use witness_x::nurbs::{Axis, Surface};
use witness_x::refine::{
    control_hull_bounds, insert_knot, projected_hull_range, remove_knots, reparameterize,
    surface_deviation_bound, Direction, UvAffineMap,
};

fn main() {
    let u = Axis::new(2, vec![2.0, 2.0, 2.0, 4.0, 4.0, 4.0]).unwrap();
    let v = Axis::new(2, vec![-3.0, -3.0, -3.0, 5.0, 5.0, 5.0]).unwrap();
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    for j in 0..3 {
        for i in 0..3 {
            poles.push([10.0 * i as f64, 5.0 * j as f64, (i * j) as f64]);
            weights.push(1.0 + 0.125 * (i + j) as f64);
        }
    }
    let s = Surface::new(u, v, poles, weights).unwrap();
    let steps = [
        (Direction::U, 3.0),
        (Direction::U, 3.0),
        (Direction::V, 1.0),
    ];
    let mut times = Vec::new();
    let mut bound = 0.0_f64;
    let mut error = 0.0_f64;
    for trial in 0..13 {
        let start = Instant::now();
        let mut refined = s.clone();
        for &(direction, t) in &steps {
            refined = insert_knot(&refined, direction, t).unwrap();
        }
        let simplified =
            remove_knots(&refined, &steps.iter().rev().copied().collect::<Vec<_>>()).unwrap();
        let deviation = surface_deviation_bound(&s, &simplified).unwrap();
        assert!(deviation <= 1e-8);
        bound = bound.max(deviation);
        assert_eq!(
            control_hull_bounds(&s),
            [[0.0, 20.0], [0.0, 10.0], [0.0, 4.0]]
        );
        assert_eq!(
            projected_hull_range(&s, [0.0, 0.0, 1.0]).unwrap(),
            [0.0, 4.0]
        );
        for swap in [false, true] {
            for reverse in [[false, false], [true, false], [false, true], [true, true]] {
                let map = UvAffineMap::new(
                    [[2.0, 4.0], [-3.0, 5.0]],
                    [[10.0, 14.0], [20.0, 24.0]],
                    swap,
                    reverse,
                )
                .unwrap();
                let mapped = reparameterize(&simplified, &map).unwrap();
                for i in 0..16 {
                    let u = 2.0 + 2.0 * (i as f64 + 0.5) / 16.0;
                    let v = -3.0 + 8.0 * ((i * 7 % 16) as f64 + 0.5) / 16.0;
                    let q = map.map_point([u, v]).unwrap();
                    let actual = map
                        .pullback_jet(&mapped.jet(q[0], q[1]).unwrap(), 3)
                        .unwrap();
                    let expected = s.jet(u, v).unwrap();
                    for a in 0..=3 {
                        for b in 0..=3 - a {
                            for k in 0..3 {
                                let e = (actual[a][b][k] - expected[a][b][k]).abs();
                                error = error.max(e);
                                assert!(e <= 1e-8);
                            }
                        }
                    }
                }
            }
        }
        if trial >= 3 {
            times.push(start.elapsed().as_secs_f64() * 1000.0);
        }
    }
    times.sort_by(f64::total_cmp);
    println!("fixture=WX-K100-REFINE-001 status=pass maps=8 samples=128 removed_knots=3 warmups=3 trials=10");
    println!("max_world_bound_mm={bound:.12e} max_native_jet_component_error={error:.12e}");
    println!(
        "median_ms={:.6} p95_ms={:.6} competitor_comparison=untested",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
}
