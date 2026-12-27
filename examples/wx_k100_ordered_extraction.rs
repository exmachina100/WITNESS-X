//! WX-K100 EVAL-001: requested derivative order and exact rational extraction.
use std::time::Instant;
use witness_x::nurbs::{Axis, Surface};
use witness_x::refine::{bezier_cells, restrict_surface, split_surface, Direction};

fn main() {
    let u = Axis::new(2, vec![2.0, 2.0, 2.0, 3.0, 4.0, 4.0, 4.0]).unwrap();
    let v = Axis::new(2, vec![-3.0, -3.0, -3.0, 1.0, 5.0, 5.0, 5.0]).unwrap();
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    for j in 0..4 {
        for i in 0..4 {
            poles.push([10.0 * i as f64, 5.0 * j as f64, (i * j) as f64]);
            weights.push(1.0 + 0.125 * (i + j) as f64);
        }
    }
    let s = Surface::new(u, v, poles, weights).unwrap();
    let mut times = Vec::new();
    let mut max_error = 0.0_f64;
    for trial in 0..13 {
        let start = Instant::now();
        let cells = bezier_cells(&s).unwrap();
        assert_eq!(cells.len(), 4);
        let (left, right) = split_surface(&s, Direction::U, 2.75).unwrap();
        let restricted = restrict_surface(&s, [[2.25, 3.75], [-1.0, 3.0]]).unwrap();
        let iso = s.iso_curve(Direction::U, 0.5).unwrap();
        for i in 0..128 {
            let a = 2.25 + 1.5 * (i as f64 + 0.5) / 128.0;
            let b = -1.0 + 4.0 * ((i * 37 % 128) as f64 + 0.5) / 128.0;
            let j = s.jet(a, b).unwrap();
            for order in 0..=3 {
                let q = s.jet_ordered(a, b, order).unwrap();
                for x in 0..=3 {
                    for y in 0..=3 - x {
                        assert_eq!(q[x][y], if x + y <= order { j[x][y] } else { [0.0; 3] });
                    }
                }
            }
            let cell = &cells[usize::from(a >= 3.0) + 2 * usize::from(b >= 1.0)];
            for p in [cell, &restricted, if a < 2.75 { &left } else { &right }] {
                let q = p.jet(a, b).unwrap();
                for x in 0..=3 {
                    for y in 0..=3 - x {
                        for k in 0..3 {
                            let e = (q[x][y][k] - j[x][y][k]).abs();
                            max_error = max_error.max(e);
                            assert!(e <= 1e-8);
                        }
                    }
                }
            }
            let p = iso.jet(a).unwrap();
            let q = s.jet(a, 0.5).unwrap();
            for k in 0..=3 {
                for x in 0..3 {
                    let e = (p[k][x] - q[k][0][x]).abs();
                    max_error = max_error.max(e);
                    assert!(e <= 1e-8);
                }
            }
        }
        if trial >= 3 {
            times.push(start.elapsed().as_secs_f64() * 1000.0);
        }
    }
    times.sort_by(f64::total_cmp);
    println!("fixture=WX-K100-EVAL-001 status=pass samples=128 orders=512 extracted_cells=4 warmups=3 trials=10");
    println!("max_native_jet_component_error={max_error:.12e}");
    println!(
        "median_ms={:.6} p95_ms={:.6} competitor_comparison=untested",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
}
