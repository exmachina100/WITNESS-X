//! Same-input release latency evidence, not a competitive kernel score.
use std::{hint::black_box, time::Instant};
use witness_x::nurbs::{Axis, Surface};

fn surface(n: usize, rational: bool) -> Surface {
    let mut knots = vec![0.; 4];
    knots.extend((1..n - 3).map(|i| i as f64 / (n - 3) as f64));
    knots.extend([1.; 4]);
    let a = Axis::new(3, knots).unwrap();
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    for j in 0..n {
        for i in 0..n {
            let u = i as f64 / (n - 1) as f64;
            let v = j as f64 / (n - 1) as f64;
            poles.push([100. * u, 100. * v, 3. * u * v + u * u]);
            weights.push(if rational {
                1. + 0.25 * u + 0.1 * v
            } else {
                1.
            });
        }
    }
    Surface::new(a.clone(), a, poles, weights).unwrap()
}
fn main() {
    for n in [8, 32, 128, 256] {
        for rational in [false, true] {
            let s = surface(n, rational);
            let mut times = Vec::new();
            let mut signature = 0u64;
            for trial in 0..13 {
                let start = Instant::now();
                let mut acc = 0u64;
                for k in 0..4096 {
                    let u = ((k * 113) % 4093) as f64 / 4093.;
                    let v = ((k * 251) % 4091) as f64 / 4091.;
                    let jet = black_box(&s).jet(u, v).unwrap();
                    for x in jet.iter().flatten().flatten() {
                        acc = acc.rotate_left(5) ^ x.to_bits();
                    }
                }
                if trial == 0 {
                    signature = acc;
                } else {
                    assert_eq!(signature, acc);
                }
                if trial >= 3 {
                    times.push(start.elapsed().as_secs_f64() * 1000.);
                }
            }
            times.sort_by(f64::total_cmp);
            println!("poles={} rational={rational} median_ms={:.6} p95_ms={:.6} signature={signature:016x}", n*n, (times[4]+times[5])/2., times[9]);
        }
    }
}
