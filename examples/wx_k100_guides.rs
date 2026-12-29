//! BOUNDARY-V001: native full and floating partial guide acceptance.
use std::time::Instant;
use witness_x::{
    boundary::{fit_surface_guides, GuideOptions, SurfaceGuide},
    nurbs::{Axis, IsoCurve, Surface},
    refine::Direction,
};

fn bezier(degree: usize, lo: f64, hi: f64) -> Axis {
    Axis::new(
        degree,
        vec![lo; degree + 1]
            .into_iter()
            .chain(vec![hi; degree + 1])
            .collect(),
    )
    .unwrap()
}
fn run() -> (f64, f64, f64) {
    let seed = Surface::new(
        bezier(3, -2., 2.),
        bezier(3, 10., 30.),
        (0..4)
            .flat_map(|v| (0..4).map(move |u| [10. * u as f64 / 3., 12. * v as f64 / 3., 0.]))
            .collect(),
        vec![1.; 16],
    )
    .unwrap();
    let mut bound = 0.0_f64;
    let mut angle = 0.0_f64;
    let mut border = 0.0_f64;
    for direction in [Direction::U, Direction::V] {
        for full in [false, true] {
            for reverse in [false, true] {
                for k in 1..=5 {
                    let height = 0.2 * k as f64;
                    let range = if full { [0., 1.] } else { [0.25, 0.75] };
                    let mut poles: Vec<_> = [range[0], (range[0] + range[1]) * 0.5, range[1]]
                        .into_iter()
                        .enumerate()
                        .map(|(i, t)| {
                            let z = if i == 1 {
                                height
                            } else if full {
                                0.
                            } else {
                                0.3 * height
                            };
                            if direction == Direction::U {
                                [10. * t, 6., z]
                            } else {
                                [5., 12. * t, z]
                            }
                        })
                        .collect();
                    if reverse {
                        poles.reverse();
                    }
                    let curve = IsoCurve::new(bezier(2, 4., 7.), poles, vec![1.; 3]).unwrap();
                    let guide = SurfaceGuide {
                        curve: &curve,
                        direction,
                        fixed: if direction == Direction::U { 20. } else { 0. },
                        span: match (direction, full) {
                            (Direction::U, true) => [-2., 2.],
                            (Direction::U, false) => [-1., 1.],
                            (Direction::V, true) => [10., 30.],
                            (Direction::V, false) => [15., 25.],
                        },
                        reverse,
                    };
                    let result =
                        fit_surface_guides(&seed, &[guide], [0., 0., 1.], GuideOptions::default())
                            .unwrap();
                    let r = &result.guides[0];
                    bound = bound.max(r.max_distance_bound_mm);
                    angle = angle.max(r.max_sample_tangent_angle_deg);
                    border = border.max(result.max_protected_boundary_pole_displacement_mm);
                    assert!(result.patch.projected_normal_lower_bound > 0.);
                }
            }
        }
    }
    assert!(bound < 1e-8 && angle < 1e-7 && border < 1e-8);
    (bound, angle, border)
}
fn main() {
    for _ in 0..3 {
        std::hint::black_box(run());
    }
    let mut times = Vec::new();
    let mut metrics = (0., 0., 0.);
    for _ in 0..10 {
        let start = Instant::now();
        metrics = std::hint::black_box(run());
        times.push(start.elapsed().as_secs_f64() * 1e3);
    }
    times.sort_by(f64::total_cmp);
    println!("BOUNDARY-V001 guides=40 tangent_stations=680 warmups=3 trials=10");
    println!("max_curve_distance_bound_mm={:.12e} max_tangent_angle_deg={:.12e} max_protected_pole_gap_mm={:.12e} median_ms={:.6} p95_nearest_rank_ms={:.6}",
        metrics.0,metrics.1,metrics.2,(times[4]+times[5])*0.5,times[9]);
}
