use std::time::Instant;
use witness_x::{
    boundary::{
        fill_concave_spatial_boundary_curves, fill_concave_spatial_closed_curve, PlaneFrame,
        SpatialRegionEdge,
    },
    nurbs::{Axis, IsoCurve},
};
fn frame(turned: bool) -> PlaneFrame {
    if turned {
        PlaneFrame {
            origin_mm: [-2., 5., 8.],
            u_direction: [0., 1., 0.],
            v_direction: [0., 0., 1.],
        }
    } else {
        PlaneFrame {
            origin_mm: [2., 1., -3.],
            u_direction: [1., 0., 0.],
            v_direction: [0., 1., 0.],
        }
    }
}
fn fixture(k: usize, closed: bool) -> (Vec<IsoCurve>, PlaneFrame) {
    // U-shaped endpoint projection has no star center; both sides of
    // the inward notch must remain distinct. Bow all original edges
    // inward, not merely out of the projection plane.
    let f = frame(k % 4 >= 2);
    let size = 1. + 0.02 * k as f64;
    let mut v: Vec<[f64; 2]> = vec![
        [0., 0.],
        [8., 0.],
        [8., 7.],
        [5., 7.],
        [5., 3.],
        [3., 3.],
        [3., 7.],
        [0., 7.],
    ];
    if k % 2 == 1 {
        v.reverse();
    }
    let sign = if k % 2 == 1 { -1. } else { 1. };
    let n = if k % 4 >= 2 {
        [1., 0., 0.]
    } else {
        [0., 0., 1.]
    };
    let world = |p: [f64; 2], z: f64| {
        std::array::from_fn(|d| {
            f.origin_mm[d]
                + size * p[0] * f.u_direction[d]
                + size * p[1] * f.v_direction[d]
                + z * n[d]
        })
    };
    let ends: Vec<_> = v
        .iter()
        .copied()
        .enumerate()
        .map(|(i, p)| world(p, 0.07 * (i as f64).sin() + 0.02 * k as f64))
        .collect();
    let mut p = Vec::new();
    let mut w = Vec::new();
    let mut out = Vec::new();
    for i in 0..v.len() {
        let j = (i + 1) % v.len();
        let a = v[i];
        let b = v[j];
        let d = [b[0] - a[0], b[1] - a[1]];
        let len = d[0].hypot(d[1]);
        let mid = [
            (a[0] + b[0]) * 0.5 - sign * d[1] / len * 0.04,
            (a[1] + b[1]) * 0.5 + sign * d[0] / len * 0.04,
        ];
        let poles = vec![ends[i], world(mid, 0.3 + 0.02 * i as f64), ends[j]];
        let weights = vec![1., 0.65 + 0.015 * (k % 10) as f64, 1.];
        if closed {
            p.extend(&poles[..2]);
            w.extend(&weights[..2]);
        } else {
            let a = -2. + i as f64;
            let b = a + 1.5 + 0.1 * i as f64;
            out.push(
                IsoCurve::new(
                    Axis::new(2, vec![a, a, a, b, b, b]).unwrap(),
                    poles,
                    weights,
                )
                .unwrap(),
            );
        }
    }
    if closed {
        p.push(ends[0]);
        w.push(1.);
        let mut knots = vec![-2.; 3];
        for i in 1..8 {
            knots.extend([-2. + i as f64 * 1.5; 2]);
        }
        knots.extend([10.; 3]);
        out.push(IsoCurve::new(Axis::new(2, knots).unwrap(), p, w).unwrap());
    }
    (out, f)
}

#[derive(Default)]
struct Evidence {
    regions: usize,
    faces: usize,
    diagonals: usize,
    samples: usize,
    gap: f64,
    diagonal_gap: f64,
    center_angle: f64,
    center_shape: f64,
}
fn trial() -> Evidence {
    let mut e = Evidence::default();
    for i in 0..40 {
        let closed = i % 3 == 0;
        let (c, f) = fixture(i, closed);
        let s = if closed {
            fill_concave_spatial_closed_curve(&c[0], f, 0.4)
        } else {
            fill_concave_spatial_boundary_curves(&c, f, 0.4)
        }
        .unwrap();
        e.regions += s.regions.len();
        e.diagonals += s.diagonals.len();
        e.diagonal_gap = e.diagonal_gap.max(s.max_diagonal_gap_mm);
        for r in &s.regions {
            e.faces += r.closure.ring.len() + 1;
            e.center_angle = e.center_angle.max(r.closure.max_center_normal_angle_deg);
            e.center_shape = e.center_shape.max(r.closure.max_center_shape_operator_gap);
            for p in &r.closure.ring {
                let SpatialRegionEdge::Boundary { source_curve, .. } =
                    r.edges[p.source_curve_index]
                else {
                    continue;
                };
                let [a, b] = p.source_range;
                for j in 0..=16 {
                    let t = if j == 16 {
                        b
                    } else {
                        a + (b - a) * j as f64 / 16.
                    };
                    let x = p.patch.surface.jet_ordered(t, 0., 0).unwrap()[0][0];
                    let y = c[source_curve].jet_ordered(t, 0).unwrap()[0];
                    e.gap = e.gap.max(
                        x.into_iter()
                            .zip(y)
                            .map(|(a, b)| (a - b).powi(2))
                            .sum::<f64>()
                            .sqrt(),
                    );
                    e.samples += 1;
                }
            }
        }
    }
    assert!(
        e.gap <= 1e-8 && e.diagonal_gap <= 1e-8 && e.center_angle <= 0.1 && e.center_shape <= 1e-7
    );
    e
}
fn main() {
    for _ in 0..3 {
        trial();
    }
    let mut times = Vec::new();
    let mut e = Evidence::default();
    for _ in 0..10 {
        let t = Instant::now();
        e = trial();
        times.push(t.elapsed().as_secs_f64() * 1000.);
    }
    times.sort_by(f64::total_cmp);
    println!("BOUNDARY-CS001 nonstar_spatial_loops=40 regions={} native_faces={} shared_diagonals={} independent_boundary_samples={} warmups=3 trials=10",e.regions,e.faces,e.diagonals,e.samples);
    println!("max_boundary_gap_mm={:.12e} max_diagonal_gap_mm={:.12e} max_center_angle_deg={:.12e} max_center_shape_operator_gap={:.12e} median_ms={:.6} p95_nearest_rank_ms={:.6}",e.gap,e.diagonal_gap,e.center_angle,e.center_shape,(times[4]+times[5])*0.5,times[9]);
}
