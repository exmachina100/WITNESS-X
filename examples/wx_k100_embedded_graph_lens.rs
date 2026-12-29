use std::time::Instant;
use witness_x::{
    graph_lens::certify_graph_lens,
    nurbs::{Axis, Surface},
    sewing::{sew_closed_native_trim_shell, NativeSewArc, NativeSewFace, NativeTrimShell},
    trim::{FreeTrimRegion, UvCurve},
};
fn fixture(case: usize, alteration: usize) -> (NativeTrimShell, [usize; 3]) {
    let p = 2 + case % 3;
    let q = 2 + (case / 3) % 3;
    let axes = match case % 3 {
        0 => [0, 1, 2],
        1 => [2, 0, 1],
        _ => [1, 0, 2],
    };
    let permutation_positive = case % 3 != 2;
    let x_forward = case % 4 != 0;
    let y_forward = case % 5 != 0;
    let upper_reversed = !(permutation_positive == (x_forward == y_forward));
    let build = |upper: bool| {
        let (ud, vd) = if upper {
            ([2., 7.], [-4., 3.])
        } else {
            ([-2., 3.], [1., 5.])
        };
        let axis = |degree, domain: [f64; 2]| {
            Axis::new(
                degree,
                [vec![domain[0]; degree + 1], vec![domain[1]; degree + 1]].concat(),
            )
            .unwrap()
        };
        let mut poles = vec![];
        let x = |i: usize| {
            let i = if x_forward { i } else { p - i };
            (i * i + i) as f64 + 0.5 * case as f64
        };
        let y = |j: usize| {
            let j = if y_forward { j } else { q - j };
            (j * j + 2 * j) as f64 - 0.25 * case as f64
        };
        for j in 0..=q {
            for i in 0..=p {
                let mut h =
                    (i * j) as f64 * 0.125 + (i * i) as f64 * 0.0625 - (j * j) as f64 * 0.03125;
                if upper && i > 0 && i < p && j > 0 && j < q {
                    h += (1. + (i + j + case) as f64 * 0.125)
                        * if alteration == 1 && i == 1 && j == 1 {
                            -1.
                        } else {
                            1.
                        };
                }
                if upper && alteration == 2 && i == 1 && j == 0 {
                    h += 1e-8;
                }
                let mut point = [0.; 3];
                point[axes[0]] = x(i);
                point[axes[1]] = y(j);
                point[axes[2]] = h;
                if upper && alteration == 3 && i == 1 && j == 1 {
                    point[axes[0]] += 0.01;
                }
                poles.push(point);
            }
        }
        let mut weights = vec![1.; (p + 1) * (q + 1)];
        if upper && alteration == 4 {
            weights[p + 2] = 1.01;
        }
        let surf = Surface::new(axis(p, ud), axis(q, vd), poles, weights).unwrap();
        let corners = [
            [ud[0], vd[0]],
            [ud[1], vd[0]],
            [ud[1], vd[1]],
            [ud[0], vd[1]],
        ];
        let mut curves = vec![];
        let mut arcs = vec![];
        for k in 0..4 {
            let i = (k + if upper { 1 } else { 0 }) % 4;
            let j = (i + 1) % 4;
            curves.push(
                UvCurve::new(
                    axis(1, [0., 1.]),
                    vec![corners[i], corners[j]],
                    vec![1., 1.],
                )
                .unwrap(),
            );
            arcs.push(NativeSewArc {
                edge_id: 10 + i as u64,
                vertices: [100 + i as u64, 100 + j as u64],
            });
        }
        NativeSewFace {
            id: if upper { 1 } else { 2 },
            region: FreeTrimRegion::new(surf, curves, vec![]).unwrap(),
            reversed: (if upper {
                upper_reversed
            } else {
                !upper_reversed
            }) ^ (alteration == 5),
            arcs,
        }
    };
    (
        sew_closed_native_trim_shell(&[build(false), build(true)], 0.01).unwrap(),
        axes,
    )
}
// Five-point Gauss quadrature integrates the degree <=7 polynomial
// projected volume integrand; evaluate independently via native jets.
fn reference(shell: &NativeTrimShell, axes: [usize; 3]) -> f64 {
    let nodes = [
        -0.906179845938664,
        -0.5384693101056831,
        0.,
        0.5384693101056831,
        0.906179845938664,
    ];
    let weights = [
        0.2369268850561891,
        0.4786286704993665,
        0.5688888888888889,
        0.4786286704993665,
        0.2369268850561891,
    ];
    let mut v = 0.;
    let a = shell.faces()[0].region.surface();
    let b = shell.faces()[1].region.surface();
    let map = |s: &Surface, u: f64, v: f64| {
        let [x, y] = s.axes().0.domain();
        let [z, w] = s.axes().1.domain();
        [x + (y - x) * u, z + (w - z) * v]
    };
    for (i, x) in nodes.into_iter().enumerate() {
        for (j, y) in nodes.into_iter().enumerate() {
            let u = (x + 1.) / 2.;
            let v0 = (y + 1.) / 2.;
            let pa = map(a, u, v0);
            let pb = map(b, u, v0);
            let ja = a.jet_ordered(pa[0], pa[1], 1).unwrap();
            let jb = b.jet_ordered(pb[0], pb[1], 0).unwrap();
            let [lo, hi] = a.axes().0.domain();
            let [l, h] = a.axes().1.domain();
            let jac = (ja[1][0][axes[0]] * ja[0][1][axes[1]] * (hi - lo) * (h - l)).abs();
            v += weights[i] * weights[j] * 0.25 * jac * (ja[0][0][axes[2]] - jb[0][0][axes[2]]);
        }
    }
    v
}
#[derive(Default)]
struct Evidence {
    cases: usize,
    min_volume: f64,
    max_volume: f64,
    max_relative_width: f64,
    max_relative_error: f64,
}
fn trial() -> Evidence {
    let mut e = Evidence {
        min_volume: f64::INFINITY,
        ..Evidence::default()
    };
    for i in 0..40 {
        let (shell, axes) = fixture(i, 0);
        let proof = certify_graph_lens(&shell, axes).unwrap();
        assert!(proof.enclosure_verified());
        assert!(!shell.enclosure_verified());
        assert_eq!(proof.shell(), &shell);
        let [lo, hi] = proof.volume_bounds_mm3();
        let v = reference(&shell, axes);
        assert!(lo > 0. && lo <= hi && (hi - lo) / lo < 1e-11);
        assert!(v >= lo - lo * 1e-12 && v <= hi + hi * 1e-12);
        e.cases += 1;
        e.min_volume = e.min_volume.min(lo);
        e.max_volume = e.max_volume.max(hi);
        e.max_relative_width = e.max_relative_width.max((hi - lo) / lo);
        e.max_relative_error = e
            .max_relative_error
            .max(((lo + (hi - lo) * 0.5) - v).abs() / v);
    }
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
    println!("SOLID-LENS001 embedded_graph_lenses={} min_volume_mm3={:.12e} max_volume_mm3={:.12e} max_relative_interval_width={:.12e} max_relative_quadrature_error={:.12e} warmups=3 trials=10 median_ms={:.6} p95_nearest_rank_ms={:.6}",e.cases,e.min_volume,e.max_volume,e.max_relative_width,e.max_relative_error,(times[4]+times[5])*0.5,times[9]);
}
