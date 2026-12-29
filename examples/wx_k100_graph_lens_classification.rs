use std::time::Instant;
use witness_x::{
    graph_lens::{certify_graph_lens, GraphLensPointLocation},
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
fn values(shell: &NativeTrimShell, axes: [usize; 3], u: f64, v: f64) -> ([f64; 3], [f64; 3]) {
    let eval = |i: usize| {
        let s = shell.faces()[i].region.surface();
        let [a, b] = s.axes().0.domain();
        let [c, d] = s.axes().1.domain();
        let p = if u == 1. { b } else { a + (b - a) * u };
        let q = if v == 1. { d } else { c + (d - c) * v };
        s.jet_ordered(p, q, 0).unwrap()[0][0]
    };
    let mut upper = eval(0);
    let lower = eval(1);
    // The two graph projections agree in exact representation. Use one
    // original projection query so the test does not require bit-identical
    // floating native-domain evaluations.
    upper[axes[0]] = lower[axes[0]];
    upper[axes[1]] = lower[axes[1]];
    (lower, upper)
}
#[derive(Default)]
struct Evidence {
    cases: usize,
    inside: usize,
    outside: usize,
    boundary: usize,
    max_uv_width: f64,
    max_height_width: f64,
}
fn trial() -> Evidence {
    use GraphLensPointLocation::*;
    let mut e = Evidence::default();
    for i in 0..40 {
        let (shell, axes) = fixture(i, 0);
        let proof = certify_graph_lens(&shell, axes).unwrap();
        for u in [0.15, 0.35, 0.55, 0.8] {
            for v in [0.2, 0.45, 0.7, 0.9] {
                let (lower, upper) = values(&shell, axes, u, v);
                let z = axes[2];
                let mut middle = lower;
                middle[z] = (lower[z] + upper[z]) * 0.5;
                let mut below = lower;
                below[z] -= 0.1;
                let mut above = upper;
                above[z] += 0.1;
                for (point, expected) in [
                    (middle, Inside),
                    (below, Outside),
                    (above, Outside),
                    (lower, Boundary),
                    (upper, Boundary),
                ] {
                    let r = proof.classify_point(point, 1e-6).unwrap();
                    assert_eq!(r.location, expected);
                    match r.location {
                        Inside => e.inside += 1,
                        Outside => e.outside += 1,
                        Boundary => e.boundary += 1,
                        Unresolved => panic!("unexpected unresolved"),
                    };
                    let bounds = r.normalized_uv_bounds.unwrap();
                    assert!(bounds[0][0] <= u + 1e-12 && bounds[0][1] >= u - 1e-12);
                    assert!(bounds[1][0] <= v + 1e-12 && bounds[1][1] >= v - 1e-12);
                    for b in bounds {
                        e.max_uv_width = e.max_uv_width.max(b[1] - b[0]);
                    }
                    for b in [r.lower_height_mm.unwrap(), r.upper_height_mm.unwrap()] {
                        e.max_height_width = e.max_height_width.max(b[1] - b[0]);
                    }
                }
            }
        }
        e.cases += 1;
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
    println!("SOLID-CLASS001 native_lenses={} inside={} outside={} boundary={} max_uv_interval_width={:.12e} max_height_interval_width_mm={:.12e} warmups=3 trials=10 median_ms={:.6} p95_nearest_rank_ms={:.6}",e.cases,e.inside,e.outside,e.boundary,e.max_uv_width,e.max_height_width,(times[4]+times[5])*0.5,times[9]);
}
