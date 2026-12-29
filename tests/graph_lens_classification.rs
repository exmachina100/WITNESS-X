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
#[test]
fn forty_native_lenses_classify_independent_interior_exterior_and_boundaries() {
    use GraphLensPointLocation::*;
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
                    assert_eq!(r.location, expected, "case {i} ({u},{v}) {r:?}");
                    let bounds = r.normalized_uv_bounds.unwrap();
                    assert!(bounds[0][0] <= u + 1e-12 && bounds[0][1] >= u - 1e-12);
                    assert!(bounds[1][0] <= v + 1e-12 && bounds[1][1] >= v - 1e-12);
                    assert!(bounds.iter().all(|b| b[1] - b[0] < 1e-10));
                }
            }
        }
        // Exact support endpoint projection, not a rounded native evaluation.
        let s = shell.faces()[1].region.surface();
        let mut corner = s.poles()[0];
        assert_eq!(
            proof.classify_point(corner, 1e-6).unwrap().location,
            Boundary
        );
        let x = axes[0];
        let x0 = corner[x];
        let x1 = s.poles()[s.axes().0.degree()][x];
        corner[x] = if x0 < x1 { x0 - 1e-4 } else { x0 + 1e-4 };
        let outside = proof.classify_point(corner, 1e-6).unwrap();
        assert_eq!(outside.location, Outside);
        assert!(outside.normalized_uv_bounds.is_none());
    }
}
#[test]
fn exact_corner_zero_tolerance_and_invalid_inputs() {
    use GraphLensPointLocation::*;
    let (shell, axes) = fixture(0, 0);
    let proof = certify_graph_lens(&shell, axes).unwrap();
    let p = shell.faces()[1].region.surface().poles()[0];
    assert_eq!(proof.classify_point(p, 0.).unwrap().location, Boundary);
    assert!(proof.classify_point([f64::NAN, 0., 0.], 1e-6).is_err());
    assert!(proof.classify_point(p, -1.).is_err());
    assert!(proof.classify_point(p, 0.02).is_err());
}
#[test]
fn uncertain_queries_never_claim_exact_boundary_or_inside() {
    use GraphLensPointLocation::*;
    let (shell, axes) = fixture(7, 0);
    let proof = certify_graph_lens(&shell, axes).unwrap();
    let (mut point, _) = values(&shell, axes, 0.43, 0.63);
    let report = proof.classify_point(point, 1e-6).unwrap();
    let [lo, hi] = report.lower_height_mm.unwrap();
    assert!(hi > lo);
    point[axes[2]] = lo + (hi - lo) * 0.5;
    assert_eq!(
        proof.classify_point(point, 0.).unwrap().location,
        Unresolved
    );
    assert_eq!(
        proof.classify_point(point, 1e-6).unwrap().location,
        Boundary
    );
    let (mut side, _) = values(&shell, axes, 0., 0.47);
    let surf = shell.faces()[1].region.surface();
    side[axes[0]] = surf.poles()[0][axes[0]];
    assert_eq!(proof.classify_point(side, 1e-6).unwrap().location, Boundary);
    let x1 = surf.poles()[surf.axes().0.degree()][axes[0]];
    side[axes[0]] = if side[axes[0]] < x1 {
        side[axes[0]].next_down()
    } else {
        side[axes[0]].next_up()
    };
    assert_eq!(proof.classify_point(side, 1e-6).unwrap().location, Outside);
}
#[test]
fn exact_dyadic_half_parameter_values_are_enclosed_without_tolerance() {
    let average = |mut values: Vec<f64>| {
        for d in 1..values.len() {
            for i in 0..values.len() - d {
                values[i] = (values[i] + values[i + 1]) * 0.5;
            }
        }
        values[0]
    };
    let eval = |s: &Surface, k: usize| {
        let n = s.axes().0.degree() + 1;
        average(
            s.poles()
                .chunks_exact(n)
                .map(|r| average(r.iter().map(|p| p[k]).collect()))
                .collect(),
        )
    };
    for i in 0..40 {
        let (shell, axes) = fixture(i, 0);
        let proof = certify_graph_lens(&shell, axes).unwrap();
        let lower = shell.faces()[1].region.surface();
        let upper = shell.faces()[0].region.surface();
        let mut p = std::array::from_fn(|k| eval(lower, k));
        let l = p[axes[2]];
        let h = eval(upper, axes[2]);
        p[axes[2]] = (l + h) * 0.5;
        let r = proof.classify_point(p, 0.).unwrap();
        assert_eq!(r.location, GraphLensPointLocation::Inside);
        for b in r.normalized_uv_bounds.unwrap() {
            assert!(b[0] <= 0.5 && b[1] >= 0.5);
        }
        let b = r.lower_height_mm.unwrap();
        assert!(b[0] <= l && l <= b[1]);
        let b = r.upper_height_mm.unwrap();
        assert!(b[0] <= h && h <= b[1]);
    }
}
