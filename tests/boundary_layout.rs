use witness_x::{
    boundary::{close_boundary_loop, QuadLayoutKind},
    nurbs::{Axis, IsoCurve},
};

fn loop_edges(points: &[[f64; 3]], w: f64) -> Vec<IsoCurve> {
    let a = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    (0..points.len())
        .map(|i| {
            let p = points[i];
            let q = points[(i + 1) % points.len()];
            let m = [
                (p[0] + q[0]) * 0.5,
                (p[1] + q[1]) * 0.5,
                (p[2] + q[2]) * 0.5 + 0.2,
            ];
            IsoCurve::new(a.clone(), vec![p, m, q], vec![1., w, 1.]).unwrap()
        })
        .collect()
}
fn poly(n: usize) -> Vec<[f64; 3]> {
    (0..n)
        .map(|i| {
            let t = 2. * std::f64::consts::PI * i as f64 / n as f64;
            [10. * t.cos(), 10. * t.sin(), 0.2 * (2. * t).sin()]
        })
        .collect()
}
fn l_shape(s: f64, shift: f64) -> Vec<[f64; 3]> {
    [[0., 0.], [6., 0.], [6., 2.], [2., 2.], [2., 6.], [0., 6.]]
        .into_iter()
        .map(|p| [p[0] * s + shift, p[1] * s, 0.1 * p[0]])
        .collect()
}
fn area(p: &[[f64; 3]]) -> f64 {
    (0..p.len())
        .map(|i| p[i][0] * p[(i + 1) % p.len()][1] - p[i][1] * p[(i + 1) % p.len()][0])
        .sum::<f64>()
        * 0.5
}
fn near(a: [f64; 3], b: [f64; 3]) {
    assert!(
        a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-8),
        "{a:?} {b:?}"
    );
}

#[test]
fn concave_loop_closes_with_exact_rational_outer_edges() {
    for i in 0..8 {
        let v = l_shape(1. + i as f64 * 0.1, i as f64 * 2.);
        let e = loop_edges(&v, 0.9 + i as f64 * 0.01);
        let before = e.clone();
        let f = close_boundary_loop(&e, [0., 0., 1.]).unwrap();
        assert_eq!(f.base.kind, QuadLayoutKind::EarCornerFan);
        assert_eq!(f.base.patches.len(), 12);
        assert_eq!(f.base.regions.len(), 4);
        assert_eq!(e, before);
        let region_area: f64 = f
            .base
            .regions
            .iter()
            .map(|r| area(&r.vertices.iter().map(|&i| v[i]).collect::<Vec<_>>()))
            .sum();
        assert!((region_area - area(&v)).abs() < 1e-8);
        let mut checked = 0;
        for r in &f.base.regions {
            for j in 0..r.vertices.len() {
                let a = r.vertices[j];
                let b = r.vertices[(j + 1) % r.vertices.len()];
                if b == (a + 1) % v.len() {
                    let s = &f.base.patches[r.first_patch + j].surface;
                    let [lo, hi] = s.axes().0.domain();
                    let fixed = s.axes().1.domain()[0];
                    let next = &f.base.patches[r.first_patch + (j + 1) % r.vertices.len()].surface;
                    let [vl, vh] = next.axes().1.domain();
                    let u = next.axes().0.domain()[0];
                    for k in 0..=10 {
                        let t = k as f64 / 10.;
                        near(
                            s.jet_ordered(lo + (hi - lo) * t, fixed, 0).unwrap()[0][0],
                            e[a].jet_ordered(t * 0.5, 0).unwrap()[0],
                        );
                        near(
                            next.jet_ordered(u, vl + (vh - vl) * t, 0).unwrap()[0][0],
                            e[a].jet_ordered(1. - t * 0.5, 0).unwrap()[0],
                        );
                    }
                    checked += 1;
                }
            }
        }
        assert_eq!(checked, e.len());
        assert!(f.base.min_projected_normal > 0.);
    }
}

#[test]
fn even_convex_loops_offer_actual_reduced_quad_candidates() {
    for n in [4, 6, 8, 10] {
        for i in 0..10 {
            let e = loop_edges(&poly(n), 0.9 + i as f64 * 0.01);
            let f = close_boundary_loop(&e, [0., 0., 1.]).unwrap();
            assert_eq!(f.base.kind, QuadLayoutKind::CornerFan);
            let q = f
                .alternatives
                .iter()
                .find(|x| x.kind == QuadLayoutKind::DiagonalQuads)
                .expect("reduced native candidate");
            assert_eq!(q.patches.len(), n / 2 - 1);
            assert!(q.min_projected_normal > 0.);
            assert!(q.max_corner_chord_ratio.is_finite());
            assert!(f.recommended_index <= f.alternatives.len());
            for r in &q.regions {
                assert_eq!(r.vertices.len(), 4);
                assert_eq!(r.patch_count, 1);
            }
        }
    }
}

#[test]
fn odd_convex_hole_does_not_depend_on_optional_suggestion() {
    let f = close_boundary_loop(&loop_edges(&poly(5), 0.95), [0., 0., 1.]).unwrap();
    assert_eq!(f.base.patches.len(), 5);
    assert!(f.alternatives.is_empty());
    assert_eq!(f.recommended_index, 0);
}
#[test]
fn invalid_loops_do_not_claim_closure() {
    let bow = [[0., 0., 0.], [6., 6., 0.], [0., 6., 0.], [6., 0., 0.]];
    assert!(close_boundary_loop(&loop_edges(&bow, 1.), [0., 0., 1.]).is_err());
    let e = loop_edges(&poly(6), 1.);
    assert!(close_boundary_loop(&e[..5], [0., 0., 1.]).is_err());
}

#[test]
fn reduced_quad_layout_preserves_every_rational_boundary_and_diagonal() {
    for n in [4, 6, 8, 10] {
        let vertices = poly(n);
        let mut e = loop_edges(&vertices, 0.94);
        // Nonuniform native axes and mixed degrees across the input loop.
        let linear = Axis::new(1, vec![-4., -4., 2., 2.]).unwrap();
        for i in (0..n).step_by(2) {
            e[i] = IsoCurve::new(
                linear.clone(),
                vec![vertices[i], vertices[(i + 1) % n]],
                vec![1.; 2],
            )
            .unwrap();
        }
        let f = close_boundary_loop(&e, [0., 0., 1.]).unwrap();
        let q = &f.alternatives[0];
        let mut checked = 0;
        for r in &q.regions {
            let s = &q.patches[r.first_patch].surface;
            for i in 0..4 {
                let a = r.vertices[i];
                let b = r.vertices[(i + 1) % 4];
                for k in 0..=20 {
                    let t = k as f64 / 20.;
                    let uv = match i {
                        0 => [t, 0.],
                        1 => [1., t],
                        2 => [1. - t, 1.],
                        _ => [0., 1. - t],
                    };
                    let got = s.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                    let want = if b == (a + 1) % n {
                        let [lo, hi] = e[a].axis().domain();
                        e[a].jet_ordered(lo + (hi - lo) * t, 0).unwrap()[0]
                    } else {
                        std::array::from_fn(|k| (1. - t) * vertices[a][k] + t * vertices[b][k])
                    };
                    near(got, want);
                }
                if b == (a + 1) % n {
                    checked += 1;
                }
            }
        }
        assert_eq!(checked, n);
    }
}
