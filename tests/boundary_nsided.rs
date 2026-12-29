use witness_x::{
    boundary::fill_n_sided,
    nurbs::{Axis, IsoCurve},
    Error,
};

fn edges(n: usize, weight: f64, scale: f64) -> Vec<IsoCurve> {
    let a = Axis::new(2, vec![-2., -2., -2., 3., 3., 3.]).unwrap();
    let pts: Vec<_> = (0..n)
        .map(|i| {
            let t = 2. * std::f64::consts::PI * i as f64 / n as f64;
            [
                10. * scale * t.cos(),
                10. * scale * t.sin(),
                0.5 * scale * (2. * t).sin(),
            ]
        })
        .collect();
    (0..n)
        .map(|i| {
            let p = pts[i];
            let q = pts[(i + 1) % n];
            let m = [
                (p[0] + q[0]) * 0.5,
                (p[1] + q[1]) * 0.5,
                (p[2] + q[2]) * 0.5 + 0.75 * scale,
            ];
            IsoCurve::new(a.clone(), vec![p, m, q], vec![1., weight, 1.]).unwrap()
        })
        .collect()
}
fn near(a: [f64; 3], b: [f64; 3]) {
    assert!(
        a.iter().zip(b).all(|(x, y)| (x - y).abs() <= 1e-8),
        "{a:?} {b:?}"
    );
}
#[test]
fn forty_curved_boundary_loops_preserve_all_edges_and_shared_spokes() {
    for n in [3, 5, 6, 8, 12] {
        for k in 0..8 {
            let e = edges(n, 0.86 + 0.02 * k as f64, 1. + k as f64 * 0.2);
            let old = e.clone();
            let f = fill_n_sided(&e, [0., 0., 1.]).unwrap();
            assert_eq!(e, old);
            assert_eq!(f.patches.len(), n);
            assert_eq!(f.split_parameters, vec![0.5; n]);
            for i in 0..n {
                let p = &f.patches[i].surface;
                assert!(f.patches[i].projected_normal_lower_bound > 0.);
                let next = &f.patches[(i + 1) % n].surface;
                let [ul, uh] = p.axes().0.domain();
                let [vl, vh] = p.axes().1.domain();
                let [nl, nh] = next.axes().0.domain();
                let [al, ah] = next.axes().1.domain();
                for j in 0..=10 {
                    let t = j as f64 / 10.;
                    let u = ul + (uh - ul) * t;
                    let v = vl + (vh - vl) * t;
                    let source = e[i].jet_ordered(-2. + 2.5 * t, 0).unwrap()[0];
                    near(p.jet_ordered(u, vl, 0).unwrap()[0][0], source);
                    let prev = e[(i + n - 1) % n].jet_ordered(3. - 2.5 * t, 0).unwrap()[0];
                    near(p.jet_ordered(ul, v, 0).unwrap()[0][0], prev);
                    // Both sides of the shared spoke use compatible rational
                    // parameterizations on this common-degree fixture.
                    near(
                        p.jet_ordered(uh, v, 0).unwrap()[0][0],
                        next.jet_ordered(nl + (nh - nl) * t, ah, 0).unwrap()[0][0],
                    );
                }
                near(p.jet_ordered(uh, vh, 0).unwrap()[0][0], f.center_mm);
                assert!(al < ah);
            }
        }
    }
}
#[test]
fn supports_thirty_two_edges() {
    let e = edges(32, 1., 1.);
    assert_eq!(fill_n_sided(&e, [0., 0., 1.]).unwrap().patches.len(), 32);
}
#[test]
fn rejects_open_wrong_orientation_and_unsupported_side_count() {
    let e = edges(5, 1., 1.);
    assert!(fill_n_sided(&e[..4], [0., 0., 1.]).is_err());
    assert!(fill_n_sided(&e, [0., 0., -1.]).is_err());
    assert!(fill_n_sided(&[], [0., 0., 1.]).is_err());
    assert!(fill_n_sided(&edges(33, 1., 1.), [0., 0., 1.]).is_err());
}
#[test]
fn rejects_nonstraight_projected_curve_and_bow_tie() {
    let mut e = edges(5, 1., 1.);
    let mut p = e[0].poles().to_vec();
    p[1][0] += 1.;
    e[0] = IsoCurve::new(e[0].axis().clone(), p, vec![1.; 3]).unwrap();
    assert_eq!(
        fill_n_sided(&e, [0., 0., 1.]),
        Err(Error::ConstraintViolation)
    );
    let pts = [[0., 0., 0.], [10., 10., 0.], [0., 10., 0.], [10., 0., 0.]];
    let a = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    let e: Vec<_> = (0..4)
        .map(|i| IsoCurve::new(a.clone(), vec![pts[i], pts[(i + 1) % 4]], vec![1.; 2]).unwrap())
        .collect();
    assert!(fill_n_sided(&e, [0., 0., 1.]).is_err());
}

#[test]
fn mixed_degrees_and_native_domains_preserve_geometric_spokes() {
    let mut e = edges(7, 0.9, 1.);
    for i in (0..7).step_by(2) {
        let p = e[i].poles()[0];
        let q = *e[i].poles().last().unwrap();
        e[i] = IsoCurve::new(
            Axis::new(1, vec![10., 10., 17., 17.]).unwrap(),
            vec![p, q],
            vec![1.; 2],
        )
        .unwrap();
    }
    let f = fill_n_sided(&e, [0., 0., 1.]).unwrap();
    assert_eq!(f.patches.len(), 7);
    assert_eq!(
        f.split_parameters,
        vec![13.5, 0.5, 13.5, 0.5, 13.5, 0.5, 13.5]
    );
    for i in 0..7 {
        let s = &f.patches[i].surface;
        let next = &f.patches[(i + 1) % 7].surface;
        let [a, b] = s.axes().0.domain();
        let [c, d] = s.axes().1.domain();
        let [x, y] = next.axes().0.domain();
        let h = next.axes().1.domain()[1];
        let [lo, hi] = e[i].axis().domain();
        for j in 0..=16 {
            let t = j as f64 / 16.;
            near(
                s.jet_ordered(a + (b - a) * t, c, 0).unwrap()[0][0],
                e[i].jet_ordered(lo + (hi - lo) * 0.5 * t, 0).unwrap()[0],
            );
            near(
                s.jet_ordered(b, c + (d - c) * t, 0).unwrap()[0][0],
                next.jet_ordered(x + (y - x) * t, h, 0).unwrap()[0][0],
            );
        }
    }
}
