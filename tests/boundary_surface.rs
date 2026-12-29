use witness_x::boundary::coons_patch;
use witness_x::nurbs::{Axis, IsoCurve};
use witness_x::Error;

fn curve(points: [[f64; 3]; 3], weight: f64, range: [f64; 2]) -> IsoCurve {
    IsoCurve::new(
        Axis::new(
            2,
            vec![range[0]; 3]
                .into_iter()
                .chain(vec![range[1]; 3])
                .collect(),
        )
        .unwrap(),
        points.to_vec(),
        vec![1., weight, 1.],
    )
    .unwrap()
}
fn edges(w: f64, scale: f64, shift: f64) -> [IsoCurve; 4] {
    let p = |x: f64, y: f64, z: f64| [shift + x * scale, y * scale, z * scale];
    [
        curve([p(0., 0., 0.), p(5., 0., 1.), p(10., 0., 0.)], w, [-2., 4.]),
        curve([p(0., 8., 0.), p(5., 8., 2.), p(10., 8., 0.)], w, [-2., 4.]),
        curve([p(0., 0., 0.), p(0., 4., 0.5), p(0., 8., 0.)], w, [3., 7.]),
        curve(
            [p(10., 0., 0.), p(10., 4., 1.5), p(10., 8., 0.)],
            w,
            [3., 7.],
        ),
    ]
}
fn hcurve(c: &IsoCurve, t: f64) -> [f64; 4] {
    let b = [(1. - t) * (1. - t), 2. * t * (1. - t), t * t];
    let mut h = [0.; 4];
    for (i, f) in b.into_iter().enumerate() {
        let w = f * c.weights()[i];
        for (j, x) in h.iter_mut().enumerate().take(3) {
            *x += c.poles()[i][j] * w;
        }
        h[3] += w;
    }
    h
}
fn reference(e: &[IsoCurve; 4], u: f64, v: f64) -> [f64; 3] {
    let b = hcurve(&e[0], u);
    let t = hcurve(&e[1], u);
    let l = hcurve(&e[2], v);
    let r = hcurve(&e[3], v);
    let corners = [
        hcurve(&e[0], 0.),
        hcurve(&e[0], 1.),
        hcurve(&e[1], 0.),
        hcurve(&e[1], 1.),
    ];
    let bilinear = [(1. - u) * (1. - v), u * (1. - v), (1. - u) * v, u * v];
    let h: [f64; 4] = std::array::from_fn(|k| {
        (1. - v) * b[k] + v * t[k] + (1. - u) * l[k] + u * r[k]
            - corners
                .iter()
                .zip(bilinear)
                .map(|(c, f)| c[k] * f)
                .sum::<f64>()
    });
    [h[0] / h[3], h[1] / h[3], h[2] / h[3]]
}

#[test]
fn forty_rational_boundary_cases_match_independent_homogeneous_formula() {
    for weight in [0.8, 0.85, 0.9, 0.95, 1.] {
        for i in 0..8 {
            let e = edges(weight, 1. + i as f64 * 0.25, i as f64 * 13.);
            let original = e.clone();
            let patch = coons_patch(&e[0], &e[1], &e[2], &e[3], [0., 0., 1.]).unwrap();
            let s = patch.surface;
            assert!(patch.projected_normal_lower_bound > 0.);
            assert_eq!(e, original);
            assert_eq!(s.axes().0, e[0].axis());
            assert_eq!(s.axes().1, e[2].axis());
            for j in 0..=8 {
                for k in 0..=8 {
                    let u = k as f64 / 8.;
                    let v = j as f64 / 8.;
                    let got = s.jet_ordered(-2. + 6. * u, 3. + 4. * v, 0).unwrap()[0][0];
                    let want = reference(&e, u, v);
                    assert!(
                        got.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-8),
                        "{got:?} {want:?}"
                    );
                }
            }
        }
    }
}
#[test]
fn rejects_incompatible_corner() {
    let e = edges(1., 1., 0.);
    let bad = curve([[0., 0., 0.1], [0., 4., 0.], [0., 8., 0.]], 1., [3., 7.]);
    assert_eq!(
        coons_patch(&e[0], &e[1], &bad, &e[3], [0., 0., 1.]),
        Err(Error::ConstraintViolation)
    );
}
#[test]
fn rejects_incompatible_opposite_domain() {
    let e = edges(1., 1., 0.);
    let bad = curve([[0., 8., 0.], [5., 8., 2.], [10., 8., 0.]], 1., [0., 1.]);
    assert!(coons_patch(&e[0], &bad, &e[2], &e[3], [0., 0., 1.]).is_err());
}
#[test]
fn rejects_nonpositive_coons_weights() {
    let e = edges(0.1, 1., 0.);
    assert!(coons_patch(&e[0], &e[1], &e[2], &e[3], [0., 0., 1.]).is_err());
}
#[test]
fn rejects_wrong_normal_or_singular_panel() {
    let e = edges(1., 1., 0.);
    assert!(coons_patch(&e[0], &e[1], &e[2], &e[3], [0., 0., -1.]).is_err());
    let u = curve([[0., 0., 0.], [5., 0., 0.], [10., 0., 0.]], 1., [-2., 4.]);
    let l = curve([[0., 0., 0.]; 3], 1., [3., 7.]);
    let r = curve([[10., 0., 0.]; 3], 1., [3., 7.]);
    assert!(coons_patch(&u, &u, &l, &r, [0., 0., 1.]).is_err());
}

#[test]
fn compatible_multispan_curves_preserve_original_boundary_domains() {
    let u = Axis::new(2, vec![-2., -2., -2., 0., 4., 4., 4.]).unwrap();
    let v = Axis::new(1, vec![3., 3., 4., 7., 7.]).unwrap();
    let b = IsoCurve::new(
        u.clone(),
        vec![
            [0., 0., 0.],
            [1.6666666666666667, 0., 1.],
            [6.666666666666667, 0., 0.5],
            [10., 0., 0.],
        ],
        vec![1.; 4],
    )
    .unwrap();
    let t = IsoCurve::new(
        u,
        vec![
            [0., 8., 0.],
            [1.6666666666666667, 8., 0.5],
            [6.666666666666667, 8., 1.],
            [10., 8., 0.],
        ],
        vec![1.; 4],
    )
    .unwrap();
    let l = IsoCurve::new(
        v.clone(),
        vec![[0., 0., 0.], [0., 2., 0.25], [0., 8., 0.]],
        vec![1.; 3],
    )
    .unwrap();
    let r = IsoCurve::new(
        v,
        vec![[10., 0., 0.], [10., 2., 0.1], [10., 8., 0.]],
        vec![1.; 3],
    )
    .unwrap();
    let p = coons_patch(&b, &t, &l, &r, [0., 0., 1.]).unwrap().surface;
    for i in 0..=25 {
        let x = -2. + 6. * i as f64 / 25.;
        let y = 3. + 4. * i as f64 / 25.;
        for (got, want) in [
            (
                p.jet_ordered(x, 3., 0).unwrap()[0][0],
                b.jet_ordered(x, 0).unwrap()[0],
            ),
            (
                p.jet_ordered(x, 7., 0).unwrap()[0][0],
                t.jet_ordered(x, 0).unwrap()[0],
            ),
            (
                p.jet_ordered(-2., y, 0).unwrap()[0][0],
                l.jet_ordered(y, 0).unwrap()[0],
            ),
            (
                p.jet_ordered(4., y, 0).unwrap()[0][0],
                r.jet_ordered(y, 0).unwrap()[0],
            ),
        ] {
            assert!(got.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-8));
        }
    }
}

#[test]
fn accepts_compatible_nonunit_corner_weights_and_rejects_incompatible_cycles() {
    let e = edges(1., 1., 0.);
    let b = IsoCurve::new(
        e[0].axis().clone(),
        e[0].poles().to_vec(),
        vec![1., 1., 0.5],
    )
    .unwrap();
    let t = IsoCurve::new(
        e[1].axis().clone(),
        e[1].poles().to_vec(),
        vec![1., 1., 0.5],
    )
    .unwrap();
    let s = coons_patch(&b, &t, &e[2], &e[3], [0., 0., 1.])
        .unwrap()
        .surface;
    for i in 0..=10 {
        let x = -2. + 6. * i as f64 / 10.;
        let y = 3. + 4. * i as f64 / 10.;
        for (got, want) in [
            (
                s.jet_ordered(x, 3., 0).unwrap()[0][0],
                b.jet_ordered(x, 0).unwrap()[0],
            ),
            (
                s.jet_ordered(x, 7., 0).unwrap()[0][0],
                t.jet_ordered(x, 0).unwrap()[0],
            ),
            (
                s.jet_ordered(-2., y, 0).unwrap()[0][0],
                e[2].jet_ordered(y, 0).unwrap()[0],
            ),
            (
                s.jet_ordered(4., y, 0).unwrap()[0][0],
                e[3].jet_ordered(y, 0).unwrap()[0],
            ),
        ] {
            assert!(got.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-8));
        }
    }
    assert!(coons_patch(&b, &e[1], &e[2], &e[3], [0., 0., 1.]).is_err());
}
