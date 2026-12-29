use witness_x::{
    nurbs::{Axis, Surface},
    Point,
};
pub fn fixture(case: usize) -> (Surface, Surface, [usize; 3]) {
    let p = 2 + case % 5;
    let q = 2 + (case / 5) % 5;
    let axes = [
        [0, 1, 2],
        [1, 2, 0],
        [2, 0, 1],
        [1, 0, 2],
        [0, 2, 1],
        [2, 1, 0],
    ][case % 6];
    let x_forward = case % 4 != 0;
    let y_forward = case % 5 != 0;
    let shift = case as f64 * 0.125;
    let axis = |d: usize, [a, b]: [f64; 2]| {
        Axis::new(d, [vec![a; d + 1], vec![b; d + 1]].concat()).unwrap()
    };
    let make = |upper: bool| {
        let domain = if upper {
            [[2. + shift, 7. + shift], [-4., 3.]]
        } else {
            [[-2., 3.], [1. + shift, 5. + shift]]
        };
        let mut poles = Vec::new();
        for j in 0..=q {
            for i in 0..=p {
                let x = if x_forward { i } else { p - i };
                let y = if y_forward { j } else { q - j };
                let mut c = [0.; 3];
                c[axes[0]] = x as f64 * 0.75 + (x * x) as f64 * 0.03125 + shift;
                c[axes[1]] = y as f64 * 0.5 + (y * y) as f64 * 0.0625 - shift;
                c[axes[2]] = (i * i + j * j + i * j) as f64 * 0.03125 + shift;
                if upper {
                    c[axes[2]] += 1.5 + (case % 7) as f64 * 0.125 + (i + j) as f64 * 0.0625;
                }
                poles.push(c);
            }
        }
        Surface::new(
            axis(p, domain[0]),
            axis(q, domain[1]),
            poles,
            vec![1.; (p + 1) * (q + 1)],
        )
        .unwrap()
    };
    (make(false), make(true), axes)
}
pub fn uv(s: &Surface, u: f64, v: f64) -> [f64; 2] {
    let a = s.axes().0.domain();
    let b = s.axes().1.domain();
    [
        if u == 1. {
            a[1]
        } else {
            a[0] + (a[1] - a[0]) * u
        },
        if v == 1. {
            b[1]
        } else {
            b[0] + (b[1] - b[0]) * v
        },
    ]
}
pub fn side_uv(k: usize, t: f64) -> [f64; 2] {
    match k {
        0 => [t, 0.],
        1 => [1., t],
        2 => [1. - t, 1.],
        _ => [0., 1. - t],
    }
}
pub fn point(s: &Surface, u: f64, v: f64) -> Point {
    let [u, v] = uv(s, u, v);
    s.jet_ordered(u, v, 0).unwrap()[0][0]
}
/// Independent tensor Gauss–Legendre integration on normalized UV;
/// 8 points integrate products through degree 15, above the admitted 11.
pub fn quadrature(lower: &Surface, upper: &Surface, axes: [usize; 3]) -> f64 {
    const X: [f64; 8] = [
        -0.9602898564975363,
        -0.7966664774136267,
        -0.525532409916329,
        -0.1834346424956498,
        0.1834346424956498,
        0.525532409916329,
        0.7966664774136267,
        0.9602898564975363,
    ];
    const W: [f64; 8] = [
        0.1012285362903763,
        0.2223810344533745,
        0.3137066458778873,
        0.362683783378362,
        0.362683783378362,
        0.3137066458778873,
        0.2223810344533745,
        0.1012285362903763,
    ];
    let [x, y, z] = axes;
    let mut volume = 0.;
    let ud = lower.axes().0.domain();
    let vd = lower.axes().1.domain();
    for (i, &u) in X.iter().enumerate() {
        for (j, &v) in X.iter().enumerate() {
            let u = (u + 1.) * 0.5;
            let v = (v + 1.) * 0.5;
            let [a, b] = uv(lower, u, v);
            let [c, d] = uv(upper, u, v);
            let l = lower.jet_ordered(a, b, 1).unwrap();
            let h = upper.jet_ordered(c, d, 0).unwrap()[0][0];
            let jac = (l[1][0][x] * l[0][1][y] - l[0][1][x] * l[1][0][y]).abs()
                * (ud[1] - ud[0])
                * (vd[1] - vd[0]);
            volume += W[i] * W[j] * 0.25 * jac * (h[z] - l[0][0][z]);
        }
    }
    volume
}

#[allow(dead_code)]
pub fn bulged(axes: [usize; 3]) -> (witness_x::nurbs::Surface, witness_x::nurbs::Surface) {
    use witness_x::nurbs::{Axis, Surface};
    let a = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let build = |upper| {
        let mut poles = vec![];
        for j in 0..3 {
            for i in 0..3 {
                let mut p = [0.; 3];
                p[axes[0]] = i as f64 / 2.;
                p[axes[1]] = j as f64 / 2.;
                p[axes[2]] = if upper {
                    if i == 1 && j == 1 {
                        2.
                    } else {
                        1.
                    }
                } else {
                    0.
                };
                poles.push(p);
            }
        }
        Surface::new(a.clone(), a.clone(), poles, vec![1.; 9]).unwrap()
    };
    (build(false), build(true))
}

#[allow(dead_code)]
pub fn step_fixture(case: usize) -> (Surface, Surface, [usize; 3]) {
    if case < 2 {
        let axes = if case == 0 { [0, 1, 2] } else { [2, 1, 0] };
        let (a, b) = bulged(axes);
        (a, b, axes)
    } else {
        fixture(case)
    }
}
