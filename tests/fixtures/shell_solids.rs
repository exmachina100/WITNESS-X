//! Closed operand solids shared by the Boolean tests and evidence example.
//! Only surfaces, outlines and shared edge identities; exact volumes.
#![allow(dead_code)]
use witness_x::{
    nurbs::{Axis, Surface},
    sewing::{sew_closed_native_region_shell, NativeHoledTrimShell, NativeSewArc, NativeSewFace},
    trim::{FreeTrimRegion, UvCurve},
};

pub type P = [f64; 3];
pub const PI: f64 = std::f64::consts::PI;
pub const K: f64 = 0.4;
pub const C: [f64; 2] = [0.5, 1.75];

pub fn axis(d: usize, lo: f64, inner: &[f64], hi: f64) -> Axis {
    Axis::new(
        d,
        [vec![lo; d + 1], inner.to_vec(), vec![hi; d + 1]].concat(),
    )
    .unwrap()
}
pub fn sub(a: P, b: P) -> P {
    std::array::from_fn(|k| a[k] - b[k])
}
pub fn dot(a: P, b: P) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
pub fn cross(a: P, b: P) -> P {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
pub fn dist(a: P, b: P) -> f64 {
    let d = sub(a, b);
    dot(d, d).sqrt()
}
/// Exact piecewise quadratic with a second-derivative jump at K.
pub fn f(x: f64) -> f64 {
    C[usize::from(x > K)] * (x - K) * (x - K)
}
/// Its integral from K.
pub fn g(x: f64) -> f64 {
    C[usize::from(x > K)] * (x - K).powi(3) / 3.
}
/// Integral of 1 + f(x) + f(y) - z over a rectangle.
pub fn column(x: [f64; 2], y: [f64; 2], z: f64) -> f64 {
    let (dx, dy) = (x[1] - x[0], y[1] - y[0]);
    (1. - z) * dx * dy + (g(x[1]) - g(x[0])) * dy + (g(y[1]) - g(y[0])) * dx
}

pub type Loop = Vec<UvCurve>;
pub fn line(p: [f64; 2], q: [f64; 2]) -> UvCurve {
    UvCurve::new(axis(1, 0., &[], 1.), vec![p, q], vec![1.; 2]).unwrap()
}
/// Counterclockwise domain outline with vertices at given breaks.
pub fn outline(s: &Surface, ub: &[f64], vb: &[f64]) -> Loop {
    let ([a, b], [c, d]) = (s.axes().0.domain(), s.axes().1.domain());
    let mut p = vec![];
    p.extend([&[a], ub].concat().iter().map(|&u| [u, c]));
    p.extend([&[c], vb].concat().iter().map(|&v| [b, v]));
    p.extend([ub, &[b]].concat().iter().rev().map(|&u| [u, d]));
    p.extend([vb, &[d]].concat().iter().rev().map(|&v| [a, v]));
    (0..p.len())
        .map(|i| line(p[i], p[(i + 1) % p.len()]))
        .collect()
}
/// Name shared vertices and edges by position; orient outward from `center`.
pub fn sew(parts: Vec<(Surface, Loop)>, center: P) -> NativeHoledTrimShell {
    let mut points: Vec<P> = vec![];
    let mut edges: Vec<[u64; 2]> = vec![];
    let faces: Vec<_> = parts
        .into_iter()
        .enumerate()
        .map(|(i, (s, outer))| {
            let at = |uv: [f64; 2]| s.jet_ordered(uv[0], uv[1], 1).unwrap();
            let mut vertex = |p: P| {
                let k = points.iter().position(|q| dist(*q, p) < 1e-9);
                k.unwrap_or_else(|| {
                    points.push(p);
                    points.len() - 1
                }) as u64
                    + 1
            };
            let arcs = outer
                .iter()
                .map(|c| {
                    let q = c.poles();
                    let v = [vertex(at(q[0])[0][0]), vertex(at(q[q.len() - 1])[0][0])];
                    let key = [v[0].min(v[1]), v[0].max(v[1])];
                    let e = edges.iter().position(|x| *x == key).unwrap_or_else(|| {
                        edges.push(key);
                        edges.len() - 1
                    });
                    NativeSewArc {
                        edge_id: e as u64 + 1,
                        vertices: v,
                    }
                })
                .collect();
            let mut mid = [0.; 2];
            for c in &outer {
                for (m, x) in mid.iter_mut().zip(c.poles()[0]) {
                    *m += x / outer.len() as f64;
                }
            }
            let j = at(mid);
            NativeSewFace {
                id: i as u64 + 1,
                reversed: dot(cross(j[1][0], j[0][1]), sub(j[0][0], center)) < 0.,
                region: FreeTrimRegion::new(s, outer, vec![]).unwrap(),
                arcs,
            }
        })
        .collect();
    sew_closed_native_region_shell(&faces, 1e-9).unwrap()
}
pub type Frame = [P; 3];
pub const UNIT: Frame = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
pub fn skew() -> Frame {
    // Orthonormal: two rotations by unrelated angles.
    let (s, c) = 0.7_f64.sin_cos();
    let (t, d) = 0.35_f64.sin_cos();
    [[c, s, 0.], [-s * d, c * d, t], [s * t, -c * t, d]]
}
pub fn put(m: &Frame, p: P) -> P {
    std::array::from_fn(|k| (0..3).map(|i| m[i][k] * p[i]).sum())
}
pub fn quad(m: &Frame, c: [P; 4]) -> Surface {
    Surface::new(
        axis(1, 0., &[], 1.),
        axis(1, 0., &[], 1.),
        c.map(|p| put(m, p)).to_vec(),
        vec![1.; 4],
    )
    .unwrap()
}
pub fn boxed(m: &Frame, lo: P, hi: P) -> NativeHoledTrimShell {
    let c =
        |i: usize| -> P { std::array::from_fn(|k| if i >> k & 1 == 0 { lo[k] } else { hi[k] }) };
    let faces = [
        [0, 1, 2, 3],
        [4, 5, 6, 7],
        [0, 1, 4, 5],
        [2, 3, 6, 7],
        [0, 2, 4, 6],
        [1, 3, 5, 7],
    ]
    .map(|q| {
        let s = quad(m, q.map(c));
        let o = outline(&s, &[], &[]);
        (s, o)
    });
    sew(
        faces.to_vec(),
        put(m, std::array::from_fn(|k| 0.5 * (lo[k] + hi[k]))),
    )
}
/// Unit block with the piecewise curved top z = 1 + f(x) + f(y).
pub fn block(m: &Frame) -> NativeHoledTrimShell {
    let (gr, fp) = (
        [0., 0.5 * K, 0.5 * (K + 1.), 1.],
        [C[0] * K * K, 0., 0., C[1] * (1. - K) * (1. - K)],
    );
    let q = || axis(2, 0., &[K], 1.);
    let mut p = vec![];
    for j in 0..4 {
        for i in 0..4 {
            p.push(put(m, [gr[i], gr[j], 1. + fp[i] + fp[j]]));
        }
    }
    let top = Surface::new(q(), q(), p, vec![1.; 16]).unwrap();
    let mut faces = vec![(top.clone(), outline(&top, &[K], &[K]))];
    for (k, x) in [(0, 0.), (0, 1.), (1, 0.), (1, 1.)] {
        let mut p = vec![];
        for up in [false, true] {
            for i in 0..4 {
                let z = if up { 1. + fp[i] + f(x) } else { 0. };
                p.push(put(m, if k == 0 { [x, gr[i], z] } else { [gr[i], x, z] }));
            }
        }
        let s = Surface::new(q(), axis(1, 0., &[], 1.), p, vec![1.; 8]).unwrap();
        let o = outline(&s, &[K], &[]);
        faces.push((s, o));
    }
    let s = quad(m, [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [1., 1., 0.]]);
    let o = outline(&s, &[K], &[K]);
    faces.push((s, o));
    sew(faces, put(m, [0.5; 3]))
}
/// Exact rational cylinder about a z axis, seams turned by `turn`.
pub fn cylinder(m: &Frame, c: [f64; 2], r: f64, z: [f64; 2], turn: f64) -> NativeHoledTrimShell {
    let w = 0.5_f64.sqrt();
    let ring: Vec<[f64; 2]> = (0..9)
        .map(|i| {
            let (s, co) = (turn + PI / 4. * i as f64).sin_cos();
            let q = if i % 2 == 0 { r } else { r / w };
            [c[0] + q * co, c[1] + q * s]
        })
        .collect();
    let at = |i: usize| ring[i % 8];
    let mut faces = vec![];
    for i in 0..4 {
        let p = z
            .iter()
            .flat_map(|&h| (0..3).map(move |k| (k, h)))
            .map(|(k, h)| put(m, [at(2 * i + k)[0], at(2 * i + k)[1], h]))
            .collect();
        let s = Surface::new(
            axis(2, 0., &[], 1.),
            axis(1, 0., &[], 1.),
            p,
            vec![1., w, 1., 1., w, 1.],
        )
        .unwrap();
        let o = outline(&s, &[], &[]);
        faces.push((s, o));
    }
    let b = 1.5 * r;
    for h in z {
        let q = |x: f64, y: f64| [c[0] + b * x, c[1] + b * y, h];
        let s = quad(m, [q(-1., -1.), q(1., -1.), q(-1., 1.), q(1., 1.)]);
        let uv =
            |p: [f64; 2]| -> [f64; 2] { std::array::from_fn(|k| 0.5 + (p[k] - c[k]) / (2. * b)) };
        let o = (0..4)
            .map(|i| {
                UvCurve::new(
                    axis(2, 0., &[], 1.),
                    (0..3).map(|k| uv(at(2 * i + k))).collect(),
                    vec![1., w, 1.],
                )
                .unwrap()
            })
            .collect();
        faces.push((s, o));
    }
    sew(faces, put(m, [c[0], c[1], 0.5 * (z[0] + z[1])]))
}
