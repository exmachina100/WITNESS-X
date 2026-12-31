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
    sew_closed_native_region_shell(&faces, 1e-6).unwrap()
}
