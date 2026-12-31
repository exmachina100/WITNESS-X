//! Independent malformed signed nesting readback adversaries.
#![allow(dead_code)]
use super::*;
use crate::{
    nurbs::{Axis, Surface},
    sewing::{sew_closed_native_region_shell, NativeSewArc, NativeSewFace},
    trim::{FreeTrimRegion, UvCurve},
};
pub type P = [f64; 3];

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

#[test]
fn malformed_touching_crossing_and_outside_voids_refuse() {
    let fixtures = [
        vec![([0., 2., 2.], [3., 5., 5.])],
        vec![([2., 2., 2.], [5., 5., 5.]), ([4., 4., 4.], [7., 7., 7.])],
        vec![([12., 12., 12.], [14., 14., 14.])],
    ];
    for boxes in fixtures {
        let mut b = vec![PositiveBoundary {
            original_index: 0,
            inward: false,
            positive: boxed(&UNIT, [0.; 3], [10.; 3]),
        }];
        for (i, (lo, hi)) in boxes.into_iter().enumerate() {
            b.push(PositiveBoundary {
                original_index: i + 1,
                inward: true,
                positive: boxed(&UNIT, lo, hi),
            });
        }
        // Deliberately skip writer's signed preflight, only to generate
        // structurally valid malformed STEP from individually valid shells.
        let (text, id, _, _) = compose_positive_boundaries(&b, STRICT_MM).unwrap();
        let err = StepFile::parse(&text)
            .unwrap()
            .edited_native_solid_with_voids(id)
            .unwrap_err();
        assert!(
            matches!(err, EditedVoidStepError::SignedTopology(_)),
            "{err:?}"
        );
    }
}
