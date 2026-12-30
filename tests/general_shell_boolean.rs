//! End-to-end Booleans of general closed native shells against exact volumes.
//! Operands are only surfaces, outlines and shared edge identities; no cut,
//! seed, classification or correspondence is supplied.
use witness_x::{
    brep_boolean::NativeBooleanOperation::{self, Difference, Intersection, Union},
    nurbs::{Axis, Surface},
    sewing::{sew_closed_native_region_shell, NativeHoledTrimShell, NativeSewArc, NativeSewFace},
    shell_boolean::{
        boolean_shells, measure_shell, NativeSolid, ShellBooleanError, ShellBooleanOptions,
        SolidShellDocument,
    },
    trim::{FreeTrimRegion, UvCurve},
};

type P = [f64; 3];
const PI: f64 = std::f64::consts::PI;
const K: f64 = 0.4;
const C: [f64; 2] = [0.5, 1.75];

fn axis(d: usize, lo: f64, inner: &[f64], hi: f64) -> Axis {
    Axis::new(
        d,
        [vec![lo; d + 1], inner.to_vec(), vec![hi; d + 1]].concat(),
    )
    .unwrap()
}
fn sub(a: P, b: P) -> P {
    std::array::from_fn(|k| a[k] - b[k])
}
fn dot(a: P, b: P) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn cross(a: P, b: P) -> P {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn dist(a: P, b: P) -> f64 {
    let d = sub(a, b);
    dot(d, d).sqrt()
}
/// Exact piecewise quadratic with a second-derivative jump at K.
fn f(x: f64) -> f64 {
    C[usize::from(x > K)] * (x - K) * (x - K)
}
/// Its integral from K.
fn g(x: f64) -> f64 {
    C[usize::from(x > K)] * (x - K).powi(3) / 3.
}
/// Integral of 1 + f(x) + f(y) - z over a rectangle.
fn column(x: [f64; 2], y: [f64; 2], z: f64) -> f64 {
    let (dx, dy) = (x[1] - x[0], y[1] - y[0]);
    (1. - z) * dx * dy + (g(x[1]) - g(x[0])) * dy + (g(y[1]) - g(y[0])) * dx
}

type Loop = Vec<UvCurve>;
fn line(p: [f64; 2], q: [f64; 2]) -> UvCurve {
    UvCurve::new(axis(1, 0., &[], 1.), vec![p, q], vec![1.; 2]).unwrap()
}
/// Counterclockwise domain outline with vertices at given breaks.
fn outline(s: &Surface, ub: &[f64], vb: &[f64]) -> Loop {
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
fn sew(parts: Vec<(Surface, Loop)>, center: P) -> NativeHoledTrimShell {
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
                for k in 0..2 {
                    mid[k] += c.poles()[0][k] / outer.len() as f64;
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
type Frame = [P; 3];
const UNIT: Frame = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
fn skew() -> Frame {
    // Orthonormal: two rotations by unrelated angles.
    let (s, c) = 0.7_f64.sin_cos();
    let (t, d) = 0.35_f64.sin_cos();
    [[c, s, 0.], [-s * d, c * d, t], [s * t, -c * t, d]]
}
fn put(m: &Frame, p: P) -> P {
    std::array::from_fn(|k| (0..3).map(|i| m[i][k] * p[i]).sum())
}
fn quad(m: &Frame, c: [P; 4]) -> Surface {
    Surface::new(
        axis(1, 0., &[], 1.),
        axis(1, 0., &[], 1.),
        c.map(|p| put(m, p)).to_vec(),
        vec![1.; 4],
    )
    .unwrap()
}
fn boxed(m: &Frame, lo: P, hi: P) -> NativeHoledTrimShell {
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
fn block(m: &Frame) -> NativeHoledTrimShell {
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
fn cylinder(m: &Frame, c: [f64; 2], r: f64, z: [f64; 2], turn: f64) -> NativeHoledTrimShell {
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

fn volume(s: &NativeHoledTrimShell) -> f64 {
    measure_shell(s).unwrap().volume_mm3
}
fn run(
    a: &NativeHoledTrimShell,
    b: &NativeHoledTrimShell,
    op: NativeBooleanOperation,
) -> NativeSolid {
    let before = (a.clone(), b.clone());
    let r = boolean_shells(a, b, op, ShellBooleanOptions::default())
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"));
    assert_eq!(before, (a.clone(), b.clone()));
    for s in r.shells() {
        assert!(s
            .edges()
            .iter()
            .all(|e| e.evidence.lift_gap_bound_mm <= 1e-6));
    }
    r
}
/// All three operations against one exact overlap volume.
fn check(
    name: &str,
    a: &NativeHoledTrimShell,
    b: &NativeHoledTrimShell,
    va: f64,
    vb: f64,
    common: f64,
) -> [NativeSolid; 3] {
    assert!(
        (volume(a) - va).abs() < 1e-12 * va.max(1.),
        "{name} A {} {va}",
        volume(a)
    );
    assert!(
        (volume(b) - vb).abs() < 1e-12 * vb.max(1.),
        "{name} B {} {vb}",
        volume(b)
    );
    let out = [Union, Intersection, Difference].map(|op| run(a, b, op));
    let exact = [va + vb - common, common, va - common];
    for (r, e) in out.iter().zip(exact) {
        let v = r.measure().volume_mm3;
        println!(
            "BOOL {name} volume={v:.12} exact={e:.12} error={:.2e}",
            (v - e).abs()
        );
        assert!((v - e).abs() < 1e-7, "{name}: {v} {e}");
    }
    out
}
fn topology(r: &NativeSolid) -> Vec<(usize, usize)> {
    r.shells()
        .iter()
        .map(|s| (s.faces().len(), s.genus()))
        .collect()
}
fn block_volume() -> f64 {
    column([0., 1.], [0., 1.], 0.)
}

#[test]
fn skew_plane_removes_an_exact_tetrahedral_corner() {
    // A box whose one face lies on x+y+z=t near the cube corner.
    let t = 0.7;
    let n = 3_f64.sqrt().recip();
    let m: Frame = {
        let z = [n; 3];
        let h = 0.5_f64.sqrt();
        let x = [h, -h, 0.];
        [x, cross(z, x), z]
    };
    let a = boxed(&UNIT, [0.; 3], [1.; 3]);
    let b = boxed(&m, [-2.1, -1.9, -1.7], [1.8, 2.2, t * n]);
    let vb = 3.9 * 4.1 * (1.7 + t * n);
    let r = check("tetra", &a, &b, 1., vb, t.powi(3) / 6.);
    assert_eq!(topology(&r[1]), [(4, 0)]);
    assert_eq!(topology(&r[2]), [(7, 0)]);
}

#[test]
fn square_post_makes_a_pocket_and_a_through_hole_in_a_curved_block() {
    let (x, y) = ([0.15, 0.7], [0.22, 0.81]);
    for m in [UNIT, skew()] {
        let a = block(&m);
        let base = (x[1] - x[0]) * (y[1] - y[0]);
        let b = boxed(&m, [x[0], y[0], 0.5], [x[1], y[1], 2.5]);
        let r = check(
            "pocket",
            &a,
            &b,
            block_volume(),
            base * 2.,
            column(x, y, 0.5),
        );
        assert_eq!(topology(&r[0]), [(11, 0)]);
        assert_eq!(topology(&r[1]), [(6, 0)]);
        assert_eq!(topology(&r[2]), [(11, 0)]);
        let b = boxed(&m, [x[0], y[0], -0.6], [x[1], y[1], 2.5]);
        let r = check(
            "through",
            &a,
            &b,
            block_volume(),
            base * 3.1,
            column(x, y, 0.),
        );
        assert_eq!(topology(&r[0]), [(16, 0)]);
        assert_eq!(topology(&r[2]), [(10, 1)]);
    }
}

#[test]
fn round_tool_cuts_the_curved_top_with_an_exact_volume() {
    // Centered on the knot corner, so each quarter integrates in closed form.
    let r = 0.27;
    let bowl = (C[0] + C[1]) * PI * r.powi(4) / 4.;
    for m in [UNIT, skew()] {
        let a = block(&m);
        for (z, genus) in [(0.5, 0), (-0.3, 1)] {
            let b = cylinder(&m, [K, K], r, [z, 2.4], 0.3);
            let depth = if genus == 0 { 0.5 } else { 1. };
            let out = check(
                "round",
                &a,
                &b,
                block_volume(),
                PI * r * r * (2.4 - z),
                PI * r * r * depth + bowl,
            );
            assert_eq!(out[2].shells()[0].genus(), genus);
        }
    }
}

#[test]
fn overlapping_corner_cuts_edges_of_both_bodies() {
    let (lo, hi) = ([0.6, 0.55, 0.7], [1.5, 1.7, 2.6]);
    for m in [UNIT, skew()] {
        let (a, b) = (block(&m), boxed(&m, lo, hi));
        let out = check(
            "corner",
            &a,
            &b,
            block_volume(),
            (0..3).map(|k| hi[k] - lo[k]).product(),
            column([lo[0], 1.], [lo[1], 1.], lo[2]),
        );
        assert!(out
            .iter()
            .all(|r| r.shells().len() == 1 && r.shells()[0].genus() == 0));
    }
}

#[test]
fn results_are_valid_operands_for_further_operations() {
    let a = block(&UNIT);
    let (x, y) = ([0.12, 0.33], [0.15, 0.82]);
    let first = run(
        &a,
        &boxed(&UNIT, [x[0], y[0], 0.5], [x[1], y[1], 2.5]),
        Difference,
    );
    let v1 = block_volume() - column(x, y, 0.5);
    let r = 0.14;
    let c = [0.72, 0.7];
    let second = run(
        &first.shells()[0],
        &cylinder(&UNIT, c, r, [-0.5, 3.], 0.3),
        Difference,
    );
    // Disc wholly on the upper quadratic pieces.
    let disc = PI * r * r * (1. + C[1] * ((c[0] - K).powi(2) + (c[1] - K).powi(2) + r * r / 2.));
    let v = second.measure().volume_mm3;
    println!("BOOL chain error={:.2e}", (v - v1 + disc).abs());
    assert!((v - v1 + disc).abs() < 1e-7);
    assert_eq!(second.shells()[0].genus(), 1);
    // A box that crosses the earlier pocket's own cut edges.
    let (p, q) = ([0.05, 0.25], [0.4, 0.6]);
    let third = run(
        &second.shells()[0],
        &boxed(&UNIT, [p[0], q[0], 0.8], [p[1], q[1], 2.7]),
        Difference,
    );
    let extra = column([p[0], x[0]], q, 0.8);
    let v3 = third.measure().volume_mm3;
    println!("BOOL chain3 error={:.2e}", (v3 - v + extra).abs());
    assert!((v3 - v + extra).abs() < 1e-7);
}

#[test]
fn separate_nested_and_touching_bodies_are_told_apart() {
    let a = block(&skew());
    let va = block_volume();
    let far = boxed(&skew(), [2., 0., 0.], [3., 1., 1.]);
    let u = run(&a, &far, Union);
    assert_eq!(u.shells().len(), 2);
    assert!((u.measure().volume_mm3 - va - 1.).abs() < 1e-11);
    assert!(run(&a, &far, Intersection).shells().is_empty());
    assert!((run(&a, &far, Difference).measure().volume_mm3 - va).abs() < 1e-11);
    let inner = cylinder(&skew(), [0.5, 0.45], 0.2, [0.3, 0.7], 0.1);
    let vi = PI * 0.04 * 0.4;
    assert!((run(&a, &inner, Union).measure().volume_mm3 - va).abs() < 1e-11);
    assert!((run(&a, &inner, Intersection).measure().volume_mm3 - vi).abs() < 1e-11);
    let hollow = run(&a, &inner, Difference);
    assert_eq!(hollow.shells().len(), 2);
    assert!((hollow.measure().volume_mm3 - va + vi).abs() < 1e-11);
    assert!(run(&inner, &a, Difference).shells().is_empty());
    // Coplanar bases are an overlap this operator must refuse, not guess.
    let flush = boxed(&skew(), [0.2, 0.2, 0.], [0.6, 0.6, 0.5]);
    for op in [Union, Intersection, Difference] {
        let r = boolean_shells(&a, &flush, op, ShellBooleanOptions::default());
        assert!(
            matches!(r, Err(ShellBooleanError::Unresolved { .. })),
            "{r:?}"
        );
    }
}

#[test]
fn document_previews_commits_undoes_and_refuses_stale_proposals() {
    let mut d = SolidShellDocument::new(block(&UNIT)).unwrap();
    let start = d.solid().clone();
    let post = |x: f64| boxed(&UNIT, [x, 0.2, 0.6], [x + 0.2, 0.7, 2.4]);
    let o = ShellBooleanOptions::default();
    let p = d.preview(&post(0.1), Difference, o).unwrap();
    let q = d.preview(&post(0.6), Difference, o).unwrap();
    assert_eq!((d.solid(), d.revision()), (&start, 0));
    let made = p.solid().clone();
    d.commit(p).unwrap();
    assert_eq!((d.solid(), d.revision()), (&made, 1));
    assert!(matches!(
        d.commit(q),
        Err(ShellBooleanError::StaleRevision { .. })
    ));
    assert_eq!(d.solid(), &made);
    d.undo().unwrap();
    assert_eq!((d.solid(), d.revision()), (&start, 2));
    d.redo().unwrap();
    assert_eq!((d.solid(), d.revision()), (&made, 3));
    let failed = d.preview(
        &boxed(&UNIT, [0.7, 0.2, 0.], [0.9, 0.7, 0.4]),
        Difference,
        o,
    );
    assert!(failed.is_err());
    assert_eq!((d.solid(), d.revision()), (&made, 3));
    // Every output face names its exact original support.
    for (i, shell) in d.solid().shells().iter().enumerate() {
        for f in shell.faces() {
            assert!(d.solid().face_source(i, f.id).is_some());
        }
    }
}
