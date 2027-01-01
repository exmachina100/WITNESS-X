//! Closed-form fixture of four knotted cubic faces, for several layouts.
//!
//! The construction of `boundary_knotted_neighbor_sides.rs`, with the knot
//! places, knot jumps and stored trim directions as data. Everything here is
//! stated for a patch with the faces on `VMin` and `VMax`. `turned` and
//! `turned_face` exchange parameters by permutation only.
#![allow(dead_code)]
use witness_x::{
    boundary::{NeighborSegment, NeighborSideMatch, TrimCorrespondence, TrimSideSegment},
    differential::analyze,
    network::Edge,
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, UvCurve},
};

pub const N: usize = 14;
pub type P = [f64; N];
pub fn p(c: &[f64]) -> P {
    std::array::from_fn(|i| c.get(i).copied().unwrap_or(0.))
}
pub fn add(a: P, b: P) -> P {
    std::array::from_fn(|i| a[i] + b[i])
}
pub fn scale(a: P, s: f64) -> P {
    a.map(|x| x * s)
}
pub fn mul(a: P, b: P) -> P {
    let mut out = [0.; N];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            if x * y != 0. {
                out[i + j] += x * y;
            }
        }
    }
    out
}
pub fn power(a: P, n: usize) -> P {
    (0..n).fold(p(&[1.]), |r, _| mul(r, a))
}
pub fn at(c: P, f: f64) -> f64 {
    c.iter().rev().fold(0., |r, x| r * f + x)
}
pub fn binomial(n: usize, k: usize) -> f64 {
    (0..k).fold(1., |r, i| r * (n - i) as f64 / (i + 1) as f64)
}
/// (x - g)^n expanded.
pub fn shifted(g: f64, n: usize) -> P {
    power(p(&[-g, 1.]), n)
}
pub fn blossom(c: P, d: usize, args: &[f64]) -> f64 {
    let mut e = vec![0.; d + 1];
    e[0] = 1.;
    for a in args {
        for i in (1..=d).rev() {
            e[i] += e[i - 1] * a;
        }
    }
    (0..=d).map(|i| c[i] * e[i] / binomial(d, i)).sum()
}
pub fn bezier(d: usize) -> Axis {
    Axis::new(d, [vec![0.; d + 1], vec![1.; d + 1]].concat()).unwrap()
}
pub const G: f64 = 0.5;
pub const HALVES: [[f64; 2]; 2] = [[0., G], [G, 1.]];
pub const UP: [f64; 3] = [0., 0., 1.];
pub const SPEED: f64 = 20.;
pub const BASE: [f64; 2] = [0., 60.];
/// Inner knot data of the four faces, all indexed by [end][face].
#[derive(Clone, Copy, Debug)]
pub struct Layout {
    /// Edge fraction of each face's knot.
    pub knot: [[f64; 2]; 2],
    /// Third-derivative jump there. Zero makes the knot redundant.
    pub jump: [[f64; 2]; 2],
    /// Whether the trim is stored against x.
    pub reversed: [[bool; 2]; 2],
}

/// Rational map of the second half: x = X / D, with D = 1, D' = 0 at G.
pub fn position(k: usize) -> (P, P) {
    if k == 0 {
        (p(&[0., 100.]), p(&[1.]))
    } else {
        let e = scale(shifted(G, 2), 0.4);
        let d = add(p(&[1.]), e);
        let n = add(scale(shifted(G, 1), 2.), e);
        (add(scale(d, 50.), scale(n, 50.)), d)
    }
}
pub fn x_at(k: usize, f: f64) -> f64 {
    let (x, d) = position(k);
    at(x, f) / at(d, f)
}
pub fn knot_x(l: &Layout, end: usize, k: usize) -> f64 {
    x_at(k, l.knot[end][k])
}
/// Profile polynomial in x, before (`false`) or after the face's knot.
pub fn profile(l: &Layout, end: usize, k: usize, after: bool) -> P {
    let first = |x: f64, active: bool| {
        let base = if end == 0 {
            p(&[40., 0.2, -0.004])
        } else {
            p(&[50., 0.1, -0.003])
        };
        let _ = x;
        if active {
            add(base, scale(shifted(knot_x(l, end, 0), 3), l.jump[end][0]))
        } else {
            base
        }
    };
    let own = if k == 0 {
        first(0., after)
    } else {
        // C1 continuation of the first face at x = 50, new curvature.
        let a = first(50., true);
        let slope: P = std::array::from_fn(|i| a.get(i + 1).map_or(0., |c| c * (i + 1) as f64));
        let bend = if end == 0 { -0.001 } else { -0.005 };
        let base = add(
            add(p(&[at(a, 50.)]), scale(shifted(50., 1), at(slope, 50.))),
            scale(shifted(50., 2), bend),
        );
        if after {
            add(base, scale(shifted(knot_x(l, end, 1), 3), l.jump[end][1]))
        } else {
            base
        }
    };
    own
}
/// y along the trims: quadratic in f, then linear in the map value.
pub fn height(end: usize, k: usize) -> P {
    let first = if end == 0 {
        p(&[30., 20., -30.])
    } else {
        p(&[85., -10., 20.])
    };
    if k == 0 {
        return first;
    }
    let slope = first[1] + 2. * first[2] * G;
    // y = y0 + slope / 2 * z, homogeneous over d.
    let (_, d) = position(1);
    let n = add(scale(shifted(G, 1), 2.), scale(shifted(G, 2), 0.4));
    add(scale(d, at(first, G)), scale(n, slope / 2.))
}
/// Homogeneous degree 8 edge curve, denominator d^4.
pub fn edge_curve(l: &Layout, end: usize, f: f64) -> [P; 4] {
    let k = usize::from(f > G);
    let (x, d) = position(k);
    let c = profile(l, end, k, f > l.knot[end][k]);
    let z = (0..=3).fold([0.; N], |s, i| {
        add(s, scale(mul(power(x, i), power(d, 4 - i)), c[i]))
    });
    let d3 = power(d, 3);
    let y = if k == 0 {
        height(end, 0)
    } else {
        mul(height(end, 1), d3)
    };
    [mul(x, d3), y, z, power(d, 4)]
}
pub fn breaks(l: &Layout) -> Vec<f64> {
    let genuine = (0..4)
        .map(|i| (i / 2, i % 2))
        .filter(|(e, k)| l.jump[*e][*k] != 0.);
    let mut b: Vec<f64> = genuine.map(|(e, k)| l.knot[e][k]).chain([G]).collect();
    b.sort_by(f64::total_cmp);
    b.dedup();
    b
}
/// Exact patch: degree 8 by 5, C2 at every knot and C1 at the junction.
pub fn exact(l: &Layout) -> Surface {
    let d = 8;
    let mut knots = vec![0.; d + 1];
    for b in breaks(l) {
        knots.extend(vec![b; if b == G { d - 1 } else { d - 2 }]);
    }
    knots.extend(vec![1.; d + 1]);
    let n = knots.len() - d - 1;
    let (mut poles, mut weights) = (vec![], vec![]);
    for j in 0..6 {
        for i in 0..n {
            let args = &knots[i + 1..=i + d];
            // A value inside the piece that these arguments belong to.
            let top = args[d - 1];
            let below = breaks(l)
                .into_iter()
                .filter(|b| *b < top)
                .fold(0., f64::max);
            let f = (below + top) / 2.;
            let (end, s) = if j < 3 {
                (0, j as f64)
            } else {
                (1, j as f64 - 5.)
            };
            let h = edge_curve(l, end, f).map(|c| blossom(c, d, args));
            let y = h[1] / h[3] + s * SPEED / 5.;
            poles.push([h[0] / h[3], y, h[2] / h[3]]);
            weights.push(h[3]);
        }
    }
    let max = weights.iter().copied().fold(0., f64::max);
    let weights = weights.iter().map(|w| w / max).collect();
    Surface::new(Axis::new(d, knots).unwrap(), bezier(5), poles, weights).unwrap()
}
pub fn bent(s: &Surface, amount: f64) -> Surface {
    let nu = s.axes().0.pole_count();
    let mut q = s.poles().to_vec();
    for j in 1..5 {
        for i in 1..nu - 1 {
            q[j * nu + i][2] += amount * (1. + i as f64 / nu as f64);
        }
    }
    Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        q,
        s.weights().to_vec(),
    )
    .unwrap()
}
/// x at u = 0 and u = 1 of each support; the second lower and the first
/// upper chart run against x.
pub const CHART: [[[f64; 2]; 2]; 2] = [[[-10., 70.], [120., 40.]], [[60., -20.], [45., 110.]]];
pub fn chart(end: usize, k: usize, x: f64) -> f64 {
    let [a, b] = CHART[end][k];
    (x - a) / (b - a)
}
pub fn support(l: &Layout, end: usize, k: usize) -> Surface {
    let [a, b] = CHART[end][k];
    let t = chart(end, k, knot_x(l, end, k));
    let knots = vec![0., 0., 0., 0., t, 1., 1., 1., 1.];
    let mut q = vec![];
    for v in [0., 100.] {
        for i in 0..5 {
            let args = &knots[i + 1..=i + 3];
            let far = args
                .iter()
                .copied()
                .max_by(|x, y| (x - t).abs().total_cmp(&(y - t).abs()))
                .unwrap();
            let xs: Vec<f64> = args.iter().map(|u| a + (b - a) * u).collect();
            let after = a + (b - a) * far > knot_x(l, end, k);
            let x = xs.iter().sum::<f64>() / 3.;
            q.push([x, BASE[end] + v, blossom(profile(l, end, k, after), 3, &xs)]);
        }
    }
    Surface::new(Axis::new(3, knots).unwrap(), bezier(1), q, vec![1.; 10]).unwrap()
}
pub fn line(a: [f64; 2], b: [f64; 2]) -> UvCurve {
    UvCurve::new(bezier(1), vec![a, b], vec![1.; 2]).unwrap()
}
/// Trim is ring arc 0. It runs in +x unless the layout stores it reversed.
pub fn reversed(l: &Layout, end: usize, k: usize) -> bool {
    l.reversed[end][k]
}
pub fn face_on(l: &Layout, s: Surface, end: usize, k: usize) -> FreeTrimRegion {
    let y = height(end, k);
    let v = |y: f64| (y - BASE[end]) / 100.;
    let trim = if k == 0 {
        let q: Vec<_> = (0..3)
            .map(|i| {
                let args: Vec<f64> = (0..2).map(|j| if j < i { G } else { 0. }).collect();
                let x = 100. * (args[0] + args[1]) / 2.;
                [chart(end, 0, x), v(blossom(y, 2, &args))]
            })
            .collect();
        UvCurve::new(bezier(2), q, vec![1.; 3]).unwrap()
    } else {
        let on = |f: f64| v(at(y, f) / at(position(1).1, f));
        line([chart(end, 1, 50.), on(G)], [chart(end, 1, 100.), on(1.)])
    };
    let (a, b) = (trim.poles()[0], trim.poles()[trim.poles().len() - 1]);
    let base = if end == 0 { 0. } else { 1. };
    let ring = if reversed(l, end, k) {
        vec![
            trim.reversed_bezier().unwrap(),
            line(a, [a[0], base]),
            line([a[0], base], [b[0], base]),
            line([b[0], base], b),
        ]
    } else {
        vec![
            trim,
            line(b, [b[0], base]),
            line([b[0], base], [a[0], base]),
            line([a[0], base], a),
        ]
    };
    FreeTrimRegion::new(s, ring, vec![]).unwrap()
}
pub struct Faces {
    pub faces: [[FreeTrimRegion; 2]; 2],
    pub maps: [TrimCorrespondence; 2],
}
impl Faces {
    pub fn new(l: &Layout) -> Self {
        // z = (2h + 0.4 h^2) / (1 + 0.4 h^2) on h in [0, 1/2].
        let w = [1., 1., 1.1];
        Self {
            faces: [0, 1].map(|e| [0, 1].map(|k| face_on(l, support(l, e, k), e, k))),
            maps: [
                TrimCorrespondence::new(vec![0., 1.], vec![1.; 2]).unwrap(),
                TrimCorrespondence::new(vec![0., 0.5, 1.], w.to_vec()).unwrap(),
            ],
        }
    }
    pub fn segments(&self, l: &Layout, end: usize, orders: [usize; 2]) -> [NeighborSegment<'_>; 2] {
        [0, 1].map(|k| NeighborSegment {
            segment: TrimSideSegment {
                neighbor: &self.faces[end][k],
                ring: 0,
                arc: 0,
                span: [0., 1.],
                order: orders[k],
            },
            side_interval: HALVES[k],
            correspondence: &self.maps[k],
            reverse: reversed(l, end, k),
            uv_offset: [0., if end == 0 { -0.1 } else { 0.05 }],
            scale: if end == 0 { SPEED / 10. } else { SPEED / 5. },
        })
    }
}
pub fn side<'a>(
    end: usize,
    segments: &'a [NeighborSegment<'a>],
    junction_order: usize,
) -> NeighborSideMatch<'a> {
    NeighborSideMatch {
        candidate_edge: [Edge::VMin, Edge::VMax][end],
        segments,
        junction_order,
    }
}

/// Closed-form audit of one segment: gap to the original trim point, normal
/// sine, and distance of the principal curvatures from (0, k(x)). Stations
/// lie in every cell between consecutive knots, one-sided at its ends.
pub fn audit(l: &Layout, s: &Surface, end: usize, k: usize) -> [f64; 3] {
    let mut cuts = vec![0.];
    cuts.extend(breaks(l));
    cuts.push(1.);
    let mut worst = [0_f64; 3];
    for w in cuts.windows(2) {
        let [a, b] = [w[0], w[1]];
        if usize::from(a >= G) != k {
            continue;
        }
        let part = witness_x::refine::restrict_surface(s, [[a, b], [0., 1.]]).unwrap();
        let c = profile(l, end, k, a >= l.knot[end][k]);
        for i in 0..=251 {
            let f = if i == 251 {
                b
            } else {
                a + (b - a) * i as f64 / 251.
            };
            let j = part.jet(f, end as f64).unwrap();
            let x = x_at(k, f);
            let q = [x, at(height(end, k), f) / at(position(k).1, f), at(c, x)];
            let d1 = c[1] + 2. * c[2] * x + 3. * c[3] * x * x;
            let d2 = 2. * c[2] + 6. * c[3] * x;
            let l = d1.hypot(1.);
            let n = [-d1 / l, 0., 1. / l];
            let g = analyze(&j).unwrap();
            let m = g.normal;
            let e = [m[1] * n[2], m[2] * n[0] - m[0] * n[2], m[1] * n[0]];
            let mut p = g.principal.map(f64::abs);
            p.sort_by(f64::total_cmp);
            let gap = (0..3)
                .map(|k| (j[0][0][k] - q[k]).powi(2))
                .sum::<f64>()
                .sqrt();
            worst[0] = worst[0].max(gap);
            worst[1] = worst[1].max(e.iter().map(|x| x * x).sum::<f64>().sqrt());
            worst[2] = worst[2].max(p[0]).max((p[1] - d2.abs() / l.powi(3)).abs());
        }
    }
    worst
}

/// A ruled face that continues the exact patch tangentially beyond u = 0 or
/// u = 1. Its trim is the shared edge, stated from v = 0 to v = 1.
pub fn lateral(s: &Surface, last: bool) -> FreeTrimRegion {
    let nu = s.axes().0.pole_count();
    let [a, b] = if last { [nu - 1, nu - 2] } else { [0, 1] };
    let (mut q, mut w) = (vec![], vec![]);
    for j in 0..6 {
        // Homogeneous extension, so that the weights continue as well.
        let at = |i: usize| (s.poles()[j * nu + i], s.weights()[j * nu + i]);
        let ((e, we), (i, wi)) = (at(a), at(b));
        let far = we + 2. * (we - wi);
        q.push(std::array::from_fn(|k| {
            (e[k] * we + 2. * (e[k] * we - i[k] * wi)) / far
        }));
        q.push(e);
        w.extend([far, we]);
    }
    let face = Surface::new(bezier(1), bezier(5), q, w).unwrap();
    let ring = vec![
        line([1., 0.], [1., 1.]),
        line([1., 1.], [0., 1.]),
        line([0., 1.], [0., 0.]),
        line([0., 0.], [1., 0.]),
    ];
    FreeTrimRegion::new(face, ring, vec![]).unwrap()
}

/// The same surface with its two parameters exchanged. No arithmetic.
pub fn turned(s: &Surface) -> Surface {
    let (u, v) = s.axes();
    let (nu, nv) = (u.pole_count(), v.pole_count());
    let order = (0..nu).flat_map(|i| (0..nv).map(move |j| j * nu + i));
    let (q, w) = order.map(|k| (s.poles()[k], s.weights()[k])).unzip();
    Surface::new(v.clone(), u.clone(), q, w).unwrap()
}
/// The same face with its native parameters exchanged.
pub fn turned_face(f: &FreeTrimRegion) -> FreeTrimRegion {
    let ring = f.loops()[0]
        .iter()
        .map(|c| {
            let q = c.poles().iter().map(|p| [p[1], p[0]]).collect();
            UvCurve::new(c.axis().clone(), q, c.weights().to_vec()).unwrap()
        })
        .collect();
    FreeTrimRegion::new(turned(f.surface()), ring, vec![]).unwrap()
}

/// The same surface with affinely mapped knots. The ends are exact, and so
/// are dyadic knots if the widths are powers of two.
pub fn on_domain(s: &Surface, d: [[f64; 2]; 2]) -> Surface {
    let (u, v) = s.axes();
    let [u, v] = [(u, d[0]), (v, d[1])].map(|(a, [lo, hi])| {
        let [l, h] = a.domain();
        let map = |k: &f64| {
            if *k == h {
                hi
            } else {
                lo + (hi - lo) * ((k - l) / (h - l))
            }
        };
        Axis::new(a.degree(), a.knots().iter().map(map).collect()).unwrap()
    });
    Surface::new(u, v, s.poles().to_vec(), s.weights().to_vec()).unwrap()
}
/// A face given on the unit square, stated on other native domains.
pub fn face_on_domain(f: &FreeTrimRegion, d: [[f64; 2]; 2]) -> FreeTrimRegion {
    let map = |p: &[f64; 2]| std::array::from_fn(|i| d[i][0] + (d[i][1] - d[i][0]) * p[i]);
    let ring = f.loops()[0]
        .iter()
        .map(|c| {
            let q = c.poles().iter().map(map).collect();
            UvCurve::new(c.axis().clone(), q, c.weights().to_vec()).unwrap()
        })
        .collect();
    FreeTrimRegion::new(on_domain(f.surface(), d), ring, vec![]).unwrap()
}
