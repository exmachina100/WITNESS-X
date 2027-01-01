//! Four original curved faces, each with its own GENUINE inner knot.
//!
//! Every face is z = h(x), a cubic spline that is C2 and not C3 at its own
//! x value, stated in its own chart (two of them run against x). Adjacent
//! faces touch tangentially at x = 50 with different curvature. The patch
//! edge follows x = 100 f on the first half (polynomial) and a rational
//! quadratic map on the second. All expected values are closed form.
use witness_x::{
    boundary::{
        certify_neighbor_side, match_certified_knotted_sides, match_certified_neighbor_sides,
        KnottedSideError, NeighborSegment, NeighborSideError, NeighborSideMatch,
        SegmentedSideIssue, TrimCorrespondence, TrimMatchError, TrimSideSegment, NETWORK_POLES,
    },
    differential::analyze,
    network::{Edge, NetworkError},
    nurbs::{Axis, Surface},
    refine::{elevate_degree, insert_knot, reparameterize, Direction, UvAffineMap},
    trim::{FreeTrimRegion, UvCurve},
};

#[path = "support/trim_dump.rs"]
mod trim_dump;

const N: usize = 14;
type P = [f64; N];
fn p(c: &[f64]) -> P {
    std::array::from_fn(|i| c.get(i).copied().unwrap_or(0.))
}
fn add(a: P, b: P) -> P {
    std::array::from_fn(|i| a[i] + b[i])
}
fn scale(a: P, s: f64) -> P {
    a.map(|x| x * s)
}
fn mul(a: P, b: P) -> P {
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
fn power(a: P, n: usize) -> P {
    (0..n).fold(p(&[1.]), |r, _| mul(r, a))
}
fn at(c: P, f: f64) -> f64 {
    c.iter().rev().fold(0., |r, x| r * f + x)
}
fn binomial(n: usize, k: usize) -> f64 {
    (0..k).fold(1., |r, i| r * (n - i) as f64 / (i + 1) as f64)
}
/// (x - g)^n expanded.
fn shifted(g: f64, n: usize) -> P {
    power(p(&[-g, 1.]), n)
}
fn blossom(c: P, d: usize, args: &[f64]) -> f64 {
    let mut e = vec![0.; d + 1];
    e[0] = 1.;
    for a in args {
        for i in (1..=d).rev() {
            e[i] += e[i - 1] * a;
        }
    }
    (0..=d).map(|i| c[i] * e[i] / binomial(d, i)).sum()
}
fn bezier(d: usize) -> Axis {
    Axis::new(d, [vec![0.; d + 1], vec![1.; d + 1]].concat()).unwrap()
}
const G: f64 = 0.5;
const HALVES: [[f64; 2]; 2] = [[0., G], [G, 1.]];
const UP: [f64; 3] = [0., 0., 1.];
const SPEED: f64 = 20.;
const BASE: [f64; 2] = [0., 60.];
/// Edge fraction of each face's knot, [end][face]. All different.
const KNOT: [[f64; 2]; 2] = [[0.125, 0.75], [0.3125, 0.875]];
/// Size of the third-derivative jump there.
const JUMP: [[f64; 2]; 2] = [[2e-4, -3e-4], [-2.5e-4, 1.5e-4]];

/// Rational map of the second half: x = X / D, with D = 1, D' = 0 at G.
fn position(k: usize) -> (P, P) {
    if k == 0 {
        (p(&[0., 100.]), p(&[1.]))
    } else {
        let e = scale(shifted(G, 2), 0.4);
        let d = add(p(&[1.]), e);
        let n = add(scale(shifted(G, 1), 2.), e);
        (add(scale(d, 50.), scale(n, 50.)), d)
    }
}
fn x_at(k: usize, f: f64) -> f64 {
    let (x, d) = position(k);
    at(x, f) / at(d, f)
}
fn knot_x(end: usize, k: usize) -> f64 {
    x_at(k, KNOT[end][k])
}
/// Profile polynomial in x, before (`false`) or after the face's knot.
fn profile(end: usize, k: usize, after: bool) -> P {
    let first = |x: f64, active: bool| {
        let base = if end == 0 {
            p(&[40., 0.2, -0.004])
        } else {
            p(&[50., 0.1, -0.003])
        };
        let _ = x;
        if active {
            add(base, scale(shifted(knot_x(end, 0), 3), JUMP[end][0]))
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
            add(base, scale(shifted(knot_x(end, 1), 3), JUMP[end][1]))
        } else {
            base
        }
    };
    own
}
/// y along the trims: quadratic in f, then linear in the map value.
fn height(end: usize, k: usize) -> P {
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
fn edge_curve(end: usize, f: f64) -> [P; 4] {
    let k = usize::from(f > G);
    let (x, d) = position(k);
    let c = profile(end, k, f > KNOT[end][k]);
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
fn breaks() -> [f64; 5] {
    let mut b = [KNOT[0][0], KNOT[1][0], G, KNOT[0][1], KNOT[1][1]];
    b.sort_by(f64::total_cmp);
    b
}
/// Exact patch: degree 8 by 5, C2 at every knot and C1 at the junction.
fn exact() -> Surface {
    let d = 8;
    let mut knots = vec![0.; d + 1];
    for b in breaks() {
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
            let below = breaks().into_iter().filter(|b| *b < top).fold(0., f64::max);
            let f = (below + top) / 2.;
            let (end, s) = if j < 3 {
                (0, j as f64)
            } else {
                (1, j as f64 - 5.)
            };
            let h = edge_curve(end, f).map(|c| blossom(c, d, args));
            let y = h[1] / h[3] + s * SPEED / 5.;
            poles.push([h[0] / h[3], y, h[2] / h[3]]);
            weights.push(h[3]);
        }
    }
    let max = weights.iter().copied().fold(0., f64::max);
    let weights = weights.iter().map(|w| w / max).collect();
    Surface::new(Axis::new(d, knots).unwrap(), bezier(5), poles, weights).unwrap()
}
fn bent(s: &Surface, amount: f64) -> Surface {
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
const CHART: [[[f64; 2]; 2]; 2] = [[[-10., 70.], [120., 40.]], [[60., -20.], [45., 110.]]];
fn chart(end: usize, k: usize, x: f64) -> f64 {
    let [a, b] = CHART[end][k];
    (x - a) / (b - a)
}
fn support(end: usize, k: usize) -> Surface {
    let [a, b] = CHART[end][k];
    let t = chart(end, k, knot_x(end, k));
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
            let after = a + (b - a) * far > knot_x(end, k);
            let x = xs.iter().sum::<f64>() / 3.;
            q.push([x, BASE[end] + v, blossom(profile(end, k, after), 3, &xs)]);
        }
    }
    Surface::new(Axis::new(3, knots).unwrap(), bezier(1), q, vec![1.; 10]).unwrap()
}
fn line(a: [f64; 2], b: [f64; 2]) -> UvCurve {
    UvCurve::new(bezier(1), vec![a, b], vec![1.; 2]).unwrap()
}
/// Trim is ring arc 0. It runs in +x, except on the first lower face.
fn reversed(end: usize, k: usize) -> bool {
    end + k == 0
}
fn face_on(s: Surface, end: usize, k: usize) -> FreeTrimRegion {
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
    let ring = if reversed(end, k) {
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
struct Faces {
    faces: [[FreeTrimRegion; 2]; 2],
    maps: [TrimCorrespondence; 2],
}
impl Faces {
    fn new() -> Self {
        // z = (2h + 0.4 h^2) / (1 + 0.4 h^2) on h in [0, 1/2].
        let w = [1., 1., 1.1];
        Self {
            faces: [0, 1].map(|e| [0, 1].map(|k| face_on(support(e, k), e, k))),
            maps: [
                TrimCorrespondence::new(vec![0., 1.], vec![1.; 2]).unwrap(),
                TrimCorrespondence::new(vec![0., 0.5, 1.], w.to_vec()).unwrap(),
            ],
        }
    }
    fn segments(&self, end: usize, orders: [usize; 2]) -> [NeighborSegment<'_>; 2] {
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
            reverse: reversed(end, k),
            uv_offset: [0., if end == 0 { -0.1 } else { 0.05 }],
            scale: if end == 0 { SPEED / 10. } else { SPEED / 5. },
        })
    }
}
fn side<'a>(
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

#[test]
fn fixture_matches_its_closed_form_with_genuine_knots() {
    let s = exact();
    for i in 0..=400 {
        let f = i as f64 / 400.;
        for end in 0..2 {
            let k = usize::from(f > G);
            let q = s.jet(f, end as f64).unwrap()[0][0];
            let x = x_at(k, f);
            let z = at(profile(end, k, f > KNOT[end][k]), x);
            assert!(
                (q[0] - x).abs() < 1e-10 && (q[2] - z).abs() < 1e-10,
                "{f} {end}"
            );
            let g = support(end, k);
            let y = at(height(end, k), f) / at(position(k).1, f);
            let g = g.jet(chart(end, k, x), (y - BASE[end]) / 100.).unwrap()[0][0];
            assert!(
                (0..3).all(|c| (g[c] - q[c]).abs() < 1e-10),
                "{f} {end} {g:?} {q:?}"
            );
        }
    }
}

#[test]
fn joint_network_refuses_four_independent_genuine_knots() {
    let n = Faces::new();
    let start = bent(&exact(), 0.5);
    let s = [n.segments(0, [2, 1]), n.segments(1, [1, 2])];
    let m = [side(0, &s[0], 1), side(1, &s[1], 1)];
    let e = match_certified_neighbor_sides(&start, &m, UP).unwrap_err();
    println!("X54: {e:?}");
    assert_eq!(
        e,
        NeighborSideError::Match(TrimMatchError::Network(NetworkError::InvalidInput))
    );
}

/// Closed-form audit of one segment: gap to the original trim point, normal
/// sine, and distance of the principal curvatures from (0, k(x)). Stations
/// lie in every cell between consecutive knots, one-sided at its ends.
fn audit(s: &Surface, end: usize, k: usize) -> [f64; 3] {
    let mut cuts = vec![0.];
    cuts.extend(breaks());
    cuts.push(1.);
    let mut worst = [0_f64; 3];
    for w in cuts.windows(2) {
        let [a, b] = [w[0], w[1]];
        if usize::from(a >= G) != k {
            continue;
        }
        let part = witness_x::refine::restrict_surface(s, [[a, b], [0., 1.]]).unwrap();
        let c = profile(end, k, a >= KNOT[end][k]);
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

/// The knots of the patch at one fraction, counted here independently.
fn knot_continuity(s: &Surface, f: f64) -> usize {
    let axis = s.axes().0;
    let near = |k: &&f64| (**k - f).abs() < 1e-12;
    axis.degree() - axis.knots().iter().filter(near).count()
}
/// Largest one-sided jump of second derivatives across u = f.
fn jump(s: &Surface, f: f64) -> [f64; 3] {
    let a = witness_x::refine::restrict_surface(s, [[0., f], [0., 1.]]).unwrap();
    let b = witness_x::refine::restrict_surface(s, [[f, 1.], [0., 1.]]).unwrap();
    let mut worst = [0_f64; 3];
    for i in 0..=40 {
        let v = i as f64 / 40.;
        let (x, y) = (a.jet(f, v).unwrap(), b.jet(f, v).unwrap());
        for (i, j) in (0..=2).flat_map(|n| (0..=n).map(move |i| (i, n - i))) {
            let gap = (0..3)
                .map(|k| (x[i][j][k] - y[i][j][k]).powi(2))
                .sum::<f64>()
                .sqrt();
            worst[i] = worst[i].max(gap);
        }
    }
    worst
}

#[test]
fn four_genuine_inner_knots_are_solved_within_the_unchanged_budget() {
    let n = Faces::new();
    let before = n.faces.clone();
    let start = bent(&exact(), 0.5);
    for (end, k) in (0..4).map(|i| (i / 2, i % 2)) {
        assert!(audit(&start, end, k)[1] > 0.01);
    }
    let mut cases = vec![];
    for (orders, junction) in [
        ([[2, 1], [1, 2]], 1),
        ([[1, 2], [2, 1]], 1),
        ([[2, 0], [0, 1]], 1),
        ([[1, 1], [1, 1]], 1),
        ([[0, 2], [2, 0]], 0),
    ] {
        let s = [n.segments(0, orders[0]), n.segments(1, orders[1])];
        let m = [side(0, &s[0], junction), side(1, &s[1], junction)];
        assert!(match_certified_neighbor_sides(&start, &m, UP).is_err());
        let r = match_certified_knotted_sides(&start, &m, UP)
            .unwrap_or_else(|e| panic!("{orders:?}: {e:?}"));
        let out = &r.boundary.patch.surface;
        println!("{orders:?} poles {:?} lines {:?}", r.network_poles, r.lines);
        // Genuine knots stay. One cell per knot interval, none over budget.
        assert!(r.eliminated.is_empty());
        assert_eq!(r.network_poles.len(), 6);
        assert!(r.network_poles.iter().all(|p| *p <= NETWORK_POLES));
        assert!(r.boundary.max_protected_edge_gap_mm < 1e-10);
        let fractions: Vec<f64> = r.lines.iter().map(|l| l.fraction).collect();
        assert_eq!(fractions, breaks());
        for l in &r.lines {
            let need = if l.fraction == G { junction } else { 2 };
            assert!(l.continuity >= need && knot_continuity(out, l.fraction) == l.continuity);
            let x = jump(out, l.fraction);
            for (order, gap) in x.iter().enumerate() {
                assert!(order > l.continuity || *gap < 1e-7, "{l:?} {x:?}");
            }
        }
        for (end, s) in r.sides.iter().enumerate() {
            for k in 0..2 {
                let (x, b, order) = (audit(out, end, k), &s.proved[k], orders[end][k]);
                println!("{orders:?} end {end} face {k}: actual={x:?} proved={b:?}");
                assert!(b.within_gates() && x[0] < 1e-10 && b.position_mm + 1e-12 > x[0]);
                assert_eq!(b.normal_angle_deg.is_some(), order > 0);
                assert_eq!(b.shape_operator_gap.is_some(), order > 1);
                assert!(order == 0 || x[1] < 1e-9);
                assert!(order < 2 || x[2] < 1e-9);
                // The weaker faces are not silently matched to more.
                assert!(order > 0 || x[1] > 1e-3, "{x:?}");
                assert!(order > 1 || x[2] > 1e-4, "{x:?}");
            }
            // The result also passes the separate check of the parent route.
            assert!(certify_neighbor_side(out, &m[end], UP).is_ok());
        }
        assert_eq!(n.faces, before);
        let lines: Vec<_> = r.lines.iter().map(|l| (l.fraction, l.continuity)).collect();
        cases.push(trim_dump::knotted(
            &format!("orders {orders:?} junction C{junction}"),
            out,
            &m,
            &r.sides,
            &lines,
        ));
        // Same input, same bits.
        assert_eq!(match_certified_knotted_sides(&start, &m, UP).unwrap(), r);
    }
    trim_dump::write_knotted("genuine.json", &cases);
}

/// A ruled face that continues the exact patch tangentially beyond u = 0 or
/// u = 1. Its trim is the shared edge, stated from v = 0 to v = 1.
fn lateral(s: &Surface, last: bool) -> FreeTrimRegion {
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

#[test]
fn lateral_neighbors_close_the_first_and_last_cell() {
    let n = Faces::new();
    let e = exact();
    let faces = [lateral(&e, false), lateral(&e, true)];
    let whole = TrimCorrespondence::new(vec![0., 1.], vec![1.; 2]).unwrap();
    let ends = [0, 1].map(|i| {
        // Inward speed over the lift of the offset, both from the patch.
        let f = i as f64;
        let d = e.jet(f, 0.5).unwrap()[1][0];
        let g = faces[i].surface().jet(1., 0.5).unwrap()[1][0];
        let size = |x: [f64; 3]| x.iter().map(|c| c * c).sum::<f64>().sqrt();
        [NeighborSegment {
            segment: TrimSideSegment {
                neighbor: &faces[i],
                ring: 0,
                arc: 0,
                span: [0., 1.],
                order: 1,
            },
            side_interval: [0., 1.],
            correspondence: &whole,
            reverse: false,
            uv_offset: [-0.1, 0.],
            scale: size(d) / (0.1 * size(g)),
        }]
    });
    let s = [n.segments(0, [2, 1]), n.segments(1, [1, 2])];
    let edge = |i: usize| NeighborSideMatch {
        candidate_edge: [Edge::UMin, Edge::UMax][i],
        segments: &ends[i],
        junction_order: 0,
    };
    let m = [side(0, &s[0], 1), edge(0), side(1, &s[1], 1), edge(1)];
    let r = match_certified_knotted_sides(&bent(&e, 0.5), &m, UP).unwrap();
    println!("lateral poles {:?}", r.network_poles);
    assert!(r
        .sides
        .iter()
        .flat_map(|s| &s.proved)
        .all(|b| b.within_gates()));
    assert!([1, 3]
        .iter()
        .all(|i| r.sides[*i].proved[0].normal_angle_deg.is_some()));
    // With axes exchanged the knotted sides lie on U edges. X55 refused this
    // as `TransverseKnots`; it is now solved with cuts in V. See
    // `boundary_knotted_u_edge_sides.rs`.
    let swap = UvAffineMap::new([[0., 1.]; 2], [[0., 1.]; 2], true, [false; 2]).unwrap();
    let turned = reparameterize(&bent(&e, 0.5), &swap).unwrap();
    let mut u = side(0, &s[0], 1);
    u.candidate_edge = Edge::UMin;
    let r = match_certified_knotted_sides(&turned, &[u], [0., 0., -1.]).unwrap();
    assert_eq!(r.cut_direction(), Some(Direction::V));
    assert!(r.sides[0].proved.iter().all(|b| b.within_gates()));
}

#[test]
fn incompatible_and_altered_sources_are_refused_with_numbers() {
    let n = Faces::new();
    let start = bent(&exact(), 0.5);
    for end in 0..2 {
        let mut orders = [[1, 1]; 2];
        orders[end] = [2, 2];
        let s = [n.segments(0, orders[0]), n.segments(1, orders[1])];
        let e = match_certified_knotted_sides(&start, &[side(0, &s[0], 1), side(1, &s[1], 1)], UP)
            .unwrap_err();
        // Closed form normal curvature along the edge at x = 50.
        let (a, b) = (profile(end, 0, true), profile(end, 1, false));
        let d1 = a[1] + 2. * a[2] * 50. + 3. * a[3] * 2500.;
        let bend = |c: P| 2. * c[2] + 6. * c[3] * 50.;
        let y = height(end, 0);
        let t = [100., y[1] + 2. * y[2] * G, 100. * d1];
        let l2 = t.iter().map(|c| c * c).sum::<f64>();
        let gap = (bend(a) - bend(b)).abs() * 1e4 / l2 / d1.hypot(1.);
        println!("2|2 at end {end}: closed form {gap:e}, {e:?}");
        assert!(gap > 1e-3);
        assert!(matches!(
            e,
            KnottedSideError::Neighbor(NeighborSideError::JunctionIncompatible {
                side, joint: 0, required: 2, available: Some(1), measure
            }) if side == end && (measure.edge_curvature_gap - gap).abs() < 1e-10
        ));
    }
    let gap = |f: FreeTrimRegion| {
        let mut n = Faces::new();
        n.faces[0][1] = f;
        let s = n.segments(0, [2, 1]);
        match match_certified_knotted_sides(&start, &[side(0, &s, 1)], UP) {
            Err(KnottedSideError::Neighbor(NeighborSideError::Match(
                TrimMatchError::BoundaryGap { gap_mm, .. },
            )))
            | Err(KnottedSideError::Neighbor(NeighborSideError::Side {
                issue: SegmentedSideIssue::SegmentGap { gap_mm, .. },
                ..
            })) => gap_mm,
            other => panic!("{other:?}"),
        }
    };
    // The inner knot of one original face moved, or its curve flattened.
    let s = support(0, 1);
    let ring = n.faces[0][1].loops()[0].clone();
    let mut knots = s.axes().0.knots().to_vec();
    knots[4] += 1e-3;
    let other = |knots: Vec<f64>, q: Vec<[f64; 3]>| {
        let s = Surface::new(Axis::new(3, knots).unwrap(), bezier(1), q, vec![1.; 10]).unwrap();
        FreeTrimRegion::new(s, ring.clone(), vec![]).unwrap()
    };
    assert!(gap(other(knots, s.poles().to_vec())) > 1e-4);
    let mut q = s.poles().to_vec();
    q[2][2] += 1e-4;
    q[7][2] += 1e-4;
    assert!(gap(other(s.axes().0.knots().to_vec(), q)) > 1e-6);
}

#[test]
fn limits_are_measured_before_solving() {
    let n = Faces::new();
    let e = exact();
    let s = [n.segments(0, [2, 1]), n.segments(1, [1, 2])];
    let run = |c: &Surface| {
        let m = [side(0, &s[0], 1), side(1, &s[1], 1)];
        match_certified_knotted_sides(c, &m, UP).unwrap_err()
    };
    // Degree 12 by 5: the window at the junction holds two cells of 13 by 6
    // poles and four strips of 13 by 2.
    let mut high = bent(&e, 0.5);
    for _ in 0..4 {
        high = elevate_degree(&high, Direction::U).unwrap();
    }
    assert_eq!(
        run(&high),
        KnottedSideError::NetworkBudget {
            cell: 2,
            poles: 2 * 78 + 4 * 26,
            limit: NETWORK_POLES
        }
    );
    // Without a rise in order every cell stands alone and fits. The final
    // guard of the whole patch, 56,925 pairs per cell, does not.
    let one = [n.segments(0, [1, 1]), n.segments(1, [1, 1])];
    let m = [side(0, &one[0], 1), side(1, &one[1], 1)];
    assert_eq!(
        match_certified_knotted_sides(&high, &m, UP).unwrap_err(),
        KnottedSideError::NormalBudget {
            pairs: 6 * 56_925,
            limit: 262_144
        }
    );
    let insert = |s: &Surface, d, t: &[f64]| {
        t.iter()
            .fold(s.clone(), |s, t| insert_knot(&s, d, *t).unwrap())
    };
    // Twelve more knots that shape the candidate, 17 cuts in all.
    let t: Vec<f64> = (1..=12).map(|i| i as f64 / 13.).collect();
    assert_eq!(
        run(&bent(&insert(&e, Direction::U, &t), 0.5)),
        KnottedSideError::CellLimit {
            cells: 18,
            limit: 17
        }
    );
    // A crease of the candidate where all faces are smooth.
    assert_eq!(
        run(&bent(&insert(&e, Direction::U, &[0.625; 8]), 0.5)),
        KnottedSideError::InteriorContinuity {
            fraction: 0.625,
            required: 1,
            available: 0
        }
    );
    assert_eq!(
        run(&insert(&e, Direction::V, &[0.5])),
        KnottedSideError::TransverseKnots { side: None }
    );
    // Unused candidate knots are the only ones that may go.
    let m = [side(0, &s[0], 1), side(1, &s[1], 1)];
    let few = insert(&e, Direction::U, &[0.05, 0.4, 0.6]);
    let r = match_certified_knotted_sides(&few, &m, UP).unwrap();
    assert_eq!(r.eliminated.len(), 1);
    assert_eq!((r.eliminated[0].side, r.eliminated[0].count), (None, 3));
    assert!(r.eliminated[0].deviation_mm < 1e-10);
    assert_eq!(r.lines.len(), 5);
    // Twelve between the five others are not all proved redundant in f64.
    // The rest is kept as if it were genuine, and counted.
    let e = run(&insert(&e, Direction::U, &t));
    assert!(
        matches!(e, KnottedSideError::NormalBudget { pairs, limit: 262_144 } if pairs > 262_144),
        "{e:?}"
    );
}

// Fixed public adversarial replay, using the original 16 audit inputs.
fn audit_transform(s: &Surface, factor: f64, shift: f64) -> Surface {
    Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        s.poles()
            .iter()
            .map(|p| {
                [
                    factor * p[0] + shift,
                    factor * p[1] + shift,
                    factor * p[2] + shift,
                ]
            })
            .collect(),
        s.weights().to_vec(),
    )
    .unwrap()
}
fn audit_surface_json(s: &Surface) -> String {
    format!(
        r#"{{"degree":[{},{}],"knots":[{:?},{:?}],"poles":{:?},"weights":{:?}}}"#,
        s.axes().0.degree(),
        s.axes().1.degree(),
        s.axes().0.knots(),
        s.axes().1.knots(),
        s.poles(),
        s.weights()
    )
}
#[test]
fn actual_x55_protected_rail_adversarial_replay() {
    let mut rows = Vec::new();
    let mut accepted = 0;
    for (factor, shift, delta, weight, one_side) in [
        (1., 0., 0., 1., false),
        (1., 0., 5e-13, 1., false),
        (1., 0., 9e-13, 1., false),
        (16., 0., 5e-13, 1., false),
        (64., 0., 5e-13, 1., false),
        (128., 0., 9e-13, 1., false),
        (1., 1e5, 0., 1., false),
        (1., 1e6, 0., 1., false),
        (1., 1e7, 0., 1., false),
        (1., 0., 0., 0.1, true),
        (1., 0., 0., 0.01, true),
        (1., 0., 0., 1e-3, true),
        (1., 0., 0., 1e-5, true),
        (1., 0., 0., 1e-7, true),
        (16., 0., 5e-13, 0.01, true),
        (64., 0., 9e-13, 0.01, true),
    ] {
        let n0 = Faces::new();
        let n = Faces {
            faces: [0, 1].map(|e| {
                [0, 1].map(|k| face_on(audit_transform(&support(e, k), factor, shift), e, k))
            }),
            maps: n0.maps,
        };
        let mut start = audit_transform(&bent(&exact(), 0.5), factor, shift);
        let knots = start
            .axes()
            .0
            .knots()
            .iter()
            .map(|&x| if x == KNOT[0][0] { x + delta } else { x })
            .collect();
        let nu = start.axes().0.pole_count();
        let weights = start
            .weights()
            .iter()
            .enumerate()
            .map(|(i, &w)| {
                if one_side && (1..=4).contains(&(i / nu)) {
                    w * weight
                } else {
                    w
                }
            })
            .collect();
        start = Surface::new(
            Axis::new(start.axes().0.degree(), knots).unwrap(),
            start.axes().1.clone(),
            start.poles().to_vec(),
            weights,
        )
        .unwrap();
        let seg = [
            n.segments(0, if one_side { [0, 0] } else { [2, 1] }),
            n.segments(1, [1, 2]),
        ];
        let both = [side(0, &seg[0], 1), side(1, &seg[1], 1)];
        let m = if one_side { &both[..1] } else { &both[..] };
        let id = format!(
            "scale={factor} shift={shift} delta={delta} weight={weight} one_side={one_side}"
        );
        match match_certified_knotted_sides(&start, m, UP) {
            Ok(r) => {
                assert!(
                    shift == 0. && weight != 1e-7,
                    "{id}: old refusal must remain refused"
                );
                accepted += 1;
                assert!(r.boundary.max_protected_edge_gap_mm <= 1e-8);
                println!(
                    "ACCEPT {id} bound={:.17e}",
                    r.boundary.max_protected_edge_gap_mm
                );
                rows.push(format!(
                    r#"{{"id":{:?},"native_bound_mm":{},"input":{},"output":{}}}"#,
                    id,
                    r.boundary.max_protected_edge_gap_mm,
                    audit_surface_json(&start),
                    audit_surface_json(&r.boundary.patch.surface)
                ));
            }
            Err(e) => {
                assert!(
                    shift != 0. || weight == 1e-7,
                    "{id}: old positive must remain accepted"
                );
                println!("REFUSE {id} {e:?}");
                rows.push(format!(
                    r#"{{"id":{:?},"refusal":{:?}}}"#,
                    id,
                    format!("{e:?}")
                ));
            }
        }
    }
    assert_eq!(
        accepted, 12,
        "retain the prior 12 accepted and four refused original inputs"
    );
    if let Some(dir) = std::env::var_os("WX_X55_RAIL_AUDIT") {
        std::fs::write(
            std::path::PathBuf::from(dir).join("actual-rails.json"),
            format!("[{}]\n", rows.join(",\n")),
        )
        .unwrap();
    }
}
