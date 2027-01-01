//! One patch edge across TWO different native faces with different orders.
//!
//! Independent construction, in this file only. Lower and upper neighbors
//! are each two cylinders about parallel axes along Y that touch
//! tangentially on a common generator: radius 50 then 80 below, 60 then 96
//! above. The first trim is a quadratic pcurve, the second an oblique line
//! under a rational quadratic map. Normals agree on the generator, principal
//! curvatures 1/50 and 1/80 do not. The exact patch is a homogeneous power
//! basis blend whose r-direction is the generator's own direction.
use witness_x::{
    boundary::{
        certify_corresponded_side, certify_neighbor_side, match_certified_knotted_sides,
        match_certified_neighbor_sides, CertifiedNeighborSides, CorrespondedSegment,
        CorrespondedSideError, CorrespondedSideMatch, NeighborSegment, NeighborSideError,
        NeighborSideMatch, SegmentedSideIssue, TrimCorrespondence, TrimMatchError, TrimSideSegment,
        TrimStripIssue,
    },
    differential::analyze,
    network::Edge,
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
fn at(c: P, f: f64) -> f64 {
    c.iter().rev().fold(0., |r, x| r * f + x)
}
fn slope(c: P, f: f64) -> f64 {
    let d: P = std::array::from_fn(|i| c.get(i + 1).map_or(0., |x| x * (i + 1) as f64));
    at(d, f)
}
fn binomial(n: usize, k: usize) -> f64 {
    (0..k).fold(1., |r, i| r * (n - i) as f64 / (i + 1) as f64)
}
/// Taylor coefficients at g to power coefficients.
fn about(g: f64, c: &[f64]) -> P {
    let mut out = [0.; N];
    let mut power = p(&[1.]);
    for x in c {
        out = add(out, scale(power, *x));
        power = mul(power, p(&[-g, 1.]));
    }
    out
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
fn bezier(d: usize, [a, b]: [f64; 2]) -> Axis {
    Axis::new(d, [vec![a; d + 1], vec![b; d + 1]].concat()).unwrap()
}
const UNIT: [f64; 2] = [0., 1.];
const H: f64 = std::f64::consts::FRAC_1_SQRT_2;
const G: f64 = 0.5;
/// Millimeters of Y per unit patch parameter at both ends. The ends come
/// within 23 mm of each other, so a larger value would fold the patch.
const SPEED: f64 = 20.;
const RADII: [[f64; 2]; 2] = [[50., 80.], [60., 96.]];
const BASE: [f64; 2] = [0., 60.];
/// Quadratic trims on the first faces, both ending at u = 1/2.
const UA: [f64; 3] = [0.15, 0.3, 0.5];
const VA: [[f64; 3]; 2] = [[0.45, 0.3, 0.35], [0.3, 0.5, 0.4]];
const U_END: f64 = 0.85;

/// Homogeneous (sin, cos, w) of a quarter circle over u = u / one.
fn circle(u: P, one: P) -> [P; 3] {
    let v = add(one, scale(u, -1.));
    let (a, b, c) = (mul(v, v), scale(mul(u, v), 2. * H), mul(u, u));
    [
        add(scale(a, -H), scale(c, H)),
        add(add(scale(a, H), scale(b, 1. / H)), scale(c, H)),
        add(add(a, b), c),
    ]
}
/// (cos, sin) turning the second face of one end about the generator.
type Tilt = [[f64; 2]; 2];
const TANGENT: Tilt = [[1., 0.]; 2];
fn turn(tilt: Tilt, end: usize, k: usize) -> [f64; 2] {
    if k == 0 {
        [1., 0.]
    } else {
        tilt[end]
    }
}
/// Center (x, z) of face `k` at one end. At u = 1/2 the first circle has
/// outward normal +Z and the second one +Z turned by the tilt, both at the
/// common point (0, first radius).
fn center(tilt: Tilt, end: usize, k: usize) -> [f64; 2] {
    let ([c, s], r) = (turn(tilt, end, k), RADII[end][k]);
    [-r * s, RADII[end][0] - r * c]
}
fn cylinder(tilt: Tilt, end: usize, k: usize) -> Surface {
    let (r, c, [co, si]) = (RADII[end][k], center(tilt, end, k), turn(tilt, end, k));
    let mut q = vec![];
    for y in [BASE[end], BASE[end] + 100.] {
        for [x, z] in [[-r * H, r * H], [0., r / H], [r * H, r * H]] {
            q.push([co * x + si * z + c[0], y, co * z - si * x + c[1]]);
        }
    }
    Surface::new(
        bezier(2, UNIT),
        bezier(1, UNIT),
        q,
        vec![1., H, 1., 1., H, 1.],
    )
    .unwrap()
}
fn quadratic(c: [f64; 3]) -> P {
    p(&[c[0], 2. * (c[1] - c[0]), c[0] - 2. * c[1] + c[2]])
}

/// Everything about the second face's trim that C1 contact determines.
struct Second {
    n: P,
    d: P,
    /// v at z = 1 for both ends.
    v: [f64; 2],
    /// Constant homogeneous factor joining the weights.
    factor: f64,
}
fn second() -> Second {
    let h = 1. - G;
    // u'(f) at the junction, from the first face.
    let ua = slope(quadratic(UA), 1.) / G;
    // Equal arc speed on circles of radius ratio 50 : 80 = 60 : 96.
    let ub = ua * RADII[0][0] / RADII[0][1];
    let sigma = ub / (U_END - UA[2]);
    // w(u) of the quarter circle and its logarithmic slope at 1/2 is zero
    // by symmetry, but keep the general formula.
    let w = circle(p(&[0., 1.]), p(&[1.]))[2];
    let log = slope(w, UA[2]) / at(w, UA[2]);
    let d1 = log * (ua - ub) / 3.;
    let d = [1., d1, 0.6];
    let dh = d[0] + d[1] * h + d[2] * h * h;
    let n = [0., sigma, (dh - sigma * h) / (h * h)];
    let v = [0, 1].map(|e| VA[e][2] + slope(quadratic(VA[e]), 1.) / G / sigma);
    Second {
        n: about(G, &n),
        d: about(G, &d),
        v,
        factor: 1.,
    }
}
/// Homogeneous edge curve of face k at one end, over the global fraction.
fn edge_curve(tilt: Tilt, end: usize, k: usize) -> [P; 4] {
    let (r, c, [co, si]) = (RADII[end][k], center(tilt, end, k), turn(tilt, end, k));
    let ([s, z, w], y, one) = if k == 0 {
        let local = |q: [f64; 3]| {
            let q = quadratic(q);
            p(&[q[0], q[1] / G, q[2] / (G * G)])
        };
        let one = p(&[1.]);
        let y = add(p(&[BASE[end]]), scale(local(VA[end]), 100.));
        (circle(local(UA), one), y, one)
    } else {
        let b = second();
        let pull = |a: f64, z: f64| add(scale(b.d, a), scale(b.n, z - a));
        let y = add(
            scale(b.d, BASE[end]),
            scale(pull(VA[end][2], b.v[end]), 100.),
        );
        (circle(pull(UA[2], U_END), b.d), y, b.d)
    };
    let f = if k == 0 { 1. } else { second().factor };
    let (s, z) = (
        add(scale(s, co), scale(z, si)),
        add(scale(z, co), scale(s, -si)),
    );
    [
        mul(add(scale(s, r), scale(w, c[0])), one),
        mul(y, w),
        mul(add(scale(z, r), scale(w, c[1])), one),
        mul(w, one),
    ]
    .map(|x| scale(x, f))
}
/// Quintic rows on one side of the junction: purely axial end speeds.
fn rows(tilt: Tilt, k: usize) -> [[P; 4]; 6] {
    let (a, b) = (edge_curve(tilt, 0, k), edge_curve(tilt, 1, k));
    let shift = |h: [P; 4], s: f64| [h[0], add(h[1], scale(h[3], s * SPEED / 5.)), h[2], h[3]];
    // Straight generators: zero second r-derivative at both ends is G2.
    [
        a,
        shift(a, 1.),
        shift(a, 2.),
        shift(b, -2.),
        shift(b, -1.),
        b,
    ]
}
/// Exact degree 6 spline patch with the stated smoothness at the junction.
fn exact(tilt: Tilt, smooth: usize) -> Surface {
    let d = 6;
    let knots = [vec![0.; d + 1], vec![G; d - smooth], vec![1.; d + 1]].concat();
    let r = [rows(tilt, 0), rows(tilt, 1)];
    let n = knots.len() - d - 1;
    let (mut poles, mut weights) = (vec![], vec![]);
    for (j, _) in r[0].iter().enumerate() {
        for i in 0..n {
            let args = &knots[i + 1..=i + d];
            let k = usize::from(args[d - 1] > G);
            let h: [f64; 4] = std::array::from_fn(|c| blossom(r[k][j][c], d, args));
            poles.push([h[0] / h[3], h[1] / h[3], h[2] / h[3]]);
            weights.push(h[3]);
        }
    }
    let max = weights.iter().copied().fold(0., f64::max);
    let weights = weights.iter().map(|w| w / max).collect();
    Surface::new(
        Axis::new(d, knots).unwrap(),
        bezier(5, UNIT),
        poles,
        weights,
    )
    .unwrap()
}
fn line(a: [f64; 2], b: [f64; 2]) -> UvCurve {
    UvCurve::new(bezier(1, UNIT), vec![a, b], vec![1.; 2]).unwrap()
}
/// Face k at one end. Its trim is ring arc 0, in +u for the upper faces and
/// in -u for the lower ones, except that the second lower ring is listed
/// clockwise, so that its trim runs in +u as well.
fn face_on(support: Surface, end: usize, k: usize) -> FreeTrimRegion {
    let trim = if k == 0 {
        let q = (0..3).map(|i| [UA[i], VA[end][i]]).collect();
        UvCurve::new(bezier(2, UNIT), q, vec![1.; 3]).unwrap()
    } else {
        // Stored longer than used: native [4, 12], the patch needs [4, 10].
        let e = second().v[end];
        let far = |a: f64, b: f64| a + (b - a) * 4. / 3.;
        let q = vec![[UA[2], VA[end][2]], [far(UA[2], U_END), far(VA[end][2], e)]];
        UvCurve::new(bezier(1, [4., 12.]), q, vec![1.; 2]).unwrap()
    };
    let (a, b) = (trim.poles()[0], trim.poles()[trim.poles().len() - 1]);
    let base = if end == 0 { 0. } else { 1. };
    let ring = if end == 0 && k == 0 {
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
    FreeTrimRegion::new(support, ring, vec![]).unwrap()
}
fn face(end: usize, k: usize) -> FreeTrimRegion {
    face_on(cylinder(TANGENT, end, k), end, k)
}
fn maps() -> [TrimCorrespondence; 2] {
    let b = second();
    let on = |c: P, i: usize| {
        let args: Vec<f64> = (0..2).map(|j| if j < i { 1. } else { G }).collect();
        blossom(c, 2, &args)
    };
    let w: Vec<f64> = (0..3).map(|i| on(b.d, i)).collect();
    [
        TrimCorrespondence::new(vec![0., 1.], vec![1.; 2]).unwrap(),
        TrimCorrespondence::new(vec![0., on(b.n, 1) / w[1], 1.], w).unwrap(),
    ]
}
fn segment(face: &FreeTrimRegion, k: usize, order: usize) -> TrimSideSegment<'_> {
    TrimSideSegment {
        neighbor: face,
        ring: 0,
        arc: 0,
        span: if k == 0 { UNIT } else { [4., 10.] },
        order,
    }
}
const HALVES: [[f64; 2]; 2] = [[0., G], [G, 1.]];

#[test]
fn single_support_route_refuses_two_adjacent_faces() {
    let faces = [face(1, 0), face(1, 1)];
    let phi = maps();
    let s = [0, 1].map(|k| CorrespondedSegment {
        segment: segment(&faces[k], k, 1),
        side_interval: HALVES[k],
        correspondence: &phi[k],
    });
    let m = CorrespondedSideMatch::new(Edge::VMax, &s, false, [0., 0.2]);
    assert_eq!(
        certify_corresponded_side(&exact(TANGENT, 1), &m).unwrap_err(),
        CorrespondedSideError::Side {
            side: 0,
            issue: SegmentedSideIssue::MismatchedSupport { segment: 1 }
        }
    );
}

#[test]
fn fixture_joins_c1_and_not_c2() {
    for end in 0..2 {
        let (a, b) = (edge_curve(TANGENT, end, 0), edge_curve(TANGENT, end, 1));
        for i in 0..4 {
            assert!((at(a[i], G) - at(b[i], G)).abs() < 1e-12, "{end} {i}");
            assert!((slope(a[i], G) - slope(b[i], G)).abs() < 1e-11, "{end} {i}");
        }
    }
}

/// Interior control poles moved; all four boundaries kept.
fn bent(s: &Surface, amount: f64) -> Surface {
    let nu = s.axes().0.pole_count();
    let mut q = s.poles().to_vec();
    for j in 1..5 {
        for i in 1..nu - 1 {
            q[j * nu + i][2] += amount * (1. + i as f64 / nu as f64);
        }
    }
    with_poles(s, q)
}
fn with_poles(s: &Surface, q: Vec<[f64; 3]>) -> Surface {
    Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        q,
        s.weights().to_vec(),
    )
    .unwrap()
}
struct Neighbors {
    faces: [[FreeTrimRegion; 2]; 2],
    maps: [TrimCorrespondence; 2],
}
type Orders = [[usize; 2]; 2];
impl Neighbors {
    fn new(tilt: Tilt) -> Self {
        Self {
            faces: [0, 1].map(|e| [0, 1].map(|k| face_on(cylinder(tilt, e, k), e, k))),
            maps: maps(),
        }
    }
    fn segments(&self, end: usize, orders: [usize; 2]) -> [NeighborSegment<'_>; 2] {
        [0, 1].map(|k| NeighborSegment {
            segment: segment(&self.faces[end][k], k, orders[k]),
            side_interval: HALVES[k],
            correspondence: &self.maps[k],
            reverse: end == 0 && k == 0,
            // Both generators run along V.
            uv_offset: [0., if end == 0 { -0.2 } else { 0.1 }],
            scale: SPEED / if end == 0 { 20. } else { 10. },
        })
    }
    fn solve(
        &self,
        start: &Surface,
        orders: Orders,
        junction_order: usize,
    ) -> Result<CertifiedNeighborSides, NeighborSideError> {
        let s = [0, 1].map(|e| self.segments(e, orders[e]));
        let m = [
            side(0, &s[0], junction_order),
            side(1, &s[1], junction_order),
        ];
        match_certified_neighbor_sides(start, &m, UP)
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
const UP: [f64; 3] = [0., 0., 1.];

/// Closed-form audit of one segment, one-sided at the junction: gap to the
/// original trim point, normal sine, and distance of the principal
/// curvatures from (0, 1/r).
fn audit(s: &Surface, tilt: Tilt, end: usize, k: usize) -> [f64; 3] {
    let (r, c) = (RADII[end][k], center(tilt, end, k));
    let e = edge_curve(tilt, end, k);
    let [a, b] = HALVES[k];
    // The surface restricted to this segment's side of the junction.
    let part = witness_x::refine::restrict_surface(s, [[a, b], UNIT]).unwrap();
    let mut worst = [0_f64; 3];
    for i in 0..=1009 {
        let f = if i == 1009 {
            b
        } else {
            a + (b - a) * i as f64 / 1009.
        };
        let j = part.jet(f, end as f64).unwrap();
        let w = at(e[3], f);
        let q = [at(e[0], f) / w, at(e[1], f) / w, at(e[2], f) / w];
        let gap = (0..3)
            .map(|k| (j[0][0][k] - q[k]).powi(2))
            .sum::<f64>()
            .sqrt();
        let n = [(q[0] - c[0]) / r, 0., (q[2] - c[1]) / r];
        assert!((n[0].hypot(n[2]) - 1.).abs() < 1e-12);
        let g = analyze(&j).unwrap();
        let m = g.normal;
        let x = [m[1] * n[2], m[2] * n[0] - m[0] * n[2], m[1] * n[0]];
        let mut p = g.principal.map(f64::abs);
        p.sort_by(f64::total_cmp);
        worst[0] = worst[0].max(gap);
        worst[1] = worst[1].max(x.iter().map(|x| x * x).sum::<f64>().sqrt());
        worst[2] = worst[2].max(p[0]).max((p[1] - 1. / r).abs());
    }
    worst
}

#[test]
fn mixed_orders_across_two_faces_are_solved_and_proved_as_requested() {
    let n = Neighbors::new(TANGENT);
    let before = n.faces.clone();
    let start = bent(&exact(TANGENT, 1), 0.5);
    for end in 0..2 {
        for k in 0..2 {
            assert!(audit(&start, TANGENT, end, k)[1] > 0.01);
        }
    }
    let mut cases = vec![];
    for (orders, junction) in [
        ([[2, 1], [1, 1]], 1),
        ([[1, 2], [1, 0]], 1),
        ([[2, 0], [0, 1]], 1),
        ([[1, 1], [1, 1]], 1),
        ([[2, 1], [1, 2]], 1),
        ([[0, 0], [2, 1]], 1),
        // Without a request for more, a G0 partner needs only C0.
        ([[2, 0], [1, 1]], 0),
        ([[1, 0], [0, 1]], 0),
    ] {
        let r = n
            .solve(&start, orders, junction)
            .unwrap_or_else(|e| panic!("{orders:?} {junction}: {e:?}"));
        let out = &r.boundary.patch.surface;
        assert!(r.boundary.max_protected_edge_gap_mm < 1e-10);
        for (end, s) in r.sides.iter().enumerate() {
            assert!(s.junction_continuity[0] >= orders[end][0].min(orders[end][1]).max(junction));
            for k in 0..2 {
                let (x, b, order) = (audit(out, TANGENT, end, k), &s.proved[k], orders[end][k]);
                println!("{orders:?} J{junction} end {end} face {k}: actual={x:?} proved={b:?}");
                assert!(b.within_gates() && x[0] < 1e-10 && b.position_mm + 1e-12 > x[0]);
                assert_eq!(b.normal_angle_deg.is_some(), order > 0);
                assert_eq!(b.shape_operator_gap.is_some(), order > 1);
                assert!(order == 0 || x[1] < 1e-9);
                assert!(order < 2 || x[2] < 1e-8);
                // Nothing beyond the request is imposed or implied.
                assert!(order > 0 || x[1] > 1e-3, "{x:?}");
                assert!(order > 1 || x[2] > 1e-4, "{x:?}");
            }
            // Measured facts of the original faces at the generator.
            let j = &s.junctions[0];
            assert!(j.position_gap_mm < 1e-12 && j.normal_angle_deg < 1e-10);
            assert!(j.twist_curvature_gap < 1e-14 && j.transverse_curvature_gap < 1e-14);
            assert!(j.edge_curvature_gap > 1e-3);
        }
        assert_eq!(n.faces, before);
        let s = [0, 1].map(|e| n.segments(e, orders[e]));
        cases.push(trim_dump::neighbors(
            &format!("orders {orders:?} junction C{junction}"),
            out,
            &[side(0, &s[0], junction), side(1, &s[1], junction)],
            &r.sides,
        ));
    }
    trim_dump::write_neighbors("mixed.json", &cases);
}

/// Unit edge tangent at the junction of one end, from closed form.
fn tangent(end: usize) -> [f64; 3] {
    let e = edge_curve(TANGENT, end, 0);
    let w = at(e[3], G);
    let d = [0, 1, 2].map(|k| (slope(e[k], G) - at(e[k], G) / w * slope(e[3], G)) / w);
    let l = d.iter().map(|x| x * x).sum::<f64>().sqrt();
    d.map(|x| x / l)
}

#[test]
fn incompatible_curvature_twist_and_tangent_are_refused_with_exact_numbers() {
    let n = Neighbors::new(TANGENT);
    let start = bent(&exact(TANGENT, 1), 0.5);
    // G2 on both faces: the edge curve itself has no second derivative.
    for (end, radii) in RADII.iter().enumerate() {
        let mut orders = [[1, 1]; 2];
        orders[end] = [2, 2];
        let jump = 1. / radii[0] - 1. / radii[1];
        let t = tangent(end);
        let e = n.solve(&start, orders, 0).unwrap_err();
        println!("G2/G2 at end {end}: {e:?}");
        assert!(
            matches!(e, NeighborSideError::JunctionIncompatible {
                side, joint: 0, required: 2, available: Some(1), measure
            } if side == end
                && (measure.edge_curvature_gap - jump * t[0] * t[0]).abs() < 1e-12
                && measure.twist_curvature_gap < 1e-14
                && measure.normal_angle_deg < 1e-10),
            "{e:?}"
        );
        // The same condition if the caller asks for a C2 patch line.
        orders[end] = [2, 1];
        assert!(matches!(
            n.solve(&start, orders, 2),
            Err(NeighborSideError::JunctionIncompatible {
                required: 2,
                available: Some(1),
                ..
            })
        ));
    }
    // A transverse direction that leaves the common generator: equal first
    // rows, equal normals, but II(t, d) differs, so not even C1.
    let mut s = n.segments(0, [1, 1]);
    let u = 0.02;
    s[0].uv_offset[0] = u;
    s[1].uv_offset[0] = u * RADII[0][0] / RADII[0][1];
    let e = match_certified_neighbor_sides(&start, &[side(0, &s, 0)], UP).unwrap_err();
    println!("twist: {e:?}");
    let speed = {
        // dx/du of the first circle at u = 1/2.
        let [x, _, w] = circle(p(&[0., 1.]), p(&[1.]));
        RADII[0][0] * slope(x, 0.5) / at(w, 0.5)
    };
    let d = [speed * u, -20.];
    let expected = (1. / 50. - 1. / 80.) * tangent(0)[0].abs() * (d[0] / d[0].hypot(d[1])).abs();
    assert!(
        matches!(e, NeighborSideError::JunctionIncompatible {
            required: 1, available: Some(0), measure, ..
        } if (measure.twist_curvature_gap - expected).abs() < 1e-12
            && measure.normal_angle_deg < 1e-10),
        "{e:?} {expected}"
    );
    // First rows that already differ: unequal inward speeds.
    let mut s = n.segments(0, [1, 1]);
    s[1].scale *= 1.01;
    assert!(matches!(
        match_certified_neighbor_sides(&start, &[side(0, &s, 0)], UP),
        Err(NeighborSideError::JunctionIncompatible {
            required: 1,
            available: None,
            ..
        })
    ));
}

#[test]
fn faces_meeting_at_an_angle_admit_only_a_g0_partner() {
    let a = 5_f64.to_radians();
    let tilt = [[a.cos(), a.sin()], [1., 0.]];
    let n = Neighbors::new(tilt);
    let start = bent(&exact(tilt, 0), 0.5);
    for (orders, ok) in [
        ([[1, 0], [1, 0]], true),
        ([[2, 0], [0, 0]], true),
        ([[0, 1], [0, 1]], true),
        ([[1, 1], [0, 0]], false),
        ([[2, 1], [0, 0]], false),
    ] {
        match n.solve(&start, orders, 0) {
            Ok(r) => {
                assert!(ok);
                assert!((r.sides[0].junctions[0].normal_angle_deg - 5.).abs() < 1e-9);
                assert!(r.sides[1].junctions[0].normal_angle_deg < 1e-9);
                for (end, s) in r.sides.iter().enumerate() {
                    for k in 0..2 {
                        let x = audit(&r.boundary.patch.surface, tilt, end, k);
                        assert!(s.proved[k].within_gates() && x[0] < 1e-10);
                        assert!(orders[end][k] == 0 || x[1] < 1e-9);
                        assert!(orders[end][k] < 2 || x[2] < 1e-8);
                    }
                }
            }
            Err(e) => {
                assert!(!ok, "{orders:?}: {e:?}");
                assert!(
                    matches!(e, NeighborSideError::JunctionIncompatible {
                        side: 0, joint: 0, required: 1, available: Some(0), measure
                    } if (measure.normal_angle_deg - 5.).abs() < 1e-9),
                    "{e:?}"
                );
            }
        }
    }
    // One interior line serves both edges. The upper edge needs it smooth
    // for G1 on both faces, which the kinked lower edge rules out.
    let e = n.solve(&start, [[1, 0], [1, 1]], 0);
    let smooth_top = bent(&exact(TANGENT, 1), 0.5);
    assert!(e.is_err());
    let flat = Neighbors::new(TANGENT);
    let r = flat.solve(&smooth_top, [[1, 0], [1, 1]], 0).unwrap();
    assert!(r.sides.iter().all(|s| s.junction_continuity[0] >= 1));
    // A smooth patch line cannot be asked for either.
    assert!(matches!(
        n.solve(&start, [[1, 0], [0, 0]], 1),
        Err(NeighborSideError::JunctionIncompatible {
            required: 1,
            available: Some(0),
            ..
        })
    ));
}

#[test]
fn different_support_knots_and_u_edges() {
    let refine = |s: Surface, k: &[f64]| {
        k.iter()
            .fold(s, |s, k| insert_knot(&s, Direction::U, *k).unwrap())
    };
    let mut n = Neighbors::new(TANGENT);
    // Interior knots differ per face; the junction u = 1/2 is a knot of the
    // second lower support only.
    let knots = [
        [vec![0.31, 0.44], vec![0.5, 0.63]],
        [vec![0.27], vec![0.71]],
    ];
    for (end, k) in (0..4).map(|i| (i / 2, i % 2)) {
        let s = refine(cylinder(TANGENT, end, k), &knots[end][k]);
        n.faces[end][k] = face_on(s, end, k);
    }
    let orders = [[2, 1], [1, 2]];
    let exact = exact(TANGENT, 1);
    for (end, &o) in orders.iter().enumerate() {
        let s = n.segments(end, o);
        let r = certify_neighbor_side(&exact, &side(end, &s, 1), UP).unwrap();
        assert!(r.proved.iter().all(|b| b.within_gates()));
    }
    // A knot one ulp before the end of an arc leaves no usable strip cell.
    // That is a typed refusal, not a guess about which side applies.
    let s = refine(cylinder(TANGENT, 0, 0), &[0.5_f64.next_down()]);
    let ulp = face_on(s, 0, 0);
    let mut s = n.segments(0, orders[0]);
    s[0].segment.neighbor = &ulp;
    assert_eq!(
        certify_neighbor_side(&exact, &side(0, &s, 1), UP).unwrap_err(),
        NeighborSideError::Match(TrimMatchError::Unsupported(
            TrimStripIssue::OutsideSingleKnotCell
        ))
    );
    // Solve with interior support knots away from the junction.
    for (k, x) in [(0, 0.31), (1, 0.63)] {
        n.faces[0][k] = face_on(refine(cylinder(TANGENT, 0, k), &[x]), 0, k);
    }
    // Four different interior knots exceed the existing 256 pole limit of
    // the network alignment on a divided patch; two fit.
    assert!(matches!(
        n.solve(&bent(&exact, 0.5), orders, 1),
        Err(NeighborSideError::Match(TrimMatchError::Network(
            witness_x::network::NetworkError::InvalidInput
        )))
    ));
    n.faces[1] = [face(1, 0), face(1, 1)];
    let r = n.solve(&bent(&exact, 0.5), orders, 1).unwrap();
    for (end, o) in orders.iter().enumerate() {
        for (k, order) in o.iter().enumerate() {
            let x = audit(&r.boundary.patch.surface, TANGENT, end, k);
            assert!(
                x[0] < 1e-10 && x[1] < 1e-9 && (*order < 2 || x[2] < 1e-8),
                "{x:?}"
            );
        }
    }

    // The same patch with its axes exchanged. One order per side works on U
    // edges, different orders are a typed layout refusal there.
    let n = Neighbors::new(TANGENT);
    let swap = UvAffineMap::new([UNIT; 2], [UNIT; 2], true, [false; 2]).unwrap();
    let turned = reparameterize(&bent(&exact, 0.5), &swap).unwrap();
    for (orders, ok) in [([[1, 1], [1, 1]], true), ([[2, 1], [1, 1]], false)] {
        let s = [0, 1].map(|e| n.segments(e, orders[e]));
        let mut m = [side(0, &s[0], 1), side(1, &s[1], 1)];
        m[0].candidate_edge = Edge::UMin;
        m[1].candidate_edge = Edge::UMax;
        let r = match_certified_neighbor_sides(&turned, &m, [0., 0., -1.]);
        if ok {
            assert!(r
                .unwrap()
                .sides
                .iter()
                .flat_map(|s| &s.proved)
                .all(|b| b.within_gates()));
        } else {
            assert_eq!(
                r.unwrap_err(),
                NeighborSideError::MixedOrderLayout { side: 0 }
            );
        }
    }
}

#[test]
fn wrong_inputs_are_typed_and_never_downgraded() {
    let n = Neighbors::new(TANGENT);
    let exact = exact(TANGENT, 1);
    let good = n.segments(0, [2, 1]);
    let run = |c: &[NeighborSegment<'_>]| {
        let m = side(0, c, 0);
        let a = certify_neighbor_side(&exact, &m, UP).unwrap_err();
        let b = match_certified_neighbor_sides(&exact, &[m], UP).unwrap_err();
        assert_eq!(a, b);
        a
    };
    assert!(certify_neighbor_side(&exact, &side(0, &good, 1), UP).is_ok());
    let edit = |i: usize, f: &dyn Fn(&mut NeighborSegment<'_>)| {
        let mut c = good;
        f(&mut c[i]);
        run(&c)
    };
    let gap = |e: NeighborSideError, least: f64| {
        assert!(
            matches!(e, NeighborSideError::Match(TrimMatchError::BoundaryGap { gap_mm, .. })
                | NeighborSideError::Side { issue: SegmentedSideIssue::SegmentGap { gap_mm, .. }, .. }
                if gap_mm > least),
            "{e:?}"
        );
    };
    assert_eq!(
        edit(1, &|c| c.side_interval[0] += 1e-12),
        NeighborSideError::SideCoverage {
            side: 0,
            segment: 1
        }
    );
    assert_eq!(
        run(&good[..1]),
        NeighborSideError::SideCoverage {
            side: 0,
            segment: 0
        }
    );
    // Wrong direction, wrong span of the longer stored arc, wrong map.
    gap(edit(0, &|c| c.reverse = false), 1.);
    gap(edit(1, &|c| c.segment.span = [4., 12.]), 1.);
    gap(edit(1, &|c| c.segment.span = [4. + 1e-6, 10.]), 1e-8);
    let mut c = n.segments(0, [2, 1]);
    c[1].correspondence = &n.maps[0];
    gap(run(&c), 0.1);
    assert_eq!(
        edit(1, &|c| c.uv_offset = [0., 0.2]),
        NeighborSideError::Match(TrimMatchError::Unsupported(TrimStripIssue::TransverseSide))
    );
    for bad in [-2., 0., f64::NAN, 1e4] {
        assert!(matches!(
            edit(0, &|c| c.scale = bad),
            NeighborSideError::Match(_)
        ));
    }
    assert!(matches!(
        edit(1, &|c| c.segment.order = 3),
        NeighborSideError::Side {
            issue: SegmentedSideIssue::UnsupportedOrder { segment: 1 },
            ..
        }
    ));
    // A second face whose axis is 1e-6 mm off no longer meets the first.
    let mut q = n.faces[0][1].surface().poles().to_vec();
    q.iter_mut().for_each(|p| p[2] += 1e-6);
    let moved = with_poles(n.faces[0][1].surface(), q);
    let moved = FreeTrimRegion::new(moved, n.faces[0][1].loops()[0].clone(), vec![]).unwrap();
    let mut c = n.segments(0, [2, 1]);
    c[1].segment.neighbor = &moved;
    gap(run(&c), 9e-7);
    // A defect confined to the G2 segment names it, at its own order. The
    // same surface is fine if that segment asks for G1 only.
    let nu = exact.axes().0.pole_count();
    let mut q = exact.poles().to_vec();
    q[2 * nu + 2][2] += 1e-3;
    let bad = with_poles(&exact, q);
    assert!(matches!(
        certify_neighbor_side(&bad, &side(0, &good, 0), UP),
        Err(NeighborSideError::ContinuityNotProved { segment: 0, order: 2, bound, .. })
            if bound.shape_operator_gap.unwrap() > 1e-7 && bound.normal_angle_deg.unwrap() < 1e-6
    ));
    let one = n.segments(0, [1, 1]);
    assert!(certify_neighbor_side(&bad, &side(0, &one, 0), UP).is_ok());
    // Budget and limits are the existing ones: degree 6 by 12 is refused.
    let mut high = exact.clone();
    for _ in 0..7 {
        high = elevate_degree(&high, Direction::V).unwrap();
    }
    for _ in 0..6 {
        high = elevate_degree(&high, Direction::U).unwrap();
    }
    assert!(match_certified_neighbor_sides(&high, &[side(0, &good, 0)], UP).is_err());
}

/// The family refused above by the pole limit: four faces, four different
/// inserted knots. They carry no geometry and are proved redundant.
#[test]
fn redundant_support_knots_no_longer_exceed_the_network() {
    let mut n = Neighbors::new(TANGENT);
    for (end, k, x) in [(0, 0, 0.31), (0, 1, 0.63), (1, 0, 0.27), (1, 1, 0.71)] {
        let s = insert_knot(&cylinder(TANGENT, end, k), Direction::U, x).unwrap();
        n.faces[end][k] = face_on(s, end, k);
    }
    let start = bent(&exact(TANGENT, 1), 0.5);
    let orders = [[2, 1], [1, 2]];
    assert!(n.solve(&start, orders, 1).is_err());
    let s = [0, 1].map(|e| n.segments(e, orders[e]));
    let m = [side(0, &s[0], 1), side(1, &s[1], 1)];
    let r = match_certified_knotted_sides(&start, &m, UP).unwrap();
    println!("{:?} {:?} {:?}", r.eliminated, r.lines, r.network_poles);
    let sides: Vec<_> = r.eliminated.iter().map(|e| e.side).collect();
    assert_eq!(sides, [Some(0), Some(0), Some(1), Some(1)]);
    assert!(r
        .eliminated
        .iter()
        .all(|e| e.count > 0 && e.deviation_mm < 1e-10));
    assert_eq!((r.lines.len(), r.lines[0].fraction), (1, G));
    let mut worst = [0_f64; 3];
    for (end, o) in orders.iter().enumerate() {
        for (k, order) in o.iter().enumerate() {
            let x = audit(&r.boundary.patch.surface, TANGENT, end, k);
            assert!(r.sides[end].proved[k].within_gates());
            assert!(
                x[0] < 1e-10 && x[1] < 1e-9 && (*order < 2 || x[2] < 1e-8),
                "{x:?}"
            );
            worst = std::array::from_fn(|i| worst[i].max(x[i]));
        }
    }
    println!("{worst:?}");
}
