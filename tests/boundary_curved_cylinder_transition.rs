//! Transition between two coaxial rational cylinders, each cut along a
//! curved, non-isoparametric trim.
//!
//! Everything expected here is known before a kernel call. In homogeneous
//! power-basis algebra, written out in this file, the exact transition is
//! the Hermite blend of closed-form cylinder jets:
//!   lower end: 2-jet of radius 50 along trim A,
//!   upper end: 1-jet of radius 60 along trim B,
//!   side edges: curves in the two planes through the axis.
//! The candidate given to the kernel has the same four boundary curves and
//! wrong interior control rows.
use witness_x::{
    boundary::{
        certify_corresponded_continuity, certify_corresponded_side, certify_trimmed_continuity,
        match_certified_corresponded_sides, match_certified_corresponded_trims,
        match_certified_trimmed_neighbors, match_segmented_neighbors, CertifiedSidesBoundary,
        CertifiedTrimError, CorrespondedSegment, CorrespondedSideError, CorrespondedSideMatch,
        CorrespondedTrimMatch, SegmentContinuityBound, SegmentedSideIssue, SegmentedTrimMatch,
        TrimCorrespondence, TrimEdgeMatch, TrimMatchError, TrimSideSegment, TrimStripIssue,
    },
    differential::analyze,
    network::{Edge, NetworkError},
    nurbs::{Axis, Surface},
    refine::{insert_knot, Direction},
    trim::{FreeTrimRegion, UvCurve},
};

#[path = "support/trim_dump.rs"]
mod trim_dump;

const N: usize = 14;
/// Coefficients of f^i.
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
fn binomial(n: usize, k: usize) -> f64 {
    (0..k).fold(1., |r, i| r * (n - i) as f64 / (i + 1) as f64)
}
/// Quadratic Bezier ordinates to power coefficients.
fn quadratic(c: [f64; 3]) -> P {
    p(&[c[0], 2. * (c[1] - c[0]), c[0] - 2. * c[1] + c[2]])
}
fn bezier(d: usize) -> Axis {
    Axis::new(d, [vec![0.; d + 1], vec![1.; d + 1]].concat()).unwrap()
}
const H: f64 = std::f64::consts::FRAC_1_SQRT_2;

/// Quarter cylinder of radius r about Y: x = r sin a, z = r cos a for a in
/// [-45, 45] degrees over u, and y = base + 100 v.
fn cylinder(r: f64, base: f64) -> Surface {
    let mut q = vec![];
    for y in [base, base + 100.] {
        q.extend([[-r * H, y, r * H], [0., y, r / H], [r * H, y, r * H]]);
    }
    Surface::new(bezier(2), bezier(1), q, vec![1., H, 1., 1., H, 1.]).unwrap()
}
/// Closed-form monotone map y = n(f) / d(f), d(0) = 1.
#[derive(Clone, Copy)]
struct Map {
    n: P,
    d: P,
    degree: usize,
}
fn affine() -> Map {
    Map {
        n: p(&[0., 1.]),
        d: p(&[1.]),
        degree: 1,
    }
}
/// y = (1 + a) f - a f^2.
fn bent(a: f64) -> Map {
    Map {
        n: p(&[0., 1. + a, -a]),
        d: p(&[1.]),
        degree: 2,
    }
}
/// y = c f / (1 - f + c f).
fn projective(c: f64) -> Map {
    Map {
        n: p(&[0., c]),
        d: p(&[1., c - 1.]),
        degree: 1,
    }
}
impl Map {
    fn at(&self, f: f64) -> f64 {
        let e = |c: P| c.iter().rev().fold(0., |r, x| r * f + x);
        e(self.n) / e(self.d)
    }
    /// The same map in the kernel's Bernstein form.
    fn kernel(&self) -> TrimCorrespondence {
        let k = self.degree;
        let b = |c: P, i: usize| -> f64 {
            (0..=i)
                .map(|a| c[a] * binomial(i, a) / binomial(k, a))
                .sum()
        };
        let w: Vec<f64> = (0..=k).map(|i| b(self.d, i)).collect();
        let mut y: Vec<f64> = (0..=k).map(|i| b(self.n, i) / w[i]).collect();
        y[k] = 1.;
        TrimCorrespondence::new(y, w).unwrap()
    }
    /// d^2 q(n / d) for a quadratic q in power form.
    fn pull(&self, q: P) -> P {
        let (n, d) = (self.n, self.d);
        add(
            add(scale(mul(d, d), q[0]), scale(mul(n, d), q[1])),
            scale(mul(n, n), q[2]),
        )
    }
}
/// Homogeneous (sin, cos, w) of the quarter circle at u = u(f) / one(f).
fn circle(u: P, one: P) -> [P; 3] {
    let v = add(one, scale(u, -1.));
    let (a, b, c) = (mul(v, v), scale(mul(u, v), 2. * H), mul(u, u));
    [
        add(scale(a, -H), scale(c, H)),
        add(add(scale(a, H), scale(b, 1. / H)), scale(c, H)),
        add(add(a, b), c),
    ]
}
/// Rows of r-Bernstein ordinates of homogeneous (x, y, z, w) polynomials.
fn surface(rows: &[[P; 4]], d: usize) -> Surface {
    let (mut poles, mut weights) = (vec![], vec![]);
    for row in rows {
        for i in 0..=d {
            let h: [f64; 4] = std::array::from_fn(|k| {
                (0..=i)
                    .map(|a| row[k][a] * binomial(i, a) / binomial(d, a))
                    .sum()
            });
            poles.push([h[0] / h[3], h[1] / h[3], h[2] / h[3]]);
            weights.push(h[3]);
        }
    }
    let max = weights.iter().copied().fold(0., f64::max);
    let weights = weights.iter().map(|w| w / max).collect();
    Surface::new(bezier(d), bezier(rows.len() - 1), poles, weights).unwrap()
}

/// Quadratic pcurve ordinates and the pcurve's true degree.
#[derive(Clone, Copy)]
struct Cut {
    u: [f64; 3],
    v: [f64; 3],
    degree: usize,
}
const U: [f64; 3] = [0.15, 0.55, 0.85];
const VA: [f64; 3] = [0.45, 0.25, 0.5];
const VB: [f64; 3] = [0.3, 0.55, 0.35];
const CURVED: [Cut; 2] = [
    Cut {
        u: U,
        v: VA,
        degree: 2,
    },
    Cut {
        u: U,
        v: VB,
        degree: 2,
    },
];
/// Straight in UV, oblique to both chart directions, curved in space.
const OBLIQUE: [Cut; 2] = [
    Cut {
        u: [0.15, 0.5, 0.85],
        v: [0.3, 0.4, 0.5],
        degree: 1,
    },
    Cut {
        u: [0.15, 0.5, 0.85],
        v: [0.5, 0.4, 0.3],
        degree: 1,
    },
];
const BASE_B: f64 = 60.;
/// Millimeters of Y per unit candidate parameter at both ends.
const SPEED: f64 = 40.;

/// Exact quintic transition rows, G2 below and G1 above, whose end curves
/// run along trims A and B at the nonuniform fractions `maps`.
fn exact_rows(cuts: [Cut; 2], maps: [Map; 2]) -> [[P; 4]; 6] {
    let end = |m: Map, r: f64, cut: Cut, base: f64| {
        let one = mul(m.d, m.d);
        let [s, c, w] = circle(m.pull(quadratic(cut.u)), one);
        let y = add(scale(one, base), scale(m.pull(quadratic(cut.v)), 100.));
        let weight = mul(w, one);
        (
            [
                scale(mul(s, one), r),
                mul(y, w),
                scale(mul(c, one), r),
                weight,
            ],
            scale(weight, SPEED / 5.),
        )
    };
    let shift = |h: [P; 4], d: P| [h[0], add(h[1], d), h[2], h[3]];
    let (a, da) = end(maps[0], 50., cuts[0], 0.);
    let (b, db) = end(maps[1], 60., cuts[1], BASE_B);
    let (a2, b1) = (shift(a, scale(da, 2.)), shift(b, scale(db, -1.)));
    // One free ordinate row in a G2/G1 Hermite blend.
    let free = std::array::from_fn(|k| scale(add(a2[k], b1[k]), 0.5));
    [a, shift(a, da), a2, free, b1, b]
}
fn along(cuts: [Cut; 2], maps: [Map; 2]) -> usize {
    // d^2 is pulled for a quadratic; projective maps need all of it.
    let one = |i: usize| {
        let rational = maps[i].d[1] != 0.;
        3 * maps[i].degree * if rational { 2 } else { cuts[i].degree }
    };
    one(0).max(one(1))
}
/// Same boundaries, interior rows displaced by known amounts.
fn candidate(cuts: [Cut; 2], maps: [Map; 2], amount: f64) -> Surface {
    let d = along(cuts, maps);
    let s = surface(&exact_rows(cuts, maps), d);
    let mut q = s.poles().to_vec();
    for j in 1..5 {
        for i in 1..d {
            q[j * (d + 1) + i][2] += amount * (1. + i as f64 / d as f64);
            q[j * (d + 1) + i][0] -= 0.3 * amount;
        }
    }
    rebuilt(&s, q)
}
fn rebuilt(s: &Surface, q: Vec<[f64; 3]>) -> Surface {
    Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        q,
        s.weights().to_vec(),
    )
    .unwrap()
}
fn curve(c: Cut) -> UvCurve {
    let q: Vec<_> = (0..3)
        .step_by(3 - c.degree)
        .map(|i| [c.u[i], c.v[i]])
        .collect();
    UvCurve::new(bezier(c.degree), q, vec![1.; c.degree + 1]).unwrap()
}
fn line(a: [f64; 2], b: [f64; 2]) -> UvCurve {
    UvCurve::new(bezier(1), vec![a, b], vec![1.; 2]).unwrap()
}
/// Lower cylinder keeps the side below trim A; its trim is arc 1, reversed.
fn lower_on(support: Surface, c: Cut) -> FreeTrimRegion {
    let (a, b) = ([c.u[0], c.v[0]], [c.u[2], c.v[2]]);
    let top = curve(c).reversed_bezier().unwrap();
    let ring = vec![
        line([a[0], 0.], [b[0], 0.]),
        line([b[0], 0.], b),
        top,
        line(a, [a[0], 0.]),
    ];
    FreeTrimRegion::new(support, ring, vec![]).unwrap()
}
fn lower(cuts: [Cut; 2]) -> FreeTrimRegion {
    lower_on(cylinder(50., 0.), cuts[0])
}
/// Upper cylinder keeps the side above trim B; its trim is arc 0.
fn upper_on(support: Surface, c: Cut) -> FreeTrimRegion {
    let (a, b) = ([c.u[0], c.v[0]], [c.u[2], c.v[2]]);
    let ring = vec![
        curve(c),
        line(b, [b[0], 1.]),
        line([b[0], 1.], [a[0], 1.]),
        line([a[0], 1.], a),
    ];
    FreeTrimRegion::new(support, ring, vec![]).unwrap()
}
fn upper(cuts: [Cut; 2]) -> FreeTrimRegion {
    upper_on(cylinder(60., BASE_B), cuts[1])
}
fn ends<'a>(
    a: &'a FreeTrimRegion,
    b: &'a FreeTrimRegion,
    orders: [usize; 2],
) -> [TrimEdgeMatch<'a>; 2] {
    let mut low = TrimEdgeMatch::new(Edge::VMin, a, 0, 2, [0., 1.], true, orders[0], [0., -0.2]);
    let mut high = TrimEdgeMatch::new(Edge::VMax, b, 0, 0, [0., 1.], false, orders[1], [0., 0.2]);
    low.map.scale = SPEED / 20.;
    high.map.scale = SPEED / 20.;
    [low, high]
}
/// Closed-form audit at one end: radius gap, trim gap, normal sine, and
/// the difference of principal curvatures from (0, 1/r).
fn audit(s: &Surface, cuts: [Cut; 2], top: bool, map: Map) -> [f64; 4] {
    audit_on(s, cuts, top, map, [0., 1.])
}
/// The same audit on one fraction interval of the edge.
fn audit_on(s: &Surface, cuts: [Cut; 2], top: bool, map: Map, [lo, hi]: [f64; 2]) -> [f64; 4] {
    let (r, base) = if top { (60., BASE_B) } else { (50., 0.) };
    let Cut { u: uc, v, .. } = cuts[usize::from(top)];
    let at =
        |c: [f64; 3], f: f64| (1. - f) * (1. - f) * c[0] + 2. * f * (1. - f) * c[1] + f * f * c[2];
    let mut worst = [0_f64; 4];
    for i in 0..=1009 {
        let f = lo + (hi - lo) * i as f64 / 1009.;
        let j = s.jet(f, if top { 1. } else { 0. }).unwrap();
        let [x, y, z] = j[0][0];
        let f = map.at(f);
        let u = at(uc, f);
        // The rational quarter circle at u, by its half-angle identity.
        let t = {
            let (a, b, c) = ((1. - u) * (1. - u), 2. * u * (1. - u), u * u);
            (H * (c - a)).atan2(H * (a + c) + b)
        };
        worst[0] = worst[0].max((x.hypot(z) - r).abs());
        worst[1] = worst[1]
            .max((x - r * t.sin()).abs())
            .max((y - base - 100. * at(v, f)).abs());
        let g = analyze(&j).unwrap();
        let n = g.normal;
        let e = [n[1] * z, n[2] * x - n[0] * z, n[1] * x];
        worst[2] = worst[2].max(e.iter().map(|q| q * q).sum::<f64>().sqrt() / r);
        let mut k = g.principal.map(f64::abs);
        k.sort_by(f64::total_cmp);
        worst[3] = worst[3].max(k[0]).max((k[1] - 1. / r).abs());
    }
    worst
}

/// Planar face through the axis containing one straight-sided candidate
/// edge, S(a, b) = 100 a e + (200 b - 20) Y, retained towards the axis.
fn side_plane(exact: &Surface, last: bool) -> FreeTrimRegion {
    let d = exact.axes().0.degree();
    let i = if last { d } else { 0 };
    let row = |j: usize| {
        (
            exact.poles()[j * (d + 1) + i],
            exact.weights()[j * (d + 1) + i],
        )
    };
    let q0 = row(0).0;
    let l = q0[0].hypot(q0[2]);
    let e = [q0[0] / l, q0[2] / l];
    let mut q = vec![];
    for y in [-20., 180.] {
        for a in [0., 100.] {
            q.push([a * e[0], y, a * e[1]]);
        }
    }
    let plane = Surface::new(bezier(1), bezier(1), q, vec![1.; 4]).unwrap();
    let (c, w): (Vec<_>, Vec<_>) = (0..6)
        .map(|j| {
            let (q, w) = row(j);
            ([(q[0] * e[0] + q[2] * e[1]) / 100., (q[1] + 20.) / 200.], w)
        })
        .unzip();
    let (a, b) = (c[0], c[5]);
    let ring = vec![
        UvCurve::new(bezier(5), c, w).unwrap(),
        line(b, [0.1, b[1]]),
        line([0.1, b[1]], [0.1, a[1]]),
        line([0.1, a[1]], a),
    ];
    FreeTrimRegion::new(plane, ring, vec![]).unwrap()
}
const UP: [f64; 3] = [0., 0., 1.];
fn assert_edge(b: &SegmentContinuityBound, a: [f64; 4], order: usize) {
    assert!(b.within_gates());
    // The proof dominates the closed form up to its own f64 evaluation.
    assert!(a[0].max(a[1]) < 1e-11 && b.position_mm + 1e-12 > a[1]);
    assert_eq!(b.normal_angle_deg.is_some(), order > 0);
    assert_eq!(b.shape_operator_gap.is_some(), order > 1);
    if order > 0 {
        assert!(a[2] < 1e-10);
    }
    if order > 1 {
        assert!(a[3] < 1e-10);
    }
}

#[test]
fn mixed_orders_close_between_two_curved_rational_trims() {
    let maps = [affine(); 2];
    let exact = surface(&exact_rows(CURVED, maps), 6);
    let (a, b) = (lower(CURVED), upper(CURVED));
    let (a0, b0) = (a.clone(), b.clone());
    let start = candidate(CURVED, maps, 0.5);
    // Not vacuous: right boundaries, wrong tangent planes.
    for top in [false, true] {
        let x = audit(&start, CURVED, top, affine());
        assert!(x[0].max(x[1]) < 1e-12 && x[2] > 0.02, "{x:?}");
    }
    for orders in [[1, 1], [2, 1], [1, 0], [0, 1]] {
        let m = ends(&a, &b, orders);
        let r = match_certified_trimmed_neighbors(&start, &m, UP).unwrap();
        let out = &r.boundary.patch.surface;
        for (k, top) in [false, true].into_iter().enumerate() {
            let x = audit(out, CURVED, top, affine());
            println!(
                "affine {orders:?} edge {k}: actual={x:?} proved={:?}",
                r.proved[k]
            );
            assert_edge(&r.proved[k], x, orders[k]);
            // An edge left at G0 is not silently reported as smoother.
            assert!(orders[k] > 0 || x[2] > 0.02);
        }
        assert_eq!((&a, &b), (&a0, &b0));
        // Exact endpoints: all four corners bit for bit.
        for f in [0., 1.] {
            for t in [0., 1.] {
                assert_eq!(out.jet(f, t).unwrap()[0][0], start.jet(f, t).unwrap()[0][0]);
            }
        }
    }
    // The closed-form transition itself is proved at G2 below, G1 above.
    let m = ends(&a, &b, [2, 1]);
    for m in &m {
        assert!(certify_trimmed_continuity(&exact, m).is_ok());
    }
}

#[test]
fn four_trimmed_neighbors_with_g2_g1_and_g0_share_one_solve() {
    for maps in [[affine(); 2], [projective(1.6), projective(0.7)]] {
        let d = along(CURVED, maps);
        let exact = surface(&exact_rows(CURVED, maps), d);
        let (a, b) = (lower(CURVED), upper(CURVED));
        let (s0, s1) = (side_plane(&exact, false), side_plane(&exact, true));
        let [low, high] = ends(&a, &b, [2, 1]);
        let flat =
            |edge, face| TrimEdgeMatch::new(edge, face, 0, 0, [0., 1.], false, 0, [-0.1, 0.]);
        let phi = [maps[0].kernel(), maps[1].kernel(), affine().kernel()];
        let edges = [
            (low, &phi[0]),
            (high, &phi[1]),
            (flat(Edge::UMin, &s0), &phi[2]),
            (flat(Edge::UMax, &s1), &phi[2]),
        ];
        let m = edges.map(|(edge, correspondence)| CorrespondedTrimMatch {
            edge,
            correspondence,
        });
        let r = match_certified_corresponded_trims(&candidate(CURVED, maps, 0.5), &m, UP).unwrap();
        let out = &r.boundary.patch.surface;
        println!("four edges: {:?}", r.proved);
        assert_edge(&r.proved[0], audit(out, CURVED, false, maps[0]), 2);
        assert_edge(&r.proved[1], audit(out, CURVED, true, maps[1]), 1);
        assert!(r.proved[2].within_gates() && r.proved[3].within_gates());
        assert!(r.boundary.max_protected_edge_gap_mm < 1e-10);

        // Edge proofs are one-sided and say nothing about a corner. At the
        // shared corner the two proved neighbors stand at right angles.
        let n = |face: &FreeTrimRegion, uv: [f64; 2]| {
            analyze(&face.surface().jet(uv[0], uv[1]).unwrap())
                .unwrap()
                .normal
        };
        let p = n(&a, [U[0], VA[0]]);
        let q = n(&s0, s0.loops()[0][0].poles()[0]);
        let dot: f64 = p.iter().zip(q).map(|(x, y)| x * y).sum();
        assert!(dot.abs() < 1e-12);
        // Asking for that impossible G1 at the plane is refused.
        let mut wrong = m;
        wrong[2].edge.order = 1;
        assert!(
            match_certified_corresponded_trims(&candidate(CURVED, maps, 0.5), &wrong, UP).is_err()
        );
    }
}

#[test]
fn distinct_nonuniform_correspondences_at_both_ends_are_solved_and_proved() {
    for (name, cuts, maps) in [
        (
            "curved projective",
            CURVED,
            [projective(1.7), projective(0.7)],
        ),
        (
            "curved projective/affine",
            CURVED,
            [projective(0.4), affine()],
        ),
        ("oblique quadratic", OBLIQUE, [bent(0.4), bent(-0.3)]),
        ("oblique quadratic/affine", OBLIQUE, [bent(-0.5), affine()]),
    ] {
        let (a, b) = (lower(cuts), upper(cuts));
        let start = candidate(cuts, maps, 0.5);
        let phi = maps.map(|m| m.kernel());
        for orders in [[1, 1], [2, 1]] {
            let e = ends(&a, &b, orders);
            let m = [0, 1].map(|i| CorrespondedTrimMatch {
                edge: e[i],
                correspondence: &phi[i],
            });
            let r = match_certified_corresponded_trims(&start, &m, UP)
                .unwrap_or_else(|e| panic!("{name} {orders:?}: {e:?}"));
            for k in 0..2 {
                let x = audit(&r.boundary.patch.surface, cuts, k == 1, maps[k]);
                println!(
                    "{name} {orders:?} edge {k}: actual={x:?} proved={:?}",
                    r.proved[k]
                );
                assert_edge(&r.proved[k], x, orders[k]);
            }
            // The affine entry point measures the difference and refuses.
            assert!(matches!(
                match_certified_trimmed_neighbors(&start, &e, UP),
                Err(CertifiedTrimError::Match(TrimMatchError::BoundaryGap { gap_mm, .. }))
                    if gap_mm > 1.
            ));
            // So does the proof, given the solved surface but no map.
            assert!(matches!(
                certify_trimmed_continuity(&r.boundary.patch.surface, &e[0]),
                Err(CertifiedTrimError::ContinuityNotProved { .. })
            ));
        }
    }
}

#[test]
fn nonuniform_neighbor_knots_and_weights_are_used_and_preserved() {
    // Same cylinders with their own unequal rational U knots, crossed by
    // the trims at interior nonuniform fractions.
    let refine = |s: Surface, knots: &[f64]| {
        knots
            .iter()
            .fold(s, |s, &k| insert_knot(&s, Direction::U, k).unwrap())
    };
    let a = lower_on(refine(cylinder(50., 0.), &[0.37, 0.61]), CURVED[0]);
    let b = upper_on(refine(cylinder(60., BASE_B), &[0.42]), CURVED[1]);
    let (a0, b0) = (a.clone(), b.clone());
    assert!(a.surface().weights().iter().any(|w| *w < 0.95));
    let maps = [projective(1.5), projective(0.8)];
    let phi = maps.map(|m| m.kernel());
    let e = ends(&a, &b, [2, 1]);
    let m = [0, 1].map(|i| CorrespondedTrimMatch {
        edge: e[i],
        correspondence: &phi[i],
    });
    let r = match_certified_corresponded_trims(&candidate(CURVED, maps, 0.5), &m, UP).unwrap();
    for k in 0..2 {
        let x = audit(&r.boundary.patch.surface, CURVED, k == 1, maps[k]);
        println!("knotted edge {k}: actual={x:?} proved={:?}", r.proved[k]);
        assert_edge(&r.proved[k], x, 2 - k);
    }
    assert_eq!((a, b), (a0, b0));
}

#[test]
fn incompatible_requests_are_refused_and_never_downgraded() {
    let maps = [projective(1.5), projective(0.7)];
    let (a, b) = (lower(CURVED), upper(CURVED));
    let phi = maps.map(|m| m.kernel());
    let start = candidate(CURVED, maps, 0.5);
    let exact = surface(&exact_rows(CURVED, maps), along(CURVED, maps));
    let with = |e: [TrimEdgeMatch<'_>; 2], phi: &[TrimCorrespondence; 2], s: &Surface| {
        let m = [0, 1].map(|i| CorrespondedTrimMatch {
            edge: e[i],
            correspondence: &phi[i],
        });
        match_certified_corresponded_trims(s, &m, UP).map(|r| r.proved)
    };
    assert!(with(ends(&a, &b, [2, 1]), &phi, &start).is_ok());

    // G2 above: the locked side edges have axial curvature there, the
    // cylinder has none. Closed form: principal curvatures disagree.
    assert!(audit(&exact, CURVED, true, maps[1])[3] > 0.01);
    assert!(with(ends(&a, &b, [2, 2]), &phi, &start).is_err());
    let top = CorrespondedTrimMatch {
        edge: ends(&a, &b, [2, 2])[1],
        correspondence: &phi[1],
    };
    let e = certify_corresponded_continuity(&exact, &top).unwrap_err();
    assert!(
        matches!(e, CertifiedTrimError::ContinuityNotProved { order: 2, bound, .. }
            if bound.shape_operator_gap.unwrap() > 0.01 && bound.normal_angle_deg.unwrap() < 1e-6),
        "{e:?}"
    );

    // A locked side edge leaving the tangent plane makes even G1
    // impossible at that corner.
    let mut q = start.poles().to_vec();
    let nu = along(CURVED, maps) + 1;
    q[nu][2] += 0.5;
    assert!(with(ends(&a, &b, [1, 1]), &phi, &rebuilt(&start, q)).is_err());

    // Radius wrong by 1e-6 mm: position is refused, not absorbed.
    let c = lower_on(cylinder(50. + 1e-6, 0.), CURVED[0]);
    assert!(matches!(
        with(ends(&c, &b, [1, 1]), &phi, &start),
        Err(CertifiedTrimError::Match(TrimMatchError::BoundaryGap { gap_mm, .. })) if gap_mm > 9e-7
    ));

    // Correspondence off by 1e-9 of the arc, about 1e-7 mm.
    let near = [projective(1.5 + 1e-8).kernel(), phi[1].clone()];
    assert!(with(ends(&a, &b, [1, 1]), &near, &start).is_err());
    assert!(certify_corresponded_continuity(
        &exact,
        &CorrespondedTrimMatch {
            edge: ends(&a, &b, [1, 1])[0],
            correspondence: &near[0],
        }
    )
    .is_err());

    // Wrong traversal, wrong side, folded chart and bad order.
    let edit = |f: &dyn Fn(&mut TrimEdgeMatch<'_>)| {
        let mut e = ends(&a, &b, [1, 1]);
        f(&mut e[0]);
        with(e, &phi, &start).unwrap_err()
    };
    assert!(matches!(
        edit(&|e| e.reverse = false),
        CertifiedTrimError::Match(TrimMatchError::BoundaryGap { .. })
    ));
    assert_eq!(
        edit(&|e| e.uv_offset = [0., 0.2]),
        CertifiedTrimError::Match(TrimMatchError::Unsupported(TrimStripIssue::TransverseSide))
    );
    edit(&|e| e.map.scale = -2.);
    assert_eq!(
        edit(&|e| e.order = 3),
        CertifiedTrimError::Match(TrimMatchError::Network(NetworkError::InvalidInput))
    );
}

#[test]
fn correspondences_that_are_not_proved_monotone_are_refused() {
    let new = |y: &[f64], w: &[f64]| TrimCorrespondence::new(y.to_vec(), w.to_vec());
    assert!(new(&[0., 0.3, 1.], &[1., 2., 1.]).is_ok());
    for (y, w) in [
        (&[0., 0.7, 0.6, 1.][..], &[1.; 4][..]),
        (&[0., 0., 1.], &[1.; 3]),
        (&[0., 1.2, 1.], &[1.; 3]),
        (&[1e-12, 0.5, 1.], &[1.; 3]),
        (&[0., 0.5, 0.9999999], &[1.; 3]),
        (&[1., 0.], &[1.; 2]),
        (&[0., f64::NAN, 1.], &[1.; 3]),
        (&[0., 0.5, 1.], &[1., -1., 1.]),
        (&[0., 0.5, 1.], &[1., 1e-9, 1.]),
        (&[0., 0.5, 1.], &[1.; 2]),
        (&[0.], &[1.]),
        (&[0., 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 1.], &[1.; 8]),
    ] {
        assert!(new(y, w).is_err(), "{y:?} {w:?}");
    }
    let c = new(&[0., 0.3, 1.], &[1., 2., 1.]).unwrap();
    assert_eq!([c.evaluate(0.).unwrap(), c.evaluate(1.).unwrap()], [0., 1.]);
    // (0.3 * 2 * 2/4 + 1/4) / (1/4 + 2 * 2/4 + 1/4)
    assert!((c.evaluate(0.5).unwrap() - 0.55 / 1.5).abs() < 1e-15);
    assert!(c.evaluate(1.1).is_err() && c.evaluate(f64::NAN).is_err());
}

#[test]
fn degree_twelve_composition_is_provable_and_within_the_solve_budget() {
    // Quadratic map on a quadratic trim of a (2,1) support: degree 12 by 5.
    // Refused through b492a575 by the normal guard's per-cell pair budget.
    // The budget is unchanged; the guard now has a smaller exact net.
    let maps = [bent(0.4), bent(-0.3)];
    let exact = surface(&exact_rows(CURVED, maps), along(CURVED, maps));
    let (a, b) = (lower(CURVED), upper(CURVED));
    let phi = maps.map(|m| m.kernel());
    let e = ends(&a, &b, [2, 1]);
    let m = [0, 1].map(|i| CorrespondedTrimMatch {
        edge: e[i],
        correspondence: &phi[i],
    });
    for k in 0..2 {
        let bound = certify_corresponded_continuity(&exact, &m[k]).unwrap();
        assert_edge(&bound, audit(&exact, CURVED, k == 1, maps[k]), 2 - k);
    }
    let r = match_certified_corresponded_trims(&exact, &m, UP).unwrap();
    assert!(r.proved.iter().all(|b| b.within_gates()));
}

/// Exact binary64 dump for `tools/curved_trim_transition_reference.py`.
/// Runs always; prints only when a path is supplied.
#[test]
fn dump_for_the_independent_rational_check() {
    let Ok(path) = std::env::var("WITNESS_CURVED_TRIM_DUMP") else {
        return;
    };
    let bits = |x: &[f64]| -> String {
        let v: Vec<_> = x
            .iter()
            .map(|x| format!("\"{:016x}\"", x.to_bits()))
            .collect();
        format!("[{}]", v.join(","))
    };
    let patch = |s: &Surface| {
        format!(
            "{{\"pu\":{},\"pv\":{},\"ku\":{},\"kv\":{},\"poles\":{},\"weights\":{}}}",
            s.axes().0.degree(),
            s.axes().1.degree(),
            bits(s.axes().0.knots()),
            bits(s.axes().1.knots()),
            bits(&s.poles().concat()),
            bits(s.weights())
        )
    };
    let mut cases = vec![];
    for (name, cuts, maps, orders) in [
        ("curved affine G2/G1", CURVED, [affine(); 2], [2, 1]),
        (
            "curved projective G2/G1",
            CURVED,
            [projective(1.7), projective(0.7)],
            [2, 1],
        ),
        (
            "curved projective G1/G1",
            CURVED,
            [projective(1.7), projective(0.7)],
            [1, 1],
        ),
        (
            "oblique quadratic G2/G1",
            OBLIQUE,
            [bent(0.4), bent(-0.3)],
            [2, 1],
        ),
    ] {
        let (a, b) = (lower(cuts), upper(cuts));
        let phi = maps.map(|m| m.kernel());
        let e = ends(&a, &b, orders);
        let m = [0, 1].map(|i| CorrespondedTrimMatch {
            edge: e[i],
            correspondence: &phi[i],
        });
        let r = match_certified_corresponded_trims(&candidate(cuts, maps, 0.5), &m, UP).unwrap();
        let edges: Vec<_> = (0..2)
            .map(|i| {
                let arc = &e[i].neighbor.loops()[0][e[i].arc];
                let p = &r.proved[i];
                format!(
                    "{{\"end\":{i},\"order\":{},\"reverse\":{},\"support\":{},\"arc_poles\":{},\"arc_weights\":{},\"phi\":{},\"phi_weights\":{},\"proved\":[{:e},{:e},{:e}]}}",
                    orders[i],
                    e[i].reverse,
                    patch(e[i].neighbor.surface()),
                    bits(&arc.poles().concat()),
                    bits(arc.weights()),
                    bits(phi[i].ordinates()),
                    bits(phi[i].weights()),
                    p.position_mm,
                    p.normal_angle_deg.unwrap_or(0.),
                    p.shape_operator_gap.unwrap_or(0.)
                )
            })
            .collect();
        cases.push(format!(
            "{{\"name\":\"{name}\",\"surface\":{},\"edges\":[{}]}}",
            patch(&r.boundary.patch.surface),
            edges.join(",")
        ));
    }
    std::fs::write(path, format!("[{}]", cases.join(",\n"))).unwrap();
}

/// Ordinates [0, y, 1], weights [1, 2, 1]: a rational quadratic that is
/// neither polynomial nor projective.
fn weighted(y: f64) -> Map {
    Map {
        n: p(&[0., 4. * y, 1. - 4. * y]),
        d: p(&[1., 2., -2.]),
        degree: 2,
    }
}
/// The transition of `exact_rows` for straight pcurves, homogenized with d
/// instead of d^2, so that no redundant common factor remains.
fn oblique_rows(maps: [Map; 2]) -> [[P; 4]; 6] {
    let end = |m: Map, r: f64, c: Cut, base: f64| {
        let pull = |q: [f64; 3]| add(scale(m.d, q[0]), scale(m.n, q[2] - q[0]));
        let [s, z, w] = circle(pull(c.u), m.d);
        let y = add(scale(m.d, base), scale(pull(c.v), 100.));
        let weight = mul(w, m.d);
        (
            [
                scale(mul(s, m.d), r),
                mul(y, w),
                scale(mul(z, m.d), r),
                weight,
            ],
            scale(weight, SPEED / 5.),
        )
    };
    let shift = |h: [P; 4], d: P| [h[0], add(h[1], d), h[2], h[3]];
    let (a, da) = end(maps[0], 50., OBLIQUE[0], 0.);
    let (b, db) = end(maps[1], 60., OBLIQUE[1], BASE_B);
    let (a2, b1) = (shift(a, scale(da, 2.)), shift(b, scale(db, -1.)));
    let free = std::array::from_fn(|k| scale(add(a2[k], b1[k]), 0.5));
    [a, shift(a, da), a2, free, b1, b]
}
fn bent_interior(s: &Surface, amount: f64) -> Surface {
    let d = s.axes().0.degree();
    let mut q = s.poles().to_vec();
    for j in 1..5 {
        for i in 1..d {
            q[j * (d + 1) + i][2] += amount * (1. + i as f64 / d as f64);
        }
    }
    rebuilt(s, q)
}
fn along_domain(s: &Surface, [lo, hi]: [f64; 2]) -> Surface {
    let [a, b] = s.axes().0.domain();
    let k = s.axes().0.knots();
    let k = k.iter().map(|k| lo + (hi - lo) * ((k - a) / (b - a)));
    Surface::new(
        Axis::new(s.axes().0.degree(), k.collect()).unwrap(),
        s.axes().1.clone(),
        s.poles().to_vec(),
        s.weights().to_vec(),
    )
    .unwrap()
}

#[test]
fn weighted_quadratic_maps_on_rational_cylinders() {
    let maps = [weighted(0.375), weighted(0.5)];
    let phi = maps.map(|m| m.kernel());
    assert_eq!(phi[0].ordinates(), [0., 0.375, 1.]);
    assert_eq!(phi[0].weights(), [1., 2., 1.]);
    let mut cases = vec![];

    // Oblique trims: degree 6 along the edge, solved from a bent interior.
    let (a, b) = (lower(OBLIQUE), upper(OBLIQUE));
    let exact = surface(&oblique_rows(maps), 6);
    let start = bent_interior(&exact, 0.5);
    assert!(audit(&start, OBLIQUE, false, maps[0])[2] > 0.01);
    for orders in [[1, 1], [2, 1]] {
        let e = ends(&a, &b, orders);
        let m = [0, 1].map(|i| CorrespondedTrimMatch {
            edge: e[i],
            correspondence: &phi[i],
        });
        let r = match_certified_corresponded_trims(&start, &m, UP).unwrap();
        let out = &r.boundary.patch.surface;
        for k in 0..2 {
            let x = audit(out, OBLIQUE, k == 1, maps[k]);
            println!(
                "weighted oblique {orders:?} edge {k}: actual={x:?} proved={:?}",
                r.proved[k]
            );
            assert_edge(&r.proved[k], x, orders[k]);
        }
        cases.push(trim_dump::case(
            &format!("weighted oblique cylinder G{}/G{}", orders[0], orders[1]),
            out,
            &m,
            &r.proved,
        ));
        // Swapped maps are another correspondence.
        let swapped = [0, 1].map(|i| CorrespondedTrimMatch {
            edge: e[i],
            correspondence: &phi[1 - i],
        });
        assert!(matches!(
            match_certified_corresponded_trims(&start, &swapped, UP),
            Err(CertifiedTrimError::Match(TrimMatchError::BoundaryGap { gap_mm, .. })) if gap_mm > 1.
        ));
    }
    // Incompatible G2 at the upper end stays refused under this map.
    let e = ends(&a, &b, [2, 2]);
    let top = CorrespondedTrimMatch {
        edge: e[1],
        correspondence: &phi[1],
    };
    assert!(matches!(
        certify_corresponded_continuity(&exact, &top),
        Err(CertifiedTrimError::ContinuityNotProved { order: 2, bound, .. })
            if bound.shape_operator_gap.unwrap() > 0.01
    ));

    // Curved trims compose to degree 12.
    let (a, b) = (lower(CURVED), upper(CURVED));
    let exact = surface(&exact_rows(CURVED, maps), along(CURVED, maps));
    let e = ends(&a, &b, [2, 1]);
    let m = [0, 1].map(|i| CorrespondedTrimMatch {
        edge: e[i],
        correspondence: &phi[i],
    });
    let proved = [0, 1].map(|k| {
        let bound = certify_corresponded_continuity(&exact, &m[k]).unwrap();
        let x = audit(&exact, CURVED, k == 1, maps[k]);
        println!("weighted curved edge {k}: actual={x:?} proved={bound:?}");
        // This degree 12 fixture comes from a power basis and is itself
        // accurate to about 2e-11 mm only.
        assert!(bound.within_gates() && x[0].max(x[1]) < 1e-10 && x[2] < 1e-10);
        assert!(bound.position_mm + 1e-12 > x[1] && (k == 1 || x[3] < 1e-10));
        bound
    });
    cases.push(trim_dump::case(
        "weighted curved cylinder, proof only",
        &exact,
        &m,
        &proved,
    ));
    assert!(match_certified_corresponded_trims(&exact, &m, UP).is_ok());
    trim_dump::write("cylinder.json", &cases);
}

#[test]
fn partial_curved_arcs_with_offset_charts_and_both_traversals() {
    // Dyadic original arcs on [4, 12]; [6, 10] is their middle half, whose
    // Bezier ordinates follow from the polar form without rounding.
    let polar = |c: [f64; 3], a: f64, b: f64| {
        (1. - a) * (1. - b) * c[0] + (a * (1. - b) + b * (1. - a)) * c[1] + a * b * c[2]
    };
    let middle = |c: [f64; 3]| {
        [
            polar(c, 0.25, 0.25),
            polar(c, 0.25, 0.75),
            polar(c, 0.75, 0.75),
        ]
    };
    let whole = [
        Cut {
            u: [0.125, 0.5, 0.875],
            v: [0.5, 0.25, 0.5],
            degree: 2,
        },
        Cut {
            u: [0.125, 0.5, 0.875],
            v: [0.25, 0.5, 0.375],
            degree: 2,
        },
    ];
    let part = whole.map(|c| Cut {
        u: middle(c.u),
        v: middle(c.v),
        degree: 2,
    });
    // The same faces with their trim arcs restated on [4, 12].
    let restate = |face: FreeTrimRegion, arc: usize| {
        let mut ring = face.loops()[0].clone();
        let axis = Axis::new(2, vec![4., 4., 4., 12., 12., 12.]).unwrap();
        ring[arc] = UvCurve::new(axis, ring[arc].poles().to_vec(), vec![1.; 3]).unwrap();
        FreeTrimRegion::new(face.surface().clone(), ring, vec![]).unwrap()
    };
    let (a, b) = (restate(lower(whole), 2), restate(upper(whole), 0));
    let maps = [projective(1.5), projective(0.75)];
    let phi = maps.map(|m| m.kernel());
    let exact = surface(&exact_rows(part, maps), 6);
    let start = along_domain(&bent_interior(&exact, 0.5), [16., 24.]);
    let mut e = ends(&a, &b, [2, 1]);
    e[0].span = [6., 10.];
    e[1].span = [6., 10.];
    let m = [0, 1].map(|i| CorrespondedTrimMatch {
        edge: e[i],
        correspondence: &phi[i],
    });
    let r = match_certified_corresponded_trims(&start, &m, UP).unwrap();
    let out = &r.boundary.patch.surface;
    assert_eq!(out.axes().0.domain(), [16., 24.]);
    let unit = along_domain(out, [0., 1.]);
    for k in 0..2 {
        let x = audit(&unit, part, k == 1, maps[k]);
        println!(
            "partial curved edge {k}: actual={x:?} proved={:?}",
            r.proved[k]
        );
        assert_edge(&r.proved[k], x, 2 - k);
        // The stored original arc itself, at t = 10 - 4 phi or 6 + 4 phi.
        let arc = &e[k].neighbor.loops()[0][e[k].arc];
        for i in 0..=100 {
            let f = i as f64 / 100.;
            let y = maps[k].at(f);
            let uv = arc
                .jet(if k == 0 { 10. - 4. * y } else { 6. + 4. * y })
                .unwrap()[0];
            let q = e[k].neighbor.surface().jet(uv[0], uv[1]).unwrap()[0][0];
            let p = out.jet(16. + 8. * f, k as f64).unwrap()[0][0];
            assert!(p.iter().zip(q).all(|(x, y)| (x - y).abs() < 1e-11));
        }
        // The complete arc is not the selected half.
        let mut other = m[k];
        other.edge.span = [4., 12.];
        assert!(certify_corresponded_continuity(out, &other).is_err());
        other.edge.span = [6., 10.];
        other.edge.reverse = !other.edge.reverse;
        assert!(certify_corresponded_continuity(out, &other).is_err());
    }
    trim_dump::write(
        "partial.json",
        &[trim_dump::case(
            "partial curved cylinder G2/G1",
            out,
            &m,
            &r.proved,
        )],
    );
}

#[test]
fn degree_twelve_maps_on_curved_trims_solve_within_the_unchanged_budget() {
    // Red on b492a575: every one of these was refused by the pair budget.
    let (a, b) = (lower(CURVED), upper(CURVED));
    let mut cases = vec![];
    for (name, maps) in [
        ("polynomial quadratic", [bent(0.4), bent(-0.3)]),
        ("weighted quadratic", [weighted(0.375), weighted(0.5)]),
        ("mixed", [weighted(0.375), affine()]),
    ] {
        assert_eq!(along(CURVED, maps), 12);
        let phi = maps.map(|m| m.kernel());
        let start = candidate(CURVED, maps, 0.5);
        for (map, top) in maps.into_iter().zip([false, true]) {
            assert!(audit(&start, CURVED, top, map)[2] > 0.01);
        }
        for orders in [[1, 1], [2, 1], [0, 1]] {
            let e = ends(&a, &b, orders);
            let m = [0, 1].map(|i| CorrespondedTrimMatch {
                edge: e[i],
                correspondence: &phi[i],
            });
            let r = match_certified_corresponded_trims(&start, &m, UP)
                .unwrap_or_else(|e| panic!("{name} {orders:?}: {e:?}"));
            let out = &r.boundary.patch.surface;
            assert_eq!([out.axes().0.degree(), out.axes().1.degree()], [12, 5]);
            for k in 0..2 {
                let x = audit(out, CURVED, k == 1, maps[k]);
                println!(
                    "degree 12 {name} {orders:?} edge {k}: actual={x:?} proved={:?}",
                    r.proved[k]
                );
                assert!(r.proved[k].within_gates() && x[0].max(x[1]) < 1e-10);
                assert!(r.proved[k].position_mm + 1e-12 > x[1]);
                assert!(orders[k] == 0 || x[2] < 1e-10);
                assert!(orders[k] < 2 || x[3] < 1e-10);
            }
            cases.push(trim_dump::case(
                &format!("solved degree 12 {name} G{}/G{}", orders[0], orders[1]),
                out,
                &m,
                &r.proved,
            ));
        }
        // More room does not mean weaker acceptance.
        let e = ends(&a, &b, [2, 2]);
        let m = [0, 1].map(|i| CorrespondedTrimMatch {
            edge: e[i],
            correspondence: &phi[i],
        });
        assert!(match_certified_corresponded_trims(&start, &m, UP).is_err());
        let e = ends(&a, &b, [1, 1]);
        let swapped = [0, 1].map(|i| CorrespondedTrimMatch {
            edge: e[i],
            correspondence: &phi[1 - i],
        });
        assert!(match_certified_corresponded_trims(&start, &swapped, UP).is_err());
        // A folded candidate keeps its boundaries but not its normal.
        assert!(match_certified_corresponded_trims(&folded(&start), &m, UP).is_err());
    }
    trim_dump::write("degree12.json", &cases);
}
/// Row 3 pushed far past the end row.
fn folded(s: &Surface) -> Surface {
    let nu = s.axes().0.pole_count();
    let mut q = s.poles().to_vec();
    for p in &mut q[3 * nu + 1..4 * nu - 1] {
        p[1] += 400.;
    }
    rebuilt(s, q)
}

#[test]
fn degree_twelve_by_six_still_exceeds_the_budget() {
    let maps = [weighted(0.375), weighted(0.5)];
    let (a, b) = (lower(CURVED), upper(CURVED));
    let phi = maps.map(|m| m.kernel());
    let e = ends(&a, &b, [1, 1]);
    let m = [0, 1].map(|i| CorrespondedTrimMatch {
        edge: e[i],
        correspondence: &phi[i],
    });
    let high = witness_x::refine::elevate_degree(&candidate(CURVED, maps, 0.5), Direction::V);
    assert_eq!(
        match_certified_corresponded_trims(&high.unwrap(), &m, UP).unwrap_err(),
        CertifiedTrimError::Match(TrimMatchError::Network(NetworkError::Geometry(
            witness_x::Error::InvalidInput
        )))
    );
}

// ---- several original segments per edge, one map per segment ----

/// Both ends on one fraction interval. Maps are functions of the GLOBAL
/// edge fraction, so smooth joins are visible in their coefficients.
#[derive(Clone, Copy)]
struct Piece {
    cuts: [Cut; 2],
    maps: [Map; 2],
}
fn poly(c: &[f64]) -> Map {
    Map {
        n: p(c),
        d: p(&[1.]),
        degree: c.len() - 1,
    }
}
/// Taylor coefficients at `g` to power coefficients.
fn about(g: f64, c: &[f64]) -> P {
    let mut out = [0.; N];
    let mut power = p(&[1.]);
    for x in c {
        out = add(out, scale(power, *x));
        power = mul(power, p(&[-g, 1.]));
    }
    out
}
/// Quadratic spline map, C1 but not C2 at 1/2, through y(1/2) = 0.4.
fn c1_quadratic() -> [Map; 2] {
    let right = about(0.5, &[0.4, 0.9, 0.6]);
    [
        poly(&[0., 0.7, 0.2]),
        Map {
            n: right,
            d: p(&[1.]),
            degree: 2,
        },
    ]
}
/// Cubic spline map, C2 but not C3 at 1/2, through y(1/2) = 0.45.
fn c2_cubic() -> [Map; 2] {
    let right = about(0.5, &[0.45, 1.05, 0.4, -0.6]);
    [
        poly(&[0., 0.8, 0.1, 0.2]),
        Map {
            n: right,
            d: p(&[1.]),
            degree: 3,
        },
    ]
}
/// Rational quadratic spline map. Numerator and denominator are both C1
/// only, with different weights on the two sides of 1/2.
fn c1_rational() -> [Map; 2] {
    [
        Map {
            n: p(&[0., 0.6, 0.3]),
            d: p(&[1., 0., 0.5]),
            degree: 2,
        },
        Map {
            n: about(0.5, &[0.375, 0.9, 1.4]),
            d: about(0.5, &[1.125, 0.5, -0.8]),
            degree: 2,
        },
    ]
}
/// Polar form of a power-basis polynomial of degree d.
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
/// Exact spline transition with knots of multiplicity d - smooth at the
/// breaks, without any kernel knot operation.
fn spline(pieces: &[Piece], breaks: &[f64], d: usize, smooth: usize) -> Surface {
    let mut knots = vec![0.; d + 1];
    for g in breaks {
        knots.extend(vec![*g; d - smooth]);
    }
    knots.extend(vec![1.; d + 1]);
    let rows: Vec<_> = pieces.iter().map(|x| exact_rows(x.cuts, x.maps)).collect();
    let n = knots.len() - d - 1;
    let (mut poles, mut weights) = (vec![], vec![]);
    for (j, _) in rows[0].iter().enumerate() {
        for i in 0..n {
            let args = &knots[i + 1..=i + d];
            let last = args[d - 1];
            let k = breaks.iter().filter(|g| **g < last).count();
            let h: [f64; 4] = std::array::from_fn(|c| blossom(rows[k][j][c], d, args));
            poles.push([h[0] / h[3], h[1] / h[3], h[2] / h[3]]);
            weights.push(h[3]);
        }
    }
    let max = weights.iter().copied().fold(0., f64::max);
    let weights = weights.iter().map(|w| w / max).collect();
    Surface::new(Axis::new(d, knots).unwrap(), bezier(5), poles, weights).unwrap()
}
fn bent_spline(s: &Surface, amount: f64) -> Surface {
    let nu = s.axes().0.pole_count();
    let mut q = s.poles().to_vec();
    for j in 1..5 {
        for i in 1..nu - 1 {
            q[j * nu + i][2] += amount * (1. + i as f64 / nu as f64);
        }
    }
    rebuilt(s, q)
}
/// The map restricted to [a, b], renormalized to a kernel correspondence.
fn local(m: Map, [a, b]: [f64; 2]) -> TrimCorrespondence {
    let k = m.degree;
    let [za, zb] = [m.at(a), m.at(b)];
    let at = |c: P, i: usize| {
        let args: Vec<f64> = (0..k).map(|j| if j < i { b } else { a }).collect();
        blossom(c, k, &args)
    };
    let w: Vec<f64> = (0..=k).map(|i| at(m.d, i) / at(m.d, 0)).collect();
    let y = (0..=k)
        .map(|i| match i {
            0 => 0.,
            i if i == k => 1.,
            _ => (at(m.n, i) / at(m.d, i) - za) / (zb - za),
        })
        .collect();
    TrimCorrespondence::new(y, w).unwrap()
}
/// Replace one ring arc by its exact halves at native parameter t.
fn split_arc(face: &FreeTrimRegion, arc: usize, t: f64) -> FreeTrimRegion {
    let mut ring = face.loops()[0].clone();
    let (l, r) = ring[arc].split_bezier(t).unwrap();
    ring.splice(arc..=arc, [l, r]);
    FreeTrimRegion::new(face.surface().clone(), ring, vec![]).unwrap()
}
fn segment(face: &FreeTrimRegion, arc: usize, order: usize) -> TrimSideSegment<'_> {
    TrimSideSegment {
        neighbor: face,
        ring: 0,
        arc,
        span: face.loops()[0][arc].axis().domain(),
        order,
    }
}
fn side_of<'a>(top: bool, s: &'a [CorrespondedSegment<'a>]) -> CorrespondedSideMatch<'a> {
    let mut m = if top {
        CorrespondedSideMatch::new(Edge::VMax, s, false, [0., 0.2])
    } else {
        CorrespondedSideMatch::new(Edge::VMin, s, true, [0., -0.2])
    };
    m.map.scale = SPEED / 20.;
    m
}
/// Two faces whose trims are each split where the edge fraction is 1/2.
struct Split {
    faces: [FreeTrimRegion; 2],
    phi: [[TrimCorrespondence; 2]; 2],
    pieces: [Piece; 2],
}
const HALVES: [[f64; 2]; 2] = [[0., 0.5], [0.5, 1.]];
impl Split {
    fn new(cuts: [Cut; 2], maps: [[Map; 2]; 2]) -> Self {
        let z = maps.map(|m| m[0].at(0.5));
        Self {
            // The lower arc runs backwards, so its parameter is 1 - z.
            faces: [
                split_arc(&lower(cuts), 2, 1. - z[0]),
                split_arc(&upper(cuts), 0, z[1]),
            ],
            phi: maps.map(|m| [0, 1].map(|i| local(m[i], HALVES[i]))),
            pieces: [0, 1].map(|i| Piece {
                cuts,
                maps: [maps[0][i], maps[1][i]],
            }),
        }
    }
    fn segments(&self, end: usize, order: usize) -> [CorrespondedSegment<'_>; 2] {
        // In edge direction: ring arcs 3 then 2 below, 0 then 1 above.
        let arcs = if end == 0 { [3, 2] } else { [0, 1] };
        [0, 1].map(|i| CorrespondedSegment {
            segment: segment(&self.faces[end], arcs[i], order),
            side_interval: HALVES[i],
            correspondence: &self.phi[end][i],
        })
    }
    fn solve(
        &self,
        start: &Surface,
        orders: [usize; 2],
    ) -> Result<CertifiedSidesBoundary, CorrespondedSideError> {
        let (a, b) = (self.segments(0, orders[0]), self.segments(1, orders[1]));
        match_certified_corresponded_sides(start, &[side_of(false, &a), side_of(true, &b)], UP)
    }
}

#[test]
fn earlier_routes_cannot_express_two_segments_with_different_maps() {
    let s = Split::new(CURVED, [c1_quadratic(), c1_quadratic()]);
    let start = bent_spline(&spline(&s.pieces, &[0.5], 12, 1), 0.5);
    // Two genuinely different local maps on either side of the junction.
    assert_ne!(s.phi[0][0], s.phi[0][1]);
    // The uniform segmented route recombines the arcs into one parent with
    // projective gauges, which is another correspondence.
    let e = ends(&s.faces[0], &s.faces[1], [1, 1]);
    let raw = [3, 2].map(|arc| segment(&s.faces[0], arc, 1));
    let mut m = SegmentedTrimMatch::new(Edge::VMin, &raw, true, [0., -0.2]);
    m.map = e[0].map;
    let r = match_segmented_neighbors(&start, &[], &[], &[m], UP);
    println!("uniform segmented route: {:?}", r.as_ref().err());
    assert!(r.is_err());
    // The single-arc correspondence stretches one arc over the edge.
    for (arc, phi) in [(3, &s.phi[0][0]), (2, &s.phi[0][1])] {
        let mut edge = e[0];
        edge.arc = arc;
        edge.span = s.faces[0].loops()[0][arc].axis().domain();
        let m = CorrespondedTrimMatch {
            edge,
            correspondence: phi,
        };
        assert!(matches!(
            match_certified_corresponded_trims(&start, &[m], UP),
            Err(CertifiedTrimError::Match(TrimMatchError::BoundaryGap { gap_mm, .. })) if gap_mm > 1.
        ));
    }
}

#[test]
fn split_curved_sides_with_different_maps_are_solved_and_proved_per_segment() {
    let global = |m: Map| [m, m];
    let mut cases = vec![];
    for (name, cuts, maps, d, smooth, orders) in [
        (
            "C1 quadratic maps",
            CURVED,
            [c1_quadratic(), c1_quadratic()],
            12,
            1,
            vec![[1, 1], [0, 1]],
        ),
        (
            "C1 rational maps",
            CURVED,
            [c1_rational(), c1_quadratic()],
            12,
            1,
            vec![[1, 1]],
        ),
        (
            "weighted restrictions",
            CURVED,
            [global(weighted(0.375)), global(weighted(0.5))],
            12,
            2,
            vec![[2, 1], [1, 1]],
        ),
        (
            "C2 cubic maps",
            OBLIQUE,
            [c2_cubic(), c2_cubic()],
            9,
            2,
            vec![[2, 1], [1, 0]],
        ),
        (
            "C2 cubic and affine",
            OBLIQUE,
            [c2_cubic(), global(affine())],
            9,
            2,
            vec![[2, 1]],
        ),
    ] {
        let s = Split::new(cuts, maps);
        let before = s.faces.clone();
        let exact = spline(&s.pieces, &[0.5], d, smooth);
        let start = bent_spline(&exact, 0.5);
        for order in orders {
            let r = s
                .solve(&start, order)
                .unwrap_or_else(|e| panic!("{name} {order:?}: {e:?}"));
            let out = &r.boundary.patch.surface;
            for end in 0..2 {
                assert_eq!(r.sides[end].solved_order, order[end]);
                assert_eq!(r.sides[end].proved.len(), 2);
                for k in 0..2 {
                    let b = &r.sides[end].proved[k];
                    let x = audit_on(out, cuts, end == 1, maps[end][k], HALVES[k]);
                    println!("{name} {order:?} end {end} segment {k}: actual={x:?} proved={b:?}");
                    assert!(b.within_gates() && x[0].max(x[1]) < 1e-10);
                    assert!(b.position_mm + 1e-12 > x[1]);
                    assert!(order[end] == 0 || x[2] < 1e-9);
                    assert!(order[end] < 2 || x[3] < 1e-9);
                    // Not vacuous: the input was wrong on this segment.
                    let y = audit_on(&start, cuts, end == 1, maps[end][k], HALVES[k]);
                    assert!(y[2] > 0.01);
                }
            }
            assert_eq!(s.faces, before);
            assert!(r.boundary.max_protected_edge_gap_mm < 1e-10);
            let (a, b) = (s.segments(0, order[0]), s.segments(1, order[1]));
            cases.push(trim_dump::sides(
                &format!("{name} G{}/G{}", order[0], order[1]),
                out,
                &[side_of(false, &a), side_of(true, &b)],
                &r.sides,
            ));
        }
        // G2 above is incompatible on every segment, whatever the maps.
        assert!(s.solve(&start, [1, 2]).is_err());
    }
    trim_dump::write_sides("segments.json", &cases);
}

#[test]
fn junction_smoothness_is_proved_or_refused_by_order() {
    // C1 maps cannot carry a G2 side, even where the support could.
    let s = Split::new(CURVED, [c1_quadratic(), c1_quadratic()]);
    let start = bent_spline(&spline(&s.pieces, &[0.5], 12, 1), 0.5);
    assert_eq!(
        s.solve(&start, [2, 1]).unwrap_err(),
        CorrespondedSideError::JunctionContinuity {
            side: 0,
            joint: 0,
            required: 2,
            available: 1
        }
    );
    // A speed jump at the junction: fine for G0, refused for G1.
    let kink = [
        poly(&[0., 0.8]),
        Map {
            n: about(0.5, &[0.4, 1.2]),
            d: p(&[1.]),
            degree: 1,
        },
    ];
    let s = Split::new(CURVED, [kink, kink]);
    let start = bent_spline(&spline(&s.pieces, &[0.5], 6, 0), 0.5);
    let r = s.solve(&start, [0, 0]).unwrap();
    assert!(r
        .sides
        .iter()
        .flat_map(|s| &s.proved)
        .all(|b| b.within_gates()));
    assert_eq!(
        s.solve(&start, [1, 0]).unwrap_err(),
        CorrespondedSideError::JunctionContinuity {
            side: 0,
            joint: 0,
            required: 1,
            available: 0
        }
    );
    // The strip is smooth but the candidate itself is stored with a C0
    // junction: nothing proves its smoothness there, so no G1 is issued.
    let smooth = Split::new(CURVED, [[affine(); 2], [affine(); 2]]);
    let creased = bent_spline(&spline(&smooth.pieces, &[0.5], 6, 0), 0.5);
    assert!(matches!(
        smooth.solve(&creased, [1, 1]),
        Err(CorrespondedSideError::JunctionContinuity {
            required: 1,
            available: 0,
            ..
        })
    ));
    assert!(smooth.solve(&creased, [0, 0]).is_ok());
}

/// Lower trim made of a line and a tangent parabola: C1, curvature jump.
fn joined() -> [Cut; 2] {
    [
        Cut {
            u: [0.15, 0.325, 0.5],
            v: [0.45, 0.4, 0.35],
            degree: 1,
        },
        Cut {
            u: [0.5, 0.675, 0.85],
            v: [0.35, 0.3, 0.5],
            degree: 2,
        },
    ]
}

#[test]
fn different_original_curves_join_with_mixed_side_segmentation() {
    let halves = [
        poly(&[0., 2.]),
        Map {
            n: p(&[-1., 2.]),
            d: p(&[1.]),
            degree: 1,
        },
    ];
    let pieces = [0, 1].map(|i| Piece {
        cuts: [joined()[i], CURVED[1]],
        maps: [halves[i], affine()],
    });
    let (l, r) = (joined()[0], joined()[1]);
    let ring = vec![
        line([l.u[0], 0.], [r.u[2], 0.]),
        line([r.u[2], 0.], [r.u[2], r.v[2]]),
        curve(r).reversed_bezier().unwrap(),
        curve(l).reversed_bezier().unwrap(),
        line([l.u[0], l.v[0]], [l.u[0], 0.]),
    ];
    let a = FreeTrimRegion::new(cylinder(50., 0.), ring, vec![]).unwrap();
    let b = upper(CURVED);
    let one = affine().kernel();
    let start = bent_spline(&spline(&pieces, &[0.5], 6, 1), 0.5);
    let low = |order| {
        [0, 1].map(|i| CorrespondedSegment {
            segment: segment(&a, 3 - i, order),
            side_interval: HALVES[i],
            correspondence: &one,
        })
    };
    // One whole arc above, two different arcs below.
    let high = [CorrespondedSegment {
        segment: segment(&b, 0, 1),
        side_interval: [0., 1.],
        correspondence: &one,
    }];
    let s = low(1);
    let m = [side_of(false, &s), side_of(true, &high)];
    let r = match_certified_corresponded_sides(&start, &m, UP).unwrap();
    assert_eq!([r.sides[0].proved.len(), r.sides[1].proved.len()], [2, 1]);
    let out = &r.boundary.patch.surface;
    for i in 0..2 {
        let x = audit_on(out, pieces[i].cuts, false, halves[i], HALVES[i]);
        println!(
            "joined curve {i}: actual={x:?} proved={:?}",
            r.sides[0].proved[i]
        );
        assert_edge(&r.sides[0].proved[i], x, 1);
    }
    assert_edge(&r.sides[1].proved[0], audit(out, CURVED, true, affine()), 1);
    trim_dump::write_sides(
        "joined.json",
        &[trim_dump::sides(
            "line and parabola G1/G1",
            out,
            &m,
            &r.sides,
        )],
    );
    // The recombining route has no parent for two different curves.
    let raw = [3, 2].map(|arc| segment(&a, arc, 1));
    assert!(matches!(
        witness_x::boundary::certify_trim_side(&raw, true),
        Err(SegmentedSideIssue::CurvatureBreak { .. })
    ));
    // The edge curve is only C1 at the junction, so the side is not G2.
    let s = low(2);
    assert!(matches!(
        match_certified_corresponded_sides(&start, &[side_of(false, &s)], UP),
        Err(CorrespondedSideError::JunctionContinuity {
            required: 2,
            available: 1,
            ..
        })
    ));
}

#[test]
fn neighbor_knots_inside_and_exactly_at_a_junction() {
    let maps = [[weighted(0.375); 2], [weighted(0.5); 2]];
    let mut s = Split::new(CURVED, maps);
    let exact = spline(&s.pieces, &[0.5], 12, 2);
    // The junction's own U value, one ulp around it, and interior knots.
    for end in 0..2 {
        let arc = if end == 0 { 2 } else { 0 };
        let last = s.faces[end].loops()[0][arc].poles()[2][0];
        for k in [last, last.next_down(), last.next_up()] {
            let face = &s.faces[end];
            let refined = [0.31, k].into_iter().fold(face.surface().clone(), |x, k| {
                insert_knot(&x, Direction::U, k).unwrap()
            });
            let ring = face.loops()[0].clone();
            let other = FreeTrimRegion::new(refined, ring, vec![]).unwrap();
            let kept = std::mem::replace(&mut s.faces[end], other);
            let c = s.segments(end, 2 - end);
            let r = certify_corresponded_side(&exact, &side_of(end == 1, &c)).unwrap();
            assert!(r.proved.iter().all(|b| b.within_gates()), "{end} {k}");
            s.faces[end] = kept;
        }
    }
    // Interior neighbor knots in a solve: the strip has five cells.
    let low = lower_on(
        insert_knot(&cylinder(50., 0.), Direction::U, 0.37).unwrap(),
        OBLIQUE[0],
    );
    let maps = [c2_cubic(), c2_cubic()];
    let mut s = Split::new(OBLIQUE, maps);
    s.faces[0] = split_arc(&low, 2, 1. - maps[0][0].at(0.5));
    let start = bent_spline(&spline(&s.pieces, &[0.5], 9, 2), 0.5);
    let r = s.solve(&start, [2, 1]).unwrap();
    for k in 0..2 {
        let x = audit_on(
            &r.boundary.patch.surface,
            OBLIQUE,
            false,
            maps[0][k],
            HALVES[k],
        );
        assert!(r.sides[0].proved[k].within_gates() && x[1] < 1e-10 && x[3] < 1e-9);
    }
}

#[test]
fn different_break_fractions_on_opposite_sides() {
    // Lower side split at 1/2, upper at 3/8.
    let (q, g) = (c1_quadratic(), 0.375);
    let up = {
        let left = poly(&[0., 0.8, 0.3]);
        let (z, dz) = (left.at(g), 0.8 + 0.6 * g);
        let c = (1. - z - dz * (1. - g)) / ((1. - g) * (1. - g));
        [
            left,
            Map {
                n: about(g, &[z, dz, c]),
                d: p(&[1.]),
                degree: 2,
            },
        ]
    };
    let pieces = [(0, 0), (0, 1), (1, 1)].map(|(i, j)| Piece {
        cuts: OBLIQUE,
        maps: [q[i], up[j]],
    });
    let start = bent_spline(&spline(&pieces, &[g, 0.5], 6, 1), 0.5);
    let a = split_arc(&lower(OBLIQUE), 1 + 1, 1. - q[0].at(0.5));
    let b = split_arc(&upper(OBLIQUE), 0, up[0].at(g));
    let ub = [[0., g], [g, 1.]];
    let phi = [0, 1].map(|i| [local(q[i], HALVES[i]), local(up[i], ub[i])]);
    let low = [0, 1].map(|i| CorrespondedSegment {
        segment: segment(&a, 3 - i, 1),
        side_interval: HALVES[i],
        correspondence: &phi[i][0],
    });
    let high = [0, 1].map(|i| CorrespondedSegment {
        segment: segment(&b, i, 1),
        side_interval: ub[i],
        correspondence: &phi[i][1],
    });
    let m = [side_of(false, &low), side_of(true, &high)];
    let r = match_certified_corresponded_sides(&start, &m, UP).unwrap();
    let out = &r.boundary.patch.surface;
    for i in 0..2 {
        assert_edge(
            &r.sides[0].proved[i],
            audit_on(out, OBLIQUE, false, q[i], HALVES[i]),
            1,
        );
        assert_edge(
            &r.sides[1].proved[i],
            audit_on(out, OBLIQUE, true, up[i], ub[i]),
            1,
        );
    }
}

#[test]
fn incomplete_reordered_or_wrong_segment_inputs_are_typed_refusals() {
    let s = Split::new(CURVED, [c1_quadratic(), c1_quadratic()]);
    let exact = spline(&s.pieces, &[0.5], 12, 1);
    let good = s.segments(0, 1);
    let run = |c: &[CorrespondedSegment<'_>]| {
        let m = side_of(false, c);
        let proof = certify_corresponded_side(&exact, &m).unwrap_err();
        let solve = match_certified_corresponded_sides(&exact, &[m], UP).unwrap_err();
        (proof, solve)
    };
    assert!(certify_corresponded_side(&exact, &side_of(false, &good)).is_ok());
    let edit = |i: usize, f: &dyn Fn(&mut CorrespondedSegment<'_>)| {
        let mut c = good;
        f(&mut c[i]);
        run(&c)
    };
    // Coverage: gap, overlap, short, long, missing, not a number.
    for (i, interval, segment) in [
        (1, [0.5 + 1e-12, 1.], 1),
        (1, [0.4, 1.], 1),
        (1, [0.5, 1. - 1e-12], 1),
        (1, [0.5, 1.5], 1),
        (0, [1e-12, 0.5], 0),
        (0, [0., f64::NAN], 0),
        (0, [0.5, 0.], 0),
    ] {
        let expected = CorrespondedSideError::SideCoverage { side: 0, segment };
        assert_eq!(
            edit(i, &|c| c.side_interval = interval),
            (expected, expected)
        );
    }
    let expected = CorrespondedSideError::SideCoverage {
        side: 0,
        segment: 0,
    };
    assert_eq!(run(&good[..1]), (expected, expected));
    let count = CorrespondedSideError::Side {
        side: 0,
        issue: SegmentedSideIssue::SegmentCount,
    };
    assert_eq!(run(&[]), (count, count));

    // A break that is not the maps' own break moves the whole edge.
    let mut c = good;
    c[0].side_interval = [0., 0.5 + 1e-6];
    c[1].side_interval = [0.5 + 1e-6, 1.];
    let (proof, solve) = run(&c);
    assert!(matches!(
        solve,
        CorrespondedSideError::Match(TrimMatchError::BoundaryGap { gap_mm, .. }) if gap_mm > 1e-6
    ));
    assert!(matches!(
        proof,
        CorrespondedSideError::ContinuityNotProved { segment: 0, .. }
    ));
    // Swapped maps, swapped arcs, wrong direction and wrong side.
    let mut c = good;
    (c[0].correspondence, c[1].correspondence) = (good[1].correspondence, good[0].correspondence);
    assert!(matches!(
        run(&c).0,
        CorrespondedSideError::ContinuityNotProved { segment: 0, .. }
    ));
    let mut c = good;
    (c[0].segment, c[1].segment) = (good[1].segment, good[0].segment);
    assert!(matches!(
        run(&c).0,
        CorrespondedSideError::Side { issue: SegmentedSideIssue::SegmentGap { joint: 0, gap_mm }, .. }
            if gap_mm > 1.
    ));
    let mut m = side_of(false, &good);
    m.reverse = false;
    assert!(matches!(
        certify_corresponded_side(&exact, &m),
        Err(CorrespondedSideError::Side {
            issue: SegmentedSideIssue::SegmentGap { .. },
            ..
        })
    ));
    let mut m = side_of(false, &good);
    m.uv_offset = [0., 0.2];
    let side =
        CorrespondedSideError::Match(TrimMatchError::Unsupported(TrimStripIssue::TransverseSide));
    assert_eq!(certify_corresponded_side(&exact, &m).unwrap_err(), side);
    assert_eq!(
        match_certified_corresponded_sides(&exact, &[m], UP).unwrap_err(),
        side
    );
    let mut m = side_of(false, &good);
    m.map.scale = -2.;
    assert!(certify_corresponded_side(&exact, &m).is_err());

    // Same UV data on a support that differs in one far pole.
    let mut q = s.faces[0].surface().poles().to_vec();
    q[5][1] += 1e-9;
    let other = rebuilt(s.faces[0].surface(), q);
    let other = FreeTrimRegion::new(other, s.faces[0].loops()[0].clone(), vec![]).unwrap();
    let mut c = s.segments(0, 1);
    c[1].segment.neighbor = &other;
    let (proof, _) = run(&c);
    assert_eq!(
        proof,
        CorrespondedSideError::Side {
            side: 0,
            issue: SegmentedSideIssue::MismatchedSupport { segment: 1 }
        }
    );
    assert!(matches!(
        edit(0, &|c| c.segment.order = 3).0,
        CorrespondedSideError::Side {
            issue: SegmentedSideIssue::UnsupportedOrder { segment: 0 },
            ..
        }
    ));
    assert!(matches!(
        edit(1, &|c| c.segment.span = [-1., 2.]).0,
        CorrespondedSideError::Side {
            issue: SegmentedSideIssue::InvalidArcOrInterval { segment: 1 },
            ..
        }
    ));
    // Defect confined to the second segment: the report names it.
    let nu = exact.axes().0.pole_count();
    let mut q = exact.poles().to_vec();
    q[nu - 3][2] += 1e-6;
    let bad = rebuilt(&exact, q);
    assert!(matches!(
        certify_corresponded_side(&bad, &side_of(false, &good)),
        Err(CorrespondedSideError::ContinuityNotProved { segment: 1, bound, .. })
            if bound.position_mm > 1e-8
    ));
}

#[test]
fn three_partial_spans_without_candidate_knots_in_remote_charts() {
    // One smooth projective map, cut into three spans of one stored arc.
    // The candidate is a single polynomial span: breaks need no knots.
    let map = projective(1.5);
    let exact = surface(&exact_rows(CURVED, [map; 2]), 6);
    let start = bent_interior(&exact, 0.5);
    let (a, b) = (lower(CURVED), upper(CURVED));
    let breaks = [0., 0.25, 0.625, 1.];
    let phi: Vec<_> = breaks
        .windows(2)
        .map(|w| local(map, [w[0], w[1]]))
        .collect();
    assert!(phi[0] != phi[1] && phi[1] != phi[2]);
    let side = |face, arc, order, backwards: bool| -> Vec<CorrespondedSegment<'_>> {
        breaks
            .windows(2)
            .zip(&phi)
            .map(|(w, correspondence)| {
                let z = [w[0], w[1]].map(|f| map.at(f));
                let span = if backwards { [1. - z[1], 1. - z[0]] } else { z };
                CorrespondedSegment {
                    segment: TrimSideSegment {
                        neighbor: face,
                        ring: 0,
                        arc,
                        span,
                        order,
                    },
                    side_interval: [w[0], w[1]],
                    correspondence,
                }
            })
            .collect()
    };
    let (low, high) = (side(&a, 2, 2, true), side(&b, 0, 1, false));
    let m = [side_of(false, &low), side_of(true, &high)];
    let r = match_certified_corresponded_sides(&start, &m, UP).unwrap();
    let out = &r.boundary.patch.surface;
    let mut cases = vec![trim_dump::sides(
        "three partial spans G2/G1",
        out,
        &m,
        &r.sides,
    )];
    for (end, side) in r.sides.iter().enumerate() {
        assert_eq!(side.proved.len(), 3);
        for (k, w) in breaks.windows(2).enumerate() {
            let x = audit_on(out, CURVED, end == 1, map, [w[0], w[1]]);
            assert_edge(&side.proved[k], x, 2 - end);
        }
    }
    // The same solved surface in an offset and in a remote along chart.
    // 1/4 and 5/8 of [1e16, 1e16 + 16] are representable.
    for domain in [[16., 24.], [1e16, 1e16 + 16.]] {
        let moved = along_domain(out, domain);
        for m in &m {
            let r = certify_corresponded_side(&moved, m).unwrap();
            assert!(r.proved.iter().all(|b| b.within_gates()));
        }
        if domain[0] == 16. {
            cases.push(trim_dump::sides(
                "three partial spans, chart 16..24",
                &moved,
                &m,
                &r.sides,
            ));
        }
    }
    // In [1e16, 1e16 + 2] the first break rounds onto the start. The stored
    // fractions still cover the edge, but the collapsed native interval is
    // refused rather than skipped.
    let collapsed = along_domain(&exact, [1e16, 1e16 + 2.]);
    assert!(matches!(
        certify_corresponded_side(&collapsed, &m[0]),
        Err(CorrespondedSideError::ContinuityNotProved { segment: 0, bound, .. })
            if bound.position_mm.is_infinite()
    ));
    // Dropping the middle span and stretching its neighbors over the gap.
    let mut hole = low.clone();
    hole.remove(1);
    hole[1].side_interval = [0.25, 1.];
    assert!(matches!(
        certify_corresponded_side(out, &side_of(false, &hole)),
        Err(CorrespondedSideError::Side {
            issue: SegmentedSideIssue::SegmentGap { joint: 0, gap_mm },
            ..
        }) if gap_mm > 1.
    ));
    trim_dump::write_sides("spans.json", &cases);
}
