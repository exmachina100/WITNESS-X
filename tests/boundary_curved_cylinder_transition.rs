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
        certify_corresponded_continuity, certify_trimmed_continuity,
        match_certified_corresponded_trims, match_certified_trimmed_neighbors, CertifiedTrimError,
        CorrespondedTrimMatch, SegmentContinuityBound, TrimCorrespondence, TrimEdgeMatch,
        TrimMatchError, TrimStripIssue,
    },
    differential::analyze,
    network::{Edge, NetworkError},
    nurbs::{Axis, Surface},
    refine::{insert_knot, Direction},
    trim::{FreeTrimRegion, UvCurve},
};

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
    let (r, base) = if top { (60., BASE_B) } else { (50., 0.) };
    let Cut { u: uc, v, .. } = cuts[usize::from(top)];
    let at =
        |c: [f64; 3], f: f64| (1. - f) * (1. - f) * c[0] + 2. * f * (1. - f) * c[1] + f * f * c[2];
    let mut worst = [0_f64; 4];
    for i in 0..=1009 {
        let f = i as f64 / 1009.;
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
fn degree_twelve_composition_is_provable_but_beyond_the_solve_budget() {
    // Quadratic map on a quadratic trim of a (2,1) support: degree 12 by 5.
    // The existing normal guard's per-cell pair budget stops the solve. The
    // proof needs no such budget and closes on the exact transition.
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
    assert_eq!(
        match_certified_corresponded_trims(&exact, &m, UP).unwrap_err(),
        CertifiedTrimError::Match(TrimMatchError::Network(NetworkError::Geometry(
            witness_x::Error::InvalidInput
        )))
    );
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
