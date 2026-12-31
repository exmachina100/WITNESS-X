//! Nonzero seam shear, single original trim arcs.
//!
//! Construction, independent of the kernel's strip, solver and proof: one
//! closed-form graph z = q(x, y) carries both faces. The retained face is
//! its chart x = 10u, y = 10v trimmed along a pcurve C. The candidate is the
//! SAME graph in another chart, expanded here by plain polynomial algebra:
//!   (u, v)(f, r) = C(f + s(f) r) - k r d,   s(f) = s0 + (s1 - s0) f,
//! so its side edges are oblique and shear s, scale k are the true seam
//! map. Its interior control rows are then bent; all four boundaries stay.
use witness_x::{
    boundary::{
        certify_trimmed_continuity, match_certified_trimmed_neighbors, CertifiedTrimError,
        SegmentContinuityBound, TrimEdgeMatch, TrimMatchError, TrimStripIssue,
    },
    differential::analyze,
    network::Edge,
    nurbs::{Axis, Surface},
    refine::{elevate_degree, insert_knot, reparameterize, Direction, UvAffineMap},
    trim::{FreeTrimRegion, UvCurve},
};

fn bezier(p: usize) -> Axis {
    Axis::new(p, [vec![0.; p + 1], vec![1.; p + 1]].concat()).unwrap()
}
fn arc(p: &[[f64; 2]]) -> UvCurve {
    UvCurve::new(bezier(p.len() - 1), p.to_vec(), vec![1.; p.len()]).unwrap()
}
fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt()
}

// ---- plain bivariate power-basis algebra, a[i][j] f^i r^j ----
const N: usize = 9;
type Poly = [[f64; N]; N];
const ZERO: Poly = [[0.; N]; N];
fn mono(c: f64, i: usize, j: usize) -> Poly {
    let mut p = ZERO;
    p[i][j] = c;
    p
}
fn add(a: Poly, b: Poly) -> Poly {
    std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] + b[i][j]))
}
fn times(a: Poly, c: f64) -> Poly {
    a.map(|r| r.map(|x| c * x))
}
fn mul(a: Poly, b: Poly) -> Poly {
    let mut p = ZERO;
    for (i, j) in (0..N * N).map(|k| (k / N, k % N)) {
        for (k, l) in (0..N * N).map(|k| (k / N, k % N)) {
            let c = a[i][j] * b[k][l];
            if c != 0. {
                p[i + k][j + l] += c;
            }
        }
    }
    p
}
fn binomial(n: usize, k: usize) -> f64 {
    (0..k).fold(1., |r, i| r * (n - i) as f64 / (i + 1) as f64)
}
/// Exact power-to-Bernstein conversion of three coordinates.
fn surface(c: [Poly; 3], [p, q]: [usize; 2]) -> Surface {
    let mut poles = vec![];
    for j in 0..=q {
        for i in 0..=p {
            poles.push(std::array::from_fn(|k| {
                let mut s = 0.;
                for (a, row) in c[k].iter().enumerate().take(i + 1) {
                    for (b, x) in row.iter().enumerate().take(j + 1) {
                        s +=
                            x * binomial(i, a) * binomial(j, b) / (binomial(p, a) * binomial(q, b));
                    }
                }
                s
            }));
        }
    }
    let w = vec![1.; poles.len()];
    Surface::new(bezier(p), bezier(q), poles, w).unwrap()
}

/// z = 0.03x^2 + 0.02xy - 0.015y^2 + 0.1x: doubly curved, both signs.
fn graph(x: Poly, y: Poly) -> Poly {
    let t = |c, a, b| times(mul(a, b), c);
    add(
        add(t(0.03, x, x), t(0.02, x, y)),
        add(t(-0.015, y, y), times(x, 0.1)),
    )
}
/// Closed-form height, unit normal, mean and Gauss curvature.
fn truth(x: f64, y: f64) -> (f64, [f64; 3], f64, f64) {
    let z = 0.03 * x * x + 0.02 * x * y - 0.015 * y * y + 0.1 * x;
    let (p, q) = (0.06 * x + 0.02 * y + 0.1, 0.02 * x - 0.03 * y);
    let (r, s, t) = (0.06, 0.02, -0.03);
    let w = 1. + p * p + q * q;
    let l = w.sqrt();
    let h = ((1. + q * q) * r - 2. * p * q * s + (1. + p * p) * t) / (2. * w * l);
    (z, [-p / l, -q / l, 1. / l], h, (r * t - s * s) / (w * w))
}
fn face(c: &[[f64; 2]]) -> FreeTrimRegion {
    let (x, y) = (mono(10., 1, 0), mono(10., 0, 1));
    let support = surface([x, y, graph(x, y)], [2, 2]);
    let (a, b) = (c[0], c[c.len() - 1]);
    let ring = vec![
        arc(c),
        arc(&[b, [b[0], 0.95]]),
        arc(&[[b[0], 0.95], [a[0], 0.95]]),
        arc(&[[a[0], 0.95], a]),
    ];
    FreeTrimRegion::new(support, ring, vec![]).unwrap()
}
/// The same graph below C under shear `s`, reaching k*d at r = 1.
fn exact_patch(c: &[[f64; 2]], s: [f64; 2], k: f64, d: [f64; 2]) -> Surface {
    let shift = add(mono(s[0], 0, 1), mono(s[1] - s[0], 1, 1));
    let t = add(mono(1., 1, 0), shift);
    let n = c.len() - 1;
    let uv: [Poly; 2] = std::array::from_fn(|a| {
        // Power coefficients of the degree-n Bezier coordinate.
        let mut out = mono(-k * d[a], 0, 1);
        let mut power = mono(1., 0, 0);
        for i in 0..=n {
            let difference: f64 = (0..=i)
                .map(|j| (-1_f64).powi((i - j) as i32) * binomial(i, j) * c[j][a])
                .sum();
            out = add(out, times(power, binomial(n, i) * difference));
            power = mul(power, t);
        }
        out
    });
    let (x, y) = (times(uv[0], 10.), times(uv[1], 10.));
    surface([x, y, graph(x, y)], [2 * n, 2 * n])
}
fn elevated(mut s: Surface) -> Surface {
    for d in [Direction::U, Direction::V] {
        while [s.axes().0, s.axes().1][usize::from(d == Direction::V)].degree() < 5 {
            s = elevate_degree(&s, d).unwrap();
        }
    }
    s
}
/// Bend interior poles only. Every boundary pole stays bit for bit.
fn bent(s: &Surface, amount: f64) -> Surface {
    let (nu, nv) = (s.axes().0.pole_count(), s.axes().1.pole_count());
    let mut p = s.poles().to_vec();
    for j in 1..nv - 1 {
        for i in 1..nu - 1 {
            p[j * nu + i][2] += amount * (1. + (i as f64 - 2.) * 0.3) / j as f64;
        }
    }
    Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        p,
        s.weights().to_vec(),
    )
    .unwrap()
}
/// Dense closed-form audit of the seam: gap mm, normal sine, |dH|, |dK|.
fn audit(s: &Surface, c: &[[f64; 2]], reverse: bool) -> [f64; 4] {
    let curve = arc(c);
    let [lo, hi] = s.axes().0.domain();
    let mut worst = [0_f64; 4];
    for i in 0..=1009 {
        let f = i as f64 / 1009.;
        let uv = curve.jet(if reverse { 1. - f } else { f }).unwrap()[0];
        let (x, y) = (10. * uv[0], 10. * uv[1]);
        let (z, n, h, k) = truth(x, y);
        let j = s.jet(lo + (hi - lo) * f, 0.).unwrap();
        let g = analyze(&j).unwrap();
        let sign = if g.normal[2] > 0. { 1. } else { -1. };
        worst[0] = worst[0].max(dist(j[0][0], [x, y, z]));
        worst[1] = worst[1].max(dist(g.normal.map(|v| sign * v), n));
        worst[2] = worst[2].max((sign * g.mean - h).abs());
        worst[3] = worst[3].max((g.gaussian - k).abs());
    }
    worst
}
const LINE: [[f64; 2]; 2] = [[0.25, 0.45], [0.75, 0.55]];
const CURVE: [[f64; 2]; 3] = [[0.25, 0.5], [0.5, 0.4], [0.75, 0.55]];
const D: [f64; 2] = [0., 0.1];

fn sheared<'a>(face: &'a FreeTrimRegion, order: usize, s: [f64; 2], k: f64) -> TrimEdgeMatch<'a> {
    let mut m = TrimEdgeMatch::new(Edge::VMin, face, 0, 0, [0., 1.], false, order, D);
    m.shear = s;
    m.map.scale = k;
    m
}
fn assert_tight(b: &SegmentContinuityBound, order: usize) {
    assert!(b.within_gates() && b.position_mm < 1e-10);
    assert_eq!(b.normal_angle_deg.is_some(), order > 0);
    assert_eq!(b.shape_operator_gap.is_some(), order > 1);
    assert!(b.normal_angle_deg.unwrap_or(0.) < 1e-5);
    assert!(b.shape_operator_gap.unwrap_or(0.) < 1e-8);
}

#[test]
fn fixture_is_the_closed_form_graph_with_genuinely_oblique_sides() {
    for c in [&LINE[..], &CURVE[..]] {
        let s = [0.12, -0.08];
        let e = exact_patch(c, s, 1.5, D);
        for i in 0..=20 {
            for j in 0..=20 {
                let p = e.jet(i as f64 / 20., j as f64 / 20.).unwrap()[0][0];
                assert!((p[2] - truth(p[0], p[1]).0).abs() < 1e-12);
            }
        }
        // The first side is displaced along the seam, not only across it.
        let (a, b) = (e.jet(0., 0.).unwrap()[0][0], e.jet(0., 1.).unwrap()[0][0]);
        assert!((b[0] - a[0]).abs() > 0.5 && (a[1] - b[1]).abs() > 1.);
    }
}

#[test]
fn sheared_seams_are_recovered_and_proved_against_the_closed_form() {
    for (c, name) in [(&LINE[..], "line"), (&CURVE[..], "curve")] {
        let face = face(c);
        let before = face.clone();
        for (s, k) in [
            ([0.1, 0.1], 1.),
            ([0.12, -0.08], 1.5),
            ([if name == "line" { -0.2 } else { -0.1 }, 0.], 0.7),
        ] {
            let seed = elevated(exact_patch(c, s, k, D));
            let candidate = bent(&seed, 0.4);
            let start = audit(&candidate, c, false);
            // The input violates G1 and G2 by a wide margin.
            assert!(start[1] > 0.05 && start[3] > 1e-3, "{start:?}");
            for order in [1, 2] {
                let m = sheared(&face, order, s, k);
                let r = match_certified_trimmed_neighbors(&candidate, &[m], [0., 0., -1.])
                    .unwrap_or_else(|e| panic!("{name} {s:?} G{order}: {e:?}"));
                let out = &r.boundary.patch.surface;
                let a = audit(out, c, false);
                println!(
                    "{name} shear={s:?} scale={k} G{order}: actual={a:?} proved={:?}",
                    r.proved[0]
                );
                assert_tight(&r.proved[0], order);
                assert!(a[0] < 1e-11 && a[1] < 1e-10);
                if order == 2 {
                    assert!(a[2] < 1e-10 && a[3] < 1e-10);
                } else {
                    // G1 was requested; curvature was not smuggled in.
                    assert!(a[3] > 1e-6);
                }
                assert!(r.boundary.max_protected_edge_gap_mm < 1e-11);
                assert_eq!(face, before);

                // Shear is essential: neither zero nor opposite shear fits
                // these locked oblique sides, and neither may be accepted.
                for wrong in [[0.; 2], s.map(|x| -x)] {
                    let m = sheared(&face, order, wrong, k);
                    assert!(
                        match_certified_trimmed_neighbors(&candidate, &[m], [0., 0., -1.]).is_err()
                    );
                    // Tangential displacement does not turn a normal, so a
                    // wrong chart may still prove G1 of this truly G1
                    // surface. It can never stand in for the G2 jet.
                    match certify_trimmed_continuity(out, &m) {
                        Ok(b) => assert!(order == 1 && b.within_gates()),
                        Err(e) => {
                            assert!(matches!(e, CertifiedTrimError::ContinuityNotProved { .. }))
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn reversed_and_rescaled_candidate_keeps_the_same_shear_proof() {
    let s = [0.12, -0.08];
    let face = face(&CURVE);
    let seed = bent(&elevated(exact_patch(&CURVE, s, 1.5, D)), 0.4);
    let map = UvAffineMap::new([[0., 1.]; 2], [[5., 12.], [2., 3.]], false, [true, false]).unwrap();
    let candidate = reparameterize(&seed, &map).unwrap();
    // Side fraction g = 1 - f reverses both the ends and the sign.
    let mut m = sheared(&face, 2, [-s[1], -s[0]], 1.5);
    m.reverse = true;
    let r = match_certified_trimmed_neighbors(&candidate, &[m], [0., 0., 1.]).unwrap();
    assert_tight(&r.proved[0], 2);
    let shifted =
        UvAffineMap::new([[5., 12.], [2., 3.]], [[0., 1.]; 2], false, [false; 2]).unwrap();
    let out = reparameterize(&r.boundary.patch.surface, &shifted).unwrap();
    let a = audit(&out, &CURVE, true);
    println!("reversed: {a:?} {:?}", r.proved[0]);
    assert!(a[0] < 1e-11 && a[1..].iter().all(|x| *x < 1e-10));
    m.reverse = false;
    assert!(match_certified_trimmed_neighbors(&candidate, &[m], [0., 0., 1.]).is_err());
}

#[test]
fn small_known_defects_of_a_sheared_seam_are_refused_at_each_gate() {
    let s = [0.12, -0.08];
    let face = face(&LINE);
    let exact = elevated(exact_patch(&LINE, s, 1.5, D));
    let edit = |row: usize, dz: f64| {
        let mut p = exact.poles().to_vec();
        for q in &mut p[row * 6..(row + 1) * 6] {
            q[2] += dz;
        }
        Surface::new(
            exact.axes().0.clone(),
            exact.axes().1.clone(),
            p,
            exact.weights().to_vec(),
        )
        .unwrap()
    };
    let run = |s1: &Surface, order| certify_trimmed_continuity(s1, &sheared(&face, order, s, 1.5));
    assert!(run(&exact, 2).is_ok());
    assert!(run(&edit(0, 0.99e-8), 0).is_ok());
    // Second row by dz: the curvature changes by 20 dz/|E_r x t|^2 times a
    // normal factor, about 20 dz/2.25 on this seam.
    assert!(run(&edit(2, 0.5e-8), 2).is_ok());
    for (row, dz, order) in [(0, 1.01e-8, 0), (1, 6e-3, 1), (2, 3e-8, 2)] {
        let bad = edit(row, dz);
        let e = run(&bad, order).unwrap_err();
        assert!(
            matches!(e, CertifiedTrimError::ContinuityNotProved { bound, .. } if !bound.within_gates()),
            "{e:?}"
        );
        // Real violations, by the closed form and not only by the bound.
        let a = audit(&bad, &LINE, false);
        match order {
            0 => assert!(a[0] > 1e-8),
            1 => assert!(a[1] > 0.1_f64.to_radians()),
            _ => assert!(a[2] > 0.5e-7),
        }
    }
}

// ---- support knots under shear ----

/// Support x = 10u, y = 10v, z = b (2u-1)_+^p: C^(p-1) at the knot u = 1/2.
fn knotted(p: usize, b: f64) -> Surface {
    let axis = Axis::new(p, [vec![0.; p + 1], vec![0.5], vec![1.; p + 1]].concat()).unwrap();
    let n = axis.pole_count();
    let mut poles = vec![];
    for y in [0., 10.] {
        for i in 0..n {
            let g = axis.knots()[i + 1..=i + p].iter().sum::<f64>() / p as f64;
            poles.push([10. * g, y, if i + 1 == n { b } else { 0. }]);
        }
    }
    let w = vec![1.; poles.len()];
    Surface::new(axis, bezier(1), poles, w).unwrap()
}
fn rectangle(s: Surface, u: [f64; 2], v: f64) -> FreeTrimRegion {
    let ring = vec![
        arc(&[[u[0], v], [u[1], v]]),
        arc(&[[u[1], v], [u[1], 1.]]),
        arc(&[[u[1], 1.], [u[0], 1.]]),
        arc(&[[u[0], 1.], [u[0], v]]),
    ];
    FreeTrimRegion::new(s, ring, vec![]).unwrap()
}
/// Second-order sheared seam jet of the cylinder z = h(x) over y < 5,
/// written as an exact degree-5 spline in f with its knot at `knot`:
///   E = F + r F_u du s + r^2/2 F_uu (du s)^2,  y = 5 - 2 r.
/// h is z = b (2u-1)_+^p on u = u0 + du f, evaluated in closed form.
fn sheared_cylinder(p: usize, b: f64, u: [f64; 2], shear: f64, order: usize) -> (Surface, f64) {
    let du = u[1] - u[0];
    let knot = (0.5 - u[0]) / du;
    // E's r^order term is C^(p-1-order) in f.
    let multiplicity = 5 + 1 + order - p;
    let axis = Axis::new(
        5,
        [vec![0.; 6], vec![knot; multiplicity], vec![1.; 6]].concat(),
    )
    .unwrap();
    // Power coefficients on the right piece in q = f - knot; left is zero.
    let c = b * (2. * du).powi(p as i32);
    let fall = |k: usize| (0..k).fold(1., |a, i| a * (p - i) as f64);
    let blossom = |power: usize, args: &[f64]| -> f64 {
        // Polar form of q^power in degree 5: elementary symmetric mean.
        let mut e = [0.; 6];
        e[0] = 1.;
        for a in args {
            for i in (1..6).rev() {
                e[i] += e[i - 1] * (a - knot);
            }
        }
        e[power] / binomial(5, power)
    };
    let n = axis.pole_count();
    let k = axis.knots().to_vec();
    let mut poles = vec![];
    // Rows of a degree-2 Bezier in r: E0, E0 + E1/2, E0 + E1 + E2/2.
    for row in 0..3 {
        for i in 0..n {
            let args = &k[i + 1..=i + 5];
            // A control point belongs to the right piece iff its polar
            // arguments reach past the knot; at the knot both agree.
            let right = args.iter().any(|a| *a > knot);
            let term = |d: usize| {
                if right {
                    c * fall(d) * shear.powi(d as i32) * blossom(p - d, args)
                } else {
                    0.
                }
            };
            let f = args.iter().sum::<f64>() / 5.;
            let r = row as f64 / 2.;
            let second = if row == 2 && order == 2 {
                term(2) / 2.
            } else {
                0.
            };
            poles.push([
                10. * (u[0] + du * f) + 10. * du * shear * r,
                5. - 2. * r,
                term(0) + 2. * r * term(1) / 2. + second,
            ]);
        }
    }
    let w = vec![1.; poles.len()];
    (Surface::new(axis, bezier(2), poles, w).unwrap(), knot)
}

#[test]
fn sheared_seam_across_a_support_knot_is_proved_on_both_cells() {
    // G1 needs C2, G2 needs C4 support for a representable sheared jet.
    for (p, order) in [(3, 1), (5, 2)] {
        let b = 1.5;
        for (u, near) in [([0.2, 0.9], false), ([0.49, 0.9], true)] {
            let face = rectangle(knotted(p, b), u, 0.5);
            let (seed, knot) = sheared_cylinder(p, b, u, 0.1, order);
            let mut seed = seed;
            while seed.axes().1.degree() < 5 {
                seed = elevate_degree(&seed, Direction::V).unwrap();
            }
            let candidate = bent(&seed, 0.2);
            let mut m =
                TrimEdgeMatch::new(Edge::VMin, &face, 0, 0, [0., 1.], false, order, [0., 0.2]);
            m.shear = [0.1; 2];
            let r = match_certified_trimmed_neighbors(&candidate, &[m], [0., 0., -1.])
                .unwrap_or_else(|e| panic!("p={p} G{order} near={near}: {e:?}"));
            println!("knot at f={knot:.4} p={p} G{order}: {:?}", r.proved[0]);
            assert!(r.proved[0].within_gates());
            // Closed form: a cylinder z = b (x/5 - 1)_+^p.
            let q = p as f64;
            for i in 0..=2000 {
                // Half the points crowd towards the knot from both sides.
                let f = if i <= 1000 {
                    i as f64 / 1000.
                } else {
                    knot + (i as f64 / 1000. - 1.5).powi(5) * 0.04
                };
                let x = 10. * (u[0] + (u[1] - u[0]) * f);
                let t = (x / 5. - 1.).max(0.);
                let slope = b * q / 5. * t.powf(q - 1.);
                let bend = b * q * (q - 1.) / 25. * t.powf(q - 2.);
                let l = slope.hypot(1.);
                let j = r.boundary.patch.surface.jet(f, 0.).unwrap();
                assert!(dist(j[0][0], [x, 5., b * t.powf(q)]) < 1e-11);
                let g = analyze(&j).unwrap();
                let s = g.normal[2].signum();
                assert!(dist(g.normal.map(|v| s * v), [-slope / l, 0., 1. / l]) < 1e-9);
                if order == 2 {
                    assert!((s * g.mean - bend / l.powi(3) / 2.).abs() < 1e-9);
                    assert!(g.gaussian.abs() < 1e-9);
                }
            }
        }
    }
}

#[test]
fn c2_support_knot_cannot_carry_a_sheared_g2_claim() {
    // Curvature of a C2 support is continuous, but the sheared r^2 jet
    // needs F_uu to be C2 here. The solve must refuse, not approximate.
    let u = [0.2, 0.9];
    let face = rectangle(knotted(3, 1.5), u, 0.5);
    let (mut seed, _) = sheared_cylinder(3, 1.5, u, 0.1, 1);
    while seed.axes().1.degree() < 5 {
        seed = elevate_degree(&seed, Direction::V).unwrap();
    }
    let mut m = TrimEdgeMatch::new(Edge::VMin, &face, 0, 0, [0., 1.], false, 2, [0., 0.2]);
    m.shear = [0.1; 2];
    let e = match_certified_trimmed_neighbors(&seed, &[m], [0., 0., -1.]).unwrap_err();
    assert!(matches!(e, CertifiedTrimError::Match(_)), "{e:?}");
}

/// Roof with a crease on v = 1/2: slope +tan on v < 1/2, -tan above.
fn roof(slope: f64) -> Surface {
    let axis = Axis::new(1, vec![0., 0., 0.5, 1., 1.]).unwrap();
    let mut p = vec![];
    for (y, z) in [(0., 0.), (5., 5. * slope), (10., 0.)] {
        for x in [0., 10.] {
            p.push([x, y, z]);
        }
    }
    Surface::new(bezier(1), axis, p, vec![1.; 6]).unwrap()
}

#[test]
fn arcs_on_or_beside_a_crease_use_only_the_retained_cell() {
    let slope: f64 = 0.2;
    // Continues the RETAINED upper half (descending in y) below y = 5.
    let plane = |s: f64, v: f64| {
        let z = |y: f64| 5. * slope + s * (y - 5.);
        let y = 10. * v;
        let mut p = vec![];
        for y in [y, y - 2.] {
            for x in [2., 8.] {
                p.push([x, y, z(y)]);
            }
        }
        elevated(Surface::new(bezier(1), bezier(1), p, vec![1.; 4]).unwrap())
    };
    let on = |v: f64| rectangle(roof(slope), [0.2, 0.8], v);
    let run = |s: &Surface, face: &FreeTrimRegion, d: f64| {
        let m = TrimEdgeMatch::new(Edge::VMin, face, 0, 0, [0., 1.], false, 1, [0., d]);
        certify_trimmed_continuity(s, &m)
    };
    let face = on(0.5);
    let b = run(&plane(-slope, 0.5), &face, 0.2).unwrap();
    assert!(b.normal_angle_deg.unwrap() < 1e-9);
    // Tangent to the discarded lower half instead.
    assert!(matches!(
        run(&plane(slope, 0.5), &face, 0.2),
        Err(CertifiedTrimError::ContinuityNotProved { .. })
    ));
    // Asking for the discarded side by a flipped offset is a typed refusal,
    // otherwise the wrong half could be certified.
    assert_eq!(
        run(&plane(slope, 0.5), &face, -0.2).unwrap_err(),
        CertifiedTrimError::Match(TrimMatchError::Unsupported(TrimStripIssue::TransverseSide))
    );
    // 1e-9 above the crease the arc is wholly in the upper cell. 1e-9
    // below, its actual support jets are those of the lower cell.
    let above = 0.5 + 1e-9;
    assert!(run(&plane(-slope, above), &on(above), 0.2).is_ok());
    let below = 0.5 - 1e-9;
    assert!(run(&plane(-slope, below), &on(below), 0.2).is_err());
    // An oblique arc through the crease has no single tangent plane.
    let ring = vec![
        arc(&[[0.2, 0.45], [0.8, 0.55]]),
        arc(&[[0.8, 0.55], [0.8, 1.]]),
        arc(&[[0.8, 1.], [0.2, 1.]]),
        arc(&[[0.2, 1.], [0.2, 0.45]]),
    ];
    let crossing = FreeTrimRegion::new(roof(slope), ring, vec![]).unwrap();
    assert!(run(&plane(-slope, 0.5), &crossing, 0.2).is_err());
}

#[test]
fn curved_arc_grazing_a_knot_line_is_proved_with_and_without_contact() {
    // Parabola with vertex height v on a C2 knot line at v = 1/2: it
    // crosses twice, touches, or just misses. One closed-form cylinder.
    let axis = Axis::new(3, vec![0., 0., 0., 0., 0.5, 1., 1., 1., 1.]).unwrap();
    let mut poles = vec![];
    for i in 0..5 {
        let g = axis.knots()[i + 1..=i + 3].iter().sum::<f64>() / 3.;
        for x in [0., 10.] {
            poles.push([x, 10. * g, if i == 4 { 1.5 } else { 0. }]);
        }
    }
    let support = Surface::new(bezier(1), axis, poles, vec![1.; 10]).unwrap();
    for vertex in [0.5 - 1e-3, 0.5 - 1e-9, 0.5, 0.5 + 1e-9, 0.5 + 1e-3] {
        let c = [
            [0.2, vertex + 0.1],
            [0.5, vertex - 0.1],
            [0.8, vertex + 0.1],
        ];
        let ring = vec![
            arc(&c),
            arc(&[c[2], [0.8, 1.]]),
            arc(&[[0.8, 1.], [0.2, 1.]]),
            arc(&[[0.2, 1.], c[0]]),
        ];
        let face = FreeTrimRegion::new(support.clone(), ring, vec![]).unwrap();
        // G1 tangent ribbon from closed-form jets: E = P + r T, where
        // P(f) = (2+6f, 10v, h), T = -(0, 1, h'(y)), v = vertex+0.1(2f-1)^2.
        // z is piecewise in f, so compare degree-limited pieces: use a
        // surface on the knot-free side only when the arc stays there.
        let stays = vertex >= 0.5;
        if !stays {
            // Two transverse crossings: a one-cell ribbon must be refused
            // unless the excursion is physically below every gate.
            let r = certify_trimmed_continuity(&ribbon(vertex), &at(&face));
            println!("graze {vertex}: {r:?}");
            assert_eq!(r.is_ok(), vertex > 0.5 - 1e-6);
        } else {
            let b = certify_trimmed_continuity(&ribbon(vertex), &at(&face)).unwrap();
            println!("graze {vertex}: {b:?}");
            assert!(b.within_gates());
        }
    }
}
fn at(face: &FreeTrimRegion) -> TrimEdgeMatch<'_> {
    TrimEdgeMatch::new(Edge::VMin, face, 0, 0, [0., 1.], false, 1, [0., 0.1])
}
/// Upper-cell cubic z = 1.5 (2v-1)^3 continued through the whole ribbon.
fn ribbon(vertex: f64) -> Surface {
    // v(f) = vertex + 0.1 - 0.4 f + 0.4 f^2, minus 0.1 r.
    let v = add(
        add(mono(vertex + 0.1, 0, 0), mono(-0.4, 1, 0)),
        add(mono(0.4, 2, 0), mono(-0.1, 0, 1)),
    );
    let t = add(times(v, 2.), mono(-1., 0, 0));
    let z = times(mul(t, mul(t, t)), 1.5);
    let x = add(mono(2., 0, 0), mono(6., 1, 0));
    surface([x, times(v, 10.), z], [6, 3])
}

#[test]
fn extra_knots_of_the_surface_do_not_change_the_proof() {
    let face = face(&LINE);
    let s = [0.1, 0.1];
    let e = elevated(exact_patch(&LINE, s, 1., D));
    let k = insert_knot(&e, Direction::U, 0.37).unwrap();
    let k = insert_knot(&k, Direction::V, 0.6).unwrap();
    assert_tight(
        &certify_trimmed_continuity(&k, &sheared(&face, 2, s, 1.)).unwrap(),
        2,
    );
}

#[test]
fn arc_starting_on_a_c1_knot_uses_one_sided_curvature_only() {
    // z = 1.5 (2u-1)_+^2 has a curvature jump at u = 1/2. An arc starting
    // exactly there lies in the right cell; 1e-9 earlier it does not.
    let shear = 0.1;
    let run = |u0: f64| {
        let face = rectangle(knotted(2, 1.5), [u0, 0.9], 0.5);
        let u = add(
            mono(u0, 0, 0),
            add(mono(0.9 - u0, 1, 0), mono((0.9 - u0) * shear, 0, 1)),
        );
        let t = add(times(u, 2.), mono(-1., 0, 0));
        let y = add(mono(5., 0, 0), mono(-2., 0, 1));
        let e = surface([times(u, 10.), y, times(mul(t, t), 1.5)], [2, 2]);
        let mut m = TrimEdgeMatch::new(Edge::VMin, &face, 0, 0, [0., 1.], false, 2, [0., 0.2]);
        m.shear = [shear; 2];
        certify_trimmed_continuity(&e, &m)
    };
    assert_tight(&run(0.5).unwrap(), 2);
    let e = run(0.5 - 1e-9).unwrap_err();
    // z'' jumps from 0 to 0.12 per mm: a real violation, not looseness.
    assert!(
        matches!(e, CertifiedTrimError::ContinuityNotProved { bound, .. }
            if bound.shape_operator_gap.unwrap() > 0.1),
        "{e:?}"
    );
}

#[test]
fn regular_patch_beyond_the_existing_normal_guard_is_provable_but_not_solved() {
    // The solver's projected-normal guard is sufficient, not necessary. It
    // refuses this regular exact patch; the guard is left as it is.
    let (s, k) = ([-0.2, 0.], 0.7);
    let face = face(&CURVE);
    let exact = elevated(exact_patch(&CURVE, s, k, D));
    let m = sheared(&face, 2, s, k);
    assert_tight(&certify_trimmed_continuity(&exact, &m).unwrap(), 2);
    let a = audit(&exact, &CURVE, false);
    assert!(a[0] < 1e-13 && a[1..].iter().all(|x| *x < 1e-12));
    assert_eq!(
        match_certified_trimmed_neighbors(&exact, &[m], [0., 0., -1.]).unwrap_err(),
        CertifiedTrimError::Match(TrimMatchError::Network(
            witness_x::network::NetworkError::Geometry(witness_x::Error::ConstraintViolation)
        ))
    );
}

#[test]
fn folded_surface_and_out_of_range_charts_are_refused_without_solving() {
    // Same plane, same edge, but lying on top of the retained face.
    let flat =
        |p: [[f64; 3]; 4]| Surface::new(bezier(1), bezier(1), p.to_vec(), vec![1.; 4]).unwrap();
    let support = flat([[0., 0., 0.], [10., 0., 0.], [0., 10., 0.], [10., 10., 0.]]);
    let face = rectangle(support, [0.2, 0.8], 0.5);
    let plate = |y: f64| flat([[2., 5., 0.], [8., 5., 0.], [2., y, 0.], [8., y, 0.]]);
    let m = TrimEdgeMatch::new(Edge::VMin, &face, 0, 0, [0., 1.], false, 1, [0., 0.2]);
    assert!(certify_trimmed_continuity(&plate(3.), &m).is_ok());
    assert!(matches!(
        certify_trimmed_continuity(&plate(7.), &m),
        Err(CertifiedTrimError::ContinuityNotProved { .. })
    ));
    let mut bad = [m; 5];
    bad[0].map.scale = -1.;
    bad[1].map.acceleration = f64::NAN;
    bad[2].widths[1] = 0.;
    bad[3].shear[0] = 1.5;
    bad[4].order = 3;
    for m in bad {
        for y in [3., 7.] {
            assert_eq!(
                certify_trimmed_continuity(&plate(y), &m).unwrap_err(),
                CertifiedTrimError::Match(TrimMatchError::Network(
                    witness_x::network::NetworkError::InvalidInput
                ))
            );
        }
    }
    for (arc, span) in [(9, [0., 1.]), (0, [0., 2.]), (0, [0.5, 0.5])] {
        let m = TrimEdgeMatch::new(Edge::VMin, &face, 0, arc, span, false, 1, [0., 0.2]);
        assert_eq!(
            certify_trimmed_continuity(&plate(3.), &m).unwrap_err(),
            CertifiedTrimError::Match(TrimMatchError::Unsupported(
                TrimStripIssue::InvalidArcOrInterval
            ))
        );
    }
}
