//! Adversaries from the independent X50 correspondence review, on exact
//! planar geometry. The source is S(u, v) = (100u, 100v, 0) or a refinement
//! of it, the trim lies on v = 1/4 and the candidate edge is built directly
//! from homogeneous control points (100 N / D, 25, 0), phi = N / D.
use witness_x::{
    boundary::{
        certify_corresponded_continuity, match_certified_corresponded_trims, CertifiedTrimError,
        CorrespondedTrimMatch, SegmentContinuityBound, TrimCorrespondence, TrimEdgeMatch,
        TrimMatchError,
    },
    network::Edge,
    nurbs::{Axis, Surface},
    refine::{elevate_degree, insert_knot, Direction},
    trim::{FreeTrimRegion, UvCurve},
};

#[path = "support/trim_dump.rs"]
mod trim_dump;

const UP: [f64; 3] = [0., 0., 1.];
const FIVE_TWELFTHS: f64 = 5. / 12.;

fn axis(p: usize, [lo, hi]: [f64; 2]) -> Axis {
    Axis::new(p, [vec![lo; p + 1], vec![hi; p + 1]].concat()).unwrap()
}
fn plane() -> Surface {
    let q = vec![
        [0., 0., 0.],
        [100., 0., 0.],
        [0., 100., 0.],
        [100., 100., 0.],
    ];
    Surface::new(axis(1, [0., 1.]), axis(1, [0., 1.]), q, vec![1.; 4]).unwrap()
}
fn line(a: [f64; 2], b: [f64; 2], domain: [f64; 2]) -> UvCurve {
    UvCurve::new(axis(1, domain), vec![a, b], vec![1.; 2]).unwrap()
}
/// Retains v <= 1/4. Its trim runs in -u, so matches use `reverse`.
fn below(support: Surface, domain: [f64; 2]) -> FreeTrimRegion {
    let unit = [0., 1.];
    let ring = vec![
        line([0., 0.], [1., 0.], unit),
        line([1., 0.], [1., 0.25], unit),
        line([1., 0.25], [0., 0.25], domain),
        line([0., 0.25], [0., 0.], unit),
    ];
    FreeTrimRegion::new(support, ring, vec![]).unwrap()
}
/// Retains v >= 1/4. Its trim runs in +u.
fn above(support: Surface, domain: [f64; 2]) -> FreeTrimRegion {
    let unit = [0., 1.];
    let ring = vec![
        line([0., 0.25], [1., 0.25], domain),
        line([1., 0.25], [1., 1.], unit),
        line([1., 1.], [0., 1.], unit),
        line([0., 1.], [0., 0.25], unit),
    ];
    FreeTrimRegion::new(support, ring, vec![]).unwrap()
}
fn map(y: &[f64], w: &[f64]) -> TrimCorrespondence {
    TrimCorrespondence::new(y.to_vec(), w.to_vec()).unwrap()
}
/// Exact edge u = lo + (hi - lo) phi, ruled into the plane by `dy` mm.
fn edge(phi: &TrimCorrespondence, [lo, hi]: [f64; 2], along: [f64; 2], dy: f64) -> Surface {
    let (mut q, mut w) = (vec![], vec![]);
    for y in [25., 25. + dy] {
        for (o, x) in phi.ordinates().iter().zip(phi.weights()) {
            q.push([100. * (lo + (hi - lo) * o), y, 0.]);
            w.push(*x);
        }
    }
    let max = w.iter().copied().fold(0., f64::max);
    let w = w.iter().map(|x| x / max).collect();
    Surface::new(
        axis(phi.ordinates().len() - 1, along),
        axis(1, [0., 1.]),
        q,
        w,
    )
    .unwrap()
}
/// Quintic across, with a bent interior and untouched boundary poles.
fn seed(s: &Surface) -> Surface {
    let mut s = s.clone();
    while s.axes().1.degree() < 5 {
        s = elevate_degree(&s, Direction::V).unwrap();
    }
    while s.axes().0.degree() < 3 {
        s = elevate_degree(&s, Direction::U).unwrap();
    }
    let nu = s.axes().0.pole_count();
    let mut q = s.poles().to_vec();
    for (k, p) in q.iter_mut().enumerate() {
        let (i, j) = (k % nu, k / nu);
        if (1..nu - 1).contains(&i) && (1..5).contains(&j) {
            p[2] += 1.5 / j as f64;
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
/// `up` joins the lower face, continuing to y > 25.
fn side(face: &FreeTrimRegion, up: bool, span: [f64; 2], order: usize) -> TrimEdgeMatch<'_> {
    let (arc, d) = if up { (2, -0.2) } else { (0, 0.2) };
    TrimEdgeMatch::new(Edge::VMin, face, 0, arc, span, up, order, [0., d])
}
type Proof = Result<SegmentContinuityBound, CertifiedTrimError>;
fn prove(s: &Surface, edge: TrimEdgeMatch<'_>, phi: &TrimCorrespondence) -> Proof {
    certify_corresponded_continuity(
        s,
        &CorrespondedTrimMatch {
            edge,
            correspondence: phi,
        },
    )
}
fn unproved(r: &Proof) -> bool {
    matches!(r, Err(CertifiedTrimError::ContinuityNotProved { .. }))
}
/// Largest closed-form edge distance from (100 u(f), 25, 0) and normal sine.
fn actual(s: &Surface, phi: &TrimCorrespondence, [lo, hi]: [f64; 2]) -> [f64; 2] {
    let [a, b] = s.axes().0.domain();
    let mut worst = [0_f64; 2];
    for i in 0..=1000 {
        let f = i as f64 / 1000.;
        let x = 100. * (lo + (hi - lo) * phi.evaluate(f).unwrap());
        let j = s.jet_ordered(a + (b - a) * f, 0., 1).unwrap();
        let [p, u, v] = [j[0][0], j[1][0], j[0][1]];
        worst[0] = worst[0].max((p[0] - x).hypot(p[1] - 25.).hypot(p[2]));
        let n = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ];
        worst[1] = worst[1].max(n[0].hypot(n[1]) / n[0].hypot(n[1]).hypot(n[2]));
    }
    worst
}

#[test]
fn weighted_nonprojective_quadratic_maps_are_proved_and_solved() {
    let face = below(plane(), [0., 1.]);
    for y in [0.375, 0.3] {
        let phi = map(&[0., y, 1.], &[1., 2., 1.]);
        // phi(1/2) = (4 y / 4 + 1 / 4) / (3 / 2); no projective map has it.
        assert!((phi.evaluate(0.5).unwrap() - (y + 0.25) / 1.5).abs() < 1e-15);
        let exact = edge(&phi, [0., 1.], [0., 1.], 20.);
        for order in 0..=2 {
            let e = side(&face, true, [0., 1.], order);
            let b = prove(&exact, e, &phi).unwrap();
            assert!(b.position_mm < 1e-11 && b.within_gates());
            let m = CorrespondedTrimMatch {
                edge: e,
                correspondence: &phi,
            };
            let start = seed(&exact);
            assert!(actual(&start, &phi, [0., 1.])[1] > 0.05);
            let r = match_certified_corresponded_trims(&start, &[m], UP).unwrap();
            let x = actual(&r.boundary.patch.surface, &phi, [0., 1.]);
            println!(
                "weighted y={y} G{order}: actual={x:?} proved={:?}",
                r.proved[0]
            );
            assert!(x[0] < 1e-12 && (order == 0 || x[1] < 1e-12));

            // Identity, wrong weight, wrong ordinate: real mm-size errors.
            for wrong in [
                map(&[0., 1.], &[1., 1.]),
                map(&[0., y, 1.], &[1., 3., 1.]),
                map(&[0., y, 1.], &[1., 1., 1.]),
                map(&[0., y + 0.01, 1.], &[1., 2., 1.]),
            ] {
                assert!(unproved(&prove(&exact, e, &wrong)));
                let m = CorrespondedTrimMatch {
                    edge: e,
                    correspondence: &wrong,
                };
                assert!(matches!(
                    match_certified_corresponded_trims(&start, &[m], UP),
                    Err(CertifiedTrimError::Match(TrimMatchError::BoundaryGap { gap_mm, .. }))
                        if gap_mm > 0.1
                ));
            }
        }
        // One unit in the last place of the ordinate is still inside the
        // gate; a displacement of 2e-8 mm is not.
        let near = map(&[0., y + 4e-10, 1.], &[1., 2., 1.]);
        assert!(unproved(&prove(
            &exact,
            side(&face, true, [0., 1.], 0),
            &near
        )));
        let ulp = map(&[0., f64::next_up(y), 1.], &[1., 2., 1.]);
        assert!(prove(&exact, side(&face, true, [0., 1.], 2), &ulp).is_ok());
    }
}

#[test]
fn partial_reversed_arcs_in_offset_native_charts() {
    // Native arc domain [4, 12] restricted to [6, 10]: u in [1/4, 3/4].
    let phi = map(&[0., 0.375, 1.], &[1., 2., 1.]);
    let (native, span, along) = ([4., 12.], [6., 10.], [16., 24.]);
    for up in [true, false] {
        let face = if up {
            below(plane(), native)
        } else {
            above(plane(), native)
        };
        let before = face.clone();
        // The arc of `below` runs in -u: reversed, u = 1/4 + phi / 2 again.
        let dy = if up { 20. } else { -20. };
        let exact = edge(&phi, [0.25, 0.75], along, dy);
        for order in 0..=2 {
            let e = side(&face, up, span, order);
            assert!(prove(&exact, e, &phi).unwrap().within_gates());
            let start = seed(&exact);
            let normal = if up { UP } else { [0., 0., -1.] };
            let m = CorrespondedTrimMatch {
                edge: e,
                correspondence: &phi,
            };
            let r = match_certified_corresponded_trims(&start, &[m], normal).unwrap();
            let out = &r.boundary.patch.surface;
            assert_eq!(out.axes().0.domain(), along);
            let x = actual(out, &phi, [0.25, 0.75]);
            println!(
                "partial up={up} G{order}: actual={x:?} proved={:?}",
                r.proved[0]
            );
            assert!(x[0] < 1e-12 && (order == 0 || x[1] < 1e-12));
            // Locked corners, up to one unit in the last place of exact
            // rational degree elevation.
            for u in along {
                for v in [0., 1.] {
                    let p = out.jet(u, v).unwrap()[0][0];
                    let q = start.jet(u, v).unwrap()[0][0];
                    for (x, y) in p.into_iter().zip(q) {
                        assert!(y.next_down() <= x && x <= y.next_up(), "{p:?} {q:?}");
                    }
                }
            }
            // Original source at t = 6 + 4 phi, or 10 - 4 phi if reversed.
            let arc = &face.loops()[0][e.arc];
            for i in 0..=64 {
                let f = i as f64 / 64.;
                let y = phi.evaluate(f).unwrap();
                let t = if up { 10. - 4. * y } else { 6. + 4. * y };
                let uv = arc.jet(t).unwrap()[0];
                let p = out.jet(16. + 8. * f, 0.).unwrap()[0][0];
                assert!((p[0] - 100. * uv[0]).hypot(p[1] - 100. * uv[1]) < 1e-12);
            }
            // Wrong direction or a neighboring span is a different curve.
            let mut wrong = e;
            wrong.reverse = !e.reverse;
            assert!(prove(&exact, wrong, &phi).is_err());
            for span in [[6., 10.5], [4., 12.], [6., 10. + 1e-8]] {
                assert!(unproved(&prove(&exact, side(&face, up, span, order), &phi)));
            }
        }
        assert_eq!(face, before);
    }
}

#[test]
fn source_and_candidate_knots_at_below_and_above_the_mapped_value() {
    // phi(1/2) is 5/12 for the first map and exactly 1/2 for the second.
    for (y, knot) in [(0.375, FIVE_TWELFTHS), (0.5, 0.5)] {
        let phi = map(&[0., y, 1.], &[1., 2., 1.]);
        assert!((phi.evaluate(0.5).unwrap() - knot).abs() < 1e-16);
        let exact = edge(&phi, [0., 1.], [16., 24.], 20.);
        let split = insert_knot(&exact, Direction::U, 20.).unwrap();
        let down = edge(&phi, [0., 1.], [16., 24.], -20.);
        let down = insert_knot(&down, Direction::U, 20.).unwrap();
        for k in [knot.next_down(), knot, knot.next_up()] {
            // Quadratic support, knot multiplicity one and two, plus a V
            // knot exactly on the trim, where the retained side matters.
            let base = elevate_degree(&plane(), Direction::U).unwrap();
            let mut support = insert_knot(&base, Direction::V, 0.25).unwrap();
            for multiplicity in 1..=2 {
                support = insert_knot(&support, Direction::U, k).unwrap();
                let (lo, hi) = (
                    below(support.clone(), [0., 1.]),
                    above(support.clone(), [0., 1.]),
                );
                for order in 0..=2 {
                    for s in [&exact, &split] {
                        let b = prove(s, side(&lo, true, [0., 1.], order), &phi).unwrap();
                        assert!(b.within_gates(), "{y} {k} {multiplicity} G{order}");
                    }
                    assert!(prove(&down, side(&hi, false, [0., 1.], order), &phi).is_ok());
                }
                // Selecting the discarded side is refused, not certified.
                let mut wrong = side(&lo, true, [0., 1.], 1);
                wrong.uv_offset = [0., 0.2];
                assert!(prove(&exact, wrong, &phi).is_err());
            }
        }
    }
}

/// Bilinear plane with z = h on the U knot line `k`, falling to zero at
/// k - e and k + e.
fn ridge(k: f64, e: f64, h: f64) -> Surface {
    let u = [0., k - e, k, k + e, 1.];
    let knots = [vec![0.], u.to_vec(), vec![1.]].concat();
    let mut q = vec![];
    for y in [0., 100.] {
        for (i, x) in u.iter().enumerate() {
            q.push([100. * x, y, if i == 2 { h } else { 0. }]);
        }
    }
    Surface::new(
        Axis::new(1, knots).unwrap(),
        axis(1, [0., 1.]),
        q,
        vec![1.; 10],
    )
    .unwrap()
}

#[test]
fn slivers_between_stations_and_knots_are_never_omitted() {
    let phi = map(&[0., 0.375, 1.], &[1., 2., 1.]);
    let flat = edge(&phi, [0., 1.], [0., 1.], 20.);
    let g0 = |s: Surface| prove(&flat, side(&below(s, [0., 1.]), true, [0., 1.], 0), &phi);
    // Exact witness: at u = k the source height is h and the edge has z = 0.
    // k is not the image of any of the 33 stations.
    let k = 0.4375 + 1. / 1024.;
    for e in [2_f64.powi(-12), 2_f64.powi(-24), 2_f64.powi(-40)] {
        for i in 0..=32 {
            let u = phi.evaluate(i as f64 / 32.).unwrap();
            assert!((u - k).abs() > e);
        }
        let r = g0(ridge(k, e, 1.01e-8));
        assert!(
            matches!(r, Err(CertifiedTrimError::ContinuityNotProved { bound, .. })
                if bound.position_mm > 1e-8),
            "{e}: {r:?}"
        );
        assert!(unproved(&g0(ridge(k, e, 1e-3))));
        // Inside the gate at the same place: a proof must include the
        // ridge. Extremely steep slivers may be refused for roundoff.
        match g0(ridge(k, e, 0.9e-8)) {
            Ok(b) => assert!(b.position_mm >= 0.9e-8, "{b:?}"),
            r => assert!(unproved(&r) && e < 1e-6),
        }
    }
    // A crease of 0.2 degrees at the mapped knot has no G1 statement.
    let slope = 0.1_f64.to_radians().tan();
    let roof = ridge(k, k.min(1. - k) * 0.999, 100. * k * 0.999 * slope);
    let face = below(roof, [0., 1.]);
    assert!(prove(&flat, side(&face, true, [0., 1.], 1), &phi).is_err());
}

#[test]
fn remote_candidate_domain_keeps_the_exact_mapped_partition() {
    // Edge refined at f = 1/4, 1/2, 3/4, stored on [1e16, 1e16 + 8].
    let phi = map(&[0., 0.375, 1.], &[1., 2., 1.]);
    let mut s = edge(&phi, [0., 1.], [0., 8.], 20.);
    for k in [2., 4., 6.] {
        s = insert_knot(&s, Direction::U, k).unwrap();
    }
    let remote = |s: &Surface| {
        let k = s.axes().0.knots().iter().map(|k| 1e16 + k).collect();
        Surface::new(
            Axis::new(s.axes().0.degree(), k).unwrap(),
            s.axes().1.clone(),
            s.poles().to_vec(),
            s.weights().to_vec(),
        )
        .unwrap()
    };
    let face = below(plane(), [0., 1.]);
    for order in 0..=2 {
        let e = side(&face, true, [0., 1.], order);
        assert!(prove(&remote(&s), e, &phi).unwrap().within_gates());
        // The same poles on a differently broken partition are another curve.
        let mut k = s.axes().0.knots().to_vec();
        for x in &mut k {
            if *x == 4. {
                *x = 4.5;
            }
        }
        let broken = Surface::new(
            Axis::new(2, k).unwrap(),
            s.axes().1.clone(),
            s.poles().to_vec(),
            s.weights().to_vec(),
        )
        .unwrap();
        assert!(unproved(&prove(&broken, e, &phi)));
        // On the remote domain 4.5 is not representable and rounds to 4;
        // the stored surface is then the correct one again.
        assert!(prove(&remote(&broken), e, &phi).is_ok());
    }
    // Remote source chart: U domain [2^20, 2^20 + 1], arc domain [2^30, ..].
    let o = 1048576.;
    let q = plane().poles().to_vec();
    let far = Surface::new(axis(1, [o, o + 1.]), axis(1, [0., 1.]), q, vec![1.; 4]).unwrap();
    let t = [1073741824., 1073741832.];
    let unit = [0., 1.];
    let ring = vec![
        line([o, 0.], [o + 1., 0.], unit),
        line([o + 1., 0.], [o + 1., 0.25], unit),
        line([o + 1., 0.25], [o, 0.25], t),
        line([o, 0.25], [o, 0.], unit),
    ];
    let face = FreeTrimRegion::new(far, ring, vec![]).unwrap();
    let exact = edge(&phi, [0.25, 0.75], [16., 24.], 20.);
    let span = [t[0] + 2., t[0] + 6.];
    for order in 0..=2 {
        assert!(prove(&exact, side(&face, true, span, order), &phi).is_ok());
    }
}

#[test]
fn map_degrees_three_to_six_and_extreme_weights() {
    let face = below(plane(), [0., 1.]);
    let mut accepted = 0;
    let mut refused = 0;
    for n in 3..=6 {
        let dyadic: Vec<f64> = (0..=n)
            .map(|i| if i == n { 1. } else { (i * i) as f64 / 64. })
            .collect();
        let mut tight = dyadic.clone();
        // Smallest admitted ordinate step.
        tight[2] = tight[1] + 1.5e-6;
        let ramp = |up: bool| -> Vec<f64> {
            (0..=n)
                .map(|i| {
                    let e = 6. * i as f64 / n as f64 - 3.;
                    10_f64.powf(if up { e } else { -e }).clamp(1e-3, 1e3)
                })
                .collect()
        };
        for y in [&dyadic, &tight] {
            for w in [vec![1.; n + 1], ramp(true), ramp(false)] {
                let phi = map(y, &w);
                let exact = edge(&phi, [0., 1.], [0., 1.], 20.);
                for order in 0..=2 {
                    match prove(&exact, side(&face, true, [0., 1.], order), &phi) {
                        Ok(b) => {
                            accepted += 1;
                            assert!(b.within_gates());
                        }
                        r => {
                            assert!(unproved(&r));
                            refused += 1;
                        }
                    }
                    // Wrong by 1e-6 mm or more in the middle: never accepted.
                    let mut z = y.clone();
                    z[n / 2 + 1] += 1e-5;
                    let r = prove(&exact, side(&face, true, [0., 1.], order), &map(&z, &w));
                    let gap = (0..=1000)
                        .map(|i| i as f64 / 1000.)
                        .map(|f| {
                            let a = phi.evaluate(f).unwrap() - map(&z, &w).evaluate(f).unwrap();
                            100. * a.abs()
                        })
                        .fold(0., f64::max);
                    assert!(gap < 1e-8 || r.is_err(), "n={n} gap={gap:e}");
                }
            }
        }
    }
    println!("degree/weight extremes: accepted {accepted}, refused {refused}");
    assert!(accepted >= 24);
}

#[test]
fn excessive_composed_degree_is_refused_before_composition() {
    // Arc degree 12, map degree 6, support (6, 6): composed degree 864.
    let mut support = plane();
    for d in [Direction::U, Direction::V] {
        for _ in 0..5 {
            support = elevate_degree(&support, d).unwrap();
        }
    }
    let n = 12;
    let q: Vec<_> = (0..=n).map(|i| [1. - i as f64 / n as f64, 0.25]).collect();
    let unit = [0., 1.];
    let ring = vec![
        line([0., 0.], [1., 0.], unit),
        line([1., 0.], [1., 0.25], unit),
        UvCurve::new(axis(n, unit), q, vec![1.; n + 1]).unwrap(),
        line([0., 0.25], [0., 0.], unit),
    ];
    let face = FreeTrimRegion::new(support, ring, vec![]).unwrap();
    let y: Vec<f64> = (0..=6).map(|i| i as f64 / 6.).collect();
    let phi = map(&y, &[1.; 7]);
    let exact = edge(&phi, [0., 1.], [0., 1.], 20.);
    let start = std::time::Instant::now();
    let r = prove(&exact, side(&face, true, [0., 1.], 2), &phi);
    assert!(
        matches!(r, Err(CertifiedTrimError::ContinuityNotProved { bound, .. })
            if bound.position_mm.is_infinite()),
        "{r:?}"
    );
    assert!(start.elapsed().as_secs() < 5);
}

#[test]
fn planar_cases_for_the_independent_reference() {
    let mut cases = vec![];
    let mut add = |name: String, s: &Surface, e: TrimEdgeMatch<'_>, phi: &TrimCorrespondence| {
        let m = CorrespondedTrimMatch {
            edge: e,
            correspondence: phi,
        };
        let proved = certify_corresponded_continuity(s, &m).unwrap();
        cases.push(trim_dump::case(&name, s, &[m], &[proved]));
    };
    let solve = |s: &Surface, edge: TrimEdgeMatch<'_>, phi: &TrimCorrespondence| {
        let m = CorrespondedTrimMatch {
            edge,
            correspondence: phi,
        };
        match_certified_corresponded_trims(&seed(s), &[m], UP)
            .unwrap()
            .boundary
            .patch
            .surface
    };
    for y in [0.3, 0.375] {
        let phi = map(&[0., y, 1.], &[1., 2., 1.]);
        let face = below(plane(), [0., 1.]);
        let e = side(&face, true, [0., 1.], 2);
        let whole = solve(&edge(&phi, [0., 1.], [0., 1.], 20.), e, &phi);
        add(format!("weighted plane y={y}"), &whole, e, &phi);

        let face = below(plane(), [4., 12.]);
        let e = side(&face, true, [6., 10.], 2);
        let part = solve(&edge(&phi, [0.25, 0.75], [16., 24.], 20.), e, &phi);
        add(format!("partial reversed plane y={y}"), &part, e, &phi);

        // The solved surface against a source with knots at the mapped 5/12
        // and on the trim level itself.
        let base = elevate_degree(&plane(), Direction::U).unwrap();
        let base = insert_knot(&base, Direction::U, FIVE_TWELFTHS).unwrap();
        let face = below(insert_knot(&base, Direction::V, 0.25).unwrap(), [0., 1.]);
        let e = side(&face, true, [0., 1.], 2);
        add(format!("knotted plane y={y}"), &whole, e, &phi);
    }
    trim_dump::write("plane.json", &cases);
}

#[test]
fn a_twist_that_keeps_the_trim_position_breaks_only_g1() {
    // z = 100 (v - 1/4) g(u): zero on the trim, so G0 holds exactly. The
    // cross slope g rises from 0 to tan(angle) within a narrow U band.
    let twisted = |k: f64, e: f64, angle: f64| {
        let g = angle.to_radians().tan();
        let u = [0., k - e, k + e, 1.];
        let mut q = vec![];
        for v in [0., 1.] {
            for (i, x) in u.iter().enumerate() {
                let h = if i > 1 { g } else { 0. };
                q.push([100. * x, 100. * v, 100. * (v - 0.25) * h]);
            }
        }
        let knots = [vec![0.], u.to_vec(), vec![1.]].concat();
        Surface::new(
            Axis::new(1, knots).unwrap(),
            axis(1, [0., 1.]),
            q,
            vec![1.; 8],
        )
        .unwrap()
    };
    let phi = map(&[0., 0.375, 1.], &[1., 2., 1.]);
    let flat = edge(&phi, [0., 1.], [0., 1.], 20.);
    for (k, e) in [(FIVE_TWELFTHS, 2_f64.powi(-12)), (0.9995, 2_f64.powi(-14))] {
        let run = |angle: f64, order: usize| {
            let face = below(twisted(k, e, angle), [0., 1.]);
            prove(&flat, side(&face, true, [0., 1.], order), &phi)
        };
        assert!(run(0.2, 0).unwrap().position_mm < 1e-9);
        let r = run(0.2, 1);
        assert!(
            matches!(r, Err(CertifiedTrimError::ContinuityNotProved { bound, .. })
                if bound.position_mm < 1e-9 && bound.normal_angle_deg.unwrap() > 0.1),
            "{r:?}"
        );
        // The same twist inside the gate is proved, and the bound sees it.
        let b = run(0.099, 1).unwrap();
        assert!((0.099..=0.1).contains(&b.normal_angle_deg.unwrap()));
    }
}
