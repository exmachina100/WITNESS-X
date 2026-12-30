//! C30: automatic regular intersection across original native knots.
use witness_x::{
    intersection::{
        discover_multicell_surface_pair, trace_multicell_surface_pair, BoundarySide,
        CellPairCoverage, KnotJoint, MulticellBranch, MulticellDiscoveryStatus, MulticellError,
        MulticellOptions, RegularOpenError,
    },
    nurbs::{Axis, Surface},
};

fn axis(d: usize, lo: f64, inner: &[f64], hi: f64) -> Axis {
    Axis::new(
        d,
        [vec![lo; d + 1], inner.to_vec(), vec![hi; d + 1]].concat(),
    )
    .unwrap()
}
fn project(p: [f64; 3]) -> ([f64; 3], f64) {
    let w = 1. + 0.25 * p[0] + 0.125 * p[1];
    (p.map(|v| v / w), w)
}
fn gap(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.into_iter()
        .zip(b)
        .fold(0.0_f64, |m, (x, y)| m.hypot(x - y))
}
/// C1 quadratic spline, second derivative 2*c[i] on spans split at `k`.
/// Returned as (value function, Greville-basis coefficients) on [0,1].
fn spline_value(k: f64, c: [f64; 2], x: f64) -> f64 {
    let d = x - k;
    if d < 0. {
        c[0] * d * d
    } else {
        c[1] * d * d
    }
}
fn spline_poles(k: f64, c: [f64; 2]) -> [f64; 4] {
    // Quadratic blossom at (0,0), (0,k), (k,1), (1,1).
    [c[0] * k * k, 0., 0., c[1] * (1. - k) * (1. - k)]
}
fn greville(k: f64) -> [f64; 4] {
    [0., 0.5 * k, 0.5 * (k + 1.), 1.]
}
/// Homogeneous graph (x, y, f(x)+f(y)), then a common projective map, so
/// poles are genuinely rational and the supports genuinely piecewise.
fn bowl(k: f64, c: [f64; 2], native: [[f64; 2]; 2], rational: bool) -> Surface {
    let m = |r: [f64; 2]| axis(2, r[0], &[r[0] + (r[1] - r[0]) * k], r[1]);
    let (g, f) = (greville(k), spline_poles(k, c));
    let mut p = vec![];
    let mut w = vec![];
    for j in 0..4 {
        for i in 0..4 {
            let q = [g[i], g[j], f[i] + f[j]];
            let (a, b) = if rational { project(q) } else { (q, 1.) };
            p.push(a);
            w.push(b);
        }
    }
    Surface::new(m(native[0]), m(native[1]), p, w).unwrap()
}
/// Plane z = z0 + sx*x + sy*y over [-.1,1.1]^2 split by its own knots.
fn plane(z0: f64, sx: f64, sy: f64, rational: bool, reverse_u: bool) -> Surface {
    let xs = [-0.1, 0.35, 1.1];
    let ys = [-0.1, 0.6, 1.1];
    let mut p = vec![];
    let mut w = vec![];
    for y in ys {
        for i in 0..3 {
            let x = xs[if reverse_u { 2 - i } else { i }];
            let q = [x, y, z0 + sx * x + sy * y];
            let (a, b) = if rational { project(q) } else { (q, 1.) };
            p.push(a);
            w.push(b);
        }
    }
    let u = if reverse_u {
        axis(1, 0., &[0.75], 1.2)
    } else {
        axis(1, 0., &[0.45], 1.2)
    };
    Surface::new(u, axis(1, 5., &[5.7], 6.2), p, w).unwrap()
}
fn unproject(p: [f64; 3]) -> [f64; 3] {
    // Inverse of project: w = 1/(1 - p.x/4 - p.y/8).
    let w = 1. / (1. - 0.25 * p[0] - 0.125 * p[1]);
    p.map(|v| v * w)
}
struct Seen {
    stations: usize,
    gap: f64,
    reference: f64,
}
/// Continuity, certificate and independent implicit reference checks.
fn verify(
    a: &Surface,
    b: &Surface,
    branch: &MulticellBranch,
    rational: bool,
    implicit: impl Fn([f64; 3]) -> f64,
) -> Seen {
    let mut seen = Seen {
        stations: 0,
        gap: 0.,
        reference: 0.,
    };
    assert!(branch.max_lift_gap_bound_mm <= 1e-7);
    let legs = &branch.legs;
    assert_eq!(legs[0].segments[0], 0);
    assert_eq!(legs.last().unwrap().segments[1], branch.segments.len());
    for w in legs.windows(2) {
        assert_eq!(w[0].segments[1], w[1].segments[0]);
        assert_ne!(w[0].cells, w[1].cells);
    }
    for w in branch.segments.windows(2) {
        assert_eq!(w[0].a.poles().last(), w[1].a.poles().first());
        assert_eq!(w[0].b.poles().last(), w[1].b.poles().first());
        assert_eq!(w[0].a.axis().domain()[1], w[1].a.axis().domain()[0]);
    }
    if branch.closed {
        let (f, l) = (&branch.segments[0], branch.segments.last().unwrap());
        assert_eq!(f.a.poles().first(), l.a.poles().last());
        assert_eq!(f.b.poles().first(), l.b.poles().last());
    }
    for s in &branch.segments {
        let [l, r] = s.a.axis().domain();
        assert_eq!(s.b.axis().domain(), [l, r]);
        for k in 0..13 {
            let t = l + (r - l) * (f64::from(k) + 0.37) / 13.;
            let (u, v) = (s.a.jet(t).unwrap()[0], s.b.jet(t).unwrap()[0]);
            let p = a.jet_ordered(u[0], u[1], 0).unwrap()[0][0];
            let q = b.jet_ordered(v[0], v[1], 0).unwrap()[0][0];
            let g = gap(p, q);
            assert!(g <= s.evidence.lift_gap_bound_mm);
            seen.gap = seen.gap.max(g);
            for x in [p, q] {
                let x = if rational { unproject(x) } else { x };
                seen.reference = seen.reference.max(implicit(x).abs());
            }
            seen.stations += 1;
        }
    }
    assert!(seen.reference <= 5e-7, "reference {}", seen.reference);
    seen
}
fn seed_of(a: &Surface, xy: [f64; 2], rev: bool) -> [f64; 4] {
    // Base-plane coordinates to original native parameters.
    let u = a.axes().0.domain();
    let v = a.axes().1.domain();
    let f = |x: f64, k: f64| {
        if x < k {
            0.45 * (x + 0.1) / (k + 0.1)
        } else {
            0.45 + 0.75 * (x - k) / (1.1 - k)
        }
    };
    let g = |y: f64| {
        if y < 0.6 {
            5. + 0.7 * (y + 0.1) / 0.7
        } else {
            5.7 + 0.5 * (y - 0.6) / 0.5
        }
    };
    let bu = f(xy[0], 0.35);
    [
        u[0] + (u[1] - u[0]) * xy[0],
        v[0] + (v[1] - v[0]) * xy[1],
        if rev { 1.2 - bu } else { bu },
        g(xy[1]),
    ]
}

const K: f64 = 0.4;
const C: [f64; 2] = [0.5, 1.75];
const NATIVE: [[f64; 2]; 2] = [[-2., 3.], [7., 9.]];

#[test]
fn open_branch_crosses_genuine_c1_knots_on_both_supports() {
    // Plane z = 0.02+0.3x+0.2y against the piecewise bowl.
    let (z0, sx, sy) = (0.02, 0.3, 0.2);
    let field = |p: [f64; 3]| {
        spline_value(K, C, p[0]) + spline_value(K, C, p[1]) - z0 - sx * p[0] - sy * p[1]
    };
    // Independent root on x=0.55 by bisection of the exact base field.
    let at = |x: f64| {
        let h = |y: f64| field([x, y, 0.]);
        let (mut l, mut r) = (0.4, 1.);
        assert!(h(l) < 0. && h(r) > 0.);
        for _ in 0..80 {
            let m = 0.5 * (l + r);
            if h(m) < 0. {
                l = m
            } else {
                r = m
            }
        }
        0.5 * (l + r)
    };
    let y = at(0.55);
    let mut totals = vec![];
    for rational in [false, true] {
        for rev in [false, true] {
            let a = bowl(K, C, NATIVE, rational);
            let b = plane(z0, sx, sy, rational, rev);
            let originals = (a.clone(), b.clone());
            let seed = seed_of(&a, [0.55, y], rev);
            let r =
                trace_multicell_surface_pair(&a, &b, seed, MulticellOptions::default()).unwrap();
            assert!(!r.closed);
            assert!(r.legs.len() >= 3, "legs {}", r.legs.len());
            assert_eq!(r.events.len(), r.legs.len() - 1);
            // At least one event is on A's own spline knot.
            assert!(r.events.iter().any(|e| {
                (e.crossed[0] && e.native[0] == 0.) || (e.crossed[1] && e.native[1] == 7.8)
            }));
            assert!(r.events.iter().any(|e| e.crossed[2] || e.crossed[3]));
            for e in r.events.iter().filter(|e| e.crossed[0] || e.crossed[1]) {
                assert_eq!(e.joint, KnotJoint::Smooth);
            }
            // Both ends must lie on true outer edges, not on knots.
            for end in [&r.start, &r.end] {
                let end = end.as_ref().unwrap();
                assert!(end.contacts.iter().any(|c| {
                    let d =
                        [a.axes().0, a.axes().1, b.axes().0, b.axes().1][c.axis.index()].domain();
                    c.native_value
                        == if c.side == BoundarySide::Lower {
                            d[0]
                        } else {
                            d[1]
                        }
                }));
            }
            let s = verify(&a, &b, &r, rational, field);
            assert_eq!(originals, (a.clone(), b.clone()));
            // Swapping operands must find the same world branch.
            let t = trace_multicell_surface_pair(
                &b,
                &a,
                [seed[2], seed[3], seed[0], seed[1]],
                MulticellOptions::default(),
            )
            .unwrap();
            assert_eq!(t.legs.len(), r.legs.len());
            let ends = |x: &MulticellBranch| {
                [&x.start, &x.end].map(|e| e.as_ref().unwrap().sample.sample.xyz_a)
            };
            let (e, f) = (ends(&r), ends(&t));
            let same = gap(e[0], f[0]).max(gap(e[1], f[1]));
            let flip = gap(e[0], f[1]).max(gap(e[1], f[0]));
            assert!(same.min(flip) < 1e-8);
            totals.push((s.stations, s.gap, s.reference, r.max_lift_gap_bound_mm));
        }
    }
    println!("C30-OPEN stations,gap,reference,bound {totals:?}");
}

#[test]
fn closed_component_crossing_knots_closes_on_its_first_event() {
    let level = 0.045;
    let field = |p: [f64; 3]| spline_value(K, C, p[0]) + spline_value(K, C, p[1]) - level;
    for rational in [false, true] {
        let a = bowl(K, C, NATIVE, rational);
        let b = plane(level, 0., 0., rational, false);
        let x = K + (level / C[1]).sqrt() * 0.6;
        let y = K + ((level - C[1] * (x - K).powi(2)) / C[1]).sqrt();
        let seed = seed_of(&a, [x, y], false);
        let r = trace_multicell_surface_pair(&a, &b, seed, MulticellOptions::default()).unwrap();
        assert!(r.closed && r.start.is_none() && r.end.is_none());
        assert_eq!(r.events.len(), r.legs.len());
        assert!(
            r.events
                .iter()
                .filter(|e| e.crossed[0] || e.crossed[1])
                .count()
                == 4
        );
        assert!(r.closure_normalized_gap.unwrap() <= 1e-7);
        let s = verify(&a, &b, &r, rational, field);
        println!(
            "C30-CLOSED legs={} stations={} gap={:e} ref={:e} bound={:e} closure={:e}",
            r.legs.len(),
            s.stations,
            s.gap,
            s.reference,
            r.max_lift_gap_bound_mm,
            r.closure_normalized_gap.unwrap()
        );
    }
}

#[test]
fn discovery_finds_two_disconnected_branches_and_reports_every_cell_pair() {
    // Trough z=f(x), constant in y, cut by a level plane: two lines.
    let level = 0.06;
    let f = spline_poles(K, C);
    let g = greville(K);
    let mut p = vec![];
    for y in [0., 0.5, 1.] {
        for i in 0..4 {
            p.push([g[i], y, f[i]]);
        }
    }
    let a = Surface::new(
        axis(2, -2., &[0.], 3.),
        axis(1, 7., &[8.], 9.),
        p,
        vec![1.; 12],
    )
    .unwrap();
    let b = plane(level, 0., 0., false, false);
    let d = discover_multicell_surface_pair(&a, &b, MulticellOptions::default()).unwrap();
    assert_eq!(d.status, MulticellDiscoveryStatus::BranchesFound);
    assert_eq!(d.branches.len(), 2, "errors {:?}", d.failures);
    let mut xs: Vec<f64> = d
        .branches
        .iter()
        .map(|r| r.start.as_ref().unwrap().sample.sample.xyz_a[0])
        .collect();
    xs.sort_by(f64::total_cmp);
    assert!((xs[0] - (K - (level / C[0]).sqrt())).abs() < 1e-8);
    assert!((xs[1] - (K + (level / C[1]).sqrt())).abs() < 1e-8);
    for r in &d.branches {
        verify(&a, &b, r, false, |p| spline_value(K, C, p[0]) - level);
    }
    assert_eq!(d.coverage.len(), 4 * 4);
    assert!(d.coverage.contains(&CellPairCoverage::Separated));
    for (k, c) in d.coverage.iter().enumerate() {
        if let CellPairCoverage::Traced { branches } = c {
            for &i in branches {
                let rec = &d.screen.records[k];
                assert!(d.branches[i].legs.iter().any(|l| l.cells == [rec.a, rec.b]));
            }
        }
    }
    assert_eq!(
        d.unresolved_pairs,
        d.coverage
            .iter()
            .filter(|c| matches!(c, CellPairCoverage::Unresolved))
            .count()
    );
    let again = discover_multicell_surface_pair(&a, &b, MulticellOptions::default()).unwrap();
    assert_eq!(d, again);
}

#[test]
fn crease_is_reported_as_a_crease_not_smoothed() {
    // Roof z=|x-.4| style C0 knot (degree 2, double knot) cut obliquely.
    let u = axis(2, 0., &[0.4, 0.4], 1.);
    let xs = [0., 0.2, 0.4, 0.7, 1.];
    let roof = |x: f64| if x < 0.4 { 0.5 * (0.4 - x) } else { x - 0.4 };
    let p = [0., 1.]
        .iter()
        .flat_map(|&y| xs.map(|x| [x, y, roof(x)]))
        .collect();
    let a = Surface::new(u, axis(1, 0., &[], 1.), p, vec![1.; 10]).unwrap();
    let b = plane(0.0, 0., 0.5, false, false);
    // roof(x) = y/2.
    let r = trace_multicell_surface_pair(
        &a,
        &b,
        seed_of(&a, [0.5, 0.2], false),
        MulticellOptions::default(),
    );
    // This line meets the crease exactly on A's outer edge y=0. The joint
    // contact is solved with both pinned; the outer edge ends the branch,
    // so it neither passes the crease nor turns back along it.
    let r = r.unwrap();
    let end = [&r.start, &r.end]
        .map(|e| e.as_ref().unwrap())
        .into_iter()
        .find(|e| e.sample.sample.a_uv == [0.4, 0.])
        .expect("exact corner end");
    assert_eq!(end.contacts.len(), 2);
    assert!(r.events.iter().all(|e| !e.crossed[0]));
    verify(&a, &b, &r, false, |p| roof(p[0]) - 0.5 * p[1]);
    // Lifted plane: the branch now truly passes over the crease.
    let b = plane(-0.12, 0., 0.5, false, false);
    let r = trace_multicell_surface_pair(
        &a,
        &b,
        seed_of(&a, [0.5, 0.44], false),
        MulticellOptions::default(),
    )
    .unwrap();
    let e: Vec<_> = r.events.iter().filter(|e| e.crossed[0]).collect();
    assert_eq!(e.len(), 1);
    assert_eq!(e[0].native[0], 0.4);
    assert_eq!(e[0].joint, KnotJoint::Crease);
    assert!(e[0].relative_derivative_gap > 0.1);
    assert!((e[0].native[1] - 0.24).abs() < 1e-9);
    verify(&a, &b, &r, false, |p| roof(p[0]) + 0.12 - 0.5 * p[1]);
}

#[test]
fn tangency_ambiguity_and_bad_input_are_refused_with_types() {
    let a = bowl(K, C, NATIVE, false);
    // Exactly tangent plane at the bowl minimum, which sits on two knots.
    let b = plane(0., 0., 0., false, false);
    let d = discover_multicell_surface_pair(&a, &b, MulticellOptions::default()).unwrap();
    assert!(d.branches.is_empty());
    assert_ne!(d.status, MulticellDiscoveryStatus::Separated);
    assert!(d.unresolved_pairs > 0);
    // A seed on a knot has no unique owning cell.
    let b = plane(0.3, 0., 0., false, false);
    let mut seed = seed_of(&a, [0.8, 0.8], false);
    seed[0] = 0.;
    assert_eq!(
        trace_multicell_surface_pair(&a, &b, seed, MulticellOptions::default()),
        Err(MulticellError::SeedOnKnot)
    );
    seed[0] = f64::NAN;
    assert_eq!(
        trace_multicell_surface_pair(&a, &b, seed, MulticellOptions::default()),
        Err(MulticellError::InvalidInput)
    );
    let far = plane(9., 0., 0., false, false);
    let d = discover_multicell_surface_pair(&a, &far, MulticellOptions::default()).unwrap();
    assert_eq!(d.status, MulticellDiscoveryStatus::Separated);
    assert_eq!(d.unresolved_pairs, 0);
    // Leg budget is explicit.
    let b = plane(0.02, 0.3, 0.2, false, false);
    let o = MulticellOptions {
        max_legs: 1,
        ..MulticellOptions::default()
    };
    let y = 0.8208;
    match trace_multicell_surface_pair(&a, &b, seed_of(&a, [0.55, y], false), o) {
        Err(MulticellError::LegBudget { .. }) => {}
        other => panic!("{other:?}"),
    }
}

#[test]
fn exact_diagonal_crossing_enters_the_opposite_knot_cell() {
    let line = |lo: f64, hi: f64| axis(1, lo, &[0.5 * (lo + hi)], hi);
    let g = [0., 0.5, 1.];
    let a = Surface::new(
        line(0., 1.),
        line(0., 1.),
        g.iter().flat_map(|&y| g.map(|x| [x, y, 0.])).collect(),
        vec![1.; 9],
    )
    .unwrap();
    // Vertical plane y=1/4+x/2 through A's knot corner, one span.
    let b = Surface::new(
        axis(1, 0., &[], 1.),
        axis(1, 0., &[], 1.),
        vec![
            [-0.25, 0.125, -1.],
            [1.25, 0.875, -1.],
            [-0.25, 0.125, 1.],
            [1.25, 0.875, 1.],
        ],
        vec![1.; 4],
    )
    .unwrap();
    let r =
        trace_multicell_surface_pair(&a, &b, [0.2, 0.35, 0.3, 0.5], MulticellOptions::default())
            .unwrap();
    assert_eq!(r.legs.len(), 2);
    assert_eq!(r.events.len(), 1);
    assert_eq!(r.events[0].crossed, [true, true, false, false]);
    assert_eq!(r.events[0].native, [0.5; 4]);
    assert_eq!(r.events[0].joint, KnotJoint::Smooth);
    verify(&a, &b, &r, false, |p| {
        p[2].abs().max((p[1] - 0.25 - 0.5 * p[0]).abs())
    });
}

#[test]
fn shared_outlines_resolve_only_when_sides_truly_coincide() {
    // Rational sources whose shared side y=0 rounds differently on each
    // chart: one spatial point, two boundary coordinates.
    let vertical = |offset: f64| {
        let (p, w) = [
            [0.3 + offset, 0. + offset, -1.],
            [0.7 + offset, 1. + offset, -1.],
            [0.3 + offset, 0. + offset, 1.],
            [0.7 + offset, 1. + offset, 1.],
        ]
        .map(project)
        .into_iter()
        .unzip();
        Surface::new(axis(1, 3., &[], 8.), axis(1, -1., &[], 6.), p, w).unwrap()
    };
    let (p, w) = [0., 1.]
        .iter()
        .flat_map(|&y| [0., 0.5, 1.].map(|x| project([x, y, 0.07 * x * y])))
        .unzip();
    let a = Surface::new(axis(1, -2., &[0.5], 3.), axis(1, 7., &[], 9.), p, w).unwrap();
    let options = MulticellOptions::default();
    let seed = |offset: f64| [-0.4, 7.5 + offset, 4.0, 2.5];
    let r = trace_multicell_surface_pair(&a, &vertical(0.), seed(0.), options).unwrap();
    for end in [&r.start, &r.end] {
        let end = end.as_ref().unwrap();
        assert_eq!(end.contacts.len(), 2, "{:?}", end.contacts);
        assert!(end.sample.sample.gap_mm <= 1e-14);
    }
    // Distinct sides 5e-11 mm apart are inside every position tolerance but
    // not coincident; they stay ambiguous instead of being joined.
    let mut tight = options;
    tight.trace.trace.tolerance_mm = 1e-12;
    let r = trace_multicell_surface_pair(&a, &vertical(5e-11), seed(0.), tight);
    assert!(
        matches!(
            r,
            Err(MulticellError::Leg {
                source: RegularOpenError::AmbiguousBoundary { .. },
                ..
            })
        ),
        "{r:?}"
    );
}
