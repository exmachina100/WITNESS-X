//! Adversarial checks of the whole-segment proof. "Actual" values are
//! evaluated on the ORIGINAL arc and support by separate native code
//! (`compare_ordered` on dense jets), never on the reconstructed parent.
use witness_x::{
    boundary::{
        certify_segmented_continuity, certify_trim_side, match_segmented_neighbors,
        trim_edge_strip, SegmentContinuityBound, SegmentedMatchError, SegmentedMatchedBoundary,
        SegmentedSideIssue, SegmentedTrimMatch, TrimSideSegment,
    },
    differential::{compare_ordered, NormalAlignment},
    network::Edge,
    nurbs::{Axis, Surface},
    refine::{elevate_degree, restrict_surface, Direction},
    trim::{FreeTrimRegion, UvCurve},
};

fn bezier(p: usize) -> Axis {
    Axis::new(p, [vec![0.; p + 1], vec![1.; p + 1]].concat()).unwrap()
}
fn arc(p: &[[f64; 2]], w: &[f64]) -> UvCurve {
    UvCurve::new(bezier(p.len() - 1), p.to_vec(), w.to_vec()).unwrap()
}
fn line(a: [f64; 2], b: [f64; 2]) -> UvCurve {
    arc(&[a, b], &[1., 1.])
}
fn regauge(c: &UvCurve, factor: f64) -> UvCurve {
    let w: Vec<_> = c
        .weights()
        .iter()
        .enumerate()
        .map(|(i, w)| w * factor.powi(i as i32))
        .collect();
    arc(c.poles(), &w)
}
fn with_poles(s: &Surface, edit: impl Fn(usize, usize, &mut [f64; 3])) -> Surface {
    let nu = s.axes().0.pole_count();
    let mut p = s.poles().to_vec();
    for (k, q) in p.iter_mut().enumerate() {
        edit(k % nu, k / nu, q);
    }
    Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        p,
        s.weights().to_vec(),
    )
    .unwrap()
}
fn elevated(mut s: Surface, d: Direction) -> Surface {
    while [s.axes().0, s.axes().1][usize::from(d == Direction::V)].degree() < 5 {
        s = elevate_degree(&s, d).unwrap();
    }
    s
}
/// Nonplanar biquadratic support on the unit square, about 6 x 10 mm.
fn support() -> Surface {
    let mut p = vec![];
    for j in 0..3 {
        for i in 0..3 {
            p.push([
                3. * i as f64,
                5. * j as f64,
                0.25 * (i * j) as f64 + if j == 2 { 0.2 } else { 0. },
            ]);
        }
    }
    Surface::new(bezier(2), bezier(2), p, vec![1.; 9]).unwrap()
}
fn region(s: Surface, bottom: Vec<UvCurve>) -> FreeTrimRegion {
    let a = bottom[0].poles()[0];
    let b = *bottom[bottom.len() - 1].poles().last().unwrap();
    let mut ring = bottom;
    ring.extend([
        line(b, [b[0], 0.9]),
        line([b[0], 0.9], [a[0], 0.9]),
        line([a[0], 0.9], a),
    ]);
    FreeTrimRegion::new(s, ring, vec![]).unwrap()
}
fn segs(face: &FreeTrimRegion, n: usize, order: usize) -> Vec<TrimSideSegment<'_>> {
    (0..n)
        .map(|arc| TrimSideSegment {
            neighbor: face,
            ring: 0,
            arc,
            span: face.loops()[0][arc].axis().domain(),
            order,
        })
        .collect()
}
const DOWN: [f64; 3] = [0., 0., -1.];

/// Largest actual original-to-surface residuals on 401 points per segment,
/// with cubic clustering towards both joints.
fn actual(r: &SegmentedMatchedBoundary, s: &[TrimSideSegment<'_>], order: usize) -> Vec<[f64; 3]> {
    let out = &r.boundary.patch.surface;
    let [lo, hi] = out.axes().0.domain();
    r.sides[0]
        .segments
        .iter()
        .zip(s)
        .map(|(x, s)| {
            let [a, b] = x.map.side_interval();
            let mut worst = [0_f64; 3];
            for i in 0..=400 {
                let q = i as f64 / 400.;
                let q = q * q * (3. - 2. * q);
                let f = if i == 400 { b } else { a + (b - a) * q };
                let t = x.map.native_parameter(f).unwrap();
                let uv = s.neighbor.loops()[s.ring][s.arc].jet(t).unwrap()[0];
                let e = out.jet_ordered(lo + (hi - lo) * f, 0., order).unwrap();
                let g = s
                    .neighbor
                    .surface()
                    .jet_ordered(uv[0], uv[1], order)
                    .unwrap();
                let c = [NormalAlignment::Same, NormalAlignment::Opposite]
                    .map(|n| compare_ordered(&e, &g, n, order).unwrap());
                let c = if c[1].normal_angle_deg < c[0].normal_angle_deg {
                    c[1]
                } else {
                    c[0]
                };
                worst[0] = worst[0].max(c.position_gap_mm);
                worst[1] = worst[1].max(c.normal_angle_deg.unwrap_or(0.));
                worst[2] = worst[2].max(c.shape_operator_gap.unwrap_or(0.));
            }
            worst
        })
        .collect()
}
/// Every proved bound must dominate the actual original-support residual.
fn assert_dominates(b: &SegmentContinuityBound, a: [f64; 3], tag: &str) {
    println!("{tag}: actual={a:?} proved={b:?}");
    assert!(b.within_gates());
    // Slack is the f64 evaluation error of the independent reference.
    assert!(b.position_mm + 1e-13 >= a[0], "{tag}");
    assert!(b.normal_angle_deg.unwrap_or(0.) + 1e-10 >= a[1], "{tag}");
    assert!(b.shape_operator_gap.unwrap_or(0.) + 1e-12 >= a[2], "{tag}");
}
/// Candidate below the arc: the native strip, bent in its interior only.
fn candidate(face: &FreeTrimRegion, depth: f64) -> Surface {
    let s = trim_edge_strip(face, 0, 0, [0., 1.], [0., -depth]).unwrap();
    with_poles(&elevated(s, Direction::V), |i, j, q| {
        if j == 1 && i == 2 {
            q[2] -= 0.02;
        }
        if j == 2 && i == 3 {
            q[2] += 0.03;
        }
    })
}
fn parent(weight: f64) -> UvCurve {
    arc(&[[0.2, 0.3], [0.5, 0.2], [0.8, 0.3]], &[1., weight, 1.])
}

#[test]
fn nonzero_parent_residuals_are_bounded_on_the_original_arcs() {
    for weight in [1., 0.65] {
        let whole = parent(weight);
        let (l, r) = whole.split_bezier(0.4).unwrap();
        // A real 2e-13 defect of one original control point, far above
        // roundoff and below the unchanged 1e-12 parent admission gate.
        let mut p = r.poles().to_vec();
        p[1][1] += 2e-13;
        let bent = arc(&p, r.weights());
        let face = region(support(), vec![l, bent]);
        let plain = region(support(), vec![whole]);
        for order in 0..=2 {
            let s = segs(&face, 2, order);
            let cert = certify_trim_side(&s, false).unwrap();
            assert!(cert.max_uv_deviation_bound() > 5e-14);
            let side = SegmentedTrimMatch::new(Edge::VMin, &s, false, [0., 0.1]);
            let out = match_segmented_neighbors(&candidate(&plain, 0.1), &[], &[], &[side], DOWN)
                .unwrap();
            let truth = actual(&out, &s, order);
            for (k, a) in truth.iter().enumerate() {
                let b = &out.sides[0].segments[k].proved;
                assert_dominates(b, *a, &format!("w={weight} G{order} segment {k}"));
            }
        }
    }
}

#[test]
fn proof_separates_surfaces_just_inside_and_outside_each_gate() {
    // Plane z = 0; the plate edge at x = 50 is moved or tilted by exactly
    // known amounts. Bounds must be both safe and useful.
    let flat = Surface::new(
        bezier(1),
        bezier(1),
        vec![
            [0., 0., 0.],
            [100., 0., 0.],
            [0., 100., 0.],
            [100., 100., 0.],
        ],
        vec![1.; 4],
    )
    .unwrap();
    let ring = vec![
        line([0., 0.], [0.5, 0.]),
        line([0.5, 0.], [0.5, 0.3]),
        line([0.5, 0.3], [0.5, 1.]),
        line([0.5, 1.], [0., 1.]),
        line([0., 1.], [0., 0.]),
    ];
    let face = FreeTrimRegion::new(flat.clone(), ring, vec![]).unwrap();
    let plate = elevated(
        restrict_surface(&flat, [[0.5, 1.], [0., 1.]]).unwrap(),
        Direction::U,
    );
    let run = |s: &Surface, order| {
        let mut segments = segs(&face, 3, order);
        segments.remove(0);
        let side = SegmentedTrimMatch::new(Edge::UMin, &segments, false, [-0.5, 0.]);
        certify_segmented_continuity(s, &side)
    };
    let refused = |r: Result<Vec<SegmentContinuityBound>, SegmentedMatchError>| match r {
        Err(SegmentedMatchError::ContinuityNotProved { bound, .. }) => bound,
        other => panic!("{other:?}"),
    };

    let lifted = |d: f64| with_poles(&plate, |_, _, q| q[2] += d);
    let b = run(&lifted(0.9999e-8), 0).unwrap();
    assert!(b
        .iter()
        .all(|b| (0.9999e-8..=1e-8).contains(&b.position_mm)));
    assert!(refused(run(&lifted(1.0001e-8), 0)).position_mm > 1e-8);

    // First interior row raised by h: slope h / (50/5) at the edge.
    let tilted = |deg: f64| {
        with_poles(&plate, |i, _, q| {
            if i > 0 {
                q[2] += 10. * i as f64 * deg.to_radians().tan();
            }
        })
    };
    let b = run(&tilted(0.0999), 1).unwrap();
    assert!(b
        .iter()
        .all(|b| (0.0999..=0.1).contains(&b.normal_angle_deg.unwrap())));
    let b = refused(run(&tilted(0.1001), 1));
    assert!((0.1001..0.1002).contains(&b.normal_angle_deg.unwrap()));

    // Second row raised by h: z_xx = 5*4*h/50^2, the normal unchanged.
    let curved = |k: f64| {
        with_poles(&plate, |i, _, q| {
            if i == 2 {
                q[2] += k * 125.;
            }
        })
    };
    let b = run(&curved(0.999e-7), 2).unwrap();
    assert!(b
        .iter()
        .all(|b| (0.999e-7..=1e-7).contains(&b.shape_operator_gap.unwrap())));
    let b = refused(run(&curved(1.001e-7), 2));
    assert!((1.001e-7..1.002e-7).contains(&b.shape_operator_gap.unwrap()));
    // The same curved surface is legitimately G1.
    assert!(run(&curved(1.001e-7), 1).is_ok());
}

#[test]
fn large_dynamic_weights_are_proved_or_refused_but_never_assumed() {
    // Unrelated gauges give each stored arc up to 1e6 weight range.
    let whole = parent(0.65);
    let plain = region(support(), vec![whole.clone()]);
    let (l, r) = whole.split_bezier(0.4).unwrap();
    for gauge in [[1e3, 1e-3], [1e-3, 1e3], [30., 40.]] {
        let face = region(
            support(),
            vec![regauge(&l, gauge[0]), regauge(&r, gauge[1])],
        );
        let s = segs(&face, 2, 2);
        let side = SegmentedTrimMatch::new(Edge::VMin, &s, false, [0., 0.1]);
        let out = match_segmented_neighbors(&candidate(&plain, 0.1), &[], &[], &[side], DOWN)
            .unwrap_or_else(|e| panic!("{gauge:?}: {e:?}"));
        for (k, a) in actual(&out, &s, 2).iter().enumerate() {
            let b = &out.sides[0].segments[k].proved;
            assert_dominates(b, *a, &format!("gauge {gauge:?} segment {k}"));
        }
    }
    // Support weights spanning 1e6 leave no usable enclosure of the parent
    // lift; the answer must be a typed refusal.
    let base = support();
    let mut w = vec![1.; 9];
    w[4] = 1e-6;
    let wild = Surface::new(bezier(2), bezier(2), base.poles().to_vec(), w).unwrap();
    let face = region(wild, vec![l, r]);
    let s = segs(&face, 2, 2);
    let e = certify_trim_side(&s, false).unwrap_err();
    assert!(matches!(e, SegmentedSideIssue::Geometry(_)), "{e:?}");
}

#[test]
fn degenerate_candidate_gauges_are_typed_refusals() {
    let whole = parent(1.);
    let (l, r) = whole.split_bezier(0.5).unwrap();
    let face = region(support(), vec![l, r]);
    let plain = region(support(), vec![whole]);
    let s = segs(&face, 2, 0);
    let side = SegmentedTrimMatch::new(Edge::VMin, &s, false, [0., 0.1]);
    let good = candidate(&plain, 0.1);
    let nu = good.axes().0.pole_count();
    let mut seen = [false; 2];
    // Same edge under t -> c t / (1 - t + c t), i.e. weights times c^i.
    for c in [1e-3, 1e-1, 1e1, 1e3, 1e-7, 1e7] {
        let w = (0..good.poles().len())
            .map(|k| good.weights()[k] * f64::powi(c, (k % nu) as i32))
            .collect::<Vec<f64>>();
        let max = w.iter().copied().fold(0., f64::max);
        let Ok(edge) = Surface::new(
            good.axes().0.clone(),
            good.axes().1.clone(),
            good.poles().to_vec(),
            w.iter().map(|x| x / max).collect(),
        ) else {
            continue;
        };
        match certify_segmented_continuity(&edge, &side) {
            // Rescaling weights of a degree-8 edge is a pure gauge change.
            Ok(b) => {
                seen[0] = true;
                assert!(b.iter().all(|b| b.within_gates()));
            }
            Err(SegmentedMatchError::Side {
                issue:
                    SegmentedSideIssue::DegenerateGauge { .. }
                    | SegmentedSideIssue::DegenerateSegment { .. }
                    | SegmentedSideIssue::NotOneRationalArc { .. },
                ..
            }) => seen[1] = true,
            Err(e) => panic!("gauge {c}: {e:?}"),
        }
    }
    println!("accepted / refused gauges seen: {seen:?}");
    assert!(seen[0]);

    // Straight edge whose own weights put all speed at one end.
    let flat = Surface::new(
        bezier(1),
        bezier(1),
        vec![[0., 0., 0.], [10., 0., 0.], [0., 10., 0.], [10., 10., 0.]],
        vec![1.; 4],
    )
    .unwrap();
    let bottom = vec![line([0.1, 0.5], [0.5, 0.5]), line([0.5, 0.5], [0.9, 0.5])];
    let face = region(flat, bottom);
    let s = segs(&face, 2, 0);
    let side = SegmentedTrimMatch::new(Edge::VMin, &s, false, [0., 0.3]);
    let edge = |w: f64| {
        Surface::new(
            bezier(1),
            bezier(1),
            vec![[1., 5., 0.], [9., 5., 0.], [1., 1., 0.], [9., 1., 0.]],
            vec![1., w, 1., w],
        )
        .unwrap()
    };
    assert!(certify_segmented_continuity(&edge(1e-3), &side).is_ok());
    for w in [1e-7, 1e-11] {
        assert!(
            matches!(
                certify_segmented_continuity(&edge(w), &side),
                Err(SegmentedMatchError::Side {
                    issue: SegmentedSideIssue::DegenerateSegment { .. },
                    ..
                })
            ),
            "{w}"
        );
    }
}

/// Twisted ruled support over [0,10]^2 whose U speed falls to 10e mm at
/// u = 0.5: regular for e > 0, singular for e = 0.
fn pinched(e: f64) -> Surface {
    // Symmetric cubic x(u) with x'(1/2) = (3/4)(20 - 2a) = 10e.
    let a = 10. - 20. * e / 3.;
    let xs = [0., a, 10. - a, 10.];
    let mut p = vec![];
    for y in [0., 10.] {
        for x in xs {
            p.push([x, y, 0.005 * x * y]);
        }
    }
    Surface::new(bezier(3), bezier(1), p, vec![1.; 8]).unwrap()
}

#[test]
fn near_singular_support_is_proved_or_refused() {
    let mut accepted = 0;
    for e in [0.5, 1e-2, 1e-4, 1e-8] {
        let s0 = pinched(e);
        let speed = s0.jet(0.5, 0.).unwrap()[1][0][0];
        assert!((speed - 10. * e).abs() < 1e-14);
        let bottom = vec![line([0.1, 0.5], [0.4, 0.5]), line([0.4, 0.5], [0.9, 0.5])];
        let face = region(s0.clone(), bottom);
        let s = segs(&face, 2, 2);
        let side = SegmentedTrimMatch::new(Edge::VMin, &s, false, [0., 0.4]);
        let plain = region(s0, vec![line([0.1, 0.5], [0.9, 0.5])]);
        let r = trim_edge_strip(&plain, 0, 0, [0., 1.], [0., -0.4])
            .map(|c| certify_segmented_continuity(&elevated(c, Direction::V), &side));
        println!("pinch e={e:e} speed={speed:e}: {r:?}");
        match r.unwrap() {
            Ok(b) => {
                accepted += 1;
                assert!(b.iter().all(|b| b.within_gates()));
            }
            Err(SegmentedMatchError::ContinuityNotProved { bound, .. }) => {
                assert!(!bound.within_gates());
            }
            Err(e) => panic!("{e:?}"),
        }
    }
    assert!(accepted >= 2);
    // Exactly singular on the arc: no normal exists, so G1 cannot hold.
    let s0 = pinched(0.);
    let bottom = vec![line([0.1, 0.5], [0.4, 0.5]), line([0.4, 0.5], [0.9, 0.5])];
    let face = region(s0.clone(), bottom);
    let plain = region(s0, vec![line([0.1, 0.5], [0.9, 0.5])]);
    let c = trim_edge_strip(&plain, 0, 0, [0., 1.], [0., -0.4]).unwrap();
    for order in [1, 2] {
        let s = segs(&face, 2, order);
        let side = SegmentedTrimMatch::new(Edge::VMin, &s, false, [0., 0.4]);
        assert!(certify_segmented_continuity(&c, &side).is_err());
    }
}

/// Support with one interior U knot; `p` is its continuity there plus one.
fn knotted(p: usize, bend: f64) -> Surface {
    let axis = Axis::new(p, [vec![0.; p + 1], vec![0.5], vec![1.; p + 1]].concat()).unwrap();
    let n = axis.pole_count();
    let mut poles = vec![];
    for y in [0., 5., 10.] {
        for i in 0..n {
            let g = axis.knots()[i + 1..=i + p].iter().sum::<f64>() / p as f64;
            poles.push([10. * g, y, if i + 1 == n { bend } else { 0.02 * y }]);
        }
    }
    let w = vec![1.; poles.len()];
    Surface::new(axis, bezier(2), poles, w).unwrap()
}

#[test]
fn curved_arcs_crossing_support_knots_are_proved_on_every_touched_cell() {
    for (p, order) in [(3, 2), (3, 1), (2, 1)] {
        for weight in [1., 0.7] {
            let whole = parent(weight);
            // The support knot u = 1/2 lies inside the first segment.
            let (l, r) = whole.split_bezier(0.65).unwrap();
            let face = region(knotted(p, 1.5), vec![l, r]);
            let plain = region(knotted(p, 1.5), vec![whole]);
            let s = segs(&face, 2, order);
            let side = SegmentedTrimMatch::new(Edge::VMin, &s, false, [0., 0.15]);
            let out = match_segmented_neighbors(&candidate(&plain, 0.15), &[], &[], &[side], DOWN)
                .unwrap_or_else(|e| panic!("p={p} G{order} w={weight}: {e:?}"));
            for (k, a) in actual(&out, &s, order).iter().enumerate() {
                let b = &out.sides[0].segments[k].proved;
                assert_dominates(b, *a, &format!("p={p} G{order} w={weight} segment {k}"));
            }
        }
    }
    // The biquadratic support is only C1 at its knot: no G2 may be claimed.
    let whole = parent(1.);
    let (l, r) = whole.split_bezier(0.65).unwrap();
    let face = region(knotted(2, 1.5), vec![l, r]);
    let plain = region(knotted(2, 1.5), vec![whole]);
    let s = segs(&face, 2, 2);
    let side = SegmentedTrimMatch::new(Edge::VMin, &s, false, [0., 0.15]);
    let c = candidate(&plain, 0.15);
    assert!(match_segmented_neighbors(&c, &[], &[], &[side], DOWN).is_err());
    // And directly by the proof, without the solver's own knot check.
    let strip = trim_edge_strip(&plain, 0, 0, [0., 1.], [0., -0.15]).unwrap();
    assert!(certify_segmented_continuity(&strip, &side).is_err());
}

#[test]
fn oblique_knot_crossing_through_the_auxiliary_strip_is_proved() {
    // The offset itself crosses the knot line, so the solver uses its
    // auxiliary jet strip. The proof uses the original support only.
    let (a, b) = ([0.3, 0.3], [0.7, 0.45]);
    let on = |t: f64| [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])];
    let split = on(0.6);
    for (p, order) in [(3, 1), (5, 2)] {
        let s0 = knotted(p, 1.5);
        let face = region(s0.clone(), vec![line(a, split), line(split, b)]);
        let whole = region(s0, vec![line(a, b)]);
        let s = segs(&face, 2, order);
        let offset = [0.05, 0.15];
        let strip =
            witness_x::boundary::trim_edge_jet_strip(&whole, 0, 0, [0., 1.], [-0.05, -0.15], order)
                .unwrap();
        let c = with_poles(&elevated(strip, Direction::V), |i, j, q| {
            if j == 2 && i == 2 {
                q[2] += 0.03;
            }
        });
        let side = SegmentedTrimMatch::new(Edge::VMin, &s, false, offset);
        let out = match_segmented_neighbors(&c, &[], &[], &[side], DOWN)
            .unwrap_or_else(|e| panic!("G{order}: {e:?}"));
        assert!(out.sides[0].segments[0].report.used_auxiliary_jet_strip);
        for (k, a) in actual(&out, &s, order).iter().enumerate() {
            let b = &out.sides[0].segments[k].proved;
            assert_dominates(b, *a, &format!("auxiliary G{order} segment {k}"));
        }
    }
}

#[test]
fn nontrivial_seam_charts_and_widths_are_part_of_the_proof() {
    // Different physical strip width: the scale must be right, and a wrong
    // one may only cause a refusal.
    let whole = parent(1.);
    let (l, r) = whole.split_bezier(0.4).unwrap();
    let face = region(support(), vec![l, r]);
    let plain = region(support(), vec![whole]);
    let s = segs(&face, 2, 2);
    let mut side = SegmentedTrimMatch::new(Edge::VMin, &s, false, [0., 0.05]);
    side.map.scale = 2.;
    let out = match_segmented_neighbors(&candidate(&plain, 0.1), &[], &[], &[side], DOWN).unwrap();
    for (k, a) in actual(&out, &s, 2).iter().enumerate() {
        assert_dominates(&out.sides[0].segments[k].proved, *a, "scale 2");
    }
    side.widths = [2., 1.];
    side.map.scale = 1.;
    side.map.acceleration = 0.1;
    side.shear = [0.02, -0.03];
    let r = match_segmented_neighbors(&candidate(&plain, 0.1), &[], &[], &[side], DOWN);
    match r {
        Ok(out) => {
            for (k, a) in actual(&out, &s, 2).iter().enumerate() {
                assert_dominates(&out.sides[0].segments[k].proved, *a, "sheared");
            }
        }
        // All four boundaries stay locked, so end shear can be infeasible.
        Err(e) => {
            println!("sheared: {e:?}");
            assert!(matches!(e, SegmentedMatchError::Match(_)));
        }
    }
}
