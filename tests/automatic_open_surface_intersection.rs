use witness_x::{
    intersection::{
        discover_regular_open_surface_pair, trace_regular_open_surface_pair, BoundarySide,
        LoopTraceStatus, OpenBoundaryContact, RegularOpenBranch, RegularOpenDiscoveryStatus,
        RegularOpenError, RegularOpenTraceOptions, TraceAxis,
    },
    nurbs::{Axis, Surface},
};

fn axis(d: usize, lo: f64, hi: f64) -> Axis {
    Axis::new(d, [vec![lo; d + 1], vec![hi; d + 1]].concat()).unwrap()
}
fn project(p: [f64; 3]) -> ([f64; 3], f64) {
    let w = 1. + 0.25 * p[0] + 0.125 * p[1];
    (p.map(|v| v / w), w)
}
fn rational(u: Axis, v: Axis, points: Vec<[f64; 3]>) -> Surface {
    let (p, w) = points.into_iter().map(project).unzip();
    Surface::new(u, v, p, w).unwrap()
}
fn h_value(h: [f64; 3], u: f64) -> f64 {
    h[0] * (1. - u).powi(2) + 2. * h[1] * u * (1. - u) + h[2] * u * u
}
fn z_value(s: f64, t: f64) -> f64 {
    0.25 + 0.125 * s + 0.25 * t * t + 0.125 * s * t
}
fn reference(h: [f64; 3], u: f64, reversed: bool) -> ([f64; 3], [f64; 4]) {
    let t = h_value(h, u);
    let s = u - 0.25 * t;
    let z = z_value(s, t);
    let native = [
        -2. + 5. * u,
        7. + 2. * z,
        10. + 4. * if reversed { 1. - s } else { s },
        -4. + 3. * t,
    ];
    (project([u, t, z]).0, native)
}
fn fixtures(h: [f64; 3], reverse_b: bool) -> (Surface, Surface) {
    // A is a curved vertical rational sheet, not a height graph
    // over XY. B is a nonplanar rational patch with independent
    // affine-skew native coordinates; actual surfaces contain
    // positive nonunit weights and differing native domains.
    let a = rational(
        axis(2, -2., 3.),
        axis(1, 7., 9.),
        (0..2)
            .flat_map(|j| (0..3).map(move |i| [i as f64 / 2., h[i], j as f64]))
            .collect(),
    );
    let b = rational(
        axis(2, 10., 14.),
        axis(2, -4., -1.),
        (0..3)
            .flat_map(|j| {
                (0..3).map(move |i| {
                    let s = if reverse_b {
                        1. - i as f64 / 2.
                    } else {
                        i as f64 / 2.
                    };
                    let t = j as f64 / 2.;
                    [
                        s + 0.25 * t,
                        t,
                        0.25 + 0.125 * s + 0.25 * if j == 2 { 1. } else { 0. } + 0.125 * s * t,
                    ]
                })
            })
            .collect(),
    );
    (a, b)
}
fn gap(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.into_iter()
        .zip(b)
        .fold(0.0_f64, |m, (x, y)| m.hypot(x - y))
}
fn root_u(h: [f64; 3]) -> f64 {
    // Independent exact-base-profile root for the B.s=0 boundary.
    let (mut l, mut r) = (0., 1.);
    for _ in 0..60 {
        let u = (l + r) * 0.5;
        if u < 0.25 * h_value(h, u) {
            l = u;
        } else {
            r = u;
        }
    }
    (l + r) * 0.5
}
fn verify(
    a: &Surface,
    b: &Surface,
    h: [f64; 3],
    rev: bool,
    branch: &RegularOpenBranch,
) -> (usize, f64, f64) {
    assert!(branch.samples.len() > 8 && branch.segments.len() > 4);
    assert!(branch.max_lift_gap_bound_mm <= 1e-7);
    assert!(branch.max_join_derivative_gap <= 1e-7);
    let expected_contacts = [
        OpenBoundaryContact {
            axis: TraceAxis::BU,
            side: if rev {
                BoundarySide::Upper
            } else {
                BoundarySide::Lower
            },
            native_value: if rev { 14. } else { 10. },
        },
        OpenBoundaryContact {
            axis: TraceAxis::AU,
            side: BoundarySide::Upper,
            native_value: 3.,
        },
    ];
    let endpoints = [&branch.start, &branch.end];
    for contact in expected_contacts {
        assert!(
            endpoints.iter().any(|e| e.contacts.contains(&contact)),
            "contacts {:?}",
            endpoints
        );
    }
    let expected = [reference(h, root_u(h), rev), reference(h, 1., rev)];
    for (p, native) in expected {
        assert!(endpoints.iter().any(|e| {
            let s = e.sample.sample;
            let uv = [s.a_uv[0], s.a_uv[1], s.b_uv[0], s.b_uv[1]];
            gap(s.xyz_a, p) < 1e-8
                && gap(s.xyz_b, p) < 1e-8
                && uv
                    .into_iter()
                    .zip(native)
                    .all(|(a, b)| (a - b).abs() < 1e-7)
        }));
    }
    let first = &branch.segments[0];
    let last = branch.segments.last().unwrap();
    assert_eq!(first.a.poles()[0], branch.start.sample.sample.a_uv);
    assert_eq!(first.b.poles()[0], branch.start.sample.sample.b_uv);
    assert_eq!(
        *last.a.poles().last().unwrap(),
        branch.end.sample.sample.a_uv
    );
    assert_eq!(
        *last.b.poles().last().unwrap(),
        branch.end.sample.sample.b_uv
    );
    let (mut count, mut max, mut max_ref) = (0, 0.0_f64, 0.0_f64);
    for (i, seg) in branch.segments.iter().enumerate() {
        assert_eq!(seg.a.axis().domain(), seg.b.axis().domain());
        let [l, r] = seg.a.axis().domain();
        if i > 0 {
            let prev = &branch.segments[i - 1];
            assert_eq!(prev.a.axis().domain()[1], l);
            assert_eq!(prev.a.poles().last(), seg.a.poles().first());
            assert_eq!(prev.b.poles().last(), seg.b.poles().first());
        }
        for k in 0..17 {
            let t = l + (r - l) * (k as f64 + 0.31) / 17.;
            let u = seg.a.jet(t).unwrap()[0];
            let v = seg.b.jet(t).unwrap()[0];
            let p = a.jet_ordered(u[0], u[1], 0).unwrap()[0][0];
            let q = b.jet_ordered(v[0], v[1], 0).unwrap()[0][0];
            let g = gap(p, q);
            assert!(g <= seg.evidence.lift_gap_bound_mm);
            let (refer, native) = reference(h, (u[0] + 2.) / 5., rev);
            let ref_gap = gap(p, refer).max(gap(q, refer));
            // Independent exact-base-profile sample check, not claimed
            // as an interval or all-component theorem.
            assert!(ref_gap <= 5e-7);
            assert!((v[0] - native[2]).abs() < 5e-6 && (v[1] - native[3]).abs() < 5e-6);
            max = max.max(g);
            max_ref = max_ref.max(ref_gap);
            count += 2;
        }
    }
    (count, max, max_ref)
}

#[test]
fn automatically_traces_native_rational_open_branch_to_different_source_boundaries() {
    let mut count = 0;
    let mut max = 0.0_f64;
    let mut reference_gap = 0.0_f64;
    let mut whole_bound = 0.0_f64;
    let mut join = 0.0_f64;
    let mut gauge_changes = 0;
    for (h, rev) in [([0.125, 0.25, 0.625], false), ([0.75, 0.125, 0.5], true)] {
        let (a, b) = fixtures(h, rev);
        let original = (a.clone(), b.clone());
        assert!(a.weights().iter().any(|w| *w != 1.) && b.weights().iter().any(|w| *w != 1.));
        let mut seed = reference(h, 0.55, rev).1;
        seed[1] += 0.001; // nearby seed, not already exact
        let options = RegularOpenTraceOptions::default();
        let branch = trace_regular_open_surface_pair(&a, &b, seed, options).unwrap();
        let (n, g, r) = verify(&a, &b, h, rev, &branch);
        count += n;
        max = max.max(g);
        reference_gap = reference_gap.max(r);
        whole_bound = whole_bound.max(branch.max_lift_gap_bound_mm);
        join = join.max(branch.max_join_derivative_gap);
        gauge_changes += branch
            .samples
            .windows(2)
            .filter(|w| w[0].gauge != w[1].gauge)
            .count();
        let mut reverse = options;
        reverse.trace.reverse = true;
        let backwards = trace_regular_open_surface_pair(&a, &b, seed, reverse).unwrap();
        assert_eq!(branch.start.contacts, backwards.end.contacts);
        assert_eq!(branch.end.contacts, backwards.start.contacts);
        assert!(
            gap(
                branch.start.sample.sample.xyz_a,
                backwards.end.sample.sample.xyz_a
            ) < 1e-8
        );
        assert!(
            gap(
                branch.end.sample.sample.xyz_a,
                backwards.start.sample.sample.xyz_a
            ) < 1e-8
        );
        // This fixture also exercises automatic discovery with no caller
        // selected seed, gauge or target boundary.
        let discovered = discover_regular_open_surface_pair(&a, &b, options).unwrap();
        assert_eq!(discovered.status, RegularOpenDiscoveryStatus::BranchFound);
        assert!(!discovered.seed_report.seeds.is_empty());
        let branch = discovered.branch.as_ref().unwrap();
        let (n, g, r) = verify(&a, &b, h, rev, branch);
        count += n;
        max = max.max(g);
        reference_gap = reference_gap.max(r);
        whole_bound = whole_bound.max(branch.max_lift_gap_bound_mm);
        join = join.max(branch.max_join_derivative_gap);
        gauge_changes += branch
            .samples
            .windows(2)
            .filter(|w| w[0].gauge != w[1].gauge)
            .count();
        assert_eq!((a, b), original);
    }
    println!("GENERIC RATIONAL OPEN INTERSECTION {count} original chart checks, paired {max:e}, analytical sample {reference_gap:e}, whole-bound {whole_bound:e}, join {join:e}, dynamic gauge changes {gauge_changes}");
}

#[test]
fn conservative_dispositions_for_closed_tangent_separated_and_budget() {
    let h = [0.125, 0.25, 0.625];
    let (a, b) = fixtures(h, false);
    let seed = reference(h, 0.5, false).1;
    let mut tiny = RegularOpenTraceOptions::default();
    tiny.trace.max_samples = 2;
    assert!(matches!(
        trace_regular_open_surface_pair(&a, &b, seed, tiny),
        Err(RegularOpenError::TraceIncomplete {
            status: LoopTraceStatus::BudgetExhausted,
            ..
        })
    ));
    let same = trace_regular_open_surface_pair(
        &a,
        &a,
        [0., 8., 0., 8.],
        RegularOpenTraceOptions::default(),
    );
    assert!(matches!(
        same,
        Err(RegularOpenError::TraceIncomplete {
            status: LoopTraceStatus::SingularOrTangential,
            ..
        })
    ));
    let far = Surface::new(
        b.axes().0.clone(),
        b.axes().1.clone(),
        b.poles().iter().map(|p| [p[0], p[1], p[2] + 20.]).collect(),
        b.weights().to_vec(),
    )
    .unwrap();
    let result =
        discover_regular_open_surface_pair(&a, &far, RegularOpenTraceOptions::default()).unwrap();
    assert_eq!(result.status, RegularOpenDiscoveryStatus::Separated);
    assert!(result.branch.is_none());
    // Closed circle branch must not be arbitrarily cut or mislabeled open.
    let q = [1., -1., 1.];
    let bowl = Surface::new(
        axis(2, 0., 1.),
        axis(2, 0., 1.),
        (0..3)
            .flat_map(|j| (0..3).map(move |i| [i as f64 - 1., j as f64 - 1., q[i] + q[j]]))
            .collect(),
        vec![1.; 9],
    )
    .unwrap();
    let plane = Surface::new(
        axis(1, 0., 1.),
        axis(1, 0., 1.),
        vec![
            [-1., -1., 0.25],
            [1., -1., 0.25],
            [-1., 1., 0.25],
            [1., 1., 0.25],
        ],
        vec![1.; 4],
    )
    .unwrap();
    let closed = trace_regular_open_surface_pair(
        &bowl,
        &plane,
        [0.75, 0.5, 0.75, 0.5],
        RegularOpenTraceOptions::default(),
    );
    assert!(matches!(
        closed,
        Err(RegularOpenError::ClosedOrRevisited { .. })
    ));
    let multi = Surface::new(
        Axis::new(1, vec![0., 0., 0.5, 1., 1.]).unwrap(),
        axis(1, 0., 1.),
        vec![
            [0., 0., 0.],
            [0.5, 0., 0.],
            [1., 0., 0.],
            [0., 1., 0.],
            [0.5, 1., 0.],
            [1., 1., 0.],
        ],
        vec![1.; 6],
    )
    .unwrap();
    assert!(matches!(
        trace_regular_open_surface_pair(
            &multi,
            &plane,
            [0.5; 4],
            RegularOpenTraceOptions::default()
        ),
        Err(RegularOpenError::UnsupportedSupport)
    ));
}

#[test]
fn simultaneous_original_domain_contacts_are_independently_pinned_or_refused() {
    let a = Surface::new(
        axis(1, 0., 1.),
        axis(1, 0., 1.),
        vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [1., 1., 0.]],
        vec![1.; 4],
    )
    .unwrap();
    let vertical = |offset: f64| {
        Surface::new(
            axis(1, 0., 1.),
            axis(1, 0., 1.),
            vec![
                [offset, 0.5, -1.],
                [1. + offset, 0.5, -1.],
                [offset, 0.5, 1.],
                [1. + offset, 0.5, 1.],
            ],
            vec![1.; 4],
        )
        .unwrap()
    };
    let b = vertical(0.);
    let branch = trace_regular_open_surface_pair(
        &a,
        &b,
        [0.5, 0.5, 0.5, 0.5],
        RegularOpenTraceOptions::default(),
    )
    .unwrap();
    for endpoint in [&branch.start, &branch.end] {
        assert_eq!(endpoint.contacts.len(), 2);
        assert!(endpoint.contacts.iter().any(|c| c.axis == TraceAxis::AU));
        assert!(endpoint.contacts.iter().any(|c| c.axis == TraceAxis::BU));
        assert_eq!(endpoint.contacts[0].side, endpoint.contacts[1].side);
    }
    // The two domain hits are now very close but physically distinct.
    // A tighter local position target prevents treating the alternate
    // boundary as the same root; this ambiguous close event must not
    // be reported as a bit-exact simultaneous source contact.
    let b = vertical(5e-11);
    let mut opts = RegularOpenTraceOptions::default();
    opts.trace.tolerance_mm = 1e-12;
    let result = trace_regular_open_surface_pair(&a, &b, [0.5, 0.5, 0.5 - 5e-11, 0.5], opts);
    assert!(
        matches!(result, Err(RegularOpenError::AmbiguousBoundary { .. })),
        "{result:?}"
    );
}
