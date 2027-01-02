//! Whole-support deviation of two rational surfaces in one chart. Expected
//! values are known in closed form. Stations only corroborate.
use witness_x::{
    nurbs::{Axis, Surface},
    refine::{insert_knot, remove_knot, surface_deviation_bound, Direction},
    support_error::{
        certify_surface_deviation, SupportErrorError, SupportErrorOptions, SupportErrorReport,
        MAX_DEVIATION_MM, MAX_SUPPORT_CELLS,
    },
    Point,
};

type Verdict = Result<SupportErrorReport, SupportErrorError>;
fn limit(limit_mm: f64) -> SupportErrorOptions {
    SupportErrorOptions {
        limit_mm,
        ..Default::default()
    }
}
fn solve(a: &Surface, b: &Surface) -> Verdict {
    certify_surface_deviation(a, b, &SupportErrorOptions::default())
}
fn clamped(p: usize, inner: &[f64], [a, b]: [f64; 2]) -> Axis {
    Axis::new(p, [&vec![a; p + 1][..], inner, &vec![b; p + 1]].concat()).unwrap()
}
fn surface(u: &Axis, v: &Axis, f: impl Fn(usize, usize) -> (Point, f64)) -> Surface {
    let n = u.pole_count();
    let at = |k| f(k % n, k / n);
    let (q, w) = (0..n * v.pole_count()).map(at).unzip();
    Surface::new(u.clone(), v.clone(), q, w).unwrap()
}
fn changed(s: &Surface, f: impl Fn(usize, &mut Point, &mut f64)) -> Surface {
    let (mut q, mut w) = (s.poles().to_vec(), s.weights().to_vec());
    for k in 0..q.len() {
        f(k, &mut q[k], &mut w[k]);
    }
    let (u, v) = s.axes();
    Surface::new(u.clone(), v.clone(), q, w).unwrap()
}
fn gap(a: &Surface, b: &Surface, [u, v]: [f64; 2]) -> f64 {
    let p = a.jet_ordered(u, v, 0).unwrap()[0][0];
    let q = b.jet_ordered(u, v, 0).unwrap()[0][0];
    (0..3).map(|k| (p[k] - q[k]).powi(2)).sum::<f64>().sqrt()
}
/// Consistency of a report, and stations that must not contradict it.
fn check(a: &Surface, b: &Surface, r: &SupportErrorReport, slack: f64) {
    assert!(r.witness.lower_mm <= r.upper_bound_mm);
    let max = r.cells.iter().map(|c| c.upper_mm).fold(0., f64::max);
    assert_eq!(max, r.upper_bound_mm);
    let min = r.cells.iter().map(|c| c.denominator_lower);
    assert_eq!(min.fold(f64::INFINITY, f64::min), r.denominator_lower);
    assert!(r.denominator_lower > 0. && r.cells_used >= r.cells.len());
    let (u, v) = a.axes();
    for j in 0..=24 {
        for i in 0..=24 {
            let at = |x: &Axis, i: usize| {
                let [lo, hi] = x.domain();
                (lo + (hi - lo) * i as f64 / 24.).min(hi)
            };
            assert!(gap(a, b, [at(u, i), at(v, j)]) <= r.upper_bound_mm + slack);
        }
    }
    assert!(gap(a, b, r.witness.uv) + slack >= r.witness.lower_mm);
    for c in &r.cells {
        for (k, axes) in [a.axes(), b.axes()].into_iter().enumerate() {
            let span = [c.first_span, c.second_span][k];
            for (d, x) in [axes.0, axes.1].into_iter().enumerate() {
                let [lo, hi] = c.knots[d];
                assert!(x.knots()[span[d]] <= lo && lo < hi && hi <= x.knots()[span[d] + 1]);
                let [f, g] = c.fraction[d];
                assert!(0. <= f && f < g && g <= 1.);
            }
        }
    }
}
fn exceeded(r: Verdict) -> SupportErrorReport {
    match r {
        Err(SupportErrorError::Exceeded(r)) => {
            assert!(r.witness.lower_mm > r.limit_mm);
            *r
        }
        other => panic!("{other:?}"),
    }
}

// ---- dump for tools/support_error_reference.py ----

fn bits(x: &[f64]) -> String {
    let x = x.iter().map(|x| format!("\"{:016x}\"", x.to_bits()));
    format!("[{}]", x.collect::<Vec<_>>().join(","))
}
fn dump(file: &str, cases: &[(&str, &Surface, &Surface, SupportErrorOptions)]) {
    let Some(dir) = std::env::var_os("WITNESS_SUPPORT_ERROR_DUMP_DIR") else {
        return;
    };
    let side = |s: &Surface| {
        let (u, v) = s.axes();
        format!(
            "{{\"pu\":{},\"pv\":{},\"ku\":{},\"kv\":{},\"poles\":{},\"weights\":{}}}",
            u.degree(),
            v.degree(),
            bits(u.knots()),
            bits(v.knots()),
            bits(&s.poles().concat()),
            bits(s.weights())
        )
    };
    let one = |(name, a, b, o): &(&str, &Surface, &Surface, SupportErrorOptions)| {
        let (verdict, r) = match certify_surface_deviation(a, b, o) {
            Ok(r) => ("certified", r),
            Err(SupportErrorError::Exceeded(r)) => ("exceeded", *r),
            Err(SupportErrorError::Unresolved(r)) => ("unresolved", *r),
            Err(e) => panic!("{e:?}"),
        };
        let cells = r.cells.iter().map(|c| {
            format!(
                "{{\"knots\":{},\"fraction\":{},\"upper\":{},\"denominator\":{}}}",
                bits(&c.knots.concat()),
                bits(&c.fraction.concat()),
                bits(&[c.upper_mm]),
                bits(&[c.denominator_lower])
            )
        });
        format!(
            "{{\"name\":\"{name}\",\"verdict\":\"{verdict}\",\"limit\":{},\"first\":{},\
             \"second\":{},\"upper\":{},\"denominator\":{},\"witness\":{{\"knots\":{},\
             \"fraction\":{},\"lower\":{}}},\"cells\":[{}]}}",
            bits(&[r.limit_mm]),
            side(a),
            side(b),
            bits(&[r.upper_bound_mm]),
            bits(&[r.denominator_lower]),
            bits(&r.witness.knots.concat()),
            bits(&r.witness.fraction),
            bits(&[r.witness.lower_mm]),
            cells.collect::<Vec<_>>().join(",")
        )
    };
    let text: Vec<_> = cases.iter().map(one).collect();
    let path = std::path::Path::new(&dir).join(file);
    std::fs::write(path, format!("[\n{}\n]\n", text.join(",\n"))).unwrap();
}

/// A curved rational support, 3 by 2 spans, degrees 3 and 2.
fn panel(at: Point) -> Surface {
    let u = clamped(3, &[1., 3.], [0., 4.]);
    let v = clamped(2, &[0.3], [-1., 2.]);
    surface(&u, &v, |i, j| {
        let (x, y) = (20. * i as f64, 30. * j as f64);
        let z = ((i * i + 3 * j) % 7) as f64;
        let w = 1. - ((i + 2 * j) % 4) as f64 / 8.;
        ([at[0] + x, at[1] + y, at[2] + z], w)
    })
}

#[test]
fn identical_supports_deviate_by_exactly_zero() {
    for s in [panel([0.; 3]), panel([1e6 + 0.1, -3e7, 1e9])] {
        let r = certify_surface_deviation(&s, &s.clone(), &limit(0.)).unwrap();
        check(&s, &s, &r, 0.);
        assert_eq!((r.upper_bound_mm, r.witness.lower_mm), (0., 0.));
        assert_eq!((r.cells.len(), r.cells_used), (6, 6));
    }
    let s = panel([0.; 3]);
    dump("identical.json", &[("identical", &s, &s, limit(0.))]);
}

/// Inserting U = 4 by hand is exact: x = 1 with weight 3/4. Knots differ.
fn halved() -> (Surface, Surface) {
    let v = clamped(1, &[], [0., 1.]);
    let y = |j| 10. * j as f64;
    let a = surface(&clamped(1, &[], [2., 6.]), &v, |i, j| {
        ([[0., 3.][i], y(j), 0.], [1., 0.5][i])
    });
    let b = surface(&clamped(1, &[4.], [2., 6.]), &v, |i, j| {
        ([[0., 1., 3.][i], y(j), 0.], [1., 0.75, 0.5][i])
    });
    (a, b)
}

#[test]
fn an_exact_knot_insertion_deviates_by_exactly_zero() {
    let (a, b) = halved();
    assert!(surface_deviation_bound(&a, &b).is_err());
    for (a, b) in [(&a, &b), (&b, &a)] {
        let r = certify_surface_deviation(a, b, &limit(0.)).unwrap();
        check(a, b, &r, 1e-14);
        assert_eq!((r.upper_bound_mm, r.cells.len()), (0., 2));
        assert_eq!(r.cells[1].knots, [[4., 6.], [0., 1.]]);
    }
    let r = solve(&a, &b).unwrap();
    assert_eq!(
        (r.cells[1].first_span, r.cells[1].second_span),
        ([1, 1], [2, 1])
    );
    // The same poles with the plain mean x = 1.5 are another surface.
    let wrong = changed(&b, |k, p, _| {
        if k % 3 == 1 {
            p[0] = 1.5;
        }
    });
    let r = exceeded(solve(&a, &wrong));
    check(&a, &wrong, &r, 1e-12);
    assert!((r.witness.lower_mm - 0.5).abs() < 1e-12);
    dump(
        "insertion.json",
        &[
            ("exact insertion", &a, &b, limit(0.)),
            ("wrong insertion", &a, &wrong, limit(1e-8)),
        ],
    );
}

/// What the rounded refinement returns is certified, not assumed.
#[test]
fn rounded_refinements_are_certified_against_their_original() {
    let s = panel([1e4, -2e4, 300.]);
    let mut t = insert_knot(&s, Direction::U, 0.7).unwrap();
    t = insert_knot(&t, Direction::V, 1.1).unwrap();
    t = insert_knot(&t, Direction::U, 3.).unwrap();
    let r = solve(&s, &t).unwrap();
    check(&s, &t, &r, 1e-10);
    assert!(r.upper_bound_mm < 1e-10, "{}", r.upper_bound_mm);
    assert_eq!(r.cells.len(), 12);
    let back = remove_knot(&t, Direction::V, 1.1).unwrap();
    let back_report = solve(&t, &back).unwrap();
    check(&t, &back, &back_report, 1e-10);
    dump(
        "refinement.json",
        &[
            ("inserted", &s, &t, limit(1e-8)),
            ("removed", &t, &back, limit(1e-8)),
        ],
    );
}

/// 2^-28 mm is one unit in the last place at 2^24 mm.
#[test]
fn a_translated_dyadic_shift_is_measured_exactly() {
    let step = 2_f64.powi(-28);
    let o = 2_f64.powi(24);
    let s = panel([o, o, o]);
    let t = changed(&s, |_, p, _| p[2] += step);
    assert_ne!(s, t);
    let above = limit(step * (1. + 1e-13));
    let r = certify_surface_deviation(&s, &t, &above).unwrap();
    assert!(r.witness.lower_mm <= step && step <= r.upper_bound_mm);
    assert!(r.witness.lower_mm > step * (1. - 1e-14));
    // Equality is not claimed while a rounding of 1e-14 is left.
    let equal = SupportErrorOptions {
        max_cells: 100,
        ..limit(step)
    };
    let open = certify_surface_deviation(&s, &t, &equal);
    assert!(matches!(open, Err(SupportErrorError::Unresolved(_))));
    exceeded(certify_surface_deviation(
        &s,
        &t,
        &limit(step * (1. - 1e-12)),
    ));
    dump(
        "translated.json",
        &[
            ("just above the shift", &s, &t, above),
            ("at the shift", &s, &t, equal),
            ("just below the shift", &s, &t, limit(step * (1. - 1e-12))),
        ],
    );
}

/// One inner pole of a biquadratic patch moves by `d`. The deviation is zero
/// on the border and d/4 in the middle.
fn bumped(d: f64) -> (Surface, Surface) {
    let (u, v) = (clamped(2, &[], [2., 6.]), clamped(2, &[], [-3., 1.]));
    let a = surface(&u, &v, |i, j| ([10. * i as f64, 10. * j as f64, 0.], 1.));
    let b = changed(&a, |k, p, _| {
        if k == 4 {
            p[2] = d;
        }
    });
    (a, b)
}

#[test]
fn an_inner_deviation_is_decided_by_subdivision() {
    let unit = 2_f64.powi(-27);
    // The hull of the whole patch says 4 units, the truth is one.
    let (a, b) = bumped(4. * unit);
    let tight = limit(unit * (1. + 1e-13));
    let r = certify_surface_deviation(&a, &b, &tight).unwrap();
    check(&a, &b, &r, 1e-20);
    assert!(unit <= r.upper_bound_mm && r.upper_bound_mm <= tight.limit_mm);
    assert!(r.cells.len() > 1);
    let (c, d) = bumped(8. * unit);
    let r = exceeded(solve(&c, &d));
    check(&c, &d, &r, 1e-20);
    assert_eq!(r.witness.uv, [4., -1.]);
    assert!((r.witness.lower_mm / unit - 2.).abs() < 1e-14);
    // Corners alone see nothing.
    let one = SupportErrorOptions {
        max_cells: 1,
        ..Default::default()
    };
    let Err(SupportErrorError::Unresolved(r)) = certify_surface_deviation(&c, &d, &one) else {
        panic!()
    };
    assert_eq!((r.witness.lower_mm, r.cells_used), (0., 1));
    assert!(r.upper_bound_mm >= 2. * unit);
    dump(
        "inner.json",
        &[
            ("bump just below the limit", &a, &b, tight),
            ("bump over the limit", &c, &d, limit(1e-8)),
            ("bump without budget", &c, &d, one),
        ],
    );
}

/// Small changes of poles and weights of a rational support.
#[test]
fn a_rational_perturbation_is_bounded() {
    let s = panel([500., 40., -7.]);
    let near = changed(&s, |k, p, w| {
        p[k % 3] += 1e-9 * (k % 5) as f64 - 2e-9;
        *w *= 1. + 1e-11 * (k % 3) as f64;
    });
    let r = solve(&s, &near).unwrap();
    check(&s, &near, &r, 1e-11);
    assert!(r.witness.lower_mm > 1e-10);
    let far = changed(&s, |k, _, w| {
        if k == 7 {
            *w *= 1. + 1e-8;
        }
    });
    let r = exceeded(solve(&s, &far));
    check(&s, &far, &r, 1e-11);
    dump(
        "rational.json",
        &[
            ("near", &s, &near, limit(1e-8)),
            ("weight moved", &s, &far, limit(1e-8)),
        ],
    );
}

/// The largest deviation is the limit itself, at a place that halving does
/// not meet: nothing is claimed.
#[test]
fn a_maximum_at_the_limit_stays_open() {
    let (u, v) = (clamped(3, &[], [0., 1.]), clamped(1, &[], [0., 1.]));
    let a = surface(&u, &v, |i, j| ([10. * i as f64, 10. * j as f64, 0.], 1.));
    let d = 1.5e-8;
    let b = changed(&a, |k, p, _| {
        if k % 4 == 1 {
            p[2] = d;
        }
    });
    // 3 t (1-t)^2 is largest at t = 1/3.
    let o = limit(d * 4. / 9.);
    match certify_surface_deviation(&a, &b, &o) {
        Err(SupportErrorError::Unresolved(r)) => {
            check(&a, &b, &r, 1e-20);
            assert!(r.cells_used <= MAX_SUPPORT_CELLS);
            assert!(r.upper_bound_mm - r.witness.lower_mm < 1e-15);
        }
        other => panic!("{other:?}"),
    }
    solve(&a, &b).unwrap();
    dump("open.json", &[("inner maximum below", &a, &b, limit(1e-8))]);
}

/// Different degrees of the same bilinear patch.
#[test]
fn an_elevated_degree_is_the_same_support() {
    let (u, v) = (clamped(1, &[], [2., 6.]), clamped(1, &[], [0., 1.]));
    let a = surface(&u, &v, |i, j| {
        ([[0., 3.][i], 10. * j as f64, 0.], [1., 0.5][i])
    });
    let b = surface(&clamped(2, &[], [2., 6.]), &v, |i, j| {
        ([[0., 1., 3.][i], 10. * j as f64, 0.], [1., 0.75, 0.5][i])
    });
    let r = certify_surface_deviation(&a, &b, &limit(0.)).unwrap();
    assert_eq!(r.upper_bound_mm, 0.);
    dump("elevated.json", &[("elevated", &a, &b, limit(0.))]);
}

/// Parameters are compared as they are. There is no other map.
#[test]
fn other_charts_are_not_matched() {
    let (a, _) = halved();
    let (u, v) = a.axes();
    let on = |u: &Axis, v: &Axis| {
        Surface::new(
            u.clone(),
            v.clone(),
            a.poles().to_vec(),
            a.weights().to_vec(),
        )
        .unwrap()
    };
    let shifted = on(&clamped(1, &[], [2., 6_f64.next_up()]), v);
    assert_eq!(
        solve(&a, &shifted),
        Err(SupportErrorError::DomainMismatch { axis: 0 })
    );
    let scaled = on(u, &clamped(1, &[], [0., 2.]));
    assert_eq!(
        solve(&a, &scaled),
        Err(SupportErrorError::DomainMismatch { axis: 1 })
    );
    // The same set of points run backward is far away point by point.
    let order = [1, 0, 3, 2];
    let back = Surface::new(
        u.clone(),
        v.clone(),
        order.map(|k| a.poles()[k]).to_vec(),
        order.map(|k| a.weights()[k]).to_vec(),
    );
    let r = exceeded(solve(&a, &back.unwrap()));
    assert_eq!(r.witness.lower_mm, 3.);
}

#[test]
fn unusable_options_and_supports_are_refused() {
    let s = panel([0.; 3]);
    for x in [-1e-9, f64::NAN, f64::INFINITY, MAX_DEVIATION_MM.next_up()] {
        assert_eq!(
            certify_surface_deviation(&s, &s, &limit(x)),
            Err(SupportErrorError::InvalidOptions)
        );
    }
    for max_cells in [0, MAX_SUPPORT_CELLS + 1] {
        let o = SupportErrorOptions {
            max_cells,
            ..Default::default()
        };
        assert_eq!(
            certify_surface_deviation(&s, &s, &o),
            Err(SupportErrorError::InvalidOptions)
        );
    }
    let few = SupportErrorOptions {
        max_cells: 5,
        ..Default::default()
    };
    assert_eq!(
        certify_surface_deviation(&s, &s, &few),
        Err(SupportErrorError::CellLimit { cells: 6, limit: 5 })
    );
    // A support with a zero or negative weight does not exist.
    let (u, v) = s.axes();
    for w in [0., -1., f64::NAN] {
        let mut weights = s.weights().to_vec();
        weights[3] = w;
        assert!(Surface::new(u.clone(), v.clone(), s.poles().to_vec(), weights).is_err());
    }
}

/// Sizes at which squares or products leave the range of binary64.
#[test]
fn extreme_numbers_never_pass_without_proof() {
    let scaled = |x: f64| {
        changed(&panel([0.; 3]), |_, p, _| {
            *p = p.map(|c| c * x);
        })
    };
    for x in [1e-300, 1e-160, 1e160, 1e290] {
        let s = scaled(x);
        let r = certify_surface_deviation(&s, &s, &limit(0.)).unwrap();
        assert_eq!(r.upper_bound_mm, 0.);
        let t = changed(&s, |k, p, _| {
            if k == 0 {
                p[0] = x;
            }
        });
        match solve(&s, &t) {
            Ok(r) => assert!(x < 1. && r.upper_bound_mm >= x && r.upper_bound_mm < 2. * x),
            e => assert!(x > 1. && exceeded(e).witness.lower_mm >= 0.99 * x),
        }
    }
    // One step of the largest coordinates is beyond every limit.
    let s = scaled(1e304);
    let t = changed(&s, |k, p, _| {
        if k == 9 {
            p[1] = p[1].next_up();
        }
    });
    match solve(&s, &t) {
        Err(SupportErrorError::Exceeded(_) | SupportErrorError::Range) => {}
        other => panic!("{other:?}"),
    }
    let huge = scaled(f64::MAX / 200.);
    let other = changed(&huge, |_, p, _| *p = p.map(|c| -c));
    assert!(solve(&huge, &other).is_err());
    // Weights from 1 to 1e-9 at once, and a narrow domain far away.
    let (u, v) = (
        clamped(2, &[1e9 + 0.25], [1e9, 1e9 + 1.]),
        clamped(2, &[], [1e-9, 3e-9]),
    );
    let a = surface(&u, &v, |i, j| {
        let w = 1e-9_f64.powf((i + j) as f64 / 5.);
        ([7. * i as f64, 7. * j as f64, (i * j) as f64], w)
    });
    let b = insert_knot(&a, Direction::U, 1e9 + 0.5).unwrap();
    let r = solve(&a, &b).unwrap();
    check(&a, &b, &r, 1e-9);
    assert!(r.denominator_lower < 1e-10);
    let (tiny, moved) = (scaled(1e-160), scaled(1.5e-160));
    dump(
        "extreme.json",
        &[
            ("conditioning", &a, &b, limit(1e-8)),
            ("tiny", &tiny, &moved, limit(1e-8)),
            ("huge", &scaled(1e160), &scaled(1.5e160), limit(1e-8)),
        ],
    );
}

/// Random rational supports with unlike knots. The perturbation is known, so
/// both verdicts can be told apart from the truth.
#[test]
fn random_supports_get_the_right_verdict() {
    let mut state = 0xbb67_ae85_84ca_a73b_u64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1_u64 << 53) as f64
    };
    let mut kept: Vec<(Surface, Surface)> = vec![];
    for round in 0..40 {
        let p = [1 + round % 4, 1 + round % 3];
        let mut axis = |p| {
            let (a, w) = (50. * next() - 25., 0.1 + 9. * next());
            clamped(p, &[a + 0.3 * w, a + 0.8 * w], [a, a + w])
        };
        let (u, v) = (axis(p[0]), axis(p[1]));
        let o = [1e3, 1e5][round % 2];
        let poles: Vec<_> = (0..u.pole_count() * v.pole_count())
            .map(|_| ([0; 3].map(|_| o + 100. * next()), 0.3 + next()))
            .collect();
        let s = surface(&u, &v, |i, j| poles[j * u.pole_count() + i]);
        let [lo, hi] = u.domain();
        let t = insert_knot(&s, Direction::U, lo + (hi - lo) * (0.05 + 0.9 * next())).unwrap();
        let r = solve(&s, &t).unwrap();
        assert!(r.upper_bound_mm < 2e-9);
        // A rigid shift adds its length exactly.
        let d = if round % 2 == 0 { 4e-9 } else { 3e-8 };
        let t = changed(&t, |_, p, _| p[round % 3] += d);
        match (round % 2, solve(&s, &t)) {
            (0, Ok(r)) => assert!(r.upper_bound_mm > 3e-9),
            (1, e) => assert!(exceeded(e).witness.lower_mm < 4e-8),
            other => panic!("{other:?}"),
        }
        if round < 6 {
            kept.push((s, t));
        }
    }
    let cases: Vec<_> = kept
        .iter()
        .map(|(a, b)| ("random", a, b, limit(1e-8)))
        .collect();
    dump("random.json", &cases);
}

/// The inputs are borrowed and every result repeats.
#[test]
fn results_repeat_and_inputs_stay() {
    let (a, b) = bumped(5e-8);
    let (x, y) = (a.clone(), b.clone());
    assert_eq!(solve(&a, &b), solve(&x, &y));
    assert_eq!((a, b), (x, y));
}
