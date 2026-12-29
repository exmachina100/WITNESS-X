use witness_x::{
    intersection::{
        trace_open_intersection_pcurves, OpenPcurveError, OpenPcurveOptions, PcurveOptions,
        TraceAxis, TraceOptions,
    },
    nurbs::{Axis, Surface},
    refine::{reparameterize, UvAffineMap},
};

fn pair() -> (Surface, Surface) {
    let u = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let p = [0., 0.5, 1.];
    let sq = [0., 0., 1.];
    let a = Surface::new(
        u.clone(),
        u.clone(),
        (0..3)
            .flat_map(|j| (0..3).map(move |i| [p[i], p[j], 0.7 * sq[i] + 0.2 * sq[j]]))
            .collect(),
        vec![1.; 9],
    )
    .unwrap();
    // B(x,z) = (x, 0.3 + 0.15*x^2 + 0.1*z^2, z).
    let b = Surface::new(
        u.clone(),
        u,
        (0..3)
            .flat_map(|j| (0..3).map(move |i| [p[i], 0.3 + 0.15 * sq[i] + 0.1 * sq[j], p[j]]))
            .collect(),
        vec![1.; 9],
    )
    .unwrap();
    (a, b)
}
#[test]
fn open_nonparallel_curved_lifts_forward_reverse_and_native_swap() {
    let (a, b) = pair();
    let map = UvAffineMap::new([[0., 1.]; 2], [[2., 5.], [-4., 3.]], true, [true, false]).unwrap();
    let b = reparameterize(&b, &map).unwrap();
    let opts = OpenPcurveOptions {
        trace: TraceOptions {
            max_step: 0.25,
            ..TraceOptions::default()
        },
        curves: PcurveOptions {
            tolerance_mm: 1e-6,
            max_segments: 256,
            max_subdivision_depth: 8,
        },
    };
    for (start, end) in [(0.1, 0.9), (0.9, 0.1)] {
        let z = 0.7 * start * start + 0.03;
        let seed = [
            start,
            0.3 + 0.15 * start * start,
            5. - 3. * z,
            -4. + 7. * start,
        ];
        let r = trace_open_intersection_pcurves(&a, &b, seed, TraceAxis::AU, end, opts).unwrap();
        assert!(r.segments.len() > 2);
        assert!(r.refinement_samples > 0);
        assert!(r.max_lift_gap_bound_mm <= opts.curves.tolerance_mm);
        assert!(r.max_join_derivative_gap <= 1e-7);
        let mut offgrid = 0.0_f64;
        let mut equation = 0.0_f64;
        let mut stations = 0;
        for s in &r.segments {
            let [lo, hi] = s.a.axis().domain();
            assert_eq!([lo, hi], s.b.axis().domain());
            for k in 0..17 {
                let t = lo + (hi - lo) * (k as f64 + 0.37) / 17.;
                let [u, v] = s.a.jet(t).unwrap()[0];
                let [x, y] = s.b.jet(t).unwrap()[0];
                let p = a.jet_ordered(u, v, 0).unwrap()[0][0];
                let q = b.jet_ordered(x, y, 0).unwrap()[0][0];
                offgrid = offgrid.max(
                    p.into_iter()
                        .zip(q)
                        .fold(0.0_f64, |m, (a, b)| m.hypot(a - b)),
                );
                equation =
                    equation.max((p[1] - 0.3 - 0.15 * p[0] * p[0] - 0.1 * p[2] * p[2]).abs());
                stations += 1;
            }
        }
        assert!(offgrid <= r.max_lift_gap_bound_mm);
        assert!(equation < 1e-6);
        assert!((r.segments[0].a.poles()[0][0] - start).abs() < 1e-14);
        assert!((r.segments.last().unwrap().a.poles()[3][0] - end).abs() < 1e-14);
        println!("OPEN-PCURVES direction={start}->{end} spans={} corrected={} offgrid={stations} max_gap_mm={offgrid:.12e} equation_residual={equation:.12e} bound_mm={:.12e} join_gap={:.12e}",r.segments.len(),r.refinement_samples,r.max_lift_gap_bound_mm,r.max_join_derivative_gap);
    }
}

#[test]
fn incomplete_or_unproved_open_curve_refuses() {
    let (a, b) = pair();
    let seed = [0.1, 0.3, 0.1, 0.03];
    let multi = witness_x::refine::insert_knot(&a, witness_x::refine::Direction::U, 0.5).unwrap();
    assert!(matches!(
        trace_open_intersection_pcurves(
            &multi,
            &b,
            seed,
            TraceAxis::AU,
            0.9,
            OpenPcurveOptions::default()
        ),
        Err(OpenPcurveError::UnsupportedSupport)
    ));
    let limited = OpenPcurveOptions {
        trace: TraceOptions {
            max_samples: 2,
            ..TraceOptions::default()
        },
        ..OpenPcurveOptions::default()
    };
    assert!(matches!(
        trace_open_intersection_pcurves(&a, &b, seed, TraceAxis::AU, 0.9, limited),
        Err(OpenPcurveError::TraceIncomplete { .. })
    ));
    let limited = OpenPcurveOptions {
        curves: PcurveOptions {
            max_segments: 1,
            ..PcurveOptions::default()
        },
        ..OpenPcurveOptions::default()
    };
    assert!(matches!(
        trace_open_intersection_pcurves(&a, &b, seed, TraceAxis::AU, 0.9, limited),
        Err(OpenPcurveError::Curve(_))
    ));
    assert!(matches!(
        trace_open_intersection_pcurves(
            &a,
            &a,
            [0.1, 0.3, 0.1, 0.3],
            TraceAxis::AU,
            0.9,
            OpenPcurveOptions::default()
        ),
        Err(OpenPcurveError::TraceIncomplete { .. })
    ));
}

#[test]
fn rational_source_with_gauge_on_other_surface() {
    let (a, b) = pair();
    let a = Surface::new(
        a.axes().0.clone(),
        a.axes().1.clone(),
        a.poles().to_vec(),
        vec![1., 0.8, 1.2, 1., 0.8, 1.2, 1., 0.8, 1.2],
    )
    .unwrap();
    let original = (a.clone(), b.clone());
    let result = trace_open_intersection_pcurves(
        &a,
        &b,
        [0.2, 0.31, 0.2, 0.05],
        TraceAxis::BU,
        0.8,
        OpenPcurveOptions {
            trace: TraceOptions {
                max_step: 0.2,
                ..TraceOptions::default()
            },
            curves: PcurveOptions {
                tolerance_mm: 1e-6,
                ..PcurveOptions::default()
            },
        },
    )
    .unwrap();
    assert_eq!((a.clone(), b.clone()), original);
    assert_eq!(result.segments.first().unwrap().b.poles()[0][0], 0.2);
    assert_eq!(result.segments.last().unwrap().b.poles()[3][0], 0.8);
    let mut max = 0.0_f64;
    for s in &result.segments {
        let [lo, hi] = s.a.axis().domain();
        for k in 0..11 {
            let t = lo + (hi - lo) * (k as f64 + 0.23) / 11.;
            let pa = s.a.jet(t).unwrap()[0];
            let pb = s.b.jet(t).unwrap()[0];
            let p = a.jet_ordered(pa[0], pa[1], 0).unwrap()[0][0];
            let q = b.jet_ordered(pb[0], pb[1], 0).unwrap()[0][0];
            max = max.max(
                p.into_iter()
                    .zip(q)
                    .fold(0.0_f64, |m, (a, b)| m.hypot(a - b)),
            );
        }
    }
    assert!(max <= result.max_lift_gap_bound_mm);
    println!("OPEN-PCURVES rational spans={} corrected={} offgrid={} max_gap_mm={max:.12e} bound_mm={:.12e}",result.segments.len(),result.refinement_samples,result.segments.len()*11,result.max_lift_gap_bound_mm);
}
