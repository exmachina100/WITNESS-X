use witness_x::{
    intersection::{
        partition_surface_pair_by_open_pcurves, trace_open_intersection_pcurves,
        OpenPartitionError, OpenPcurveOptions, PcurveOptions, TraceAxis, TraceOptions,
    },
    nurbs::{Axis, Surface},
    refine::{reparameterize, UvAffineMap},
    trim::TrimLocation,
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
fn actual_curved_crossing_partitions_four_original_support_regions() {
    let (a, b) = pair();
    let map = UvAffineMap::new([[0., 1.]; 2], [[2., 5.], [-4., 3.]], true, [true, false]).unwrap();
    let b = reparameterize(&b, &map).unwrap();
    let original = (a.clone(), b.clone());
    for (start, end) in [(0., 1.), (1., 0.)] {
        let z = 0.7 * start * start + 0.03;
        let trace = trace_open_intersection_pcurves(
            &a,
            &b,
            [
                start,
                0.3 + 0.15 * start * start,
                5. - 3. * z,
                -4. + 7. * start,
            ],
            TraceAxis::AU,
            end,
            OpenPcurveOptions {
                trace: TraceOptions {
                    max_step: 0.25,
                    ..TraceOptions::default()
                },
                curves: PcurveOptions {
                    tolerance_mm: 1e-5,
                    ..PcurveOptions::default()
                },
            },
        )
        .unwrap();
        let r = partition_surface_pair_by_open_pcurves(&a, &b, &trace, 1e-5).unwrap();
        assert_eq!(r.a.crossing_axis, 0);
        assert_eq!(r.b.crossing_axis, 1);
        assert_eq!(r.evidence.len(), trace.segments.len());
        let mut max_lift = 0.0_f64;
        let mut max_gap = 0.0_f64;
        let mut stations = 0;
        let mut max_area_error = 0.0_f64;
        let mut max_perimeter_error = 0.0_f64;
        for (face, uv_side, support) in [(&r.a, 0, &a), (&r.b, 1, &b)] {
            assert_eq!(face.lower.surface(), support);
            assert_eq!(face.upper.surface(), support);
            assert_eq!(face.lower.loops().len(), 1);
            assert_eq!(face.upper.loops().len(), 1);
            assert_eq!(face.lower.loops()[0].len(), trace.segments.len() + 3);
            assert_eq!(face.upper.loops()[0].len(), trace.segments.len() + 3);
            assert_eq!(face.seam_uses.len(), trace.segments.len());
            let d = [support.axes().0.domain(), support.axes().1.domain()];
            let other = 1 - face.crossing_axis;
            // Independent normalized polygon quadrature: each output has
            // positive CCW area and their shared reversed arcs cancel,
            // leaving the original unit rectangle. Check the six
            // perimeter subarcs cover exactly four unit side lengths.
            let mut area_sum = 0.;
            let mut perimeter = 0.;
            for region in [&face.lower, &face.upper] {
                let mut area = 0.;
                let normalized = |p: [f64; 2]| {
                    std::array::from_fn::<_, 2, _>(|k| (p[k] - d[k][0]) / (d[k][1] - d[k][0]))
                };
                for (idx, arc) in region.loops()[0].iter().enumerate() {
                    let [lo, hi] = arc.axis().domain();
                    for k in 0..16 {
                        let p = normalized(arc.jet(lo + (hi - lo) * k as f64 / 16.).unwrap()[0]);
                        let q =
                            normalized(arc.jet(lo + (hi - lo) * (k + 1) as f64 / 16.).unwrap()[0]);
                        area += 0.5 * (p[0] * q[1] - p[1] * q[0]);
                    }
                    if idx >= trace.segments.len() {
                        let p = normalized(arc.poles()[0]);
                        let q = normalized(arc.poles()[1]);
                        assert!((0..2).any(|k| p[k] == q[k] && (p[k] == 0. || p[k] == 1.)));
                        perimeter += (p[0] - q[0]).abs() + (p[1] - q[1]).abs();
                    }
                }
                assert!(area > 0.);
                area_sum += area;
            }
            max_area_error = max_area_error.max((area_sum - 1.).abs());
            max_perimeter_error = max_perimeter_error.max((perimeter - 4.).abs());
            assert!(max_area_error < 1e-12);
            assert!(max_perimeter_error < 1e-12);
            for (i, pair) in trace.segments.iter().enumerate() {
                let source = if uv_side == 0 { &pair.a } else { &pair.b };
                let use_pair = face.seam_uses[i];
                assert_ne!(use_pair.lower.reversed, use_pair.upper.reversed);
                for (region, use_) in [(&face.lower, use_pair.lower), (&face.upper, use_pair.upper)]
                {
                    let arc = &region.loops()[0][use_.arc_index];
                    let expected = if use_.reversed {
                        source.reversed_bezier().unwrap()
                    } else {
                        source.clone()
                    };
                    assert_eq!(*arc, expected);
                    let [lo, hi] = arc.axis().domain();
                    for k in 0..7 {
                        let f = (k as f64 + 0.32) / 7.;
                        let t = lo + (hi - lo) * f;
                        let uv = source.jet(t).unwrap()[0];
                        let q = support.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                        let ta = if use_.reversed { hi - (hi - lo) * f } else { t };
                        let p = region.boundary_jet(0, use_.arc_index, ta).unwrap()[0];
                        max_gap = max_gap.max(
                            p.into_iter()
                                .zip(q)
                                .fold(0.0_f64, |m, (x, y)| m.hypot(x - y)),
                        );
                        stations += 1;
                    }
                }
                // An off-grid graph point gives a strict low/high witness
                // in the original native parameter rectangle.
                let [lo, hi] = source.axis().domain();
                let uv = source.jet(lo + (hi - lo) * 0.37).unwrap()[0];
                for (k, expected) in [(0, TrimLocation::Inside), (1, TrimLocation::Outside)] {
                    let mut p = uv;
                    p[other] = (p[other] + d[other][k]) * 0.5;
                    assert_eq!(face.lower.classify(p).unwrap(), expected);
                    assert_eq!(
                        face.upper.classify(p).unwrap(),
                        if k == 0 {
                            TrimLocation::Outside
                        } else {
                            TrimLocation::Inside
                        }
                    );
                }
            }
        }
        for (s, e) in trace.segments.iter().zip(&r.evidence) {
            let [lo, hi] = s.a.axis().domain();
            for k in 0..11 {
                let t = lo + (hi - lo) * (k as f64 + 0.23) / 11.;
                let pa = s.a.jet(t).unwrap()[0];
                let pb = s.b.jet(t).unwrap()[0];
                let p = a.jet_ordered(pa[0], pa[1], 0).unwrap()[0][0];
                let q = b.jet_ordered(pb[0], pb[1], 0).unwrap()[0][0];
                let g = p
                    .into_iter()
                    .zip(q)
                    .fold(0.0_f64, |m, (x, y)| m.hypot(x - y));
                assert!(g <= e.lift_gap_bound_mm);
                max_lift = max_lift.max(g);
            }
        }
        assert!(max_gap < 1e-12);
        assert_eq!((a.clone(), b.clone()), original);
        println!("OPEN-PARTITION direction={start}->{end} faces=4 source_stations={stations} max_source_gap_mm={max_gap:.12e} paired_lift_mm={max_lift:.12e} paired_segments={} area_error={max_area_error:.12e} perimeter_error={max_perimeter_error:.12e}",trace.segments.len());
    }
}

#[test]
fn refuses_interior_endpoints_and_stale_sources() {
    let (a, b) = pair();
    let trace = trace_open_intersection_pcurves(
        &a,
        &b,
        [0.1, 0.3, 0.1, 0.03],
        TraceAxis::AU,
        0.9,
        OpenPcurveOptions::default(),
    )
    .unwrap();
    assert!(matches!(
        partition_surface_pair_by_open_pcurves(&a, &b, &trace, 0.01),
        Err(OpenPartitionError::BoundaryEndpoints { .. })
    ));
    let trace = trace_open_intersection_pcurves(
        &a,
        &b,
        [0., 0.3, 0., 0.018],
        TraceAxis::AU,
        1.,
        OpenPcurveOptions::default(),
    )
    .unwrap();
    let mut bad = trace.clone();
    let arc = &bad.segments[0].b;
    let [lo, hi] = arc.axis().domain();
    bad.segments[0].b = witness_x::trim::UvCurve::new(
        Axis::new(3, [vec![lo + 1.; 4], vec![hi + 1.; 4]].concat()).unwrap(),
        arc.poles().to_vec(),
        arc.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        partition_surface_pair_by_open_pcurves(&a, &b, &bad, 0.01),
        Err(OpenPartitionError::ParameterMismatch { .. })
    ));
    let moved = Surface::new(
        b.axes().0.clone(),
        b.axes().1.clone(),
        b.poles()
            .iter()
            .map(|p| [p[0], p[1] + 0.03, p[2]])
            .collect(),
        b.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        partition_surface_pair_by_open_pcurves(&a, &moved, &trace, 0.01),
        Err(OpenPartitionError::Pcurve { .. })
    ));
}
