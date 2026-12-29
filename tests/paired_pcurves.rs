use witness_x::{
    intersection::{
        construct_paired_closed_pcurves, discover_surface_pair_seeds,
        partition_surface_pair_by_pcurves, trace_regular_closed_intersection,
        validate_paired_pcurves, LoopTraceOptions, LoopTraceStatus, PcurveError, PcurveOptions,
        SeedSearchOptions,
    },
    nurbs::{Axis, Surface},
    refine::{insert_knot, Direction},
    trim::UvCurve,
};
fn bowl_plane(r: f64, variant: usize) -> (Surface, Surface) {
    let u = Axis::new(2, vec![-2., -2., -2., 3., 3., 3.]).unwrap();
    let v = Axis::new(2, vec![1., 1., 1., 5., 5., 5.]).unwrap();
    let pu = Axis::new(1, vec![0., 0., 2., 2.]).unwrap();
    let pv = Axis::new(1, vec![-1., -1., 3., 3.]).unwrap();
    let q = [1., -1., 1.];
    let shift = [variant as f64 * 0.01, -(variant as f64) * 0.02, 0.3];
    let tf = |p: [f64; 3]| {
        let b = match variant % 3 {
            0 => p,
            1 => [p[2], p[0], p[1]],
            _ => [p[1], p[2], p[0]],
        };
        std::array::from_fn(|k| b[k] + shift[k])
    };
    let a = Surface::new(
        u,
        v,
        (0..3)
            .flat_map(|j| (0..3).map(move |i| tf([i as f64 - 1., j as f64 - 1., q[i] + q[j]])))
            .collect(),
        vec![1.; 9],
    )
    .unwrap();
    let b = Surface::new(
        pu,
        pv,
        [
            [-1., -1., r * r],
            [1., -1., r * r],
            [-1., 1., r * r],
            [1., 1., r * r],
        ]
        .map(tf)
        .to_vec(),
        vec![1.; 4],
    )
    .unwrap();
    (a, b)
}

fn source_gap(a: &Surface, b: &Surface, ca: &UvCurve, cb: &UvCurve, f: f64) -> f64 {
    let [x, y] = ca.axis().domain();
    let [u, v] = cb.axis().domain();
    let p = ca.jet(if f == 1. { y } else { x + (y - x) * f }).unwrap()[0];
    let q = cb.jet(if f == 1. { v } else { u + (v - u) * f }).unwrap()[0];
    let p = a.jet_ordered(p[0], p[1], 0).unwrap()[0][0];
    let q = b.jet_ordered(q[0], q[1], 0).unwrap()[0][0];
    p.into_iter()
        .zip(q)
        .map(|(x, y)| (x - y).powi(2))
        .sum::<f64>()
        .sqrt()
}
fn rational_quarter(radius: f64) -> (UvCurve, UvCurve) {
    let points = [[radius, 0.], [radius, radius], [0., radius]];
    let a = points.map(|p| [-2. + (p[0] + 1.) * 2.5, 1. + (p[1] + 1.) * 2.]);
    let b = points.map(|p| [p[0] + 1., -1. + (p[1] + 1.) * 2.]);
    let w = vec![1., 1. / 2.0_f64.sqrt(), 1.];
    (
        UvCurve::new(
            Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
            a.to_vec(),
            w.clone(),
        )
        .unwrap(),
        UvCurve::new(
            Axis::new(2, vec![2., 2., 2., 7., 7., 7.]).unwrap(),
            b.to_vec(),
            w,
        )
        .unwrap(),
    )
}
#[test]
fn rational_quarter_arc_certificate_over_whole_interval() {
    let (a, b) = bowl_plane(0.6, 0);
    let (ca, cb) = rational_quarter(0.6);
    let m = validate_paired_pcurves(&a, &b, &ca, &cb, 0.01).unwrap();
    assert!(m.lift_gap_bound_mm <= 1e-6, "{:?}", m);
    for i in 0..=200 {
        assert!(source_gap(&a, &b, &ca, &cb, i as f64 / 200.) <= m.lift_gap_bound_mm);
    }
}
#[test]
fn incompatible_and_cross_cell_curves_refuse_explicitly() {
    let (a, b) = bowl_plane(0.6, 0);
    let (ca, cb) = rational_quarter(0.6);
    let moved = UvCurve::new(
        cb.axis().clone(),
        cb.poles().iter().map(|p| [p[0] + 0.05, p[1]]).collect(),
        cb.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        validate_paired_pcurves(&a, &b, &ca, &moved, 0.01),
        Err(PcurveError::Tolerance { .. })
    ));
    let multi = insert_knot(&a, Direction::U, 1.0).unwrap();
    assert!(matches!(
        validate_paired_pcurves(&multi, &b, &ca, &cb, 0.01),
        Err(PcurveError::UnsupportedCell { .. })
    ));
}
#[test]
fn forty_automatically_traced_loops_become_continuous_paired_pcurves() {
    for i in 0..40 {
        let radius = 0.35 + (i % 20) as f64 * 0.025;
        let (a, b) = bowl_plane(radius, i);
        let seeds = discover_surface_pair_seeds(&a, &b, SeedSearchOptions::default()).unwrap();
        let chosen = &seeds.seeds[i % seeds.seeds.len()];
        let s = chosen.sample;
        let p = [s.a_uv[0], s.a_uv[1], s.b_uv[0], s.b_uv[1]];
        let trace =
            trace_regular_closed_intersection(&a, &b, p, chosen.gauge, LoopTraceOptions::default())
                .unwrap();
        assert_eq!(trace.status, LoopTraceStatus::Closed);
        let paired = construct_paired_closed_pcurves(&a, &b, &trace, PcurveOptions::default())
            .unwrap_or_else(|e| panic!("case {i}: {e:?}"));
        assert!(paired.segments.len() > 15);
        assert!(paired.max_lift_gap_bound_mm <= 0.01);
        assert!(paired.max_join_derivative_gap <= 1e-7);
        let partition = partition_surface_pair_by_pcurves(&a, &b, &paired, 0.01).unwrap();
        let arcs = (0..paired.segments.len())
            .map(|i| witness_x::sewing::NativeSewArc {
                edge_id: i as u64 + 1,
                vertices: [i as u64 + 1, ((i + 1) % paired.segments.len()) as u64 + 1],
            })
            .collect::<Vec<_>>();
        let shell = witness_x::sewing::sew_closed_native_trim_shell(
            &[
                witness_x::sewing::NativeSewFace {
                    id: 1,
                    region: partition.a.inside.clone(),
                    reversed: false,
                    arcs: arcs.clone(),
                },
                witness_x::sewing::NativeSewFace {
                    id: 2,
                    region: partition.b.inside.clone(),
                    reversed: true,
                    arcs,
                },
            ],
            0.00001,
        )
        .unwrap();
        assert_eq!(shell.euler_characteristic(), 2);
        assert_eq!(shell.vertex_count(), paired.segments.len());
        assert_eq!(shell.edges().len(), paired.segments.len());
        assert!(!shell.enclosure_verified());

        for (faces, center, corner) in [
            (&partition.a, [0.5, 3.], [-1.9, 1.1]),
            (&partition.b, [1., 1.], [0.1, -0.9]),
        ] {
            use witness_x::trim::TrimLocation::*;
            assert_eq!(faces.inside.classify(center).unwrap(), Inside);
            assert_eq!(faces.outside.classify(center).unwrap(), Outside);
            assert_eq!(faces.inside.classify(corner).unwrap(), Outside);
            assert_eq!(faces.outside.classify(corner).unwrap(), Inside);
        }
        let n = paired.segments.len();
        for j in 0..n {
            let s = &paired.segments[j];
            let next = &paired.segments[(j + 1) % n];
            assert_eq!(s.a.poles().last(), next.a.poles().first());
            assert_eq!(s.b.poles().last(), next.b.poles().first());
            for (end, start) in [(&s.a, &next.a), (&s.b, &next.b)] {
                let d = end.jet(end.axis().domain()[1]).unwrap()[1];
                let e = start.jet(start.axis().domain()[0]).unwrap()[1];
                assert!((d[0] - e[0]).hypot(d[1] - e[1]) < 1e-7);
            }
            for k in 0..=20 {
                assert!(
                    source_gap(&a, &b, &s.a, &s.b, k as f64 / 20.) <= s.evidence.lift_gap_bound_mm
                )
            }
        }
    }
}

#[test]
fn rational_bicubic_lifts_with_distinct_native_uv_and_cubic_pcurves() {
    use witness_x::refine::{reparameterize, UvAffineMap};
    let axis = Axis::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    for j in 0..4 {
        for i in 0..4 {
            poles.push([i as f64 * 3., j as f64 * 2., (i * j) as f64 * 0.25]);
            weights.push(0.65 + 0.02 * (i + j) as f64);
        }
    }
    let a = Surface::new(axis.clone(), axis.clone(), poles, weights).unwrap();
    let map = UvAffineMap::new([[0., 1.]; 2], [[2., 7.], [-4., 3.]], true, [true, false]).unwrap();
    let b = reparameterize(&a, &map).unwrap();
    let points = vec![[0.1, 0.2], [0.4, 0.9], [0.65, 0.15], [0.8, 0.75]];
    let p2 = points
        .iter()
        .map(|p| [7. - 5. * p[1], -4. + 7. * p[0]])
        .collect();
    let w = vec![1., 0.71, 0.82, 1.];
    let ca = UvCurve::new(axis.clone(), points, w.clone()).unwrap();
    let cb = UvCurve::new(axis, p2, w).unwrap();
    let r = validate_paired_pcurves(&a, &b, &ca, &cb, 0.01).unwrap();
    assert!(r.lift_gap_bound_mm <= 1e-6, "{r:?}");
    for k in 0..=200 {
        assert!(source_gap(&a, &b, &ca, &cb, k as f64 / 200.) <= r.lift_gap_bound_mm);
    }
}
#[test]
fn stale_source_geometry_is_not_accepted_as_a_closed_pcurve() {
    let (a, b) = bowl_plane(0.6, 0);
    let seeds = discover_surface_pair_seeds(&a, &b, SeedSearchOptions::default()).unwrap();
    let chosen = &seeds.seeds[0];
    let s = chosen.sample;
    let trace = trace_regular_closed_intersection(
        &a,
        &b,
        [s.a_uv[0], s.a_uv[1], s.b_uv[0], s.b_uv[1]],
        chosen.gauge,
        LoopTraceOptions::default(),
    )
    .unwrap();
    assert_eq!(trace.status, LoopTraceStatus::Closed);
    let moved = Surface::new(
        b.axes().0.clone(),
        b.axes().1.clone(),
        b.poles().iter().map(|p| [p[0], p[1], p[2] + 0.1]).collect(),
        b.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        construct_paired_closed_pcurves(&a, &moved, &trace, PcurveOptions::default()),
        Err(PcurveError::SourceMismatch { .. })
    ));
}

#[test]
fn ten_nonplanar_closed_pairs_become_certified_lift_agreement_curves() {
    use witness_x::refine::{reparameterize, UvAffineMap};
    let u = Axis::new(2, vec![-2., -2., -2., 3., 3., 3.]).unwrap();
    let v = Axis::new(2, vec![1., 1., 1., 5., 5., 5.]).unwrap();
    let q = [1., -1., 1.];
    for i in 0..10 {
        let radius = 0.4 + i as f64 * 0.035;
        let make = |offset: bool| {
            let p = (0..3)
                .flat_map(|j| {
                    (0..3).map(move |k| {
                        let x = k as f64 - 1.;
                        let y = j as f64 - 1.;
                        let mut z = 0.6 * q[k] - 0.2 * q[j] + 0.3 * x * y;
                        if offset {
                            z += q[k] + q[j] - radius * radius;
                        }
                        match i % 3 {
                            0 => [x, y, z],
                            1 => [z, x, y],
                            _ => [y, z, x],
                        }
                    })
                })
                .collect();
            Surface::new(u.clone(), v.clone(), p, vec![1.; 9]).unwrap()
        };
        let a = make(false);
        let b = make(true);
        let map = UvAffineMap::new(
            [[-2., 3.], [1., 5.]],
            [[0., 2.], [-1., 3.]],
            i % 2 == 1,
            [i % 3 == 0, i % 4 == 0],
        )
        .unwrap();
        let b = reparameterize(&b, &map).unwrap();
        let seeds = discover_surface_pair_seeds(&a, &b, SeedSearchOptions::default()).unwrap();
        let s = &seeds.seeds[0];
        let seed = [
            s.sample.a_uv[0],
            s.sample.a_uv[1],
            s.sample.b_uv[0],
            s.sample.b_uv[1],
        ];
        let r =
            trace_regular_closed_intersection(&a, &b, seed, s.gauge, LoopTraceOptions::default())
                .unwrap();
        assert_eq!(r.status, LoopTraceStatus::Closed, "case {i} {:?}", r.status);
        let paired = construct_paired_closed_pcurves(&a, &b, &r, PcurveOptions::default()).unwrap();
        assert!(paired.max_lift_gap_bound_mm <= 0.01);
        let partition = partition_surface_pair_by_pcurves(&a, &b, &paired, 0.01).unwrap();
        let arcs = (0..paired.segments.len())
            .map(|i| witness_x::sewing::NativeSewArc {
                edge_id: i as u64 + 1,
                vertices: [i as u64 + 1, ((i + 1) % paired.segments.len()) as u64 + 1],
            })
            .collect::<Vec<_>>();
        let shell = witness_x::sewing::sew_closed_native_trim_shell(
            &[
                witness_x::sewing::NativeSewFace {
                    id: 1,
                    region: partition.a.inside.clone(),
                    reversed: false,
                    arcs: arcs.clone(),
                },
                witness_x::sewing::NativeSewFace {
                    id: 2,
                    region: partition.b.inside.clone(),
                    reversed: true,
                    arcs,
                },
            ],
            0.00001,
        )
        .unwrap();
        assert_eq!(shell.euler_characteristic(), 2);
        assert_eq!(shell.vertex_count(), paired.segments.len());
        assert_eq!(shell.edges().len(), paired.segments.len());
        assert!(!shell.enclosure_verified());

        use witness_x::trim::TrimLocation::*;
        for (faces, center, corner) in [
            (&partition.a, [0.5, 3.], [-1.9, 1.1]),
            (&partition.b, [1., 1.], [0.1, -0.9]),
        ] {
            assert_eq!(faces.inside.classify(center).unwrap(), Inside);
            assert_eq!(faces.outside.classify(center).unwrap(), Outside);
            assert_eq!(faces.inside.classify(corner).unwrap(), Outside);
            assert_eq!(faces.outside.classify(corner).unwrap(), Inside);
        }
        for pair in &paired.segments {
            for k in 0..=20 {
                assert!(
                    source_gap(&a, &b, &pair.a, &pair.b, k as f64 / 20.)
                        <= pair.evidence.lift_gap_bound_mm
                );
            }
        }
    }
}

#[test]
fn admitted_paired_curve_loops_can_build_existing_native_trim_regions() {
    use witness_x::trim::{FreeTrimRegion, TrimLocation};
    let (a, b) = bowl_plane(0.6, 0);
    let seeds = discover_surface_pair_seeds(&a, &b, SeedSearchOptions::default()).unwrap();
    let chosen = &seeds.seeds[0];
    let s = chosen.sample;
    let trace = trace_regular_closed_intersection(
        &a,
        &b,
        [s.a_uv[0], s.a_uv[1], s.b_uv[0], s.b_uv[1]],
        chosen.gauge,
        LoopTraceOptions::default(),
    )
    .unwrap();
    let paired = construct_paired_closed_pcurves(&a, &b, &trace, PcurveOptions::default()).unwrap();
    let ra = FreeTrimRegion::new(
        a.clone(),
        paired.segments.iter().map(|p| p.a.clone()).collect(),
        vec![],
    )
    .unwrap();
    let rb = FreeTrimRegion::new(
        b.clone(),
        paired.segments.iter().map(|p| p.b.clone()).collect(),
        vec![],
    )
    .unwrap();
    assert_eq!(ra.classify([0.5, 3.]).unwrap(), TrimLocation::Inside);
    assert_eq!(rb.classify([1., 1.]).unwrap(), TrimLocation::Inside);
    assert_eq!(ra.classify([-1.9, 1.1]).unwrap(), TrimLocation::Outside);
    assert_eq!(rb.classify([0.1, -0.9]).unwrap(), TrimLocation::Outside);
    assert_eq!(ra.surface(), &a);
    assert_eq!(rb.surface(), &b);
}
