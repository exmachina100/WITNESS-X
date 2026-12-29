use witness_x::{
    intersection::{
        partition_surface_pair_by_pcurves, validate_paired_pcurves, PairedPartitionError,
        PairedPcurveLoop, PairedPcurveSegment,
    },
    nurbs::{Axis, Surface},
    trim::{TrimLocation, UvCurve},
};
fn fixture(r: f64, case: usize) -> (Surface, Surface, PairedPcurveLoop) {
    let a_axis = Axis::new(2, vec![-1., -1., -1., 1., 1., 1.]).unwrap();
    let b_axis = Axis::new(2, vec![0., 0., 0., 4., 4., 4.]).unwrap();
    let q = [1., -1., 1.];
    let build = |offset: bool| {
        (0..3)
            .flat_map(|j| {
                (0..3).map(move |i| {
                    let x = i as f64 - 1.;
                    let y = j as f64 - 1.;
                    let mut z = if case % 2 == 0 {
                        0.
                    } else {
                        0.3 * q[i] - 0.17 * q[j] + 0.2 * x * y
                    };
                    if offset {
                        z += q[i] + q[j] - r * r;
                    }
                    match case % 3 {
                        0 => [x, y, z],
                        1 => [z, x, y],
                        _ => [y, z, x],
                    }
                })
            })
            .collect()
    };
    let a = Surface::new(a_axis.clone(), a_axis, build(false), vec![1.; 9]).unwrap();
    let b = Surface::new(b_axis.clone(), b_axis, build(true), vec![1.; 9]).unwrap();
    let n = [[1., 0.], [0., 1.], [-1., 0.], [0., -1.]];
    let mut segments = vec![];
    for i in 0..4 {
        let p = n[i];
        let z = n[(i + 1) % 4];
        let points = [p, [p[0] + z[0], p[1] + z[1]], z].map(|v| v.map(|x| x * r));
        let weights = vec![1., 1. / 2.0_f64.sqrt(), 1.];
        let c = UvCurve::new(
            Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
            points.to_vec(),
            weights.clone(),
        )
        .unwrap();
        let d = UvCurve::new(
            Axis::new(2, vec![2., 2., 2., 5., 5., 5.]).unwrap(),
            points.map(|p| p.map(|x| 2. + 2. * x)).to_vec(),
            weights,
        )
        .unwrap();
        let evidence = validate_paired_pcurves(&a, &b, &c, &d, 0.01).unwrap();
        segments.push(PairedPcurveSegment {
            a: c,
            b: d,
            evidence,
        });
    }
    (
        a,
        b,
        PairedPcurveLoop {
            segments,
            max_lift_gap_bound_mm: 0.,
            max_sample_gap_mm: 0.,
            closure_adjustment_mm: 0.,
            normalized_closure_adjustment: 0.,
            max_join_derivative_gap: 0.,
        },
    )
}
#[test]
fn forty_native_partitions_are_complementary_and_preserve_supports() {
    for case in 0..40 {
        let r = 0.26 + case as f64 * 0.014;
        let (a, b, lo) = fixture(r, case);
        let p = partition_surface_pair_by_pcurves(&a, &b, &lo, 0.01).unwrap();
        assert_eq!(p.a.inside.surface(), &a);
        assert_eq!(p.a.outside.surface(), &a);
        assert_eq!(p.b.inside.surface(), &b);
        assert_eq!(p.b.outside.surface(), &b);
        assert_eq!(p.a.inside.loops()[0], p.a.outside.loops()[1]);
        assert_eq!(p.b.inside.loops()[0], p.b.outside.loops()[1]);
        assert_eq!(p.evidence.len(), 4);
        for i in -9..=9 {
            for j in -9..=9 {
                let x = i as f64 / 10.;
                let y = j as f64 / 10.;
                if (x.hypot(y) - r).abs() < 1e-6 {
                    continue;
                }
                let inside = x.hypot(y) < r;
                let expected = if inside {
                    TrimLocation::Inside
                } else {
                    TrimLocation::Outside
                };
                let opposite = if inside {
                    TrimLocation::Outside
                } else {
                    TrimLocation::Inside
                };
                for (f, uv) in [(&p.a, [x, y]), (&p.b, [2. + 2. * x, 2. + 2. * y])] {
                    assert_eq!(f.inside.classify(uv).unwrap(), expected);
                    assert_eq!(f.outside.classify(uv).unwrap(), opposite);
                    let face = if inside { &f.inside } else { &f.outside };
                    assert_eq!(
                        face.jet(uv).unwrap(),
                        face.surface().jet(uv[0], uv[1]).unwrap()
                    );
                }
            }
        }
        for k in 0..4 {
            let s = &lo.segments[k];
            let ua = s.a.poles()[0];
            let ub = s.b.poles()[0];
            for (f, uv) in [(&p.a, ua), (&p.b, ub)] {
                assert_eq!(f.inside.classify(uv).unwrap(), TrimLocation::Boundary);
                assert_eq!(f.outside.classify(uv).unwrap(), TrimLocation::Boundary);
            }
            for j in 0..=20 {
                let f = j as f64 / 20.;
                let aa = p.a.inside.boundary_jet(0, k, f).unwrap()[0];
                let ab = p.a.outside.boundary_jet(1, k, f).unwrap()[0];
                let ba = p.b.inside.boundary_jet(0, k, 2. + 3. * f).unwrap()[0];
                let bb = p.b.outside.boundary_jet(1, k, 2. + 3. * f).unwrap()[0];
                assert_eq!(aa, ab);
                assert_eq!(ba, bb);
                let gap = aa
                    .into_iter()
                    .zip(ba)
                    .map(|(x, y)| (x - y).powi(2))
                    .sum::<f64>()
                    .sqrt();
                assert!(gap <= p.evidence[k].lift_gap_bound_mm);
            }
        }
        assert_eq!(
            partition_surface_pair_by_pcurves(
                p.a.inside.surface(),
                p.b.outside.surface(),
                &lo,
                0.01
            )
            .unwrap(),
            p
        );
    }
}
#[test]
fn stale_support_and_forged_or_open_boundaries_refuse() {
    let (a, b, lo) = fixture(0.6, 0);
    let moved = Surface::new(
        b.axes().0.clone(),
        b.axes().1.clone(),
        b.poles().iter().map(|p| [p[0], p[1], p[2] + 0.1]).collect(),
        b.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        partition_surface_pair_by_pcurves(&a, &moved, &lo, 0.01),
        Err(PairedPartitionError::Pcurve { .. })
    ));
    let mut open = lo.clone();
    open.segments.swap(1, 2);
    assert!(partition_surface_pair_by_pcurves(&a, &b, &open, 0.01).is_err());
    let mut duplicate = lo.clone();
    duplicate.segments.extend(lo.segments.clone());
    assert!(partition_surface_pair_by_pcurves(&a, &b, &duplicate, 0.01).is_err());
    assert!(partition_surface_pair_by_pcurves(&a, &b, &lo, f64::NAN).is_err());
    assert!(partition_surface_pair_by_pcurves(&a, &b, &lo, 0.011).is_err());
}
#[test]
fn contact_with_outer_rectangle_refuses_atomically() {
    let (a, b, lo) = fixture(1., 0);
    assert!(matches!(
        partition_surface_pair_by_pcurves(&a, &b, &lo, 0.01),
        Err(PairedPartitionError::BoundaryContact { .. })
    ));
}
