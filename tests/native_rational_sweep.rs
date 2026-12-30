use witness_x::{
    graph_lens::{
        sweep_native_rational_section, NativeRationalSweepError, NativeRationalSweepSpec,
        SweepOrientation,
    },
    nurbs::{Axis, IsoCurve},
    trim::TrimLocation,
    Point,
};
fn axis(d: usize, lo: f64, hi: f64) -> Axis {
    Axis::new(d, [vec![lo; d + 1], vec![hi; d + 1]].concat()).unwrap()
}
fn section() -> IsoCurve {
    IsoCurve::new(
        axis(2, -3., 7.),
        vec![[3., 0., 2.], [3., 3., 2.], [0., 3., 2.]],
        vec![0.5, 0.5, 1.],
    )
    .unwrap()
}
fn rail(rational: bool, reverse: bool) -> IsoCurve {
    let mut p = vec![[1., -2., -1.], [2., 0., 0.], [5., -3., 3.], [4., 2., 5.]];
    let mut w = if rational {
        vec![1., 0.5, 0.75, 1.]
    } else {
        vec![1.; 4]
    };
    if reverse {
        p.reverse();
        w.reverse();
    }
    IsoCurve::new(axis(3, 4., 9.), p, w).unwrap()
}
fn spec(sign: i8) -> NativeRationalSweepSpec {
    NativeRationalSweepSpec {
        orientation: SweepOrientation::FixedFrameTranslation,
        rail_gauge_axis: 2,
        rail_gauge_sign: sign,
        section_projection: [-1, 1, 0],
        position_tolerance_mm: 1e-8,
        first_jet_tolerance_mm_per_native_parameter: 1e-8,
        second_jet_tolerance_mm_per_native_parameter_squared: 1e-8,
    }
}
fn norm(p: Point) -> f64 {
    p.into_iter().fold(0.0_f64, f64::hypot)
}
fn distance(a: Point, b: Point) -> f64 {
    norm(std::array::from_fn(|k| a[k] - b[k]))
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
#[test]
fn genuine_rational_section_sweeps_nonlinear_polynomial_and_rational_3d_rail() {
    for (rational, reverse) in [(false, false), (true, true)] {
        let c = section();
        let r = rail(rational, reverse);
        let immutable = [c.clone(), r.clone()];
        let q = sweep_native_rational_section(&c, &r, spec(if reverse { -1 } else { 1 })).unwrap();
        assert_eq!([c.clone(), r.clone()], immutable);
        assert_eq!(q.source_section, c);
        assert_eq!(q.source_rail, r);
        let s = q.region.surface();
        assert_eq!(s.axes(), (c.axis(), r.axis()));
        assert_eq!(q.certificate.exact_product_weights, 12);
        assert!(q.certificate.rail_is_nonlinear && q.certificate.injective_fixed_frame);
        assert_eq!(q.boundaries.start_section, c);
        assert_eq!(q.boundaries.end_section.axis(), c.axis());
        assert_eq!(q.boundaries.rail_at_section_start.axis(), r.axis());
        assert_eq!(q.boundaries.rail_at_section_end.axis(), r.axis());
        assert_eq!(q.region.classify([0., 6.]).unwrap(), TrimLocation::Inside);
        assert_eq!(q.region.classify([-4., 6.]).unwrap(), TrimLocation::Outside);
        let mut pmax = 0.0_f64;
        let mut first = 0.0_f64;
        let mut second = 0.0_f64;
        let mut mixed = 0.0_f64;
        let mut boundary = 0.0_f64;
        let mut curved = 0.0_f64;
        let mut torsion_numerator = 0.0_f64;
        let mut min_section_projection = f64::INFINITY;
        let mut min_rail_projection = f64::INFINITY;
        let mut area = f64::INFINITY;
        let r0 = r.jet_ordered(4., 0).unwrap()[0];
        for i in 0..23 {
            let u = match i {
                0 => -3.,
                22 => 7.,
                _ => -3. + 10. * (i as f64 - 0.423) / 22.,
            };
            let a = c.jet_ordered(u, 2).unwrap();
            min_section_projection = min_section_projection.min(a[1][1] - a[1][0]);
            for j in 0..21 {
                let v = match j {
                    0 => 4.,
                    20 => 9.,
                    _ => 4. + 5. * (j as f64 - 0.217) / 20.,
                };
                let b = r.jet_ordered(v, 3).unwrap();
                min_rail_projection =
                    min_rail_projection.min(if reverse { -b[1][2] } else { b[1][2] });
                let tangent_cross = cross(b[1], b[2]);
                torsion_numerator = torsion_numerator.max(
                    tangent_cross
                        .iter()
                        .zip(b[3])
                        .map(|(a, b)| a * b)
                        .sum::<f64>()
                        .abs(),
                );
                let x = s.jet_ordered(u, v, 2).unwrap();
                let expected = std::array::from_fn(|k| a[0][k] + b[0][k] - r0[k]);
                pmax = pmax.max(distance(expected, x[0][0]));
                first = first
                    .max(distance(a[1], x[1][0]))
                    .max(distance(b[1], x[0][1]));
                second = second
                    .max(distance(a[2], x[2][0]))
                    .max(distance(b[2], x[0][2]));
                mixed = mixed.max(norm(x[1][1]));
                curved = curved.max(norm(cross(b[1], b[2])));
                area = area.min(norm(cross(x[1][0], x[0][1])));
                if j == 0 {
                    boundary = boundary.max(distance(
                        x[0][0],
                        q.boundaries.start_section.jet_ordered(u, 0).unwrap()[0],
                    ));
                }
                if j == 20 {
                    boundary = boundary.max(distance(
                        x[0][0],
                        q.boundaries.end_section.jet_ordered(u, 0).unwrap()[0],
                    ));
                }
                if i == 0 {
                    boundary = boundary.max(distance(
                        x[0][0],
                        q.boundaries
                            .rail_at_section_start
                            .jet_ordered(v, 0)
                            .unwrap()[0],
                    ));
                }
                if i == 22 {
                    boundary = boundary.max(distance(
                        x[0][0],
                        q.boundaries.rail_at_section_end.jet_ordered(v, 0).unwrap()[0],
                    ));
                }
                assert!(cross(x[1][0], x[0][1]).iter().all(|v| v.is_finite()));
            }
        }
        assert!(
            pmax < 1e-11
                && first < 1e-11
                && second < 1e-11
                && mixed < 1e-11
                && boundary < 1e-11
                && curved > 0.1
                && torsion_numerator > 0.1
        );
        assert!(area >= q.certificate.jacobian_area_lower_mm2_per_native_uv);
        assert!(
            min_section_projection
                >= q.certificate
                    .section
                    .projected_derivative_lower_mm_per_native_parameter
        );
        assert!(
            min_rail_projection
                >= q.certificate
                    .rail
                    .projected_derivative_lower_mm_per_native_parameter
        );
        assert_eq!(q.boundaries.ring_forward, [true, true, false, false]);
        eprintln!("actual native nonplanar rail torsion numerator {torsion_numerator:.6e}; observed section/rail projection minima {min_section_projection:.6e}/{min_rail_projection:.6e}, certified lower {:.6e}/{:.6e}",q.certificate.section.projected_derivative_lower_mm_per_native_parameter,q.certificate.rail.projected_derivative_lower_mm_per_native_parameter);
        eprintln!("native rational sweep rational rail={rational}, reversed={reverse}: 483 independent positions, gap {pmax:.6e} mm, first {first:.6e}, second {second:.6e}, mixed {mixed:.6e}, boundaries {boundary:.6e} mm, actual rail curvature numerator {curved:.6e}, Jacobian min {area:.6e}, bound {:.6e}",q.certificate.jacobian_area_lower_mm2_per_native_uv);
    }
}
#[test]
fn folds_nonplanar_straight_and_unsupported_transport_fail_closed() {
    let c = section();
    let r = rail(true, false);
    assert!(matches!(
        sweep_native_rational_section(&c, &r, spec(-1)),
        Err(NativeRationalSweepError::UnprovedRailMonotonicity)
    ));
    let multispan = IsoCurve::new(
        Axis::new(2, vec![4., 4., 4., 6.5, 9., 9., 9.]).unwrap(),
        r.poles().to_vec(),
        r.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        sweep_native_rational_section(&c, &multispan, spec(1)),
        Err(NativeRationalSweepError::UnsupportedNativeCurve { section: false })
    ));
    let mut follow = spec(1);
    follow.orientation = SweepOrientation::RotationMinimizingFrame;
    assert!(matches!(
        sweep_native_rational_section(&c, &r, follow),
        Err(NativeRationalSweepError::UnsupportedOrientation)
    ));
    // The historical control-polygon "fold" is actually monotone:
    // projected derivative in v has minimum 0.6, not a fold.
    let valid = IsoCurve::new(
        r.axis().clone(),
        vec![[0., 0., 0.], [1., 2., 3.], [2., 1., 2.], [3., 3., 5.]],
        vec![1.; 4],
    )
    .unwrap();
    let admitted = sweep_native_rational_section(&c, &valid, spec(1)).unwrap();
    assert!(
        admitted
            .certificate
            .rail
            .projected_derivative_lower_mm_per_native_parameter
            > 0.
    );
    assert!(
        admitted
            .certificate
            .rail
            .projected_derivative_lower_mm_per_native_parameter
            <= 0.6
    );
    for (z, midpoint_negative) in [([0., 4., -4., 0.], true), ([0., 1., 0., 1.], false)] {
        let bad = IsoCurve::new(
            r.axis().clone(),
            vec![
                [0., 0., z[0]],
                [1., 2., z[1]],
                [2., 1., z[2]],
                [3., 3., z[3]],
            ],
            vec![1.; 4],
        )
        .unwrap();
        let mid = bad.jet_ordered(6.5, 1).unwrap()[1][2];
        if midpoint_negative {
            assert!(mid < 0.);
        } else {
            assert!(mid.abs() < 1e-14);
        }
        assert!(matches!(
            sweep_native_rational_section(&c, &bad, spec(1)),
            Err(NativeRationalSweepError::UnprovedRailMonotonicity)
        ));
    }
    let folded = IsoCurve::new(
        c.axis().clone(),
        vec![[3., 0., 2.], [0., 3., 2.], [3., 0., 2.]],
        vec![0.5, 0.5, 1.],
    )
    .unwrap();
    assert!(matches!(
        sweep_native_rational_section(&folded, &r, spec(1)),
        Err(NativeRationalSweepError::UnprovedSectionMonotonicity)
    ));
    let nonplanar = IsoCurve::new(
        c.axis().clone(),
        vec![[3., 0., 2.], [3., 3., 2.125], [0., 3., 2.]],
        vec![0.5, 0.5, 1.],
    )
    .unwrap();
    assert!(matches!(
        sweep_native_rational_section(&nonplanar, &r, spec(1)),
        Err(NativeRationalSweepError::NonplanarSection)
    ));
    let straight = IsoCurve::new(
        r.axis().clone(),
        vec![[0., 0., 0.], [1., 2., 1.], [2., 4., 2.], [3., 6., 3.]],
        vec![1.; 4],
    )
    .unwrap();
    assert!(matches!(
        sweep_native_rational_section(&c, &straight, spec(1)),
        Err(NativeRationalSweepError::StraightRail)
    ));
    // Actual source weight products cannot be represented exactly.
    let inexact = IsoCurve::new(c.axis().clone(), c.poles().to_vec(), vec![0.3, 0.7, 1.]).unwrap();
    assert!(matches!(
        sweep_native_rational_section(&inexact, &r, spec(1)),
        Err(NativeRationalSweepError::InexactArithmetic)
    ));
}

#[test]
fn valid_nonmonotone_control_rail_sweeps_with_whole_derivative_proof() {
    let c = section();
    // Actual frozen C38 unsupported gauge is strictly increasing:
    // dz/dv=(12-30t+27t^2)/5 >= 11/15 over t=(v-4)/5.
    let frozen = IsoCurve::new(
        axis(3, 4., 9.),
        vec![[1., -2., -1.], [2., 0., 3.], [5., -3., 2.], [4., 2., 5.]],
        vec![1.; 4],
    )
    .unwrap();
    let q = sweep_native_rational_section(&c, &frozen, spec(1)).unwrap();
    assert!(
        q.certificate
            .rail
            .projected_derivative_lower_mm_per_native_parameter
            > 0.
    );
    assert!(
        q.certificate
            .rail
            .projected_derivative_lower_mm_per_native_parameter
            <= 11. / 15.
    );
    assert_eq!(q.source_rail, frozen);
    // Polynomial derivative [12,-9,12] in normalized Bernstein form:
    // minimum1.5 at t=.5, requires subdivision of a negative coefficient.
    // Same genuine rational rail has independent positive weight structure.
    for rational in [false, true] {
        for reverse in [false, true] {
            let mut p = vec![[0., 0., 0.], [1., 2., 4.], [2., 1., 1.], [3., 3., 5.]];
            let mut w = if rational {
                vec![1., 0.75, 0.75, 1.]
            } else {
                vec![1.; 4]
            };
            if reverse {
                p.reverse();
                w.reverse();
            }
            let r = IsoCurve::new(axis(3, 4., 9.), p, w).unwrap();
            let s =
                sweep_native_rational_section(&c, &r, spec(if reverse { -1 } else { 1 })).unwrap();
            assert_eq!(s.source_section, c);
            assert_eq!(s.source_rail, r);
            let cert = s.certificate.rail;
            assert!(cert.projected_derivative_lower_mm_per_native_parameter > 0.);
            assert!(cert.derivative_coefficients > 5);
            let mut observed = f64::INFINITY;
            let mut max_pos = 0.0_f64;
            let mut max_jet = 0.0_f64;
            let r0 = r.jet_ordered(4., 0).unwrap()[0];
            for i in 0..=200 {
                let t = i as f64 / 200.;
                let v = 4. + 5. * t;
                let rj = r.jet_ordered(v, 2).unwrap();
                let projected = rj[1][2] * if reverse { -1. } else { 1. };
                observed = observed.min(projected);
                // Independent scalar rational derivative via Bernstein power polynomial.
                let s0 = if reverse { 1. - t } else { t };
                let (w0, dw0, n, dn) = if rational {
                    // W=1-3/4*t+3/4*t^2; Q=9*t-63/4*t²+47/4*t³.
                    (
                        1. - 0.75 * s0 + 0.75 * s0 * s0,
                        -0.75 + 1.5 * s0,
                        9. * s0 - 15.75 * s0 * s0 + 11.75 * s0 * s0 * s0,
                        9. - 31.5 * s0 + 35.25 * s0 * s0,
                    )
                } else {
                    (
                        1.,
                        0.,
                        12. * s0 - 21. * s0 * s0 + 14. * s0 * s0 * s0,
                        12. - 42. * s0 + 42. * s0 * s0,
                    )
                };
                let expected = (dn * w0 - n * dw0) / (5. * w0 * w0);
                assert!(
                    (projected - expected).abs() < 1e-11,
                    "{rational} {reverse} {t}: {projected} vs {expected}"
                );
                assert!(projected >= cert.projected_derivative_lower_mm_per_native_parameter);
                for u in [-3., -1.3, 0.7, 7.] {
                    let a = c.jet_ordered(u, 2).unwrap();
                    let j = s.region.surface().jet_ordered(u, v, 2).unwrap();
                    let expected = std::array::from_fn(|k| a[0][k] + rj[0][k] - r0[k]);
                    max_pos = max_pos.max(distance(expected, j[0][0]));
                    max_jet = max_jet
                        .max(distance(a[1], j[1][0]))
                        .max(distance(rj[1], j[0][1]))
                        .max(distance(a[2], j[2][0]))
                        .max(distance(rj[2], j[0][2]))
                        .max(norm(j[1][1]));
                    assert!(
                        norm(cross(j[1][0], j[0][1]))
                            >= s.certificate.jacobian_area_lower_mm2_per_native_uv
                    );
                }
            }
            assert!(max_pos < 1e-11 && max_jet < 1e-11);
            println!("nonmonotone rail rational={rational} reversed={reverse} samples804 observed {observed:e} certified {:e}, {} positive coefficients, pos {max_pos:e} jets {max_jet:e}",cert.projected_derivative_lower_mm_per_native_parameter,cert.derivative_coefficients);
        }
    }
}
