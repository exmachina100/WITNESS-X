//! Red-pending current C27 lane extension: exact common multispan original U
//! axis and rational weights, genuine shape change, preserved native V C2.
use witness_x::{
    graph_lens::{
        loft_native_rational_sections, NativeLoftSection, NativeRationalLoftError,
        NativeRationalLoftSpec,
    },
    nurbs::{Axis, IsoCurve},
    trim::TrimLocation,
    Point,
};

fn profile() -> Vec<NativeLoftSection> {
    let axis = Axis::new(3, vec![-2., -2., -2., -2., -1., 2., 2., 2., 2.]).unwrap();
    let weights = vec![1., 0.5, 1., 0.75, 1.];
    let x = [
        [0., 2., 4., 7., 9.],
        [1., 3., 6., 9., 12.],
        [-1., 1., 5., 8., 11.],
    ];
    let y = [
        [0., 1., 3., 2., 4.],
        [0., 4., 1., 5., 2.],
        [2., 0., 4., 3., 6.],
    ];
    (0..3)
        .map(|i| NativeLoftSection {
            station: [-2., 3., 13.][i],
            curve: IsoCurve::new(
                axis.clone(),
                (0..5)
                    .map(|k| [x[i][k], y[i][k], [1., 6., 16.][i]])
                    .collect(),
                weights.clone(),
            )
            .unwrap(),
        })
        .collect()
}
fn spec(sign: i8) -> NativeRationalLoftSpec {
    NativeRationalLoftSpec {
        axial_gauge_axis: 2,
        axial_gauge_sign: sign,
        section_projection: [1, 0, 0],
        position_tolerance_mm: 1e-8,
        first_jet_tolerance_mm_per_native_parameter: 1e-8,
        second_jet_tolerance_mm_per_native_parameter_squared: 1e-8,
    }
}
fn norm(p: Point) -> f64 {
    p.into_iter().fold(0., f64::hypot)
}
fn delta(a: Point, b: Point) -> f64 {
    norm(std::array::from_fn(|k| a[k] - b[k]))
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn mix(a: Point, b: Point, h: f64) -> Point {
    std::array::from_fn(|k| (1. - h) * a[k] + h * b[k])
}
#[test]
fn common_nonuniform_multispan_u_preserves_original_basis_and_exact_v_c2() {
    use std::fmt::Write;
    let mut report = String::new();
    for sign in [1_i8, -1] {
        let mut source = profile();
        if sign == -1 {
            source.reverse();
            for (s, v) in source.iter_mut().zip([-2., 8., 13.]) {
                s.station = v;
            }
        }
        let original = source.clone();
        // Current exact source refuses this at its single-cell nu==degree+1 guard.
        let loft = loft_native_rational_sections(&source, spec(sign)).unwrap();
        assert_eq!(source, original);
        assert_eq!(loft.original_sections, original);
        assert_eq!(loft.boundaries.initial_section, original[0].curve);
        assert_eq!(loft.boundaries.terminal_section, original[2].curve);
        let s = loft.region.surface();
        assert_eq!(s.axes().0, original[0].curve.axis());
        assert_eq!(
            s.axes().0.knots(),
            &[-2., -2., -2., -2., -1., 2., 2., 2., 2.]
        );
        assert_eq!(s.axes().0.pole_count(), 5);
        assert_eq!(s.axes().1.degree(), 5);
        assert_eq!(s.axes().1.pole_count(), 11);
        assert_eq!(loft.certificate.native_v_cells, 2);
        assert_eq!(loft.certificate.exact_interior_c2_joins, 1);
        assert!(loft.certificate.injective_axial_gauge);
        assert!(loft.certificate.nontranslational_source_shapes);
        // Original source rows and original rational weights stay bit-identical,
        // including the interior V station. No replacement with refined U cells.
        let (weight_rows, remainder) = s.weights().as_chunks::<5>();
        assert!(remainder.is_empty());
        for row in weight_rows {
            assert_eq!(row, original[0].curve.weights());
        }
        for (sec, row) in original.iter().zip([0, 5, 10]) {
            assert_eq!(&s.poles()[row * 5..(row + 1) * 5], sec.curve.poles());
        }
        assert_eq!(
            loft.region.classify([0., 1.]).unwrap(),
            TrimLocation::Inside
        );
        assert_eq!(
            loft.region.classify([3., 1.]).unwrap(),
            TrimLocation::Outside
        );
        let lower = loft
            .certificate
            .section_projection_derivative_lower_mm_per_native_u;
        let area = loft.certificate.jacobian_area_lower_mm2_per_native_uv;
        assert!(lower > 0. && lower <= 1. / 64.);
        assert!(area > 0. && area <= 1. / 128.);
        let us = [-2., -1.75, -1.5, -1.25, -1., -0.5, 0., 0.5, 1., 1.5, 2.];
        let mut worst = 0.0_f64;
        let mut samples = 0;
        for u in us {
            for sec in &original {
                let c = sec.curve.jet_ordered(u, 2).unwrap();
                let j = s.jet_ordered(u, sec.station, 2).unwrap();
                assert!(delta(c[0], j[0][0]) < 1e-10);
                assert!(delta(c[1], j[1][0]) < 1e-10);
                assert!(delta(c[2], j[2][0]) < 1e-10);
                assert!(delta(j[0][1], [0., 0., f64::from(sign)]) < 1e-10);
                assert!(norm(j[0][2]) < 1e-10 && norm(j[1][1]) < 1e-10);
            }
            for (cell, pair) in original.windows(2).enumerate() {
                let a = pair[0].curve.jet_ordered(u, 2).unwrap();
                let b = pair[1].curve.jet_ordered(u, 2).unwrap();
                let span = pair[1].station - pair[0].station;
                for t in [0., 0.125, 0.25, 0.5, 0.75, 0.875, 1.] {
                    let v = pair[0].station + t * span;
                    // Bernstein-tail form independent from implementation power expression.
                    let h = 10. * t * t * t * (1. - t) * (1. - t)
                        + 5. * t * t * t * t * (1. - t)
                        + t * t * t * t * t;
                    let hp = 30. * t * t * (1. - t) * (1. - t) / span;
                    let hpp = 60. * t * (1. - t) * (1. - 2. * t) / (span * span);
                    let mut p = mix(a[0], b[0], h);
                    p[2] = a[0][2] + (b[0][2] - a[0][2]) * t;
                    let mut dv = std::array::from_fn(|k| hp * (b[0][k] - a[0][k]));
                    dv[2] = f64::from(sign);
                    let mut dvv = std::array::from_fn(|k| hpp * (b[0][k] - a[0][k]));
                    dvv[2] = 0.;
                    let duv = std::array::from_fn(|k| hp * (b[1][k] - a[1][k]));
                    let j = s.jet_ordered(u, v, 2).unwrap();
                    let actual = [j[0][0], j[1][0], j[0][1], j[2][0], j[1][1], j[0][2]];
                    let expected = [p, mix(a[1], b[1], h), dv, mix(a[2], b[2], h), duv, dvv];
                    for (x, y) in actual.into_iter().zip(expected) {
                        let gap = delta(x, y);
                        assert!(gap < 1e-10);
                        worst = worst.max(gap);
                    }
                    assert!(j[1][0][0] >= lower);
                    assert!(norm(cross(j[1][0], j[0][1])) >= area);
                    write!(
                        &mut report,
                        "{sign},{cell},{u:.17e},{v:.17e},{lower:.17e},{area:.17e}"
                    )
                    .unwrap();
                    for value in actual.into_iter().flatten() {
                        write!(&mut report, ",{value:.17e}").unwrap();
                    }
                    writeln!(&mut report).unwrap();
                    samples += 1;
                }
            }
        }
        // Actual knot side continuity, separately in U and V; the exact
        // Fraction oracle verifies both native polynomial limits at U=-1.
        for v in [
            original[0].station,
            (original[0].station + original[1].station) * 0.5,
            original[1].station,
        ] {
            let center = s.jet_ordered(-1., v, 2).unwrap();
            for offset in [-1e-7, 1e-7] {
                let side = s.jet_ordered(-1. + offset, v, 2).unwrap();
                for (i, j) in [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)] {
                    assert!(delta(center[i][j], side[i][j]) < 1e-5);
                }
            }
        }
        for u in [-1.25, -1., 0.5] {
            let v = original[1].station;
            let center = s.jet_ordered(u, v, 2).unwrap();
            for offset in [-1e-7, 1e-7] {
                let side = s.jet_ordered(u, v + offset, 2).unwrap();
                for (i, j) in [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)] {
                    assert!(delta(center[i][j], side[i][j]) < 1e-5);
                }
            }
        }
        assert_eq!(samples, 154);
        println!("native common multispan U sign={sign}: {samples} actual source-law stations, max jet gap {worst:e}, whole projection lower {lower:e}, Jacobian lower {area:e}");
    }
    if let Ok(path) = std::env::var("WX_WK99_05_MULTISPAN_LOFT") {
        std::fs::write(path, report).unwrap();
    }
}

#[test]
fn common_multispan_unsupported_or_unproved_inputs_refuse_without_downgrade() {
    let source = profile();
    let mut bad = source.clone();
    bad[1].curve = IsoCurve::new(
        Axis::new(3, vec![-2., -2., -2., -2., 0., 2., 2., 2., 2.]).unwrap(),
        source[1].curve.poles().to_vec(),
        source[1].curve.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        loft_native_rational_sections(&bad, spec(1)),
        Err(NativeRationalLoftError::IncompatibleSectionBasis { index: 1 })
    ));
    bad = source.clone();
    bad[1].curve = IsoCurve::new(
        source[1].curve.axis().clone(),
        source[1].curve.poles().to_vec(),
        vec![1., 0.5, 0.75, 0.75, 1.],
    )
    .unwrap();
    assert!(matches!(
        loft_native_rational_sections(&bad, spec(1)),
        Err(NativeRationalLoftError::IncompatibleSectionWeights { index: 1 })
    ));
    bad = source.clone();
    let mut p = source[1].curve.poles().to_vec();
    p[2][0] = p[1][0] - 1.;
    bad[1].curve = IsoCurve::new(
        source[1].curve.axis().clone(),
        p,
        source[1].curve.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        loft_native_rational_sections(&bad, spec(1)),
        Err(NativeRationalLoftError::UnprovedSectionMonotonicity { index: 1 })
    ));
    // A C1 U knot must not be labeled as a complete C2 profile.
    bad = source.clone();
    for sec in &mut bad {
        let mut p = sec.curve.poles().to_vec();
        let last = *p.last().unwrap();
        p.push([last[0] + 1., last[1], last[2]]);
        sec.curve = IsoCurve::new(
            Axis::new(3, vec![-2., -2., -2., -2., -1., -1., 2., 2., 2., 2.]).unwrap(),
            p,
            vec![1., 0.5, 1., 0.75, 1., 0.5],
        )
        .unwrap();
    }
    assert!(matches!(
        loft_native_rational_sections(&bad, spec(1)),
        Err(NativeRationalLoftError::UnsupportedSection { index: 0 })
    ));
    // Proposed first profile certifies exact stored homogeneous insertion;
    // alpha=1/5 for this changed domain cannot roundtrip in binary64.
    bad = source.clone();
    for sec in &mut bad {
        sec.curve = IsoCurve::new(
            Axis::new(3, vec![-2., -2., -2., -2., -1., 3., 3., 3., 3.]).unwrap(),
            sec.curve.poles().to_vec(),
            sec.curve.weights().to_vec(),
        )
        .unwrap();
    }
    assert!(matches!(
        loft_native_rational_sections(&bad, spec(1)),
        Err(NativeRationalLoftError::InexactArithmetic)
    ));
    bad = source.clone();
    for (i, sec) in bad.iter_mut().enumerate() {
        let p = source[0]
            .curve
            .poles()
            .iter()
            .map(|p| [p[0] + i as f64, p[1], sec.station + 3.])
            .collect();
        sec.curve = IsoCurve::new(
            source[0].curve.axis().clone(),
            p,
            source[0].curve.weights().to_vec(),
        )
        .unwrap();
    }
    assert!(matches!(
        loft_native_rational_sections(&bad, spec(1)),
        Err(NativeRationalLoftError::TranslateOnly)
    ));
}
