use witness_x::{
    graph_lens::{
        loft_native_rational_sections, NativeLoftSection, NativeRationalLoftError,
        NativeRationalLoftSpec,
    },
    nurbs::{Axis, IsoCurve},
    trim::TrimLocation,
    Point,
};
fn curve(p: Vec<Point>) -> IsoCurve {
    IsoCurve::new(
        Axis::new(2, vec![-3., -3., -3., 7., 7., 7.]).unwrap(),
        p,
        vec![0.5, 0.5, 1.],
    )
    .unwrap()
}
fn sections() -> Vec<NativeLoftSection> {
    vec![
        NativeLoftSection {
            station: -2.,
            curve: curve(vec![[3., 0., 1.], [3., 3., 1.], [0., 3., 1.]]),
        },
        NativeLoftSection {
            station: 3.,
            curve: curve(vec![[4., -1., 6.], [5., 3., 6.], [1., 4., 6.]]),
        },
        NativeLoftSection {
            station: 13.,
            curve: curve(vec![[2., 2., 16.], [3., 5., 16.], [-1., 5., 16.]]),
        },
    ]
}
fn spec(sign: i8) -> NativeRationalLoftSpec {
    NativeRationalLoftSpec {
        axial_gauge_axis: 2,
        axial_gauge_sign: sign,
        section_projection: [-1, 1, 0],
        position_tolerance_mm: 1e-8,
        first_jet_tolerance_mm_per_native_parameter: 1e-8,
        second_jet_tolerance_mm_per_native_parameter_squared: 1e-8,
    }
}
fn norm(p: Point) -> f64 {
    p.into_iter().fold(0.0_f64, f64::hypot)
}
fn diff(a: Point, b: Point) -> f64 {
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
fn native_c2_loft_interpolates_three_nontranslated_rational_original_sections() {
    for reverse in [false, true] {
        let mut input = sections();
        if reverse {
            input.reverse();
            for (s, v) in input.iter_mut().zip([-2., 8., 13.]) {
                s.station = v;
            }
        }
        let sign = if reverse { -1 } else { 1 };
        let immutable = input.clone();
        let q = loft_native_rational_sections(&input, spec(sign)).unwrap();
        assert_eq!(input, immutable);
        assert_eq!(q.original_sections, input);
        assert_eq!(q.certificate.section_count, 3);
        assert_eq!(q.certificate.native_v_cells, 2);
        assert_eq!(q.certificate.exact_interior_c2_joins, 1);
        assert!(q.certificate.nontranslational_source_shapes);
        let s = q.region.surface();
        assert_eq!(s.axes().0, input[0].curve.axis());
        assert_eq!(s.axes().1.degree(), 5);
        assert_eq!(s.axes().1.pole_count(), 11);
        assert_eq!(q.boundaries.initial_section, input[0].curve);
        assert_eq!(q.boundaries.terminal_section, input[2].curve);
        assert_eq!(q.region.classify([1., 0.]).unwrap(), TrimLocation::Inside);
        assert_eq!(q.region.classify([8., 0.]).unwrap(), TrimLocation::Outside);
        let mut original_gap = 0.0_f64;
        let mut station_jet = 0.0_f64;
        let mut pos = 0.0_f64;
        let mut first = 0.0_f64;
        let mut second = 0.0_f64;
        let mut mixed = 0.0_f64;
        let mut area = f64::INFINITY;
        for i in 0..21 {
            let u = match i {
                0 => -3.,
                20 => 7.,
                _ => -3. + 10. * (i as f64 - 0.389) / 20.,
            };
            for sec in &input {
                let a = sec.curve.jet_ordered(u, 2).unwrap();
                let b = s.jet_ordered(u, sec.station, 2).unwrap();
                original_gap = original_gap.max(diff(a[0], b[0][0]));
                station_jet = station_jet
                    .max(diff(a[1], b[1][0]))
                    .max(diff(a[2], b[2][0]))
                    .max(diff([0., 0., f64::from(sign)], b[0][1]))
                    .max(norm(b[0][2]))
                    .max(norm(b[1][1]));
            }
            for pair in input.windows(2) {
                let a = pair[0].curve.jet_ordered(u, 2).unwrap();
                let b = pair[1].curve.jet_ordered(u, 2).unwrap();
                let span = pair[1].station - pair[0].station;
                for j in 0..17 {
                    let t = (j as f64 + 0.217) / 17.;
                    let v = pair[0].station + t * span;
                    // Independent evaluation using Bernstein polynomial tail
                    // probability instead of operation's power expression.
                    let h =
                        10. * t.powi(3) * (1. - t).powi(2) + 5. * t.powi(4) * (1. - t) + t.powi(5);
                    let hp = 30. * t.powi(2) * (1. - t).powi(2) / span;
                    let hpp = 60. * t * (1. - t) * (1. - 2. * t) / span.powi(2);
                    let s = s.jet_ordered(u, v, 2).unwrap();
                    let mut p = std::array::from_fn(|k| a[0][k] + (b[0][k] - a[0][k]) * h);
                    p[2] = a[0][2] + (b[0][2] - a[0][2]) * t;
                    let du = std::array::from_fn(|k| a[1][k] + (b[1][k] - a[1][k]) * h);
                    let duu = std::array::from_fn(|k| a[2][k] + (b[2][k] - a[2][k]) * h);
                    let mut dv = std::array::from_fn(|k| (b[0][k] - a[0][k]) * hp);
                    dv[2] = f64::from(sign);
                    let mut dvv = std::array::from_fn(|k| (b[0][k] - a[0][k]) * hpp);
                    dvv[2] = 0.;
                    let duv = std::array::from_fn(|k| (b[1][k] - a[1][k]) * hp);
                    pos = pos.max(diff(p, s[0][0]));
                    first = first.max(diff(du, s[1][0])).max(diff(dv, s[0][1]));
                    second = second.max(diff(duu, s[2][0])).max(diff(dvv, s[0][2]));
                    mixed = mixed.max(diff(duv, s[1][1]));
                    area = area.min(norm(cross(s[1][0], s[0][1])));
                }
            }
        }
        // Genuine C2 join at actual native station: one-sided approach
        // first/second derivatives converge to native exact station jets.
        let v = input[1].station;
        let center = s.jet_ordered(1.7, v, 2).unwrap();
        let mut one_sided = 0.0_f64;
        for eps in [-1e-7, 1e-7] {
            let j = s.jet_ordered(1.7, v + eps, 2).unwrap();
            one_sided = one_sided
                .max(diff(j[1][0], center[1][0]))
                .max(diff(j[0][1], center[0][1]))
                .max(diff(j[2][0], center[2][0]))
                .max(diff(j[1][1], center[1][1]))
                .max(diff(j[0][2], center[0][2]));
        }
        assert!(
            original_gap < 1e-11
                && station_jet < 1e-11
                && pos < 1e-11
                && first < 1e-11
                && second < 1e-11
                && mixed < 1e-11
                && one_sided < 1e-5
        );
        assert!(area >= q.certificate.jacobian_area_lower_mm2_per_native_uv);
        eprintln!("native C2 rational loft reverse={reverse}: 714 independent off-grid positions, 63 original section stations gap {original_gap:.6e} mm, original through-order-2 station jet gap {station_jet:.6e}; interpolation {pos:.6e}, first {first:.6e}, second {second:.6e}, mixed {mixed:.6e}, one-sided 1e-7 jet approach {one_sided:.6e}; minimum area {area:.6e} lower {:.6e}",q.certificate.jacobian_area_lower_mm2_per_native_uv);
    }
}
#[test]
fn incompatible_weights_gauge_folds_translation_and_inexact_station_refuse() {
    let base = sections();
    let mut bad = base.clone();
    bad[1].curve = IsoCurve::new(
        base[1].curve.axis().clone(),
        base[1].curve.poles().to_vec(),
        vec![0.5, 0.75, 1.],
    )
    .unwrap();
    assert!(matches!(
        loft_native_rational_sections(&bad, spec(1)),
        Err(NativeRationalLoftError::IncompatibleSectionWeights { index: 1 })
    ));
    bad = base.clone();
    bad[1].station = 4.;
    assert!(matches!(
        loft_native_rational_sections(&bad, spec(1)),
        Err(NativeRationalLoftError::IncompatibleGaugeStation { index: 1 })
    ));
    bad = base.clone();
    bad[1].curve = curve(vec![[4., -1., 6.], [5., 3., 6.25], [1., 4., 6.]]);
    assert!(matches!(
        loft_native_rational_sections(&bad, spec(1)),
        Err(NativeRationalLoftError::NonplanarSection { index: 1 })
    ));
    bad = base.clone();
    bad[1].curve = curve(vec![[4., -1., 6.], [0., 3., 6.], [4., -1., 6.]]);
    assert!(matches!(
        loft_native_rational_sections(&bad, spec(1)),
        Err(NativeRationalLoftError::UnprovedSectionMonotonicity { index: 1 })
    ));
    bad = base.clone();
    for (i, s) in bad.iter_mut().enumerate() {
        let z = s.station + 3.;
        let x = i as f64;
        s.curve = curve(vec![[3. + x, 0., z], [3. + x, 3., z], [x, 3., z]]);
    }
    assert!(matches!(
        loft_native_rational_sections(&bad, spec(1)),
        Err(NativeRationalLoftError::TranslateOnly)
    ));
    bad = base.clone();
    bad[1].station = 4.;
    bad[1].curve = curve(vec![[4., -1., 7.], [5., 3., 7.], [1., 4., 7.]]);
    assert!(matches!(
        loft_native_rational_sections(&bad, spec(1)),
        Err(NativeRationalLoftError::InexactArithmetic)
    ));
}

#[test]
fn four_distinct_sections_form_three_native_cells_and_two_c2_interior_joins() {
    let mut input = sections();
    input.push(NativeLoftSection {
        station: 18.,
        curve: curve(vec![[3., -2., 21.], [4., 2., 21.], [-2., 4., 21.]]),
    });
    let q = loft_native_rational_sections(&input, spec(1)).unwrap();
    assert_eq!(q.certificate.section_count, 4);
    assert_eq!(q.certificate.native_v_cells, 3);
    assert_eq!(q.certificate.exact_interior_c2_joins, 2);
    assert_eq!(q.region.surface().axes().1.pole_count(), 16);
    let mut station_gap = 0.0_f64;
    let mut station_jet = 0.0_f64;
    let mut mid_gap = 0.0_f64;
    for i in 0..17 {
        let u = -3. + 10. * (i as f64 + 0.319) / 17.;
        for sec in &input {
            let c = sec.curve.jet_ordered(u, 2).unwrap();
            let s = q.region.surface().jet_ordered(u, sec.station, 2).unwrap();
            station_gap = station_gap.max(diff(c[0], s[0][0]));
            station_jet = station_jet
                .max(diff(c[1], s[1][0]))
                .max(diff(c[2], s[2][0]))
                .max(diff([0., 0., 1.], s[0][1]))
                .max(norm(s[0][2]))
                .max(norm(s[1][1]));
        }
        for pair in input.windows(2) {
            let c0 = pair[0].curve.jet_ordered(u, 0).unwrap()[0];
            let c1 = pair[1].curve.jet_ordered(u, 0).unwrap()[0];
            let expected = std::array::from_fn(|k| (c0[k] + c1[k]) * 0.5);
            let v = (pair[0].station + pair[1].station) * 0.5;
            let actual = q.region.surface().jet_ordered(u, v, 1).unwrap();
            mid_gap = mid_gap.max(diff(expected, actual[0][0]));
            assert!(
                norm(cross(actual[1][0], actual[0][1]))
                    >= q.certificate.jacobian_area_lower_mm2_per_native_uv
            );
        }
    }
    assert!(station_gap < 1e-11 && station_jet < 1e-11 && mid_gap < 1e-11);
    eprintln!("4-source 3-cell native C2 loft: 68 original station comparisons gap {station_gap:.6e} mm, through-order-2 jet gap {station_jet:.6e}, 51 genuine interior midpoint positions gap {mid_gap:.6e} mm; actual two C2 interior joins");
}
