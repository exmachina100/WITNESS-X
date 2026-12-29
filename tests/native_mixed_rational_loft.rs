use witness_x::{
    graph_lens::{
        loft_native_mixed_rational_sections, NativeLoftSection, NativeRationalLoftError,
        NativeRationalLoftSpec,
    },
    nurbs::{Axis, IsoCurve},
};
fn input() -> Vec<NativeLoftSection> {
    let a = Axis::new(2, vec![-3., -3., -3., 7., 7., 7.]).unwrap();
    [[1., 0.5, 0.25], [1., 0.125, 0.015625], [1., 0.5, 0.25]]
        .into_iter()
        .enumerate()
        .map(|(i, w)| {
            let z = [1., 6., 16.][i];
            let poles = vec![
                [0., 165. * i as f64, z],
                [165., 165. * ((i + 1) * (i + 1)) as f64, z],
                [495. + 165. * i as f64, 165. * (i as f64 - 1.), z],
            ];
            NativeLoftSection {
                station: [-2., 3., 13.][i],
                curve: IsoCurve::new(a.clone(), poles, w.to_vec()).unwrap(),
            }
        })
        .collect()
}
fn spec() -> NativeRationalLoftSpec {
    NativeRationalLoftSpec {
        axial_gauge_axis: 2,
        axial_gauge_sign: 1,
        section_projection: [1, 0, 0],
        position_tolerance_mm: 1e-8,
        first_jet_tolerance_mm_per_native_parameter: 1e-8,
        second_jet_tolerance_mm_per_native_parameter_squared: 1e-8,
    }
}
#[test]
fn exact_genuine_distinct_denominator_rational_curved_section_loft() {
    let source = input();
    let q = loft_native_mixed_rational_sections(&source, spec()).unwrap();
    assert_ne!(source[0].curve.weights(), source[1].curve.weights());
    assert_eq!(q.original_sections, source);
    assert_eq!(q.loft.original_sections, source);
    assert_eq!(q.loft.boundaries.initial_section, source[0].curve);
    assert_eq!(q.loft.boundaries.terminal_section, source[2].curve);
    assert_eq!(q.common_denominator_degree, 4);
    assert_eq!(q.unique_denominators, 2);
    assert_eq!(q.loft.certificate.exact_interior_c2_joins, 1);
    assert!(q.loft.certificate.jacobian_area_lower_mm2_per_native_uv > 0.);
    assert!(
        q.max_original_position_gap_mm < 1e-9
            && q.max_original_first_jet_gap < 1e-9
            && q.max_original_second_jet_gap < 1e-9
    );
    println!("exact mixed native rational denominator degree {}, {} true original stations, {} between-section stations, position {:.6e} mm, first {:.6e}, second {:.6e}, positive area bound {:.6e}",q.common_denominator_degree,q.independent_original_stations,q.independent_between_section_stations,q.max_original_position_gap_mm,q.max_original_first_jet_gap,q.max_original_second_jet_gap,q.loft.certificate.jacobian_area_lower_mm2_per_native_uv);
}
#[test]
fn incompatible_exact_mixed_weight_product_refuses() {
    let mut source = input();
    let c = &source[1].curve;
    source[1].curve =
        IsoCurve::new(c.axis().clone(), c.poles().to_vec(), vec![1., 0.25, 0.5]).unwrap();
    assert!(matches!(
        loft_native_mixed_rational_sections(&source, spec()),
        Err(NativeRationalLoftError::InexactArithmetic)
    ));
}
