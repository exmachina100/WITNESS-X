use witness_x::{
    graph_lens::{
        sweep_native_rotation_minimizing_quarter, TransportedSweepError, TransportedSweepSpec,
    },
    nurbs::{Axis, IsoCurve},
};
fn source(sign: i8) -> (IsoCurve, IsoCurve, TransportedSweepSpec) {
    let c = [2., -1., 3.];
    let t = f64::from(sign);
    let rail = IsoCurve::new(
        Axis::new(2, vec![-3., -3., -3., 5., 5., 5.]).unwrap(),
        vec![
            [7., -1., 3.],
            [7., -1. + 5. * t, 3.],
            [2., -1. + 5. * t, 3.],
        ],
        vec![0.5, 0.5, 1.],
    )
    .unwrap();
    let section = IsoCurve::new(
        Axis::new(2, vec![2., 2., 2., 6., 6., 6.]).unwrap(),
        vec![[6., -1., 2.], [8., -1., 3.], [7., -1., 5.]],
        vec![1., 0.5, 0.75],
    )
    .unwrap();
    let spec = TransportedSweepSpec {
        axes: [0, 1, 2],
        rail_center_mm: c,
        turn_sign: sign,
        section_monotone_axis: 2,
        section_monotone_sign: 1,
        position_tolerance_mm: 1e-8,
        first_jet_tolerance: 1e-8,
        second_jet_tolerance: 1e-8,
    };
    (section, rail, spec)
}
#[test]
fn genuine_circular_rail_transports_original_rational_cross_section() {
    for sign in [-1, 1] {
        let (section, rail, spec) = source(sign);
        let q = sweep_native_rotation_minimizing_quarter(&section, &rail, spec).unwrap();
        assert_eq!(q.source_section, section);
        assert_eq!(q.source_rail, rail);
        assert!(q.whole_jacobian_lower_mm2_per_native_uv > 0.);
        let p = q.region.surface().jet_ordered(4., 1., 0).unwrap()[0][0];
        let rho = section.jet_ordered(4., 0).unwrap()[0][0] - 2.;
        assert!(((p[0] - 2.).hypot(p[1] + 1.) - rho).abs() < 1e-10);
        assert!(
            q.max_position_gap_mm < 1e-9
                && q.max_first_jet_gap < 1e-9
                && q.max_second_jet_gap < 1e-9
        );
        println!("actual rotation-minimizing circular rail sign {sign}, {} original section/rail jet stations, pos {:.6e} mm, first {:.6e}, second {:.6e}, orthogonality {:.6e}, frame spin {:.6e}, whole Jacobian {:.6e}",q.independent_stations,q.max_position_gap_mm,q.max_first_jet_gap,q.max_second_jet_gap,q.max_rail_frame_orthogonality_error,q.max_frame_spin_about_rail_tangent,q.whole_jacobian_lower_mm2_per_native_uv);
    }
}
#[test]
fn rejects_axis_contact_and_nonmatching_rail() {
    let (section, rail, spec) = source(1);
    let mut p = section.poles().to_vec();
    p[0][0] = 2.;
    let contact = IsoCurve::new(section.axis().clone(), p, section.weights().to_vec()).unwrap();
    assert!(matches!(
        sweep_native_rotation_minimizing_quarter(&contact, &rail, spec),
        Err(TransportedSweepError::AxisContact)
    ));
    let mut p = rail.poles().to_vec();
    p[1][0] += 0.25;
    let bad = IsoCurve::new(rail.axis().clone(), p, rail.weights().to_vec()).unwrap();
    assert!(matches!(
        sweep_native_rotation_minimizing_quarter(&section, &bad, spec),
        Err(TransportedSweepError::UnsupportedRail)
    ));
}
