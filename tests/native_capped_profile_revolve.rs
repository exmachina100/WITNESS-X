use witness_x::{
    graph_lens::{revolve_native_capped_profile, ProfileRevolveError, ProfileRevolveSpec},
    nurbs::{Axis, IsoCurve},
};
fn spec() -> ProfileRevolveSpec {
    ProfileRevolveSpec {
        axes: [0, 1, 2],
        base_center_mm: [0.; 3],
        position_tolerance_mm: 1e-5,
        jet_tolerance: 1e-8,
        normal_tolerance_deg: 1e-6,
        shape_tolerance_per_mm: 1e-6,
    }
}
#[test]
fn actual_cubic_and_multispan_rational_original_meridians() {
    let a = IsoCurve::new(
        Axis::new(3, vec![-3.; 4].into_iter().chain(vec![2.; 4]).collect()).unwrap(),
        vec![[2., 0., 0.], [3., 0., 1.], [4., 0., 3.], [2., 0., 5.]],
        vec![1.; 4],
    )
    .unwrap();
    let b = IsoCurve::new(
        Axis::new(2, vec![-2., -2., -2., 1., 1., 4., 4., 4.]).unwrap(),
        vec![
            [2., 0., -1.],
            [4., 0., 1.],
            [3., 0., 2.],
            [1., 0., 3.],
            [2., 0., 6.],
        ],
        vec![1., 0.5, 1., 0.75, 1.],
    )
    .unwrap();
    for (c, n) in [(a, 1), (b, 2)] {
        let got = revolve_native_capped_profile(&c, spec()).unwrap();
        assert_eq!(got.original_profile, c);
        assert_eq!(got.shell().faces().len(), 4 * n + 2);
        assert_eq!(got.shell().edges().len(), 8 * n + 4);
        assert_eq!(got.shell().vertex_count(), 4 * (n + 1));
        let [lo, hi] = c.axis().domain();
        let mut volume = 0.;
        let steps = 10000;
        let dt = (hi - lo) / steps as f64;
        for i in 0..steps {
            let p = c.jet_ordered(lo + (i as f64 + 0.5) * dt, 1).unwrap();
            volume += std::f64::consts::PI * p[0][0].powi(2) * p[1][2] * dt;
        }
        let bound = got.volume_bounds_mm3();
        assert!(bound[0] <= volume && volume <= bound[1]);
        assert!(got.maximum_source_position_gap_mm < 1e-10 && got.maximum_source_jet_gap < 1e-10);
        assert!(
            got.maximum_angular_normal_gap_deg < 1e-7
                && got.maximum_angular_shape_gap_per_mm < 1e-7
        );
        println!("capped native profile {n} original spans, {} independent source stations, position {:.6e}, jets {:.6e}, angular normal {:.6e} deg, shape {:.6e}/mm, paired lift {:.6e}, numerical volume {volume:.12} within {bound:?}, global axial derivative lower {:.6e}, Jacobian {:.6e}",got.independent_position_and_jet_stations,got.maximum_source_position_gap_mm,got.maximum_source_jet_gap,got.maximum_angular_normal_gap_deg,got.maximum_angular_shape_gap_per_mm,got.maximum_paired_lift_bound_mm,got.axial_derivative_lower_mm_per_native_parameter,got.jacobian_lower_mm2_per_native_uv);
    }
}
#[test]
fn rejects_axis_contact_and_nonmonotone_profile() {
    for p in [
        vec![[0., 0., 0.], [2., 0., 1.], [3., 0., 2.]],
        vec![[2., 0., 0.], [3., 0., 3.], [3., 0., 2.]],
    ] {
        let c = IsoCurve::new(
            Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
            p,
            vec![1.; 3],
        )
        .unwrap();
        assert!(matches!(
            revolve_native_capped_profile(&c, spec()),
            Err(ProfileRevolveError::UnsupportedProfile)
        ));
    }
}
