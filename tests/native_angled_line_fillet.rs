use witness_x::{
    graph_lens::{fillet_native_angled_lines, AngledCurveFilletSpec, NativeCurveToolError},
    nurbs::{Axis, IsoCurve},
    Point,
};

fn line(a: Point, b: Point, lo: f64, hi: f64) -> IsoCurve {
    IsoCurve::new(
        Axis::new(1, vec![lo, lo, hi, hi]).unwrap(),
        vec![a, b],
        vec![1.; 2],
    )
    .unwrap()
}
fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|k| a[k] - b[k])
}
fn dot(a: Point, b: Point) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}
fn norm(a: Point) -> f64 {
    dot(a, a).sqrt()
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn unit(a: Point) -> Point {
    a.map(|x| x / norm(a))
}
fn spec(radius_mm: f64) -> AngledCurveFilletSpec {
    AngledCurveFilletSpec {
        radius_mm,
        position_tolerance_mm: 1e-8,
        tangent_tolerance_deg: 1e-7,
    }
}

#[test]
fn tilted_original_lines_acute_obtuse_and_reversed_turns_preserve_native_domains() {
    let corner = [17., -13., 5.];
    let radius = 0.7;
    let mut max_radius = 0.0_f64;
    let mut max_source = 0.0_f64;
    let mut max_plane = 0.0_f64;
    let mut max_certificate = 0.0_f64;
    let mut max_join = 0.0_f64;
    let mut max_angle = 0.0_f64;
    let mut min_speed = f64::INFINITY;
    // Both original direction lengths are 3. Their product dot signs yield
    // respectively acute and obtuse turns; the third reverses the first.
    let fixtures = [
        ([1., 2., 2.], [2., 1., 2.]),
        ([1., 2., 2.], [-2., -2., -1.]),
        ([-2., -1., -2.], [-1., -2., -2.]),
    ];
    for (d1, d2) in fixtures {
        let a = std::array::from_fn(|k| corner[k] - 6. * d1[k]);
        let b = std::array::from_fn(|k| corner[k] + 8. * d2[k]);
        let first = line(a, corner, -7., 12.);
        let second = line(corner, b, 3., 27.);
        let q = fillet_native_angled_lines(&first, &second, spec(radius)).unwrap();
        assert_eq!(q.original, [first.clone(), second.clone()]);
        assert_eq!(q.fillet.axis().degree(), 2);
        assert_eq!(q.fillet.axis().pole_count(), 3);
        assert_eq!(q.fillet.poles()[1], corner);
        assert_eq!(
            q.retained[0].axis().domain(),
            [-7., q.original_trim_parameters[0]]
        );
        assert_eq!(
            q.retained[1].axis().domain(),
            [q.original_trim_parameters[1], 27.]
        );
        // Independent geometric oracle, using angle acos rather than the
        // implementation's half-angle construction and explicit fixture lengths.
        let c = dot(d1, d2) / 9.;
        let theta = c.acos();
        let setback = radius * (theta / 2.).tan();
        let u = 12. - 19. * setback / 18.;
        let v = 3. + setback;
        assert!((q.original_trim_parameters[0] - u).abs() < 2e-13);
        assert!((q.original_trim_parameters[1] - v).abs() < 2e-13);
        assert!((q.fillet.weights()[1] - (theta / 2.).cos()).abs() < 2e-14);
        assert!((q.turn_angle_deg - theta.to_degrees()).abs() < 2e-12);
        let n = unit(cross(d1, d2));
        let normal_in = cross(n, unit(d1));
        let independent_center: Point =
            std::array::from_fn(|k| corner[k] - d1[k] / 3. * setback + radius * normal_in[k]);
        assert!(norm(sub(q.center_mm, independent_center)) < 2e-13);
        let retained_ranges = [q.retained[0].axis().domain(), q.retained[1].axis().domain()];
        for (i, [lo, hi]) in retained_ranges.into_iter().enumerate() {
            for j in 0..=32 {
                let t = match j {
                    0 => lo,
                    32 => hi,
                    _ => lo + (hi - lo) * j as f64 / 32.,
                };
                let old = q.original[i].jet_ordered(t, 1).unwrap();
                let new = q.retained[i].jet_ordered(t, 1).unwrap();
                let gap = norm(sub(old[0], new[0]));
                assert!(gap <= q.retained_source_gap_bound_mm + 2e-13);
                assert!(norm(sub(old[1], new[1])) < 3e-13);
                max_source = max_source.max(gap);
            }
        }
        let mut case_radius = 0.0_f64;
        let mut case_plane = 0.0_f64;
        for j in 0..=128 {
            let t = j as f64 / 128.;
            let jet = q.fillet.jet_ordered(t, 2).unwrap();
            let dr = sub(jet[0], independent_center);
            let radius_gap = (norm(dr) - radius).abs();
            let plane_gap = dot(sub(jet[0], corner), n).abs();
            case_radius = case_radius.max(radius_gap);
            case_plane = case_plane.max(plane_gap);
            assert!((dot(dr, jet[1]) / norm(jet[1])).abs() < 2e-12);
            assert!(
                dot(jet[1], q.projection_direction)
                    >= q.projected_speed_lower_mm_per_parameter - 2e-12
            );
            let curvature = norm(cross(jet[1], jet[2])) / norm(jet[1]).powi(3);
            assert!((curvature - 1. / radius).abs() < 2e-11);
        }
        // The outward certificate encloses exact coefficients; evaluator and
        // independently reconstructed oracle add their own finite roundoff.
        assert!(case_radius <= q.radius_gap_bound_mm + 2e-13);
        assert!(case_plane <= q.plane_gap_bound_mm + 2e-13);
        assert!(q.radius_gap_bound_mm < 1e-8 && q.plane_gap_bound_mm < 1e-8);
        max_radius = max_radius.max(case_radius);
        max_plane = max_plane.max(case_plane);
        max_join = max_join.max(q.max_join_gap_mm);
        max_angle = max_angle.max(q.max_join_tangent_angle_deg);
        max_certificate = max_certificate.max(q.radius_gap_bound_mm);
        min_speed = min_speed.min(q.projected_speed_lower_mm_per_parameter);
    }
    eprintln!(
        "G37 extension: 3 original tilted corners; 387 arc radius/planarity/curvature stations, 198 retained native-source stations; radius error {max_radius:.6e} mm, whole radial bound {max_certificate:.6e} mm, retained gap {max_source:.6e} mm, plane {max_plane:.6e} mm, join {max_join:.6e} mm tangent {max_angle:.6e} deg, progress lower {min_speed:.6e} mm/t"
    );
}

#[test]
fn refuses_noncoincident_collinear_incompatible_radius_and_non_affine() {
    let first = line([-6., -12., -12.], [0.; 3], -7., 12.);
    let second = line([0.; 3], [16., 8., 16.], 3., 27.);
    assert!(matches!(
        fillet_native_angled_lines(&first, &second, spec(100.)),
        Err(NativeCurveToolError::IncompatibleFilletRadius)
    ));
    assert!(matches!(
        fillet_native_angled_lines(&first, &second, spec(f64::NAN)),
        Err(NativeCurveToolError::InvalidInput)
    ));
    for end in [[1., 2., 2.], [-1., -2., -2.], [0.; 3]] {
        assert!(matches!(
            fillet_native_angled_lines(&first, &line([0.; 3], end, 3., 27.), spec(0.2)),
            Err(NativeCurveToolError::UnsupportedSource)
        ));
    }
    assert!(matches!(
        fillet_native_angled_lines(
            &first,
            &line([0., 0.001, 0.], [16., 8., 16.], 3., 27.),
            spec(0.2)
        ),
        Err(NativeCurveToolError::NoncoincidentCorner)
    ));
    let rational_line = IsoCurve::new(
        second.axis().clone(),
        second.poles().to_vec(),
        vec![1., 0.5],
    )
    .unwrap();
    assert!(matches!(
        fillet_native_angled_lines(&first, &rational_line, spec(0.2)),
        Err(NativeCurveToolError::UnsupportedSource)
    ));
    let tight = AngledCurveFilletSpec {
        position_tolerance_mm: 1e-17,
        ..spec(0.7)
    };
    assert!(matches!(
        fillet_native_angled_lines(&first, &second, tight),
        Err(NativeCurveToolError::Residual { .. })
    ));
    assert!(matches!(
        fillet_native_angled_lines(&first, &second, spec(1e-300)),
        Err(NativeCurveToolError::IncompatibleFilletRadius)
    ));
    let near = line([0.; 3], [1., 2., 2.0000000001], 3., 27.);
    assert!(matches!(
        fillet_native_angled_lines(&first, &near, spec(0.2)),
        Err(NativeCurveToolError::UnsupportedSource)
    ));
}
