use witness_x::{
    graph_lens::{
        offset_circular_extrusion_normal, CylinderNormalOffsetError, CylinderNormalOffsetSpec,
    },
    nurbs::{Axis, Surface},
    Point,
};
fn cylinder(
    axes: [usize; 3],
    center: [f64; 2],
    short: bool,
    reverse_u: bool,
    reverse_v: bool,
) -> Surface {
    // Exact normalized rational quarter- and shorter circle charts,
    // not rounded cosine weights or non-dyadic normalized weights.
    let (mut radial, mut w) = if short {
        ([[25., 0.], [25., 18.75], [7., 24.]], [25. / 64., 0.5, 1.])
    } else {
        ([[3., 0.], [3., 3.], [0., 3.]], [1., 1., 2.])
    };
    if reverse_u {
        radial.reverse();
        w.reverse();
    }
    let mut z = [-2., 5.];
    if reverse_v {
        z.reverse();
    }
    let mut p = vec![];
    let mut weights = vec![];
    for height in z {
        for (i, q) in radial.iter().enumerate() {
            let mut pt = [0.; 3];
            pt[axes[0]] = center[0] + q[0];
            pt[axes[1]] = center[1] + q[1];
            pt[axes[2]] = height;
            p.push(pt);
            weights.push(w[i]);
        }
    }
    Surface::new(
        Axis::new(2, vec![-3., -3., -3., 7., 7., 7.]).unwrap(),
        Axis::new(1, vec![4., 4., 9., 9.]).unwrap(),
        p,
        weights,
    )
    .unwrap()
}
fn spec(axes: [usize; 3], center: [f64; 2], radius: f64, d: f64) -> CylinderNormalOffsetSpec {
    CylinderNormalOffsetSpec {
        axes,
        center_mm: center,
        radius_mm: radius,
        distance_mm: d,
        tolerance_mm: 1e-8,
        normal_angle_tolerance_deg: 1e-7,
    }
}
fn norm(p: Point) -> f64 {
    p.into_iter().fold(0.0_f64, f64::hypot)
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
#[test]
fn actual_circular_extrusion_true_outward_and_inward_normal_at_original_parameters() {
    for (axes, center, short, ru, rv, radius, d, outward) in [
        ([0, 1, 2], [2., -1.], false, false, false, 3., 0.75, true),
        (
            [2, 0, 1],
            [0.5, -0.25],
            true,
            true,
            false,
            25.,
            -12.5,
            false,
        ),
        ([1, 0, 2], [4., -2.], false, true, true, 3., -1.25, false),
    ] {
        let s = cylinder(axes, center, short, ru, rv);
        let immutable = s.clone();
        let q = offset_circular_extrusion_normal(&s, spec(axes, center, radius, d)).unwrap();
        let target = q.surface();
        let cert = q.certificate();
        let e = q.evidence();
        assert_eq!(s, immutable);
        assert_eq!(target.axes(), s.axes());
        assert_eq!(target.weights(), s.weights());
        assert_eq!(target.poles().len(), s.poles().len());
        assert_eq!(cert.offset_radius_mm, radius + d);
        assert_eq!(cert.circle_identity_coefficients_per_support, 5);
        assert_eq!(cert.parametric_normal_is_outward, outward);
        assert_eq!(cert.angular_increasing, !ru);
        assert_eq!(cert.axial_increasing, !rv);
        assert!(cert
            .angular_derivative_lower_bound_rad_per_native_u
            .iter()
            .all(|&x| x > 0.));
        assert!(cert
            .jacobian_area_lower_bound_mm2_per_native_uv
            .iter()
            .all(|&x| x > 0.));
        assert!(e.stations >= 55);
        let mut max = 0.0_f64;
        let mut signed = 0.0_f64;
        let mut actual_min = f64::INFINITY;
        let mut stations = 0;
        let axis_sign = if outward { 1. } else { -1. };
        // Different native parameter stations from operation evidence, using
        // only the original surface derivatives for the normal direction.
        for i in 0..19 {
            let u = -3. + 10. * (i as f64 + 0.37) / 19.;
            for j in 0..7 {
                let v = 4. + 5. * (j as f64 + 0.61) / 7.;
                let a = s.jet_ordered(u, v, 1).unwrap();
                let b = target.jet_ordered(u, v, 1).unwrap();
                let n = cross(a[1][0], a[0][1]);
                let normal = n.map(|x| axis_sign * x / norm(n));
                let p = a[0][0];
                let q = b[0][0];
                let diff: Point = std::array::from_fn(|k| q[k] - p[k]);
                let expected: Point = std::array::from_fn(|k| normal[k] * d);
                max = max.max(norm(std::array::from_fn(|k| diff[k] - expected[k])));
                signed = signed.max(
                    (diff
                        .into_iter()
                        .zip(normal)
                        .map(|(x, y)| x * y)
                        .sum::<f64>()
                        - d)
                        .abs(),
                );
                assert!((q[axes[2]] - p[axes[2]]).abs() < 1e-12);
                let source_angular = norm(a[1][0]) / radius;
                let target_angular = norm(b[1][0]) / (radius + d);
                actual_min = actual_min.min(source_angular);
                assert!(source_angular >= cert.angular_derivative_lower_bound_rad_per_native_u[0]);
                assert!(target_angular >= cert.angular_derivative_lower_bound_rad_per_native_u[1]);
                assert!(norm(n) >= cert.jacobian_area_lower_bound_mm2_per_native_uv[0]);
                assert!(
                    norm(cross(b[1][0], b[0][1]))
                        >= cert.jacobian_area_lower_bound_mm2_per_native_uv[1]
                );
                stations += 1;
            }
        }
        assert!(max < 1e-10 && signed < 1e-10);
        assert!(e.max_signed_normal_position_gap_mm < 1e-10);
        assert!(e.max_normal_change_angle_deg < 1e-8);
        eprintln!("whole-cell source/output Jacobian lower bounds {:?} mm²/native-UV, axial lower {:.12e} mm/native-v, source/output halfplane {:?}, measured source/offset radius error {:.6e}/{:.6e} mm, observed signed normal step {:.6e} mm, normal change {:.6e} deg",cert.jacobian_area_lower_bound_mm2_per_native_uv,cert.axial_derivative_lower_bound_mm_per_native_v,cert.open_half_plane_directions,e.max_source_radius_error_mm,e.max_offset_radius_error_mm,e.max_signed_normal_distance_error_mm,e.max_normal_change_angle_deg);
        eprintln!("true normal circular extrusion radius {radius} -> {}, outward param normal {outward}, {stations} independent position stations gap {max:.6e} mm signed {signed:.6e} mm, source angular min {actual_min:.6e} rad/native-u, certificate {:?}, original/output normal angle {:.6e}/{:.6e} deg",radius+d,cert.angular_derivative_lower_bound_rad_per_native_u,e.max_source_normal_angle_deg,e.max_offset_normal_angle_deg);
    }
}
#[test]
fn collapse_non_circle_non_extrusion_and_inexact_profiles_refuse() {
    let axes = [0, 1, 2];
    let center = [0., 0.];
    let s = cylinder(axes, center, false, false, false);
    assert!(matches!(
        offset_circular_extrusion_normal(&s, spec(axes, center, 3., -3.)),
        Err(CylinderNormalOffsetError::RadiusCollapse { radius_mm: 0. })
    ));
    let mut p = s.poles().to_vec();
    p[1][1] += 0.125;
    p[4][1] += 0.125;
    let bad = Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        p,
        s.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        offset_circular_extrusion_normal(&bad, spec(axes, center, 3., 0.75)),
        Err(CylinderNormalOffsetError::CircleIdentity { .. })
    ));
    let mut p = s.poles().to_vec();
    p[3][0] += 0.125;
    let taper = Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        p,
        s.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        offset_circular_extrusion_normal(&taper, spec(axes, center, 3., 0.75)),
        Err(CylinderNormalOffsetError::UnsupportedExtrusion)
    ));
    let p = vec![[3., 0., -2.]; 3]
        .into_iter()
        .chain(vec![[3., 0., 5.]; 3])
        .collect();
    let stalled = Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        p,
        s.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        offset_circular_extrusion_normal(&stalled, spec(axes, center, 3., 0.75)),
        Err(CylinderNormalOffsetError::AngularRegularity { .. })
    ));
    let w = vec![1., 0.5_f64.sqrt(), 1., 1., 0.5_f64.sqrt(), 1.];
    let rounded = Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        s.poles().to_vec(),
        w,
    )
    .unwrap();
    assert!(matches!(
        offset_circular_extrusion_normal(&rounded, spec(axes, center, 3., 0.75)),
        Err(CylinderNormalOffsetError::InexactArithmetic
            | CylinderNormalOffsetError::CircleIdentity { .. })
    ));
    // This analytical radius-five stereographic representation is exact
    // before storage, but Surface::new divides by max=1.25, creating rounded
    // native 0.8 weights. Reject the actual stored near-circle, do not
    // silently reinterpret it as the analytical ideal.
    let normalized = Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        vec![
            [5., 0., -2.],
            [5., 2.5, -2.],
            [3., 4., -2.],
            [5., 0., 5.],
            [5., 2.5, 5.],
            [3., 4., 5.],
        ],
        vec![1., 1., 1.25, 1., 1., 1.25],
    )
    .unwrap();
    assert_eq!(normalized.weights()[0], 0.8);
    assert!(matches!(
        offset_circular_extrusion_normal(&normalized, spec(axes, center, 5., -2.5)),
        Err(CylinderNormalOffsetError::InexactArithmetic
            | CylinderNormalOffsetError::CircleIdentity { .. })
    ));
    let shorter = cylinder(axes, center, true, false, false);
    assert!(matches!(
        offset_circular_extrusion_normal(&shorter, spec(axes, center, 25., 1.)),
        Err(CylinderNormalOffsetError::InexactArithmetic)
    ));
}
