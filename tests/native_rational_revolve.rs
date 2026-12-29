use witness_x::{
    differential::{compare_ordered, NormalAlignment},
    graph_lens::{
        revolve_native_closed_rational_meridian, NativeRationalRevolveError,
        NativeRationalRevolveSpec,
    },
    nurbs::{Axis, IsoCurve},
    Point,
};
const Q: [[f64; 2]; 9] = [
    [1., 0.],
    [1., 1.],
    [0., 1.],
    [-1., 1.],
    [-1., 0.],
    [-1., -1.],
    [0., -1.],
    [1., -1.],
    [1., 0.],
];
const W: [f64; 9] = [0.5, 0.5, 1., 0.5, 0.5, 0.5, 1., 0.5, 0.5];
fn spec(axes: [usize; 3], ms: i8, asign: i8, major: f64, minor: f64) -> NativeRationalRevolveSpec {
    NativeRationalRevolveSpec {
        axes,
        axis_center_mm: [2., -1.],
        axial_center_mm: 3.,
        major_radius_mm: major,
        minor_radius_mm: minor,
        meridian_sign: ms,
        angular_sign: asign,
        position_tolerance_mm: 1e-6,
        first_jet_tolerance_mm_per_native_parameter: 1e-8,
        second_jet_tolerance_mm_per_native_parameter_squared: 1e-8,
        normal_tolerance_deg: 1e-7,
        shape_tolerance_per_mm: 1e-7,
    }
}
fn profile(s: NativeRationalRevolveSpec) -> IsoCurve {
    let mut poles = vec![];
    for xy in Q {
        let mut p = [0.; 3];
        p[s.axes[0]] = s.axis_center_mm[0] + s.major_radius_mm + s.minor_radius_mm * xy[0];
        p[s.axes[1]] = s.axis_center_mm[1];
        p[s.axes[2]] = s.axial_center_mm + s.minor_radius_mm * xy[1] * f64::from(s.meridian_sign);
        poles.push(p);
    }
    IsoCurve::new(
        Axis::new(
            2,
            vec![-3., -3., -3., 0., 0., 5., 5., 7., 7., 11., 11., 11.],
        )
        .unwrap(),
        poles,
        W.to_vec(),
    )
    .unwrap()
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
fn full_native_periodic_torus_from_actual_closed_meridian() {
    for spec in [
        spec([0, 1, 2], 1, 1, 5., 1.5),
        spec([2, 1, 0], -1, -1, 7., 2.),
    ] {
        let c = profile(spec);
        let immutable = c.clone();
        let q = revolve_native_closed_rational_meridian(&c, spec).unwrap();
        assert_eq!(c, immutable);
        assert_eq!(q.original_meridian, c);
        assert_eq!(q.shell.faces().len(), 16);
        assert_eq!(q.shell.edges().len(), 32);
        assert_eq!(q.shell.vertex_count(), 16);
        assert_eq!(q.shell.euler_characteristic(), 0);
        assert_eq!(q.shell.genus(), 1);
        assert!(
            q.certificate.embedded_periodic_surface
                && q.certificate.geometric_meridian_g2
                && q.certificate.geometric_angular_g2
        );
        assert!(!q.shell.enclosure_verified());
        let mut radius_gap = 0.0_f64;
        let mut original = 0.0_f64;
        let mut n = 0;
        let mut area = f64::INFINITY;
        for source in &q.face_sources {
            let s = q.shell.faces()[(source.face_id - 1) as usize]
                .region
                .surface();
            assert_eq!(s.axes().0.domain(), source.original_meridian_span);
            assert_eq!(s.axes().1.domain(), source.angular_chart);
            for i in 0..13 {
                let u = source.original_meridian_span[0]
                    + (source.original_meridian_span[1] - source.original_meridian_span[0])
                        * (i as f64 + 0.379)
                        / 13.;
                let src = c.jet_ordered(u, 1).unwrap();
                for j in 0..11 {
                    let v = source.angular_chart[0] + (j as f64 + 0.217) / 11.;
                    let p = s.jet_ordered(u, v, 1).unwrap();
                    let x = p[0][0][spec.axes[0]] - spec.axis_center_mm[0];
                    let y = p[0][0][spec.axes[1]] - spec.axis_center_mm[1];
                    let z = p[0][0][spec.axes[2]] - spec.axial_center_mm;
                    radius_gap = radius_gap.max(
                        ((x.hypot(y) - spec.major_radius_mm).hypot(z) - spec.minor_radius_mm).abs(),
                    );
                    area = area.min(norm(cross(p[1][0], p[0][1])));
                    n += 1;
                }
                if source.angular_quadrant == 0 {
                    original = original.max(diff(src[0], s.jet_ordered(u, 0., 0).unwrap()[0][0]));
                }
                if source.angular_quadrant == 3 {
                    original = original.max(diff(src[0], s.jet_ordered(u, 4., 0).unwrap()[0][0]));
                }
            }
        }
        let mut gap = 0.0_f64;
        let mut angle = 0.0_f64;
        let mut shape = 0.0_f64;
        let mut wrap_count = 0;
        for edge in q.shell.edges() {
            let [a, b] = edge.uses;
            let fa = &q.shell.faces()[(a.face_id - 1) as usize];
            let fb = &q.shell.faces()[(b.face_id - 1) as usize];
            let ca = &fa.region.loops()[0][a.arc_index];
            let cb = &fb.region.loops()[0][b.arc_index];
            let same = fa.arcs[a.arc_index].vertices == fb.arcs[b.arc_index].vertices;
            if q.meridian_wrap_edges.contains(&edge.id) || q.angular_wrap_edges.contains(&edge.id) {
                wrap_count += 1;
            }
            for i in 0..19 {
                let f = (i as f64 + 0.491) / 19.;
                let x = ca.jet(f).unwrap()[0];
                let y = cb.jet(if same { f } else { 1. - f }).unwrap()[0];
                let a = fa.region.surface().jet_ordered(x[0], x[1], 2).unwrap();
                let b = fb.region.surface().jet_ordered(y[0], y[1], 2).unwrap();
                let z = compare_ordered(&a, &b, NormalAlignment::Same, 2).unwrap();
                gap = gap.max(z.position_gap_mm);
                angle = angle.max(z.normal_angle_deg.unwrap());
                shape = shape.max(z.shape_operator_gap.unwrap());
            }
        }
        assert_eq!(wrap_count, 8);
        assert!(
            radius_gap < 1e-10 && original < 1e-10 && gap < 1e-10 && angle < 1e-8 && shape < 1e-8
        );
        assert!(area >= q.certificate.jacobian_area_lower_mm2_per_native_uv);
        eprintln!("exact native periodic torus R={} r={}: {n} independent torus stations radius gap {radius_gap:.6e} mm, original meridian gap {original:.6e} mm, 608 independent seams including periodic wrap gap {gap:.6e} mm, normal {angle:.6e} deg, shape {shape:.6e}/mm, full lift {:.6e}, Jacobian min {area:.6e} vs lower {:.6e}",spec.major_radius_mm,spec.minor_radius_mm,q.evidence.max_paired_lift_bound_mm,q.certificate.jacobian_area_lower_mm2_per_native_uv);
        eprintln!("original/analytic jets: {} native positions, first {:.6e}, second {:.6e}, mixed {:.6e}, outward normal {:.6e} deg; 16F/32E/16V genus1",q.evidence.face_stations,q.evidence.max_first_jet_gap_mm_per_native_parameter,q.evidence.max_second_jet_gap_mm_per_native_parameter_squared,q.evidence.max_mixed_jet_gap_mm_per_native_uv,q.evidence.max_outward_normal_angle_deg);
    }
}
#[test]
fn axis_spindle_open_noncircular_weights_and_wrong_meridian_refuse() {
    let s = spec([0, 1, 2], 1, 1, 5., 1.5);
    let c = profile(s);
    for major in [1., 1.5] {
        let mut a = s;
        a.major_radius_mm = major;
        assert!(matches!(
            revolve_native_closed_rational_meridian(&c, a),
            Err(NativeRationalRevolveError::AxisOrSpindle { .. })
        ));
    }
    let open = IsoCurve::new(
        Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
        c.poles()[..3].to_vec(),
        W[..3].to_vec(),
    )
    .unwrap();
    assert!(matches!(
        revolve_native_closed_rational_meridian(&open, s),
        Err(NativeRationalRevolveError::UnsupportedMeridianProfile)
    ));
    let mut p = c.poles().to_vec();
    p[1][1] += 0.125;
    let noncircular = IsoCurve::new(c.axis().clone(), p, c.weights().to_vec()).unwrap();
    assert!(matches!(
        revolve_native_closed_rational_meridian(&noncircular, s),
        Err(NativeRationalRevolveError::UnsupportedMeridianProfile)
    ));
    let mut w = c.weights().to_vec();
    w[1] = 0.75;
    let near = IsoCurve::new(c.axis().clone(), c.poles().to_vec(), w).unwrap();
    assert!(matches!(
        revolve_native_closed_rational_meridian(&near, s),
        Err(NativeRationalRevolveError::IncompatibleMeridianWeights)
    ));
    let mut reversed = s;
    reversed.meridian_sign = -1;
    assert!(matches!(
        revolve_native_closed_rational_meridian(&c, reversed),
        Err(NativeRationalRevolveError::UnsupportedMeridianProfile)
    ));
}
