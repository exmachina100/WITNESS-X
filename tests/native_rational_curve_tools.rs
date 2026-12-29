use witness_x::{
    graph_lens::{
        fillet_native_orthogonal_lines, intersect_native_rational_curve_line,
        offset_native_circular_curve, CircularCurveOffsetSpec, NativeCurveLineIntersectionSpec,
        NativeCurveToolError, OrthogonalCurveFilletSpec,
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
fn circle(n: usize, sign: i8) -> IsoCurve {
    let mut k = vec![-3.; 3];
    for i in 1..n {
        k.extend([-3. + 5. * i as f64; 2]);
    }
    k.extend([-3. + 5. * n as f64; 3]);
    IsoCurve::new(
        Axis::new(2, k).unwrap(),
        Q[..=2 * n]
            .iter()
            .map(|q| [3. * q[0], f64::from(sign) * 3. * q[1], 2.])
            .collect(),
        W[..=2 * n].to_vec(),
    )
    .unwrap()
}
fn line(a: Point, b: Point, lo: f64, hi: f64) -> IsoCurve {
    IsoCurve::new(
        Axis::new(1, vec![lo, lo, hi, hi]).unwrap(),
        vec![a, b],
        vec![1.; 2],
    )
    .unwrap()
}
fn norm(a: Point) -> f64 {
    a.into_iter().fold(0.0_f64, f64::hypot)
}
#[test]
fn original_native_full_and_partial_rational_circle_true_offsets() {
    for (n, sign, d) in [(4, 1, 0.75), (1, -1, -0.5)] {
        let c = circle(n, sign);
        let spec = CircularCurveOffsetSpec {
            axes: [0, 1, 2],
            center_mm: [0., 0.],
            plane_mm: 2.,
            original_radius_mm: 3.,
            signed_distance_mm: d,
            traversal_sign: sign,
            quadrant_count: n,
            position_tolerance_mm: 1e-8,
            tangent_tolerance_deg: 1e-7,
        };
        let q = offset_native_circular_curve(&c, spec).unwrap();
        assert_eq!(q.original, c);
        assert_eq!(q.offset.axis(), c.axis());
        assert_eq!(q.offset.weights(), c.weights());
        assert_eq!(q.closed, n == 4);
        let mut max = 0.0_f64;
        let mut tangent = 0.0_f64;
        for s in &q.original_native_spans {
            for i in 0..27 {
                let t = s[0] + (s[1] - s[0]) * (i as f64 + 0.493) / 27.;
                let x = c.jet_ordered(t, 1).unwrap();
                let y = q.offset.jet_ordered(t, 1).unwrap();
                let normal = [x[0][0] / 3., x[0][1] / 3., 0.];
                max = max.max(norm(std::array::from_fn(|k| {
                    y[0][k] - x[0][k] - d * normal[k]
                })));
                tangent = tangent.max((x[1][0] * y[1][1] - x[1][1] * y[1][0]).abs());
            }
        }
        assert!(max < 1e-12 && tangent < 1e-12);
        eprintln!("G37 exact circular offset {n} native quadrant(s) signed d={d}, {} independent actual offset positions gap {max:.6e} mm, tangent cross {tangent:.6e}, native closure {}",27*n,q.closed);
        let mut collapse = spec;
        collapse.signed_distance_mm = -3.;
        assert!(matches!(
            offset_native_circular_curve(&c, collapse),
            Err(NativeCurveToolError::RadiusCollapse)
        ));
    }
}
#[test]
fn original_orthogonal_line_fillet_retains_native_trim_parameters() {
    let a = line([-4., 0., 2.], [0., 0., 2.], -2., 6.);
    let b = line([0., 0., 2.], [0., 8., 2.], 3., 11.);
    let spec = OrthogonalCurveFilletSpec {
        radius_mm: 1.,
        position_tolerance_mm: 1e-8,
        tangent_tolerance_deg: 1e-7,
    };
    let q = fillet_native_orthogonal_lines(&a, &b, spec).unwrap();
    assert_eq!(q.original, [a.clone(), b.clone()]);
    assert_eq!(q.original_trim_parameters, [4., 4.]);
    assert_eq!(q.retained[0].axis().domain(), [-2., 4.]);
    assert_eq!(q.retained[1].axis().domain(), [4., 11.]);
    let mut gap = 0.0_f64;
    for i in 0..31 {
        let t = (i as f64 + 0.217) / 31.;
        let p = q.fillet.jet_ordered(t, 1).unwrap()[0];
        gap = gap.max(((p[0] + 1.).hypot(p[1] - 1.) - 1.).abs());
    }
    assert!(gap < 1e-12 && q.max_join_gap_mm < 1e-12 && q.max_join_tangent_angle_deg < 1e-9);
    eprintln!("G37 exact original orthogonal line fillet 31 independent circle positions gap {gap:.6e} mm, join gap {:.6e}, tangent {:.6e} deg, native cuts {:?}",q.max_join_gap_mm,q.max_join_tangent_angle_deg,q.original_trim_parameters);
    assert!(matches!(
        fillet_native_orthogonal_lines(
            &a,
            &b,
            OrthogonalCurveFilletSpec {
                radius_mm: 4.,
                ..spec
            }
        ),
        Err(NativeCurveToolError::IncompatibleFilletRadius)
    ));
}
#[test]
fn actual_original_rational_curve_line_intersection_native_parameter_and_tangent_refusal() {
    let c = circle(1, 1);
    let l = line([0., 1.5, 2.], [4., 1.5, 2.], 2., 8.);
    let spec = NativeCurveLineIntersectionSpec {
        axes: [0, 1, 2],
        position_tolerance_mm: 1e-8,
    };
    let q = intersect_native_rational_curve_line(&c, &l, spec).unwrap();
    assert_eq!(q.original_curve, c);
    assert_eq!(q.original_line, l);
    assert_eq!(q.hits.len(), 1);
    let h = q.hits[0];
    assert!((h.original_curve_parameter - (-3. + 5. * (2. - 3.0_f64.sqrt()))).abs() < 1e-10);
    let x = 6.75_f64.sqrt();
    assert!((h.original_line_parameter - (2. + 6. * x / 4.)).abs() < 1e-10);
    assert!(h.lift_gap_mm < 1e-9 && h.transverse_tangent_angle_deg > 20.);
    eprintln!("G37 independent analytic original curve/line hit native u {:.12}, line {:.12}, actual source lift {:.6e}mm; transverse tangent {:.6e} deg",h.original_curve_parameter,h.original_line_parameter,h.lift_gap_mm,h.transverse_tangent_angle_deg);
    let tangent = line([3., -1., 2.], [3., 1., 2.], 2., 8.);
    assert!(matches!(
        intersect_native_rational_curve_line(&c, &tangent, spec),
        Err(NativeCurveToolError::UnresolvedOrTangentIntersection(_))
    ));
}
