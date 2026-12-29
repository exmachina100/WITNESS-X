use witness_x::{
    differential::{compare_ordered, NormalAlignment},
    graph_lens::{
        blend_variable_width_g2_edge, VariableWidthG2BlendError, VariableWidthG2BlendSpec,
    },
    nurbs::{Axis, Surface},
    trim::TrimLocation,
    Point,
};
fn source(
    origin: Point,
    axes: [usize; 3],
    signs: [i8; 3],
    which: usize,
    width: f64,
    length: f64,
) -> Surface {
    let mut points = vec![];
    for v in [0., length] {
        for u in [0., width] {
            let mut p = origin;
            p[axes[which]] += f64::from(signs[which]) * u;
            p[axes[2]] += f64::from(signs[2]) * v;
            points.push(p);
        }
    }
    Surface::new(
        Axis::new(1, vec![0., 0., width, width]).unwrap(),
        Axis::new(1, vec![0., 0., length, length]).unwrap(),
        points,
        vec![1.; 4],
    )
    .unwrap()
}
fn spec(axes: [usize; 3], signs: [i8; 3], w: [f64; 2]) -> VariableWidthG2BlendSpec {
    VariableWidthG2BlendSpec {
        axes,
        signs,
        width_mm: w,
        tolerance_mm: 1e-7,
        normal_tolerance_deg: 1e-7,
        shape_tolerance_per_mm: 1e-8,
    }
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn norm(a: Point) -> f64 {
    a.into_iter().fold(0.0_f64, f64::hypot)
}
#[test]
fn actual_variable_width_g2_has_zero_original_normal_curvature_but_curved_interior() {
    for (origin, axes, signs, w) in [
        ([2., -1., 3.], [0, 1, 2], [1, 1, 1], [0.5, 1.75]),
        ([1., 4., -2.], [1, 2, 0], [-1, 1, -1], [2., 0.75]),
    ] {
        let a = source(origin, axes, signs, 0, 4., 6.);
        let b = source(origin, axes, signs, 1, 5., 6.);
        let q = blend_variable_width_g2_edge([&a, &b], spec(axes, signs, w)).unwrap();
        let s = q.blend.surface();
        assert_eq!(s.axes().0.degree(), 5);
        assert_eq!(s.weights(), &[1.; 12]);
        assert_eq!(q.retained[0].surface(), &a);
        assert_eq!(q.retained[1].surface(), &b);
        assert_eq!(q.certificate.exact_zero_normal_rows_per_boundary, 3);
        for i in 0..2 {
            let mut source_poles = q.retained[i].loops()[0][q.retained_ring_arc[i]]
                .poles()
                .to_vec();
            let mut blend_poles = q.blend.loops()[0][q.blend_ring_arc[i]].poles().to_vec();
            if !q.retained_ring_forward[i] {
                source_poles.reverse();
            }
            if !q.blend_ring_forward[i] {
                blend_poles.reverse();
            }
            assert_eq!(source_poles, q.seams[i].a.poles());
            assert_eq!(blend_poles, q.seams[i].b.poles());
        }
        let mut gap = 0.0_f64;
        let mut angle = 0.0_f64;
        let mut shape = 0.0_f64;
        let mut interior_curvature = 0.0_f64;
        for j in 0..27 {
            let f = (j as f64 + 0.493) / 27.;
            let v = 6. * f;
            let width = (1. - f) * w[0] + f * w[1];
            for i in 0..19 {
                let t = match i {
                    0 => 0.,
                    18 => 1.,
                    _ => (i as f64 + 0.379) / 19.,
                };
                let p = s.jet_ordered(t, v, 2).unwrap();
                let n = cross(p[1][0], p[0][1]);
                assert!(norm(n) >= q.certificate.jacobian_area_lower_mm2_per_native_uv);
                if i == 0 || i == 18 {
                    let face = usize::from(i == 18);
                    let original = [&a, &b][face].jet_ordered(width, v, 2).unwrap();
                    let an = cross(original[1][0], original[0][1]);
                    let same = an.iter().zip(n).map(|(x, y)| x * y).sum::<f64>() > 0.;
                    let r = compare_ordered(
                        &original,
                        &p,
                        if same {
                            NormalAlignment::Same
                        } else {
                            NormalAlignment::Opposite
                        },
                        2,
                    )
                    .unwrap();
                    gap = gap.max(r.position_gap_mm);
                    angle = angle.max(r.normal_angle_deg.unwrap());
                    shape = shape.max(r.shape_operator_gap.unwrap());
                    assert_eq!(
                        q.retained[face].classify([width / 2., v]).unwrap(),
                        TrimLocation::Outside
                    );
                    assert_eq!(
                        q.retained[face]
                            .classify([(width + [4., 5.][face]) * 0.5, v])
                            .unwrap(),
                        TrimLocation::Inside
                    );
                } else {
                    // Genuine non-flat interior, section curvature from exact
                    // native first/second t derivatives.
                    interior_curvature = interior_curvature
                        .max(norm(cross(p[1][0], p[2][0])) / norm(p[1][0]).powi(3));
                }
            }
        }
        assert!(gap < 1e-12 && angle < 1e-9 && shape < 1e-8 && interior_curvature > 0.1);
        eprintln!("variable G2 width {w:?}: 513 off-grid sections including 54 actual original seams; gap {gap:.6e} mm, normal {angle:.6e} deg, shape {shape:.6e} /mm, interior section curvature {interior_curvature:.6e} /mm, paired whole-curve bounds {:?}",q.seams.iter().map(|s|s.evidence.lift_gap_bound_mm).collect::<Vec<_>>());
    }
}
#[test]
fn incompatible_curvature_or_width_and_invalid_targets_refuse() {
    let axes = [0, 1, 2];
    let signs = [1, 1, 1];
    let origin = [0.; 3];
    let a = source(origin, axes, signs, 0, 4., 6.);
    let b = source(origin, axes, signs, 1, 5., 6.);
    assert!(matches!(
        blend_variable_width_g2_edge([&a, &b], spec(axes, signs, [1., 4.])),
        Err(VariableWidthG2BlendError::WidthOverlap { .. })
    ));
    assert!(matches!(
        blend_variable_width_g2_edge([&a, &b], spec(axes, signs, [0., 2.])),
        Err(VariableWidthG2BlendError::InvalidInput)
    ));
    // True quadratic nonplanar source with common straight seam. It must not
    // be replaced by an ideal plane; would require nonzero shape.
    let curved = Surface::new(
        Axis::new(2, vec![0., 0., 0., 5., 5., 5.]).unwrap(),
        Axis::new(1, vec![0., 0., 6., 6.]).unwrap(),
        vec![
            [0., 0., 0.],
            [0., 2.5, 0.],
            [0.5, 5., 0.],
            [0., 0., 6.],
            [0., 2.5, 6.],
            [0.5, 5., 6.],
        ],
        vec![1.; 6],
    )
    .unwrap();
    assert!(matches!(
        blend_variable_width_g2_edge([&a, &curved], spec(axes, signs, [1., 2.])),
        Err(VariableWidthG2BlendError::IncompatibleOriginalSource { face: 1 })
    ));
    let mut invalid = spec(axes, signs, [1., 2.]);
    invalid.shape_tolerance_per_mm = f64::NAN;
    assert!(matches!(
        blend_variable_width_g2_edge([&a, &b], invalid),
        Err(VariableWidthG2BlendError::InvalidInput)
    ));
}
