use witness_x::{
    graph_lens::{blend_variable_circular_edge, VariableEdgeBlendError, VariableEdgeBlendSpec},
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
    let mut p = vec![];
    for v in [0., length] {
        for u in [0., width] {
            let mut q = origin;
            q[axes[which]] += f64::from(signs[which]) * u;
            q[axes[2]] += f64::from(signs[2]) * v;
            p.push(q);
        }
    }
    Surface::new(
        Axis::new(1, vec![0., 0., width, width]).unwrap(),
        Axis::new(1, vec![0., 0., length, length]).unwrap(),
        p,
        vec![1.; 4],
    )
    .unwrap()
}
fn spec(axes: [usize; 3], signs: [i8; 3], r: [f64; 2]) -> VariableEdgeBlendSpec {
    VariableEdgeBlendSpec {
        axes,
        signs,
        radius_mm: r,
        tolerance_mm: 1e-7,
        normal_tolerance_deg: 1e-7,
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
fn actual_varying_radius_native_blend_and_original_retained_g1_trims() {
    for (origin, axes, signs, r) in [
        ([2., 3., -1.], [0, 1, 2], [1, 1, 1], [0.5, 1.75]),
        ([-1., 2., 3.], [2, 0, 1], [-1, 1, -1], [2., 0.75]),
    ] {
        let a = source(origin, axes, signs, 0, 4., 6.);
        let b = source(origin, axes, signs, 1, 5., 6.);
        let immutable = [a.clone(), b.clone()];
        let q = blend_variable_circular_edge([&a, &b], spec(axes, signs, r)).unwrap();
        assert_eq!([a.clone(), b.clone()], immutable);
        assert_eq!(q.retained[0].surface(), &a);
        assert_eq!(q.retained[1].surface(), &b);
        for i in 0..2 {
            let source_arc = &q.retained[i].loops()[0][q.retained_ring_arc[i]];
            let blend_arc = &q.blend.loops()[0][q.blend_ring_arc[i]];
            let mut source_poles = source_arc.poles().to_vec();
            let mut blend_poles = blend_arc.poles().to_vec();
            if !q.retained_ring_forward[i] {
                source_poles.reverse();
            }
            if !q.blend_ring_forward[i] {
                blend_poles.reverse();
            }
            assert_eq!(source_poles, q.seams[i].a.poles());
            assert_eq!(blend_poles, q.seams[i].b.poles());
        }
        assert_eq!(q.blend.surface().weights(), &[0.5, 0.5, 1., 0.5, 0.5, 1.]);
        assert!(
            q.certificate.exact_g1_both_original_planes
                && q.certificate.exact_quarter_circle_sections
        );
        let mut radius_error = 0.0_f64;
        let mut gap = 0.0_f64;
        let mut angle = 0.0_f64;
        for j in 0..23 {
            let f = (j as f64 + 0.379) / 23.;
            let v = 6. * f;
            let radius = (1. - f) * r[0] + f * r[1];
            for i in 0..19 {
                let t = match i {
                    0 => 0.,
                    18 => 1.,
                    _ => (i as f64 + 0.61) / 19.,
                };
                let p = q.blend.surface().jet_ordered(t, v, 1).unwrap();
                let n = cross(p[1][0], p[0][1]);
                let x = (p[0][0][axes[0]] - origin[axes[0]]) * f64::from(signs[0]);
                let y = (p[0][0][axes[1]] - origin[axes[1]]) * f64::from(signs[1]);
                radius_error = radius_error.max(((x - radius).hypot(y - radius) - radius).abs());
                assert!(norm(n) >= q.certificate.jacobian_area_lower_bound_mm2_per_native_uv);
                if i == 0 || i == 18 {
                    let s = usize::from(i == 18);
                    let original = [&a, &b][s].jet_ordered(radius, v, 1).unwrap();
                    gap = gap.max(norm(std::array::from_fn(|k| {
                        original[0][0][k] - p[0][0][k]
                    })));
                    let m = cross(original[1][0], original[0][1]);
                    angle = angle.max(
                        norm(cross(n, m))
                            .atan2(n.iter().zip(m).map(|(a, b)| a * b).sum::<f64>().abs())
                            .to_degrees(),
                    );
                    assert_eq!(
                        q.retained[s].classify([radius / 2., v]).unwrap(),
                        TrimLocation::Outside
                    );
                    assert_eq!(
                        q.retained[s]
                            .classify([(radius + [4., 5.][s]) * 0.5, v])
                            .unwrap(),
                        TrimLocation::Inside
                    );
                }
            }
        }
        assert!(radius_error < 1e-12 && gap < 1e-12 && angle < 1e-9);
        eprintln!("genuine radius {:?}: 437 off-grid sections + 46 original seams, radius gap {:.6e} mm, original seam gap {:.6e} mm, normal angle {:.6e} deg; paired whole-curve bounds {:?}, certificate Jacobian lower {:.6e}, original support equality retained",r,radius_error,gap,angle,q.seams.iter().map(|s|s.evidence.lift_gap_bound_mm).collect::<Vec<_>>(),q.certificate.jacobian_area_lower_bound_mm2_per_native_uv);
    }
}
#[test]
fn rejects_radius_collapse_overlap_constant_and_wrong_source() {
    let origin = [0.; 3];
    let axes = [0, 1, 2];
    let signs = [1, 1, 1];
    let a = source(origin, axes, signs, 0, 4., 6.);
    let b = source(origin, axes, signs, 1, 5., 6.);
    for r in [[0., 1.], [-1., 1.], [1., 1.]] {
        assert!(matches!(
            blend_variable_circular_edge([&a, &b], spec(axes, signs, r)),
            Err(VariableEdgeBlendError::InvalidInput)
        ));
    }
    assert!(matches!(
        blend_variable_circular_edge([&a, &b], spec(axes, signs, [1., 4.])),
        Err(VariableEdgeBlendError::Overlap { .. })
    ));
    let shifted = source([0.25, 0., 0.], axes, signs, 1, 5., 6.);
    assert!(matches!(
        blend_variable_circular_edge([&a, &shifted], spec(axes, signs, [1., 2.])),
        Err(VariableEdgeBlendError::NoncoincidentSourceEdge)
    ));
    let mut p = b.poles().to_vec();
    p[3][0] = 0.125;
    let tilted = Surface::new(
        b.axes().0.clone(),
        b.axes().1.clone(),
        p,
        b.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        blend_variable_circular_edge([&a, &tilted], spec(axes, signs, [1., 2.])),
        Err(VariableEdgeBlendError::UnsupportedSource { face: 1 })
    ));
}
