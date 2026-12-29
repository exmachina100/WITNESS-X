use witness_x::{
    intersection::{intersect_cubic_curve_quadratic_graph, CurveGraphError, CurveGraphEventKind},
    nurbs::{Axis, IsoCurve, Surface},
};

fn axis(p: usize, [a, b]: [f64; 2]) -> Axis {
    Axis::new(p, [vec![a; p + 1], vec![b; p + 1]].concat()).unwrap()
}
fn surface() -> Surface {
    let mut poles = Vec::new();
    for y in [-2., 2.] {
        for (x, z) in [(2., 0.), (5., 0.), (8., 3.)] {
            poles.push([x, y, z]);
        }
    }
    Surface::new(axis(2, [-4., 6.]), axis(1, [10., 14.]), poles, vec![1.; 6]).unwrap()
}
fn curve(z: [f64; 4]) -> IsoCurve {
    IsoCurve::new(
        axis(3, [20., 28.]),
        z.into_iter()
            .enumerate()
            .map(|(i, z)| [2. + 2. * i as f64, 0., z])
            .collect(),
        vec![1.; 4],
    )
    .unwrap()
}
#[test]
fn exact_double_tangency_and_distinct_transverse_intersection_on_original_curved_surface() {
    // Surface height is 3f². Curve minus surface is
    // 3(f-1/4)^2(f-3/4), with exact dyadic Bernstein heights.
    let a = curve([-0.140625, 0.296875, 0.484375, 3.421875]);
    let b = surface();
    let saved = (a.clone(), b.clone());
    let r = intersect_cubic_curve_quadratic_graph(&a, &b, 1e-8, 0.1).unwrap();
    assert_eq!(
        r.events[0].kind,
        CurveGraphEventKind::IsolatedDoubleTangency
    );
    assert_eq!(r.events[0].exact_normalized_rational, [1, 4]);
    assert_eq!(r.events[0].curve_parameter, 22.);
    assert_eq!(r.events[0].surface_uv, [-1.5, 12.]);
    assert_eq!(r.events[1].kind, CurveGraphEventKind::Transverse);
    assert_eq!(r.events[1].exact_normalized_rational, [3, 4]);
    assert_eq!(r.events[1].curve_parameter, 26.);
    assert_eq!(r.events[1].surface_uv, [3.5, 12.]);
    assert_eq!(r.events[0].normalized_height_first_derivative_mm, 0.);
    assert_eq!(r.events[0].normalized_height_second_derivative_mm, -3.);
    assert_eq!(r.events[1].normalized_height_first_derivative_mm, 0.75);
    assert!(r.events[0].tangent_plane_angle_deg < 1e-7);
    assert!(r.events[1].tangent_plane_angle_deg > 4.);
    for e in &r.events {
        let p = a.jet_ordered(e.curve_parameter, 0).unwrap()[0];
        let q = b.jet_ordered(e.surface_uv[0], e.surface_uv[1], 0).unwrap()[0][0];
        let gap = p
            .iter()
            .zip(q)
            .map(|(x, y)| (x - y).powi(2))
            .sum::<f64>()
            .sqrt();
        assert!(gap < 1e-8 && e.original_position_gap_mm < 1e-8);
        assert!(
            e.independent_first_derivative_gap_mm < 1e-7
                && e.independent_second_derivative_gap_mm < 1e-7
        );
        println!("CURVE-GRAPH {:?} t={} uv={:?} gap_mm={:.12e} tangent_deg={:.12e} first_mm={:.12e} second_mm={:.12e}",e.kind,e.curve_parameter,e.surface_uv,e.original_position_gap_mm,e.tangent_plane_angle_deg,e.normalized_height_first_derivative_mm,e.normalized_height_second_derivative_mm);
    }
    // Isolated double root has equal signs on both sides, transverse root
    // flips sign. Independently evaluate the original native geometry.
    for e in &r.events {
        let height = |t: f64| {
            let p = a.jet_ordered(t, 0).unwrap()[0];
            let uv = [-4. + 10. * (t - 20.) / 8., 12.];
            p[2] - b.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0][2]
        };
        let l = height(e.curve_parameter - 0.01);
        let r = height(e.curve_parameter + 0.01);
        assert!(l.abs() > 1e-7 && r.abs() > 1e-7);
        assert_eq!(
            l.is_sign_positive() == r.is_sign_positive(),
            e.kind == CurveGraphEventKind::IsolatedDoubleTangency
        );
    }
    assert_eq!((a, b), saved);
}
#[test]
fn refuses_approximate_double_root_triple_root_and_non_dyadic_input() {
    let b = surface();
    let approx = curve([-0.140625 + 1. / 1048576., 0.296875, 0.484375, 3.421875]);
    assert!(matches!(
        intersect_cubic_curve_quadratic_graph(&approx, &b, 1e-8, 0.1),
        Err(CurveGraphError::UnresolvedMultiplicity { .. })
    ));
    let triple = curve([-0.375, 0.375, 0.625, 3.375]);
    assert!(matches!(
        intersect_cubic_curve_quadratic_graph(&triple, &b, 1e-8, 0.1),
        Err(CurveGraphError::UnresolvedMultiplicity { .. })
    ));
    let non_dyadic = curve([-0.140625 + 1e-8, 0.296875, 0.484375, 3.421875]);
    assert!(
        matches!(intersect_cubic_curve_quadratic_graph(&non_dyadic,&b,1e-8,0.1),Err(CurveGraphError::UnsupportedProfile{feature:"height not on exact dyadic grid",residual}) if residual>0.)
    );
}
