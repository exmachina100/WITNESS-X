use witness_x::{
    graph_lens::{
        fillet_native_circle_line, CircleLineFilletError, CircleLineFilletSpec,
        NativeCurveToolError,
    },
    nurbs::{Axis, IsoCurve},
    Point,
};

const O: Point = [10., -5., 7.];
const SOURCE_R: f64 = 5.;
const R: f64 = 1.1;
fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|k| a[k] - b[k])
}
fn norm(a: Point) -> f64 {
    dot(a, a).sqrt()
}
fn dot(a: Point, b: Point) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn frame(reversed: bool) -> (Point, Point) {
    let a = [1. / 3., 2. / 3., 2. / 3.];
    let b = [2. / 3., 1. / 3., -2. / 3.];
    if reversed {
        (b, a)
    } else {
        (a, b)
    }
}
fn position(e0: Point, e1: Point, x: f64, y: f64) -> Point {
    std::array::from_fn(|k| O[k] + x * e0[k] + y * e1[k])
}
fn circle(e0: Point, e1: Point, alternate: bool) -> IsoCurve {
    let w = if alternate {
        vec![0.5, 0.5, 1.]
    } else {
        vec![1., 0.5_f64.sqrt(), 1.]
    };
    IsoCurve::new(
        Axis::new(2, vec![-3.5, -3.5, -3.5, 8.75, 8.75, 8.75]).unwrap(),
        vec![
            position(e0, e1, SOURCE_R, 0.),
            position(e0, e1, SOURCE_R, SOURCE_R),
            position(e0, e1, 0., SOURCE_R),
        ],
        w,
    )
    .unwrap()
}
fn line(start: Point, end: Point) -> IsoCurve {
    IsoCurve::new(
        Axis::new(1, vec![2.25, 2.25, 11., 11.]).unwrap(),
        vec![start, end],
        vec![1.; 2],
    )
    .unwrap()
}
fn spec(r: f64) -> CircleLineFilletSpec {
    CircleLineFilletSpec {
        source_center_mm: O,
        source_radius_mm: SOURCE_R,
        radius_mm: r,
        position_tolerance_mm: 1e-8,
        tangent_tolerance_deg: 1e-7,
    }
}
fn sample(lo: f64, hi: f64, i: usize, n: usize) -> f64 {
    if i == 0 {
        lo
    } else if i == n {
        hi
    } else {
        lo + (hi - lo) * i as f64 / n as f64
    }
}

#[test]
fn actual_tilted_rational_circle_left_right_and_reversed_arc_line_fillets() {
    let mut max_circle = 0.0_f64;
    let mut max_retained = 0.0_f64;
    let mut max_retained_jet = 0.0_f64;
    let mut max_curvature = 0.0_f64;
    let mut max_actual = 0.0_f64;
    let mut max_arc_bound = 0.0_f64;
    let mut max_source_bound = 0.0_f64;
    let mut max_restriction_bound = 0.0_f64;
    let mut max_join = 0.0_f64;
    let mut max_angle = 0.0_f64;
    let mut max_plane = 0.0_f64;
    let mut min_progress = f64::INFINITY;
    // True rational quarter-circle source with two distinct homogeneous
    // parameterizations; reverse the source orientation on the third.
    for (side, alternate, reversed) in [(1_i8, false, false), (-1, true, false), (1, true, true)] {
        let (e0, e1) = frame(reversed);
        let source = circle(e0, e1, alternate);
        let corner = source.poles()[2];
        let end = std::array::from_fn(|k| corner[k] - 12. * f64::from(side) * e1[k]);
        let outgoing = line(corner, end);
        let q = fillet_native_circle_line(&source, &outgoing, spec(R)).unwrap();
        assert_eq!(q.original, [source.clone(), outgoing.clone()]);
        assert_eq!(q.oriented_offset_side, side);
        assert_eq!(q.retained[0].axis().degree(), 2);
        assert_eq!(
            q.retained[0].axis().domain(),
            [-3.5, q.original_trim_parameters[0]]
        );
        assert_eq!(
            q.retained[1].axis().domain(),
            [q.original_trim_parameters[1], 11.]
        );
        assert_eq!(q.fillet.axis().degree(), 2);
        // Independent closed form for this radial outgoing line:
        // inside offset radius R0-r, outside R0+r. Offset line at x=r.
        let offset = SOURCE_R - f64::from(side) * R;
        let y = (offset * offset - R * R).sqrt();
        let independent_center = position(e0, e1, R, y);
        let independent_p = position(e0, e1, SOURCE_R * R / offset, SOURCE_R * y / offset);
        let independent_q = position(e0, e1, 0., y);
        let u = q.original_trim_parameters[0];
        let v = q.original_trim_parameters[1];
        // Verify exact native projective weight restriction separately from
        // positions/derivatives; arbitrary common normalization is immaterial.
        let fraction = (u + 3.5) / 12.25;
        let w = source.weights();
        let w01 = w[0] * (1. - fraction) + w[1] * fraction;
        let w12 = w[1] * (1. - fraction) + w[2] * fraction;
        let expected = [w[0], w01, w01 * (1. - fraction) + w12 * fraction];
        let wmax = expected.into_iter().fold(0.0_f64, f64::max);
        for (got, expected) in q.retained[0].weights().iter().zip(expected) {
            assert!((*got - expected / wmax).abs() < 2e-15);
        }
        assert!(norm(sub(q.center_mm, independent_center)) < 3e-13);
        assert!(norm(sub(source.jet_ordered(u, 1).unwrap()[0], independent_p)) < 3e-13);
        assert!(norm(sub(outgoing.jet_ordered(v, 1).unwrap()[0], independent_q)) < 3e-13);
        assert!((q.line_setback_mm - (y - SOURCE_R).abs()).abs() < 3e-13);
        let n = cross(e0, e1);
        for i in 0..=64 {
            let t = sample(-3.5, u, i, 64);
            let a = source.jet_ordered(t, 2).unwrap();
            let b = q.retained[0].jet_ordered(t, 2).unwrap();
            let actual = norm(sub(a[0], O));
            max_circle = max_circle.max((actual - SOURCE_R).abs());
            let gap = norm(sub(a[0], b[0]));
            assert!(gap <= q.retained_arc_source_gap_bound_mm + 2e-13);
            max_retained = max_retained.max(gap);
            for order in 1..=2 {
                let gap = norm(sub(a[order], b[order]));
                assert!(gap < 3e-13);
                max_retained_jet = max_retained_jet.max(gap);
            }
            let t_line = sample(v, 11., i, 64);
            let a = outgoing.jet_ordered(t_line, 1).unwrap();
            let b = q.retained[1].jet_ordered(t_line, 1).unwrap();
            let gap = norm(sub(a[0], b[0]));
            assert!(gap <= q.retained_line_source_gap_bound_mm + 2e-13);
            max_retained = max_retained.max(gap);
        }
        let mut radius_case = 0.0_f64;
        for i in 0..=128 {
            let t = i as f64 / 128.;
            let j = q.fillet.jet_ordered(t, 2).unwrap();
            let radius = norm(sub(j[0], independent_center));
            radius_case = radius_case.max((radius - R).abs());
            let plane = dot(sub(j[0], corner), n).abs();
            assert!(plane <= q.plane_gap_bound_mm + 3e-13);
            max_plane = max_plane.max(plane);
            let curvature = norm(cross(j[1], j[2])) / norm(j[1]).powi(3);
            max_curvature = max_curvature.max((curvature - 1. / R).abs());
            assert!((curvature - 1. / R).abs() < 2e-11);
            assert!(
                dot(j[1], q.projection_direction)
                    >= q.projected_speed_lower_mm_per_parameter - 2e-12
            );
        }
        assert!(radius_case <= q.radius_gap_bound_mm + 3e-13);
        assert!(q.radius_gap_bound_mm < 1e-8);
        assert!(q.source_circle_radius_gap_bound_mm < 1e-8);
        assert!(q.retained_arc_source_gap_bound_mm < 1e-8);
        max_actual = max_actual.max(radius_case);
        max_arc_bound = max_arc_bound.max(q.radius_gap_bound_mm);
        max_source_bound = max_source_bound.max(q.source_circle_radius_gap_bound_mm);
        max_restriction_bound = max_restriction_bound.max(q.retained_arc_source_gap_bound_mm);
        max_join = max_join.max(q.max_join_gap_mm);
        max_angle = max_angle.max(q.max_join_tangent_angle_deg);
        min_progress = min_progress.min(q.projected_speed_lower_mm_per_parameter);
    }
    eprintln!(
        "G37 original circular arc-line: 3 tilted original rational source arcs, 387 new arc radius/plane/curvature stations, 390 retained arc+line native stations; source radial err {max_circle:.6e} mm whole bound {max_source_bound:.6e} mm, retained source gap {max_retained:.6e} mm whole bound {max_restriction_bound:.6e} mm jet gap {max_retained_jet:.6e}, new radius {max_actual:.6e} mm whole bound {max_arc_bound:.6e} mm, plane {max_plane:.6e} mm curvature {max_curvature:.6e}/mm, join {max_join:.6e} mm tangent {max_angle:.6e} deg, progress lower {min_progress:.6e} mm/t"
    );
}

#[test]
fn explicitly_refuses_wrong_source_profile_plane_and_unavailable_corner_contact() {
    let (e0, e1) = frame(false);
    let source = circle(e0, e1, false);
    let corner = source.poles()[2];
    let inside = line(corner, position(e0, e1, 0., SOURCE_R - 12.));
    let outside = line(corner, position(e0, e1, 0., SOURCE_R + 12.));
    assert!(matches!(
        fillet_native_circle_line(&source, &inside, spec(SOURCE_R)),
        Err(CircleLineFilletError::Curve(
            NativeCurveToolError::RadiusCollapse
        ))
    ));
    let short = line(corner, position(e0, e1, 0., SOURCE_R + 0.1));
    assert!(matches!(
        fillet_native_circle_line(&source, &short, spec(R)),
        Err(CircleLineFilletError::NoInteriorContact)
    ));
    let tangent = line(corner, position(e0, e1, -10., SOURCE_R));
    assert!(matches!(
        fillet_native_circle_line(&source, &tangent, spec(R)),
        Err(CircleLineFilletError::Curve(
            NativeCurveToolError::UnsupportedSource
        ))
    ));
    let n = cross(e0, e1);
    let displaced = std::array::from_fn(|k| outside.poles()[1][k] + n[k]);
    assert!(matches!(
        fillet_native_circle_line(&source, &line(corner, displaced), spec(R)),
        Err(CircleLineFilletError::Curve(
            NativeCurveToolError::Noncoplanar
        ))
    ));
    let start = std::array::from_fn(|k| corner[k] + 0.001 * n[k]);
    assert!(matches!(
        fillet_native_circle_line(&source, &line(start, outside.poles()[1]), spec(R)),
        Err(CircleLineFilletError::Curve(
            NativeCurveToolError::NoncoincidentCorner
        ))
    ));
    let not_circle = IsoCurve::new(
        source.axis().clone(),
        source.poles().to_vec(),
        vec![1., 0.6, 1.],
    )
    .unwrap();
    assert!(matches!(
        fillet_native_circle_line(&not_circle, &inside, spec(R)),
        Err(CircleLineFilletError::Curve(
            NativeCurveToolError::Residual { .. }
        ))
    ));
    let not_affine = IsoCurve::new(
        inside.axis().clone(),
        inside.poles().to_vec(),
        vec![1., 0.7],
    )
    .unwrap();
    assert!(matches!(
        fillet_native_circle_line(&source, &not_affine, spec(R)),
        Err(CircleLineFilletError::Curve(
            NativeCurveToolError::UnsupportedSource
        ))
    ));
    let tight = CircleLineFilletSpec {
        position_tolerance_mm: 1e-17,
        ..spec(R)
    };
    assert!(matches!(
        fillet_native_circle_line(&source, &inside, tight),
        Err(CircleLineFilletError::Curve(
            NativeCurveToolError::Residual { .. }
        ))
    ));
}

#[test]
fn two_geometric_offset_roots_inside_original_arc_select_only_the_oriented_contact() {
    let (e0, e1) = frame(false);
    let source = circle(e0, e1, true);
    let corner = source.poles()[2];
    let r = 0.4;
    let h = 0.5_f64.sqrt();
    // At a 135 degree left corner, both offset intersections fall strictly
    // within the source circle's first-quadrant minor arc. The farther
    // intersection asks for a right-turn fillet and must not be selected.
    let outgoing = line(corner, position(e0, e1, 12. * h, SOURCE_R - 12. * h));
    let q = fillet_native_circle_line(&source, &outgoing, spec(r)).unwrap();
    let offset_radius = SOURCE_R - r;
    let perp = SOURCE_R * h + r;
    let root = (offset_radius * offset_radius - perp * perp).sqrt();
    let roots = [SOURCE_R * h - root, SOURCE_R * h + root];
    let centers = roots.map(|t| [r * h + t * h, SOURCE_R + r * h - t * h]);
    assert!(centers.iter().all(|c| c[0] > 0. && c[1] > 0.));
    let near = position(e0, e1, centers[0][0], centers[0][1]);
    let far = position(e0, e1, centers[1][0], centers[1][1]);
    let travel: Point = std::array::from_fn(|k| (e0[k] - e1[k]) * h);
    let normal = cross(e0, e1);
    let near_tangent = cross(normal, sub(near, O));
    let far_tangent = cross(normal, sub(far, O));
    assert!(dot(normal, cross(near_tangent, travel)) > 0.);
    assert!(dot(normal, cross(far_tangent, travel)) < 0.);
    assert!(norm(sub(q.center_mm, near)) < 3e-13);
    assert!(norm(sub(q.center_mm, far)) > 1.);
    assert!((q.line_setback_mm - roots[0]).abs() < 3e-13);
    assert!(q.max_join_tangent_angle_deg < 1e-7);
    assert!(q.radius_gap_bound_mm < 1e-8);
    eprintln!("G37 both offset roots are strictly interior; accepted oriented line trim distance {:.9} mm vs wrong-side root {:.9} mm; rejected center separation {:.9} mm", roots[0], roots[1], norm(sub(q.center_mm, far)));
}
