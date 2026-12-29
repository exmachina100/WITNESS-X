use witness_x::{
    graph_lens::{
        fillet_native_circle_circle, CircleCircleFilletError, CircleCircleFilletSpec,
        NativeCurveToolError,
    },
    nurbs::{Axis, IsoCurve},
    Point,
};

const CORNER: Point = [11., -7., 3.];
const A: f64 = 5.;
const B: f64 = 7.;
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
fn frame(reverse: bool) -> [Point; 2] {
    let a = [1. / 3., 2. / 3., 2. / 3.];
    let b = [2. / 3., 1. / 3., -2. / 3.];
    if reverse {
        [b, a]
    } else {
        [a, b]
    }
}
fn point(axes: [Point; 2], x: f64, y: f64) -> Point {
    std::array::from_fn(|k| CORNER[k] + x * axes[0][k] + y * axes[1][k])
}
fn curve(controls: [Point; 3], weights: [f64; 3], lo: f64, hi: f64) -> IsoCurve {
    IsoCurve::new(
        Axis::new(2, vec![lo, lo, lo, hi, hi, hi]).unwrap(),
        controls.to_vec(),
        weights.to_vec(),
    )
    .unwrap()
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
fn spec(axes: [Point; 2], center_sign: f64, radius: f64) -> CircleCircleFilletSpec {
    CircleCircleFilletSpec {
        source_centers_mm: [point(axes, -A, 0.), point(axes, 0., B * center_sign)],
        source_radii_mm: [A, B],
        radius_mm: radius,
        position_tolerance_mm: 1e-8,
        tangent_tolerance_deg: 1e-7,
    }
}
fn sources(
    axes: [Point; 2],
    center_sign: f64,
    outgoing_sign: f64,
    alternate: bool,
) -> [IsoCurve; 2] {
    let first_weights = if alternate {
        [0.5, 0.5, 1.]
    } else {
        [1., 0.5_f64.sqrt(), 1.]
    };
    let second_weights = if alternate {
        [1., 0.5, 0.5]
    } else {
        [0.5, 0.5, 1.]
    };
    [
        curve(
            [point(axes, -A, -A), point(axes, 0., -A), CORNER],
            first_weights,
            -4.,
            8.,
        ),
        curve(
            [
                CORNER,
                point(axes, outgoing_sign * B, 0.),
                point(axes, outgoing_sign * B, center_sign * B),
            ],
            second_weights,
            3.,
            14.5,
        ),
    ]
}

/// Independent analytic oracle in the original 2D design frame: subtract
/// squared circle equations, express y as a function of x, then solve a
/// scalar quadratic in x. Distinct from the production center-axis formula.
fn offset_centers(center_sign: f64, rho: [f64; 2]) -> [[f64; 2]; 2] {
    let center_y = B * center_sign;
    let k = (rho[0] * rho[0] - rho[1] * rho[1] - A * A + B * B) / (2. * center_y);
    let m = -A / center_y;
    let a = 1. + m * m;
    let b = 2. * A + 2. * k * m;
    let c = A * A + k * k - rho[0] * rho[0];
    let d = (b * b - 4. * a * c).sqrt();
    [(-b - d) / (2. * a), (-b + d) / (2. * a)].map(|x| [x, k + m * x])
}
fn interior(center: [f64; 2], center_sign: f64, outgoing_sign: f64) -> bool {
    let [x, y] = center;
    x + A > 0. && y < 0. && x * outgoing_sign > 0. && (y - B * center_sign) * center_sign < 0.
}
fn tangent_sign(center: [f64; 2], center_sign: f64, orientation: f64) -> f64 {
    let [x, y] = center;
    let t0 = [-y, x + A];
    let t1 = [-orientation * (y - B * center_sign), orientation * x];
    (t0[0] * t1[1] - t0[1] * t1[0]).signum()
}
fn expected_weights(source: &IsoCurve, cut: f64, keep_left: bool) -> [f64; 3] {
    let [lo, hi] = source.axis().domain();
    let t = (cut - lo) / (hi - lo);
    let w = source.weights();
    let w01 = (1. - t) * w[0] + t * w[1];
    let w12 = (1. - t) * w[1] + t * w[2];
    let w012 = (1. - t) * w01 + t * w12;
    let expected = if keep_left {
        [w[0], w01, w012]
    } else {
        [w012, w12, w[2]]
    };
    let max = expected.into_iter().fold(0.0_f64, f64::max);
    expected.map(|w| w / max)
}

#[test]
fn original_distinct_radii_tilted_circle_circle_i_o_mixed_orientation() {
    let mut max_new_radius = 0.0_f64;
    let mut max_new_bound = 0.0_f64;
    let mut max_source_bound = 0.0_f64;
    let mut max_retained = 0.0_f64;
    let mut max_retained_bound = 0.0_f64;
    let mut max_jet = 0.0_f64;
    let mut max_plane = 0.0_f64;
    let mut max_curvature = 0.0_f64;
    let mut max_center_gap = 0.0_f64;
    let mut max_join = 0.0_f64;
    let mut max_tangent = 0.0_f64;
    let mut min_progress = f64::INFINITY;
    // Both inward, mixed inward/outward due opposite source curvature,
    // and both outward in reversed tilted plane orientation.
    let profiles = [
        (-1., -1., 1_i8, 1_i8, 1.5, false, true),
        (1., -1., -1, 1, 1.1, false, false),
        (1., 1., 1, -1, 1.1, true, true),
    ];
    for (cs, os, ori, side, radius, reverse, alternate) in profiles {
        let axes = frame(reverse);
        let [first, second] = sources(axes, cs, os, alternate);
        let spec = spec(axes, cs, radius);
        let q = fillet_native_circle_circle(&first, &second, spec).unwrap();
        assert_eq!(q.original, [first.clone(), second.clone()]);
        assert_eq!(q.source_orientations, [1, ori]);
        assert_eq!(q.oriented_offset_side, side);
        let rho = [
            A - f64::from(side) * radius,
            B - f64::from(side * ori) * radius,
        ];
        assert_eq!(q.offset_radii_mm, rho);
        let roots = offset_centers(cs, rho);
        let correct = roots
            .into_iter()
            .filter(|c| {
                interior(*c, cs, os) && tangent_sign(*c, cs, f64::from(ori)) == f64::from(side)
            })
            .collect::<Vec<_>>();
        assert_eq!(correct.len(), 1);
        let [x, y] = correct[0];
        let independent_center = point(axes, x, y);
        assert!(norm(sub(q.center_mm, independent_center)) < 2e-13);
        let independent_contacts = [
            point(axes, -A + A * (x + A) / rho[0], A * y / rho[0]),
            point(axes, B * x / rho[1], B * cs + B * (y - B * cs) / rho[1]),
        ];
        let cuts = q.original_trim_parameters;
        assert_eq!(q.retained[0].axis().domain(), [-4., cuts[0]]);
        assert_eq!(q.retained[1].axis().domain(), [cuts[1], 14.5]);
        for i in 0..2 {
            assert_eq!(q.retained[i].axis().degree(), 2);
            let expected = expected_weights(&q.original[i], cuts[i], i == 0);
            for (&actual, expected) in q.retained[i].weights().iter().zip(expected) {
                assert!((actual - expected).abs() < 2e-15);
            }
            let actual = q.original[i].jet_ordered(cuts[i], 0).unwrap()[0];
            assert!(norm(sub(actual, independent_contacts[i])) < 2e-13);
            let [lo, hi] = q.retained[i].axis().domain();
            for j in 0..=64 {
                let t = sample(lo, hi, j, 64);
                let a = q.original[i].jet_ordered(t, 2).unwrap();
                let b = q.retained[i].jet_ordered(t, 2).unwrap();
                let gap = norm(sub(a[0], b[0]));
                assert!(gap <= q.retained_source_gap_bounds_mm[i] + 3e-13);
                max_retained = max_retained.max(gap);
                for order in 1..=2 {
                    let gap = norm(sub(a[order], b[order]));
                    assert!(gap < 3e-13);
                    max_jet = max_jet.max(gap);
                }
                let radius_gap =
                    (norm(sub(a[0], spec.source_centers_mm[i])) - spec.source_radii_mm[i]).abs();
                assert!(radius_gap <= q.source_circle_radius_gap_bounds_mm[i] + 3e-13);
            }
            max_retained_bound = max_retained_bound.max(q.retained_source_gap_bounds_mm[i]);
            max_source_bound = max_source_bound.max(q.source_circle_radius_gap_bounds_mm[i]);
        }
        let n = cross(axes[0], axes[1]);
        let mut radius_case = 0.0_f64;
        for j in 0..=128 {
            let t = j as f64 / 128.;
            let z = q.fillet.jet_ordered(t, 2).unwrap();
            radius_case = radius_case.max((norm(sub(z[0], independent_center)) - radius).abs());
            let plane = dot(sub(z[0], CORNER), n).abs();
            assert!(plane <= q.plane_gap_bound_mm + 3e-13);
            max_plane = max_plane.max(plane);
            let curvature = norm(cross(z[1], z[2])) / norm(z[1]).powi(3);
            let curvature_error = (curvature - 1. / radius).abs();
            assert!(curvature_error < 2e-11);
            max_curvature = max_curvature.max(curvature_error);
            assert!(
                dot(z[1], q.projection_direction)
                    >= q.projected_speed_lower_mm_per_parameter - 2e-12
            );
        }
        assert!(radius_case <= q.radius_gap_bound_mm + 3e-13);
        assert!(q.radius_gap_bound_mm < 1e-8);
        max_new_radius = max_new_radius.max(radius_case);
        max_new_bound = max_new_bound.max(q.radius_gap_bound_mm);
        max_center_gap = max_center_gap.max(q.max_center_offset_gap_mm);
        max_join = max_join.max(q.max_join_gap_mm);
        max_tangent = max_tangent.max(q.max_join_tangent_angle_deg);
        min_progress = min_progress.min(q.projected_speed_lower_mm_per_parameter);
        // Both true geometry centers for the first profile lie strictly on
        // both original arcs, yet only one has the correct oriented turn.
        if cs < 0. {
            assert!(roots.iter().all(|c| interior(*c, cs, os)));
            let far = roots
                .into_iter()
                .find(|c| tangent_sign(*c, cs, f64::from(ori)) != f64::from(side))
                .unwrap();
            let wrong_center = point(axes, far[0], far[1]);
            assert!(norm(sub(q.center_mm, wrong_center)) > 1.);
            eprintln!("G37 arc-arc both offset centers strictly interior; accepted center ({x:.9},{y:.9}), opposite-turn center ({:.9},{:.9}), separation {:.9} mm", far[0], far[1], norm(sub(q.center_mm, wrong_center)));
        }
    }
    eprintln!("G37 native original circle-circle: 3 tilted distinct-radius pairs; 387 arc radius/plane/curvature stations and 390 retained native rational source stations; original whole radius bound {max_source_bound:.6e} mm, retained gap {max_retained:.6e} mm whole outward bound {max_retained_bound:.6e} mm, native source jet {max_jet:.6e}; new radius error {max_new_radius:.6e} mm bound {max_new_bound:.6e} mm, plane {max_plane:.6e} mm, curvature {max_curvature:.6e}/mm, offset center {max_center_gap:.6e} mm, join {max_join:.6e} mm tangent {max_tangent:.6e} deg, projected speed lower {min_progress:.6e} mm/t");
}

#[test]
fn rejects_invalid_circle_loci_noncoincidence_noncoplanarity_and_no_contact() {
    let axes = frame(false);
    let [first, second] = sources(axes, -1., -1., true);
    let s = spec(axes, -1., 1.5);
    assert!(matches!(
        fillet_native_circle_circle(
            &first,
            &second,
            CircleCircleFilletSpec { radius_mm: A, ..s }
        ),
        Err(CircleCircleFilletError::Curve(
            NativeCurveToolError::RadiusCollapse
        ))
    ));
    assert!(matches!(
        fillet_native_circle_circle(
            &first,
            &second,
            CircleCircleFilletSpec { radius_mm: 2., ..s }
        ),
        Err(CircleCircleFilletError::NoInteriorContact)
    ));
    assert!(matches!(
        fillet_native_circle_circle(
            &first,
            &second,
            CircleCircleFilletSpec {
                source_radii_mm: [A, B + 0.2],
                ..s
            }
        ),
        Err(CircleCircleFilletError::Curve(
            NativeCurveToolError::Residual { .. }
        ))
    ));
    let invalid = curve(
        [second.poles()[0], second.poles()[1], second.poles()[2]],
        [1., 0.6, 1.],
        3.,
        14.5,
    );
    assert!(matches!(
        fillet_native_circle_circle(&first, &invalid, s),
        Err(CircleCircleFilletError::Curve(
            NativeCurveToolError::Residual { .. }
        ))
    ));
    let shifted = curve(
        [point(axes, 0.001, 0.), second.poles()[1], second.poles()[2]],
        [1., 0.5, 0.5],
        3.,
        14.5,
    );
    assert!(matches!(
        fillet_native_circle_circle(&first, &shifted, s),
        Err(CircleCircleFilletError::Curve(
            NativeCurveToolError::NoncoincidentCorner
        ))
    ));
    let n = cross(axes[0], axes[1]);
    let tilted_x = std::array::from_fn(|k| (axes[0][k] + n[k]) * 0.5_f64.sqrt());
    let [_, tilted] = sources([tilted_x, axes[1]], -1., -1., true);
    assert!(matches!(
        fillet_native_circle_circle(&first, &tilted, s),
        Err(CircleCircleFilletError::Curve(
            NativeCurveToolError::Noncoplanar
        ))
    ));
    let smooth = curve(
        [CORNER, point(axes, 0., A), point(axes, -A, A)],
        [1., 0.5_f64.sqrt(), 1.],
        3.,
        14.5,
    );
    let same_circle = CircleCircleFilletSpec {
        source_centers_mm: [s.source_centers_mm[0]; 2],
        source_radii_mm: [A; 2],
        ..s
    };
    assert!(matches!(
        fillet_native_circle_circle(&first, &smooth, same_circle),
        Err(CircleCircleFilletError::Curve(
            NativeCurveToolError::UnsupportedSource
        ))
    ));
    assert!(matches!(
        fillet_native_circle_circle(
            &first,
            &second,
            CircleCircleFilletSpec {
                position_tolerance_mm: 1e-17,
                ..s
            }
        ),
        Err(CircleCircleFilletError::Curve(
            NativeCurveToolError::Residual { .. }
        ))
    ));
}

#[test]
fn original_non_quarter_120_and_60_degree_arcs_keep_distinct_native_projective_weights() {
    let axes = frame(true);
    let r = 1.5;
    let s = spec(axes, -1., r);
    let polar = |o: [f64; 2], radius: f64, angle: f64| {
        point(
            axes,
            o[0] + radius * angle.cos(),
            o[1] + radius * angle.sin(),
        )
    };
    let first_half = 60.0_f64.to_radians();
    let second_half = 30.0_f64.to_radians();
    let first = curve(
        [
            polar([-A, 0.], A, -2. * first_half),
            polar([-A, 0.], A / first_half.cos(), -first_half),
            CORNER,
        ],
        [0.5, 0.5_f64.sqrt() * first_half.cos(), 1.],
        -4.,
        8.,
    );
    let start_angle = std::f64::consts::FRAC_PI_2;
    let second = curve(
        [
            CORNER,
            polar([0., -B], B / second_half.cos(), start_angle + second_half),
            polar([0., -B], B, start_angle + 2. * second_half),
        ],
        [1., 0.5_f64.sqrt() * second_half.cos(), 0.5],
        3.,
        14.5,
    );
    let q = fillet_native_circle_circle(&first, &second, s).unwrap();
    let rho = [A - r, B - r];
    let correct = offset_centers(-1., rho)
        .into_iter()
        .find(|c| tangent_sign(*c, -1., 1.) > 0.)
        .unwrap();
    let center = point(axes, correct[0], correct[1]);
    assert!(norm(sub(q.center_mm, center)) < 2e-13);
    assert_eq!(q.original, [first.clone(), second.clone()]);
    let mut max_source = 0.0_f64;
    let mut max_radius = 0.0_f64;
    let mut max_source_jet = 0.0_f64;
    for i in 0..2 {
        let cut = q.original_trim_parameters[i];
        let expected = expected_weights(&q.original[i], cut, i == 0);
        for (&actual, expected) in q.retained[i].weights().iter().zip(expected) {
            assert!((actual - expected).abs() < 2e-15);
        }
        let [lo, hi] = q.retained[i].axis().domain();
        for j in 0..=48 {
            let t = sample(lo, hi, j, 48);
            let old = q.original[i].jet_ordered(t, 2).unwrap();
            let retained = q.retained[i].jet_ordered(t, 2).unwrap();
            let gap = norm(sub(old[0], retained[0]));
            assert!(gap <= q.retained_source_gap_bounds_mm[i] + 3e-13);
            max_source = max_source.max(gap);
            for order in 1..=2 {
                let gap = norm(sub(old[order], retained[order]));
                assert!(gap < 3e-13);
                max_source_jet = max_source_jet.max(gap);
            }
        }
    }
    for j in 0..=96 {
        let p = q.fillet.jet_ordered(j as f64 / 96., 1).unwrap()[0];
        max_radius = max_radius.max((norm(sub(p, center)) - r).abs());
    }
    assert!(max_radius <= q.radius_gap_bound_mm + 3e-13);
    assert!(q.max_join_tangent_angle_deg < 1e-7);
    eprintln!("G37 non-quarter 120/60° actual original arcs: 98 retained source stations gap {max_source:.6e} mm jet {max_source_jet:.6e}, 97 new radius stations err {max_radius:.6e} mm whole bound {:.6e} mm, G1 {:.6e} deg", q.radius_gap_bound_mm, q.max_join_tangent_angle_deg);
}
