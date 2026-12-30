use witness_x::{
    nurbs::{Axis, Surface},
    rolling_ball::{trace_rolling_ball_contacts, ContactRequest},
    variable_blend::{blend_variable_angle, VariableRadiusLaw},
    Point,
};
fn original(d: Point, reverse: bool, width: f64) -> Surface {
    let mut poles = vec![];
    for z in if reverse { [7., 1.] } else { [1., 7.] } {
        for x in [0., width] {
            poles.push([2. + x * d[0], -3. + x * d[1], z]);
        }
    }
    Surface::new(
        Axis::new(1, vec![-2., -2., 3., 3.]).unwrap(),
        Axis::new(1, vec![4., 4., 9., 9.]).unwrap(),
        poles,
        vec![1.; 4],
    )
    .unwrap()
}
fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] - b[i])
}
fn norm(a: Point) -> f64 {
    a.into_iter().fold(0.0, f64::hypot)
}
fn dot(a: Point, b: Point) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn unit_cross(a: Point, b: Point) -> Point {
    let q = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    let l = norm(q);
    q.map(|v| v / l)
}
#[test]
fn variable_radius_original_wedge_and_independent_signed_contact_solver_agree() {
    let law = VariableRadiusLaw::new(
        Axis::new(2, vec![2., 2., 2., 3.5, 5., 5., 5.]).unwrap(),
        vec![0.7, 1.5, 0.9, 2.],
    )
    .unwrap();
    let mut center_err = 0.0_f64;
    let mut contact_err = 0.0_f64;
    let mut radius_err = 0.0_f64;
    let mut normal_err = 0.0_f64;
    let mut chart_err = 0.0_f64;
    for theta in [0.8_f64, 1.7, 2.5] {
        let a = original([1., 0., 0.], false, 12.);
        let b = original([theta.cos(), theta.sin(), 0.], true, 13.);
        let blend = blend_variable_angle([&a, &b], &law).unwrap();
        assert_eq!(blend.sources(), [&a, &b]);
        for k in 0..19 {
            let t = 2.1 + 2.8 * k as f64 / 18.;
            let r = law.radius(t).unwrap();
            let uv = blend.contacts(t).unwrap();
            let station = [uv[0][1]];
            // Both chart normals point away from the inside wedge: A uses +z
            // chart v, B uses -z. Negative equal signed radii are required.
            let trace = trace_rolling_ball_contacts(
                &a,
                &b,
                ContactRequest {
                    signed_radii: [-r, -r],
                    gauge: 1,
                    seed: [uv[0][0] + 0.015, uv[0][1], uv[1][0] + 0.02, uv[1][1] - 0.03],
                    stations: &station,
                    max_chart_step: 0.2,
                },
            )
            .unwrap();
            assert!(trace.matches_sources(&a, &b));
            let solved = &trace.contacts()[0];
            let expected = [
                2. + r * (1. + theta.cos()) / theta.sin(),
                -3. + r,
                1. + 6. * (t - 2.) / 3.,
            ];
            center_err = center_err.max(norm(sub(solved.center, expected)));
            for i in 0..2 {
                let sj = [&a, &b][i].jet_ordered(uv[i][0], uv[i][1], 1).unwrap();
                let source_normal = unit_cross(sj[1][0], sj[0][1]);
                let bp = blend.surface.jet_ordered(i as f64, t, 1).unwrap();
                let blend_normal = unit_cross(bp[1][0], bp[0][1]);
                contact_err = contact_err
                    .max(norm(sub(solved.points[i], bp[0][0])))
                    .max(norm(sub(solved.points[i], sj[0][0])));
                radius_err = radius_err.max((norm(sub(solved.center, bp[0][0])) - r).abs());
                normal_err = normal_err
                    .max(norm(sub(solved.normals[i], source_normal)))
                    .max(1. - dot(blend_normal, source_normal).abs());
                chart_err = chart_err
                    .max((solved.parameters[2 * i] - uv[i][0]).abs())
                    .max((solved.parameters[2 * i + 1] - uv[i][1]).abs());
                assert!(dot(sub(solved.center, solved.points[i]), source_normal) < 0.);
            }
        }
    }
    eprintln!("57 signed variable-radius station solves: center {center_err:e} mm, 114 contacts {contact_err:e} mm, radius {radius_err:e} mm, normal {normal_err:e}, chart {chart_err:e}");
    assert!(
        center_err < 1e-9
            && contact_err < 1e-9
            && radius_err < 1e-9
            && normal_err < 1e-10
            && chart_err < 1e-9
    );
}
