use witness_x::{
    nurbs::{Axis, Surface},
    variable_blend::{blend_variable_angle, VariableRadiusLaw},
    Point,
};
fn surface(d: Point, reverse: bool, width: f64) -> Surface {
    let mut p = vec![];
    for z in if reverse { [7., 1.] } else { [1., 7.] } {
        for x in [0., width] {
            p.push([2. + x * d[0], -3. + x * d[1], z]);
        }
    }
    Surface::new(
        Axis::new(1, vec![-2., -2., 3., 3.]).unwrap(),
        Axis::new(1, vec![4., 4., 9., 9.]).unwrap(),
        p,
        vec![1.; 4],
    )
    .unwrap()
}
#[test]
fn actual_nonconstant_multiknot_radius_and_oblique_original_faces() {
    for theta in [0.7_f64, 1.4, 2.3] {
        let d = [theta.cos(), theta.sin(), 0.];
        let a = surface([1., 0., 0.], false, 12.);
        let b = surface(d, true, 13.);
        let law = VariableRadiusLaw::new(
            Axis::new(2, vec![2., 2., 2., 3.5, 5., 5., 5.]).unwrap(),
            vec![0.7, 1.5, 0.9, 2.],
        )
        .unwrap();
        let result = blend_variable_angle([&a, &b], &law).unwrap();
        let mut maxerr = 0.0_f64;
        let mut maxgap = 0.0_f64;
        let mut max_tangent = 0.0_f64;
        for j in 0..47 {
            let t = 2. + 3. * j as f64 / 46.;
            let (f, poles) = if t <= 3.5 {
                ((t - 2.) / 1.5, [0.7, 1.5, 1.2])
            } else {
                ((t - 3.5) / 1.5, [1.2, 0.9, 2.])
            };
            let radius =
                (1. - f).powi(2) * poles[0] + 2. * f * (1. - f) * poles[1] + f.powi(2) * poles[2];
            assert!((law.radius(t).unwrap() - radius).abs() < 1e-14);
            let c = [
                2. + radius * (1. + theta.cos()) / theta.sin(),
                -3. + radius,
                1. + 6. * (t - 2.) / 3.,
            ];
            for k in 0..31 {
                let u = k as f64 / 30.;
                let p = result.surface.jet_ordered(u, t, 1).unwrap()[0][0];
                maxerr = maxerr.max(((p[0] - c[0]).hypot(p[1] - c[1]) - radius).abs());
            }
            let contacts = result.contacts(t).unwrap();
            for i in 0..2 {
                let src = [&a, &b][i]
                    .jet_ordered(contacts[i][0], contacts[i][1], 1)
                    .unwrap();
                let got = result.surface.jet_ordered(i as f64, t, 1).unwrap();
                let gap = (0..3)
                    .map(|k| (src[0][0][k] - got[0][0][k]).powi(2))
                    .sum::<f64>()
                    .sqrt();
                maxgap = maxgap.max(gap);
                assert!(gap < 1e-10);
                let dir = if i == 0 {
                    [0., 1., 0.]
                } else {
                    [-theta.sin(), theta.cos(), 0.]
                };
                let normal_residual = (0..3).map(|k| dir[k] * got[1][0][k]).sum::<f64>().abs();
                let along_residual = (0..3).map(|k| dir[k] * got[0][1][k]).sum::<f64>().abs();
                max_tangent = max_tangent.max(normal_residual).max(along_residual);
                assert!(normal_residual < 1e-10 && along_residual < 1e-10);
            }
        }
        eprintln!("angle {theta}: 1457 radius samples max error {maxerr:e}, 94 original contacts max gap {maxgap:e}, tangent residual {max_tangent:e}");
        assert!(maxerr < 1e-10);
    }
}
#[test]
fn rejects_nonpositive_laws_and_contacts_outside_faces() {
    let axis = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    assert!(VariableRadiusLaw::new(axis.clone(), vec![1., 0.]).is_err());
    let law = VariableRadiusLaw::new(axis, vec![1., 2.]).unwrap();
    let a = surface([1., 0., 0.], false, 0.5);
    let b = surface([0., 1., 0.], false, 3.);
    assert!(blend_variable_angle([&a, &b], &law).is_err());
    let c = surface([1., 0., 0.], true, 3.);
    assert!(blend_variable_angle([&b, &b], &law).is_err());
    assert!(blend_variable_angle([&a, &c], &law).is_err());
}

#[test]
fn arbitrary_rigid_placement_and_sources_immutable() {
    let theta = 1.15_f64;
    let rotate = |p: Point| {
        [
            p[2] + 5.,
            p[0] * 0.6 - p[1] * 0.8 - 2.,
            p[0] * 0.8 + p[1] * 0.6 + 4.,
        ]
    };
    let a = surface([1., 0., 0.], false, 10.);
    let b = surface([theta.cos(), theta.sin(), 0.], true, 11.);
    let rotate_surface = |s: &Surface| {
        Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            s.poles().iter().copied().map(rotate).collect(),
            s.weights().to_vec(),
        )
        .unwrap()
    };
    let ar = rotate_surface(&a);
    let br = rotate_surface(&b);
    let law = VariableRadiusLaw::new(
        Axis::new(2, vec![2., 2., 2., 3.5, 5., 5., 5.]).unwrap(),
        vec![0.7, 1.5, 0.9, 2.],
    )
    .unwrap();
    let plain = blend_variable_angle([&a, &b], &law).unwrap();
    let tilted = blend_variable_angle([&ar, &br], &law).unwrap();
    assert_eq!(tilted.sources(), [&ar, &br]);
    let mut worst = 0.0_f64;
    for i in 0..17 {
        for j in 0..19 {
            let u = i as f64 / 16.;
            let v = 2. + 3. * j as f64 / 18.;
            let p = rotate(plain.surface.jet_ordered(u, v, 0).unwrap()[0][0]);
            let q = tilted.surface.jet_ordered(u, v, 0).unwrap()[0][0];
            worst = worst.max((0..3).map(|k| (p[k] - q[k]).powi(2)).sum::<f64>().sqrt());
        }
    }
    eprintln!("rigid equivariance 323 stations max {worst:e}");
    assert!(worst < 1e-10);
}
