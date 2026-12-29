use witness_x::{
    graph_lens::{revolve_native_closed_rational_meridian, NativeRationalRevolveSpec},
    nurbs::{Axis, IsoCurve},
    step::{export_rational_torus, StepFile},
};
fn original(spec: NativeRationalRevolveSpec) -> IsoCurve {
    let q = [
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
    let p = q
        .into_iter()
        .map(|xy| {
            let mut p = [0.; 3];
            p[spec.axes[0]] =
                spec.axis_center_mm[0] + spec.major_radius_mm + spec.minor_radius_mm * xy[0];
            p[spec.axes[1]] = spec.axis_center_mm[1];
            p[spec.axes[2]] =
                spec.axial_center_mm + spec.minor_radius_mm * xy[1] * f64::from(spec.meridian_sign);
            p
        })
        .collect();
    IsoCurve::new(
        Axis::new(
            2,
            vec![-3., -3., -3., 0., 0., 5., 5., 7., 7., 11., 11., 11.],
        )
        .unwrap(),
        p,
        vec![0.5, 0.5, 1., 0.5, 0.5, 0.5, 1., 0.5, 0.5],
    )
    .unwrap()
}
fn spec(axes: [usize; 3], sign: i8, major: f64, minor: f64) -> NativeRationalRevolveSpec {
    NativeRationalRevolveSpec {
        axes,
        axis_center_mm: [2., -1.],
        axial_center_mm: 3.,
        major_radius_mm: major,
        minor_radius_mm: minor,
        meridian_sign: sign,
        angular_sign: sign,
        position_tolerance_mm: 1e-6,
        first_jet_tolerance_mm_per_native_parameter: 1e-8,
        second_jet_tolerance_mm_per_native_parameter_squared: 1e-8,
        normal_tolerance_deg: 1e-7,
        shape_tolerance_per_mm: 1e-7,
    }
}
#[test]
fn native_exact_rational_torus_closed_step_product_roundtrip() {
    for spec in [spec([0, 1, 2], 1, 5., 1.5), spec([2, 1, 0], -1, 7., 2.)] {
        let c = original(spec);
        let q = revolve_native_closed_rational_meridian(&c, spec).unwrap();
        let ex = export_rational_torus(&q, spec).expect("native torus STEP");
        let imported = StepFile::parse(&ex.text)
            .unwrap()
            .rational_torus_solid(ex.solid_id)
            .unwrap();
        assert_eq!(q.original_meridian, imported.original_meridian);
        assert_eq!(q.shell, imported.torus.shell);
        assert_eq!(ex.faces, imported.faces);
        assert_eq!(ex.edges, imported.edges);
        assert_eq!(ex.vertices, imported.vertices);
        assert_eq!(ex.pcurves.len(), 64);
        assert_eq!(imported.torus.shell.genus(), 1);
        assert!(imported.torus.certificate.embedded_periodic_surface);
        assert!(!imported.torus.shell.enclosure_verified());
        assert_eq!(
            imported.analytic_volume_mm3,
            2. * std::f64::consts::PI.powi(2) * spec.major_radius_mm * spec.minor_radius_mm.powi(2)
        );
        let tamper = ex.text.replacen("CLOSED_SHELL", "OPEN_SHELL", 1);
        assert!(StepFile::parse(&tamper)
            .unwrap()
            .rational_torus_solid(ex.solid_id)
            .is_err());
        let p = q.shell.faces()[0].region.surface().poles()[0];
        let old = format!(
            "#7=CARTESIAN_POINT('',({:.17E},{:.17E},{:.17E}));",
            p[0], p[1], p[2]
        );
        let new = format!(
            "#7=CARTESIAN_POINT('',({:.17E},{:.17E},{:.17E}));",
            p[0] + 2e-10,
            p[1],
            p[2]
        );
        assert!(ex.text.contains(&old));
        assert!(StepFile::parse(&ex.text.replacen(&old, &new, 1))
            .unwrap()
            .rational_torus_solid(ex.solid_id)
            .is_err());
    }
}
