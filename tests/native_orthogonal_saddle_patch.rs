use witness_x::{
    cylinder_boolean::{
        build_native_cylinder, place_native_cylinder_world_x, EmbeddedNativeCylinder,
        NativeCylinderSpec, WorldXNativeCylinder,
    },
    solid_fillet::{build_orthogonal_equal_cylinder_saddle_patch, OrthogonalSaddleError},
    Point,
};
fn sources(radius: f64, extent: f64) -> (EmbeddedNativeCylinder, WorldXNativeCylinder) {
    let a = build_native_cylinder(
        NativeCylinderSpec {
            center_mm: [0.; 2],
            radius_mm: radius,
            z_mm: [-extent, extent],
        },
        1e-7,
    )
    .unwrap();
    let b = place_native_cylinder_world_x(&a, 1e-7).unwrap();
    (a, b)
}
fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] - b[i])
}
fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(a, b)| a * b).sum()
}
fn len(a: Point) -> f64 {
    a[0].hypot(a[1]).hypot(a[2])
}
fn unit(a: Point) -> Point {
    let n = len(a);
    a.map(|p| p / n)
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[test]
fn exact_rational_saddle_has_original_whole_contacts_and_nonpenetrating_envelope() {
    for (r, rho, k) in [(3., 0.25, 0.25), (2., 0.125, 0.125), (4., 0.5, 0.2)] {
        let (z, x) = sources(r, 7.);
        let originals = (z.clone(), x.clone());
        let patch = build_orthogonal_equal_cylinder_saddle_patch(&z, &x, rho, k, 1e-7).unwrap();
        assert_eq!(patch.source_face_ids(), [1, 1]);
        assert_eq!(
            &patch.original_supports()[0],
            z.shell()
                .faces()
                .iter()
                .find(|f| f.id == 1)
                .unwrap()
                .region
                .surface()
        );
        assert_eq!(
            &patch.original_supports()[1],
            x.shell()
                .faces()
                .iter()
                .find(|f| f.id == 1)
                .unwrap()
                .region
                .surface()
        );
        assert_eq!(patch.surface().axes().0.degree(), 6);
        assert_eq!(patch.surface().axes().1.degree(), 2);
        assert!(patch.surface().weights().iter().all(|w| *w > 0.));
        assert!(patch
            .contact_evidence()
            .iter()
            .all(|e| e.lift_gap_bound_mm <= 1e-7));
        assert!(patch.normal_certificate().lower_bound > 0.);
        let mut sphere = 0_f64;
        let mut envelope = 0_f64;
        let mut g1 = 0_f64;
        let mut residual = 0_f64;
        let mut min_clearance = f64::INFINITY;
        for i in 0..=40 {
            let u = i as f64 / 40.;
            let c = patch.center_curve().jet(u).unwrap();
            let w = k * u;
            let expected = [
                (r + rho) * (1. - w * w) / (1. + w * w),
                (r + rho) * 2. * w / (1. + w * w),
                -(r + rho) * (1. - w * w) / (1. + w * w),
            ];
            assert!(len(sub(c[0], expected)) < 1e-12);
            for j in 0..=24 {
                let v = j as f64 / 24.;
                let d = patch.surface().jet_ordered(u, v, 1).unwrap();
                let p = d[0][0];
                sphere = sphere.max((len(sub(c[0], p)) - rho).abs());
                envelope = envelope.max(dot(sub(c[0], p), unit(c[1])).abs());
                let n = unit(cross(d[1][0], d[0][1]));
                g1 = g1.max(len(cross(n, unit(sub(c[0], p)))));
                let clearance = p[0].hypot(p[1]).min(p[1].hypot(p[2])) - r;
                min_clearance = min_clearance.min(clearance);
                if r == 3. && i % 5 == 0 && j % 4 == 0 {
                    println!("SADDLE_P {:.17} {:.17} {:.17}", p[0], p[1], p[2]);
                }
                if j == 0 || j == 24 {
                    let side = usize::from(j == 24);
                    let uv = patch.source_contact_pcurves()[side].jet(u).unwrap()[0];
                    let original = patch.original_supports()[side]
                        .jet_ordered(uv[0], uv[1], 1)
                        .unwrap();
                    residual = residual.max(len(sub(p, original[0][0])));
                    g1 = g1.max(len(cross(n, unit(cross(original[1][0], original[0][1])))));
                }
            }
        }
        assert!(sphere < 1e-12 && envelope < 1e-12 && g1 < 1e-11 && residual < 1e-12);
        assert!(min_clearance >= -1e-12);
        assert_eq!((z, x), originals);
        eprintln!("saddle r={r},rho={rho}, k={k}: radius {sphere:e}, envelope {envelope:e}, G1 {g1:e}, contact {residual:e}, clearance {min_clearance:e}, whole {:?}, projected rank {}",patch.contact_evidence().map(|p|p.lift_gap_bound_mm),patch.normal_certificate().lower_bound);
    }
}

#[test]
fn tangent_nodes_axial_interference_and_mismatched_sources_refuse() {
    let (z, x) = sources(3., 7.);
    assert!(matches!(
        build_orthogonal_equal_cylinder_saddle_patch(&z, &x, 0.25, 1., 1e-7),
        Err(OrthogonalSaddleError::InvalidInput)
    ));
    assert!(matches!(
        build_orthogonal_equal_cylinder_saddle_patch(&z, &x, 1., 0.25, 1e-7),
        Err(OrthogonalSaddleError::UnsupportedGeometry)
    ));
    let (_, x2) = sources(2., 7.);
    assert!(matches!(
        build_orthogonal_equal_cylinder_saddle_patch(&z, &x2, 0.25, 0.25, 1e-7),
        Err(OrthogonalSaddleError::UnsupportedGeometry)
    ));
    let (z, x) = sources(3., 3.4);
    assert!(matches!(
        build_orthogonal_equal_cylinder_saddle_patch(&z, &x, 0.25, 0.25, 1e-7),
        Err(OrthogonalSaddleError::AxialInterference)
    ));
}
