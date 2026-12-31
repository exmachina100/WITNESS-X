use witness_x::{
    cylinder_boolean::{build_native_cylinder, place_native_cylinder_world_x, NativeCylinderSpec},
    solid_fillet::{
        build_orthogonal_equal_cylinder_saddle_node_patch,
        build_orthogonal_equal_cylinder_saddle_node_patch_at, OrthogonalSaddleError,
    },
    trim::TrimLocation,
    Point,
};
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
fn eight_exact_triangular_node_sectors_have_regular_apices_and_original_g1_contacts() {
    let r = 3.;
    let rho = 0.25;
    let k = 0.125;
    let z = build_native_cylinder(
        NativeCylinderSpec {
            center_mm: [0.; 2],
            radius_mm: r,
            z_mm: [-7., 7.],
        },
        1e-7,
    )
    .unwrap();
    let x = place_native_cylinder_world_x(&z, 1e-7).unwrap();
    let originals = (z.clone(), x.clone());
    let mut min_rank = f64::INFINITY;
    let mut sphere = 0_f64;
    let mut envelope = 0_f64;
    let mut g1 = 0_f64;
    let mut contact = 0_f64;
    let mut whole = 0_f64;
    let mut direct = 0_f64;
    for (node_sign, quadrant) in [1, -1]
        .into_iter()
        .flat_map(|sign| [[1, -1], [1, 1], [-1, -1], [-1, 1]].map(|q| (sign, q)))
    {
        let p = if node_sign == 1 {
            build_orthogonal_equal_cylinder_saddle_node_patch(&z, &x, rho, quadrant, k, 1e-7)
        } else {
            build_orthogonal_equal_cylinder_saddle_node_patch_at(
                &z, &x, rho, node_sign, quadrant, k, 1e-7,
            )
        }
        .unwrap();
        assert_eq!(p.node_sign(), node_sign);
        let chart = |positive| {
            if node_sign == 1 {
                if positive {
                    1
                } else {
                    2
                }
            } else if positive {
                4
            } else {
                3
            }
        };
        let ids = [chart(quadrant[0] > 0), chart(quadrant[1] < 0)];
        assert_eq!(p.source_face_ids(), ids);
        assert_eq!(
            &p.original_supports()[0],
            z.shell()
                .faces()
                .iter()
                .find(|f| f.id == ids[0])
                .unwrap()
                .region
                .surface()
        );
        assert_eq!(
            &p.original_supports()[1],
            x.shell()
                .faces()
                .iter()
                .find(|f| f.id == ids[1])
                .unwrap()
                .region
                .surface()
        );
        let region = p.region();
        let s = region.surface();
        assert_eq!(region.loops().len(), 1);
        assert_eq!(region.loops()[0].len(), 3);
        assert_eq!(region.classify([0., 0.]).unwrap(), TrimLocation::Boundary);
        assert_eq!(region.classify([0., 0.5]).unwrap(), TrimLocation::Outside);
        let node = s.jet_ordered(0., 0., 1).unwrap();
        assert!(len(sub(node[0][0], [0., f64::from(node_sign) * r, 0.])) < 1e-13);
        let n = cross(node[1][0], node[0][1]);
        assert!(len(n) > 1e-3);
        assert!(len(cross(unit(n), [0., 1., 0.])) < 1e-12);
        let w_max = 2. * k / (1. + k * k);
        let expected_rank = 2. * k * w_max * rho * (2. * r + rho);
        assert!((len(n) - expected_rank).abs() < 1e-12);
        min_rank = min_rank.min(p.normal_certificate().lower_bound);
        assert!(p.normal_certificate().lower_bound > 0.);
        whole = whole.max(
            p.contact_evidence()
                .iter()
                .map(|e| e.lift_gap_bound_mm)
                .fold(0., f64::max),
        );
        for edge in &region.loops()[0] {
            let a = edge.jet(0.).unwrap()[0];
            let b = edge.jet(1.).unwrap()[0];
            assert!(
                len(sub(
                    s.jet_ordered(a[0], a[1], 0).unwrap()[0][0],
                    s.jet_ordered(b[0], b[1], 0).unwrap()[0][0]
                )) > 1e-3
            );
        }
        for i in 0..=20 {
            let u = i as f64 / 20.;
            let t = k * u;
            let c = 2. * t / (1. + t * t);
            let si = f64::from(node_sign) * (1. - t * t) / (1. + t * t);
            let center = p.center_curve().jet(u).unwrap();
            let [sx, sz] = quadrant.map(f64::from);
            let n1 = [sx * c, si, 0.];
            let n2 = [0., si, sz * c];
            let d = si * si;
            for j in 0..=12 {
                let v = j as f64 / 12.;
                let w = c * v / w_max;
                let [sx, sz] = quadrant.map(f64::from);
                let jn = s.jet_ordered(u, w, 1).unwrap();
                let q = jn[0][0];
                let g = 1. + d + v * v * (1. - d);
                let n: Point = std::array::from_fn(|i| {
                    ((1. + d - 2. * v * d - v * v * (1. - d)) * n1[i] + 2. * v * n2[i]) / g
                });
                direct = direct.max(len(sub(
                    q,
                    std::array::from_fn(|i| center[0][i] - rho * n[i]),
                )));
                sphere = sphere.max((len(sub(center[0], q)) - rho).abs());
                envelope = envelope.max(dot(sub(center[0], q), unit(center[1])).abs());
                g1 = g1.max(len(cross(unit(cross(jn[1][0], jn[0][1])), unit(n))));
                assert!(q[0].hypot(q[1]) >= r - 1e-12 && q[1].hypot(q[2]) >= r - 1e-12);
                assert!(sx * q[0] >= r * c - 1e-12 && sz * q[2] >= r * c - 1e-12);
                assert!(sx * q[0] <= (r + rho) * c + 1e-12 && sz * q[2] <= (r + rho) * c + 1e-12);
                if i % 5 == 0 && j % 3 == 0 {
                    println!("NODE_P {:.17} {:.17} {:.17}", q[0], q[1], q[2]);
                }
                if j == 0 || j == 12 {
                    let side = usize::from(j == 12);
                    let original = p.source_contact_pcurves()[side].jet(u).unwrap()[0];
                    let oj = p.original_supports()[side]
                        .jet_ordered(original[0], original[1], 1)
                        .unwrap();
                    contact = contact.max(len(sub(q, oj[0][0])));
                    g1 = g1.max(len(cross(
                        unit(cross(jn[1][0], jn[0][1])),
                        unit(cross(oj[1][0], oj[0][1])),
                    )));
                }
            }
        }
    }
    assert_eq!((z, x), originals);
    assert!(
        min_rank > 0.
            && whole <= 1e-7
            && sphere < 1e-12
            && envelope < 1e-12
            && g1 < 1e-11
            && contact < 1e-12
            && direct < 1e-12
    );
    println!("NODE EVIDENCE rank={min_rank:e} sphere={sphere:e} envelope={envelope:e} g1={g1:e} contact={contact:e} whole={whole:e} exact-ribbon-equivalence={direct:e}");
}
#[test]
fn invalid_node_sector_quadrant_and_cap_interference_refuse() {
    let z = build_native_cylinder(
        NativeCylinderSpec {
            center_mm: [0.; 2],
            radius_mm: 3.,
            z_mm: [-7., 7.],
        },
        1e-7,
    )
    .unwrap();
    let x = place_native_cylinder_world_x(&z, 1e-7).unwrap();
    assert!(matches!(
        build_orthogonal_equal_cylinder_saddle_node_patch_at(&z, &x, 0.25, 0, [1, 1], 0.125, 1e-7),
        Err(OrthogonalSaddleError::InvalidInput)
    ));
    assert!(matches!(
        build_orthogonal_equal_cylinder_saddle_node_patch(&z, &x, 0.25, [0, 1], 0.125, 1e-7),
        Err(OrthogonalSaddleError::InvalidInput)
    ));
    assert!(matches!(
        build_orthogonal_equal_cylinder_saddle_node_patch(&z, &x, 0.25, [1, 1], 0.25, 1e-7),
        Err(OrthogonalSaddleError::InvalidInput)
    ));
    let z = build_native_cylinder(
        NativeCylinderSpec {
            center_mm: [0.; 2],
            radius_mm: 3.,
            z_mm: [-3.4, 3.4],
        },
        1e-7,
    )
    .unwrap();
    let x = place_native_cylinder_world_x(&z, 1e-7).unwrap();
    assert!(matches!(
        build_orthogonal_equal_cylinder_saddle_node_patch(&z, &x, 0.25, [1, 1], 0.125, 1e-7),
        Err(OrthogonalSaddleError::AxialInterference)
    ));
}
