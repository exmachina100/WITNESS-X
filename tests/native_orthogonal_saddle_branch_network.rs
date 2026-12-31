use witness_x::{
    cylinder_boolean::{build_native_cylinder, place_native_cylinder_world_x, NativeCylinderSpec},
    nurbs::Surface,
    solid_fillet::{build_orthogonal_equal_cylinder_saddle_branch_network, OrthogonalSaddleError},
    Point,
};
fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] - b[i])
}
fn len(a: Point) -> f64 {
    a[0].hypot(a[1]).hypot(a[2])
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn unit(a: Point) -> Point {
    let l = len(a);
    a.map(|x| x / l)
}
fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(a, b)| a * b).sum()
}
fn normal(s: &Surface, u: f64, v: f64) -> Point {
    let j = s.jet_ordered(u, v, 1).unwrap();
    unit(cross(j[1][0], j[0][1]))
}
#[test]
fn exact_complete_saddle_branch_contact_coverage_and_transverse_seams() {
    let r = 3.;
    let rho = 0.25;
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
    let n = build_orthogonal_equal_cylinder_saddle_branch_network(&z, &x, rho, 1e-7).unwrap();
    assert_eq!(n.halves.len(), 8);
    assert_eq!(n.middle_seams.len(), 4);
    let mut whole = 0_f64;
    let mut seam = 0_f64;
    let mut g1 = 0_f64;
    let mut sphere = 0_f64;
    let mut envelope = 0_f64;
    let mut min_rank = f64::INFINITY;
    let mut contact = 0_f64;
    let mut seen = std::collections::BTreeSet::new();
    for h in &n.halves {
        assert!(seen.insert(h.signs));
        assert_eq!(h.middle.len(), 4);
        assert_eq!(h.seams.len(), 4);
        assert_eq!(h.middle[0].half_angle_range()[0], 0.);
        assert_eq!(h.middle[3].half_angle_range()[1], 7. / 9.);
        assert_eq!(h.node.node_sign(), h.signs[1]);
        let ids = h.middle[0].source_face_ids();
        assert_eq!(h.node.source_face_ids(), ids);
        let sources = [
            z.shell()
                .faces()
                .iter()
                .find(|f| f.id == ids[0])
                .unwrap()
                .region
                .surface(),
            x.shell()
                .faces()
                .iter()
                .find(|f| f.id == ids[1])
                .unwrap()
                .region
                .surface(),
        ];
        for (i, m) in h.middle.iter().enumerate() {
            assert_eq!(m.source_face_ids(), ids);
            assert!(m.normal_certificate().lower_bound > 0.);
            min_rank = min_rank.min(m.normal_certificate().lower_bound);
            whole = whole.max(
                m.contact_evidence()
                    .iter()
                    .map(|p| p.lift_gap_bound_mm)
                    .fold(0., f64::max),
            );
            let [lo, hi] = m.half_angle_range();
            if i > 0 {
                assert_eq!(lo, h.middle[i - 1].half_angle_range()[1]);
            }
            for (j, source) in sources.iter().enumerate() {
                let c = &m.source_contact_pcurves()[j];
                let positive = ids[j] % 2 == 1;
                assert!(c.poles().windows(2).all(|w| if positive {
                    w[0][0] < w[1][0]
                } else {
                    w[0][0] > w[1][0]
                }));
                if i > 0 {
                    let p = h.middle[i - 1].source_contact_pcurves()[j].jet(1.).unwrap()[0];
                    let q = c.jet(0.).unwrap()[0];
                    assert!((p[0] - q[0]).abs() < 1e-12 && (p[1] - q[1]).abs() < 1e-12);
                } else {
                    assert!(
                        (c.jet(0.).unwrap()[0][0] - if positive { 0. } else { 1. }).abs() < 1e-12
                    );
                }
                if i == 3 {
                    let p = c.jet(1.).unwrap()[0];
                    let q = h.node.source_contact_pcurves()[j].jet(1.).unwrap()[0];
                    assert!((p[0] - q[0]).abs() < 1e-12 && (p[1] - q[1]).abs() < 1e-12);
                    assert!(
                        (h.node.source_contact_pcurves()[j].jet(0.).unwrap()[0][0]
                            - if positive { 1. } else { 0. })
                        .abs()
                            < 1e-12
                    );
                }
                for step in 0..=16 {
                    let t = step as f64 / 16.;
                    let uv = c.jet(t).unwrap()[0];
                    let a = source.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                    let b = m.surface().jet_ordered(t, j as f64, 0).unwrap()[0][0];
                    contact = contact.max(len(sub(a, b)));
                    g1 = g1.max(len(cross(
                        normal(source, uv[0], uv[1]),
                        normal(m.surface(), t, j as f64),
                    )));
                }
            }
            for a in 0..=8 {
                let u = a as f64 / 8.;
                let center = m.center_curve().jet(u).unwrap();
                let q = lo + (hi - lo) * u;
                let [sx, sy, sz] = h.signs.map(f64::from);
                let c = (1. - q * q) / (1. + q * q);
                let s = 2. * q / (1. + q * q);
                assert!(
                    len(sub(
                        center[0],
                        [sx * (r + rho) * c, sy * (r + rho) * s, sz * (r + rho) * c]
                    )) < 1e-12
                );
                for b in 0..=8 {
                    let v = b as f64 / 8.;
                    let p = m.surface().jet_ordered(u, v, 0).unwrap()[0][0];
                    sphere = sphere.max((len(sub(center[0], p)) - rho).abs());
                    envelope = envelope.max(dot(sub(center[0], p), unit(center[1])).abs());
                    assert!(p[0].hypot(p[1]) >= r - 1e-12 && p[1].hypot(p[2]) >= r - 1e-12);
                    if a == 4 && [2, 4, 6].contains(&b) {
                        println!("BRANCH_P {:.17} {:.17} {:.17}", p[0], p[1], p[2]);
                    }
                }
            }
            let (next, next_u) = if i < 3 {
                (h.middle[i + 1].surface(), 0.)
            } else {
                (h.node.region().surface(), 1.)
            };
            seam = seam.max(h.seams[i].lift_gap_bound_mm);
            for j in 0..=32 {
                let v = j as f64 / 32.;
                let a = m.surface().jet_ordered(1., v, 0).unwrap()[0][0];
                let b = next.jet_ordered(next_u, v, 0).unwrap()[0][0];
                assert!(len(sub(a, b)) < 1e-12);
                g1 = g1.max(len(cross(
                    normal(m.surface(), 1., v),
                    normal(next, next_u, v),
                )));
            }
        }
    }
    for (i, ev) in n.middle_seams.iter().enumerate() {
        seam = seam.max(ev.lift_gap_bound_mm);
        let a = &n.halves[2 * i].middle[0];
        let b = &n.halves[2 * i + 1].middle[0];
        for j in 0..=32 {
            let v = j as f64 / 32.;
            assert!(
                len(sub(
                    a.surface().jet_ordered(0., v, 0).unwrap()[0][0],
                    b.surface().jet_ordered(0., v, 0).unwrap()[0][0]
                )) < 1e-12
            );
            g1 = g1.max(len(cross(
                normal(a.surface(), 0., v),
                normal(b.surface(), 0., v),
            )));
        }
    }
    assert_eq!((z, x), originals);
    assert!(
        whole <= 1e-7
            && seam <= 1e-7
            && g1 < 1e-10
            && sphere < 1e-12
            && envelope < 1e-12
            && contact < 1e-12
    );
    println!("BRANCH EVIDENCE rank={min_rank:e} whole-contact={whole:e} whole-transverse={seam:e} G1={g1:e} sphere={sphere:e} envelope={envelope:e} actual-contact={contact:e}");
}
#[test]
fn branch_unsupported_sources_and_axial_interference_refuse() {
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
        build_orthogonal_equal_cylinder_saddle_branch_network(&z, &x, 0.25, 1e-7),
        Err(OrthogonalSaddleError::AxialInterference)
    ));
}
