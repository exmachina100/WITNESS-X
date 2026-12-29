use witness_x::cylinder_boolean::{
    build_native_cylinder, intersect_orthogonal_equal_radius_native_cylinder_sides,
    place_native_cylinder_world_x, EmbeddedNativeCylinder, NativeCylinderSpec,
    OrthogonalCylinderIntersectionError,
};
use witness_x::nurbs::Surface;

fn cyl(center: [f64; 2], r: f64, z: [f64; 2]) -> EmbeddedNativeCylinder {
    build_native_cylinder(
        NativeCylinderSpec {
            center_mm: center,
            radius_mm: r,
            z_mm: z,
        },
        1e-7,
    )
    .unwrap()
}
fn gap(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.into_iter()
        .zip(b)
        .fold(0.0_f64, |m, (x, y)| m.hypot(x - y))
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn unit(a: [f64; 3]) -> [f64; 3] {
    let n = gap(a, [0.; 3]);
    a.map(|x| x / n)
}
fn normal(s: &Surface, uv: [f64; 2]) -> [f64; 3] {
    let j = s.jet_ordered(uv[0], uv[1], 1).unwrap();
    unit(cross(j[1][0], j[0][1]))
}
#[test]
fn true_world_x_rigid_source_placement_preserves_original_uv_and_topology() {
    let original = cyl([0.5, -0.25], 2., [-3., 5.]);
    let untouched = original.clone();
    let x = place_native_cylinder_world_x(&original, 1e-7).unwrap();
    assert_eq!(x.source(), &original);
    assert_eq!(x.shell().faces().len(), 6);
    assert_eq!(x.shell().edges().len(), 12);
    assert_eq!(x.shell().vertex_count(), 8);
    assert_eq!(x.shell().euler_characteristic(), 2);
    assert_eq!(x.shell().genus(), 0);
    let mut max = 0.0_f64;
    let mut count = 0;
    for face in original.shell().faces() {
        let rotated = x.shell().faces().iter().find(|f| f.id == face.id).unwrap();
        assert_eq!(rotated.reversed, face.reversed);
        assert_eq!(rotated.arcs, face.arcs);
        assert_eq!(rotated.region.loops(), face.region.loops());
        let a = face.region.surface();
        let b = rotated.region.surface();
        assert_eq!(a.axes(), b.axes());
        assert_eq!(a.weights(), b.weights());
        assert_eq!(
            a.poles()
                .iter()
                .map(|p| [p[2], p[1], -p[0]])
                .collect::<Vec<_>>(),
            b.poles()
        );
        for i in 0..11 {
            for j in 0..7 {
                let [u, v] = std::array::from_fn(|k| {
                    let axis = [a.axes().0, a.axes().1][k];
                    let [lo, hi] = axis.domain();
                    lo + (hi - lo) * [(i as f64 + 0.23) / 11., (j as f64 + 0.41) / 7.][k]
                });
                let p = a.jet_ordered(u, v, 0).unwrap()[0][0];
                let q = b.jet_ordered(u, v, 0).unwrap()[0][0];
                max = max.max(gap([p[2], p[1], -p[0]], q));
                count += 1;
            }
        }
    }
    assert_eq!(original, untouched);
    assert!(max < 1e-12);
    println!("WORLD-X ORIGINAL PLACEMENT {count} chart stations gap {max:e}");
}

#[test]
fn nonparallel_original_cylinders_cross_on_two_exact_planar_rational_loops() {
    let mut max_gap = 0.0_f64;
    let mut max_eq = 0.0_f64;
    let mut max_normal = 0.0_f64;
    let mut max_lift_jet = 0.0_f64;
    let mut max_bound = 0.0_f64;
    let mut count = 0;
    for (r, z, xz) in [(1., [-2., 3.], [-3., 2.]), (2., [-4., 4.], [-4., 5.])] {
        let a = cyl([0., 0.], r, z);
        let b_local = cyl([0., 0.], r, xz);
        let b = place_native_cylinder_world_x(&b_local, 1e-7).unwrap();
        let copies = (a.clone(), b.clone());
        let result = intersect_orthogonal_equal_radius_native_cylinder_sides(&a, &b, 1e-7).unwrap();
        assert_eq!(result.branches.len(), 2);
        assert_eq!(result.tangent_nodes.len(), 2);
        assert_eq!(result.tangent_nodes[0].point, [0., -r, 0.]);
        assert_eq!(result.tangent_nodes[1].point, [0., r, 0.]);
        for (node_index, node) in result.tangent_nodes.iter().enumerate() {
            assert_eq!(node.incident_endpoints.len(), 4);
            for hit in &node.incident_endpoints {
                assert_eq!(
                    result.branches[hit.branch].segments[hit.segment].tangent_nodes[hit.end],
                    Some(node_index)
                );
            }
            // The surfaces have parallel normals there, but the
            // two analytic branches cross in the common tangent plane.
            let branch_tangents = [0, 1].map(|branch| {
                let hit = node
                    .incident_endpoints
                    .iter()
                    .find(|h| h.branch == branch)
                    .unwrap();
                unit(
                    result.branches[branch].segments[hit.segment]
                        .world_arc
                        .jet(hit.end as f64)
                        .unwrap()[1],
                )
            });
            assert!(gap(cross(branch_tangents[0], branch_tangents[1]), [0.; 3]) > 1. - 1e-12);
        }
        for (branch_index, branch) in result.branches.iter().enumerate() {
            assert_eq!(branch.plane_sign, [-1, 1][branch_index]);
            assert_eq!(branch.segments.len(), 4);
            let sign = f64::from(branch.plane_sign);
            for (i, segment) in branch.segments.iter().enumerate() {
                assert_eq!(segment.z_face_id, i as u64 + 1);
                let expected_x = if branch.plane_sign == -1 { i } else { i ^ 1 };
                assert_eq!(segment.x_face_id, expected_x as u64 + 1);
                assert_eq!(segment.world_arc.weights(), [1., 0.625, 0.78125]);
                max_bound = max_bound
                    .max(segment.z_reference_evidence.lift_gap_bound_mm)
                    .max(segment.x_reference_evidence.lift_gap_bound_mm)
                    .max(segment.paired_evidence.lift_gap_bound_mm);
                let next = &branch.segments[(i + 1) % 4];
                assert!(
                    gap(
                        segment.world_arc.jet(1.).unwrap()[0],
                        next.world_arc.jet(0.).unwrap()[0]
                    ) < 1e-12
                );
                assert_eq!(
                    segment.tangent_nodes.iter().filter(|n| n.is_some()).count(),
                    1
                );
                let sa = a
                    .shell()
                    .faces()
                    .iter()
                    .find(|f| f.id == segment.z_face_id)
                    .unwrap()
                    .region
                    .surface();
                let sb = b
                    .shell()
                    .faces()
                    .iter()
                    .find(|f| f.id == segment.x_face_id)
                    .unwrap()
                    .region
                    .surface();
                for end in 0..2 {
                    let t = end as f64;
                    let pa = segment.z_pcurve.jet(t).unwrap()[0];
                    let pb = segment.x_pcurve.jet(t).unwrap()[0];
                    let c = cross(normal(sa, pa), normal(sb, pb));
                    let n = gap(c, [0.; 3]);
                    if segment.tangent_nodes[end].is_some() {
                        assert!(n < 1e-12);
                    } else {
                        assert!((n - 1.).abs() < 1e-12);
                    }
                }
                for j in 0..31 {
                    let t = (j as f64 + 0.27) / 31.;
                    let pa = segment.z_pcurve.jet(t).unwrap()[0];
                    let pb = segment.x_pcurve.jet(t).unwrap()[0];
                    assert!(pa.into_iter().chain(pb).all(|x| (0.0..=1.0).contains(&x)));
                    let qa = sa.jet_ordered(pa[0], pa[1], 0).unwrap()[0][0];
                    let qb = sb.jet_ordered(pb[0], pb[1], 0).unwrap()[0][0];
                    let jet = segment.world_arc.jet(t).unwrap();
                    let p = jet[0];
                    for (surface, curve) in [(sa, &segment.z_pcurve), (sb, &segment.x_pcurve)] {
                        let native = curve.jet(t).unwrap();
                        let j = surface.jet_ordered(native[0][0], native[0][1], 1).unwrap();
                        let lifted = std::array::from_fn(|k| {
                            j[1][0][k] * native[1][0] + j[0][1][k] * native[1][1]
                        });
                        max_lift_jet = max_lift_jet.max(gap(lifted, jet[1]));
                    }
                    let ga = gap(qa, p);
                    let gb = gap(qb, p);
                    let ab = gap(qa, qb);
                    assert!(ga <= segment.z_reference_evidence.lift_gap_bound_mm);
                    assert!(gb <= segment.x_reference_evidence.lift_gap_bound_mm);
                    assert!(ab <= segment.paired_evidence.lift_gap_bound_mm);
                    max_gap = max_gap.max(ga).max(gb).max(ab);
                    for q in [qa, qb, p] {
                        let eq = (q[0].hypot(q[1]) - r)
                            .abs()
                            .max((q[1].hypot(q[2]) - r).abs())
                            .max((q[2] - sign * q[0]).abs());
                        max_eq = max_eq.max(eq);
                    }
                    let n = cross(normal(sa, pa), normal(sb, pb));
                    let sine = gap(n, [0.; 3]);
                    let expected = (1.0_f64 - (p[1] / r).powi(4)).max(0.).sqrt();
                    assert!(sine > 0.);
                    max_normal = max_normal.max((sine - expected).abs());
                    assert!(gap(cross(unit(n), unit(jet[1])), [0.; 3]) < 1e-10);
                    count += 3;
                }
            }
        }
        assert_eq!((a, b), copies);
    }
    assert!(
        max_gap < 1e-12
            && max_eq < 1e-12
            && max_normal < 1e-10
            && max_lift_jet < 1e-10
            && max_bound <= 1e-7
    );
    println!("ORTHOGONAL CYLINDERS {count} original/paired evaluations gap {max_gap:e}, radial/plane {max_eq:e}, normal sine {max_normal:e}, original first jet {max_lift_jet:e}, whole-bound {max_bound:e}");
}

#[test]
fn nonparallel_clipping_displaced_centers_and_unequal_radii_refuse() {
    use OrthogonalCylinderIntersectionError as E;
    let a = cyl([0., 0.], 1., [-2., 2.]);
    for (b, expected) in [
        (cyl([0., 0.], 1.25, [-3., 3.]), E::RadiusMismatch),
        (cyl([0., 0.25], 1., [-3., 3.]), E::UnsupportedCenter),
        (cyl([0., 0.], 1., [-0.75, 2.]), E::AxialExtentClipsCurve),
        (cyl([0., 0.], 1., [-1., 2.]), E::AxialExtentClipsCurve),
    ] {
        let x = place_native_cylinder_world_x(&b, 1e-7).unwrap();
        assert_eq!(
            intersect_orthogonal_equal_radius_native_cylinder_sides(&a, &x, 1e-7),
            Err(expected)
        );
    }
    let x = place_native_cylinder_world_x(&a, 1e-7).unwrap();
    assert!(intersect_orthogonal_equal_radius_native_cylinder_sides(&a, &x, f64::NAN).is_err());
}
