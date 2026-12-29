use witness_x::cylinder_boolean::{
    build_native_cylinder, intersect_parallel_native_cylinder_sides, CylinderIntersectionError,
    CylinderIntersectionKind, EmbeddedNativeCylinder, NativeCylinderIntersectionBranch,
    NativeCylinderSpec,
};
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
fn verify(
    a: &EmbeddedNativeCylinder,
    b: &EmbeddedNativeCylinder,
    branch: &NativeCylinderIntersectionBranch,
) -> (usize, f64) {
    let mut count = 0;
    let mut max = 0.0_f64;
    for (s, uses) in [(a, &branch.a_uses), (b, &branch.b_uses)] {
        for u in uses {
            let f = s
                .shell()
                .faces()
                .iter()
                .find(|f| f.id == u.original_face_id)
                .unwrap();
            for i in 0..23 {
                let t = (i as f64 + 0.41) / 23.;
                let uv = u.pcurve.jet(t).unwrap()[0];
                let p = f.region.surface().jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                let expected = std::array::from_fn::<_, 3, _>(|k| {
                    branch.exact_world_endpoints[0][k]
                        + t * (branch.exact_world_endpoints[1][k]
                            - branch.exact_world_endpoints[0][k])
                });
                let gap = p
                    .into_iter()
                    .zip(expected)
                    .fold(0.0_f64, |m, (a, b)| m.hypot(a - b));
                assert!(gap <= u.analytic_line_evidence.lift_gap_bound_mm);
                let radius = (p[0] - s.spec().center_mm[0]).hypot(p[1] - s.spec().center_mm[1]);
                assert!((radius - s.spec().radius_mm).abs() < 1e-12);
                max = max.max(gap);
                count += 1;
            }
        }
    }
    assert_eq!(
        branch.original_pair_evidence.len(),
        branch.a_uses.len() * branch.b_uses.len()
    );
    for p in &branch.original_pair_evidence {
        let ua = branch
            .a_uses
            .iter()
            .find(|u| u.original_face_id == p.a_face)
            .unwrap();
        let ub = branch
            .b_uses
            .iter()
            .find(|u| u.original_face_id == p.b_face)
            .unwrap();
        let sa = a
            .shell()
            .faces()
            .iter()
            .find(|f| f.id == p.a_face)
            .unwrap()
            .region
            .surface();
        let sb = b
            .shell()
            .faces()
            .iter()
            .find(|f| f.id == p.b_face)
            .unwrap()
            .region
            .surface();
        for i in 0..17 {
            let t = (i as f64 + 0.29) / 17.;
            let x = ua.pcurve.jet(t).unwrap()[0];
            let y = ub.pcurve.jet(t).unwrap()[0];
            let a = sa.jet_ordered(x[0], x[1], 0).unwrap()[0][0];
            let b = sb.jet_ordered(y[0], y[1], 0).unwrap()[0][0];
            let gap = a
                .into_iter()
                .zip(b)
                .fold(0.0_f64, |m, (a, b)| m.hypot(a - b));
            assert!(gap <= p.evidence.lift_gap_bound_mm);
            max = max.max(gap);
            count += 1;
        }
    }
    (count, max)
}
#[test]
fn actual_disconnected_transverse_cylinder_side_branches_with_original_paired_uv() {
    let a = cyl([0., 0.], 5., [0., 4.]);
    let b = cyl([6.25, 0.], 3.75, [1., 5.]);
    let imm = [a.clone(), b.clone()];
    let mut count = 0;
    let mut gap = 0.0_f64;
    for (a, b) in [(&a, &b), (&b, &a)] {
        let r = intersect_parallel_native_cylinder_sides(a, b, 1e-7).unwrap();
        assert_eq!(r.kind, CylinderIntersectionKind::TwoTransverseBranches);
        assert_eq!(r.common_height_mm, Some([1., 4.]));
        assert_eq!(r.branches.len(), 2);
        for (branch, y) in r.branches.iter().zip([-3., 3.]) {
            assert_eq!(branch.exact_world_endpoints, [[4., y, 1.], [4., y, 4.]]);
            assert_eq!((branch.a_uses.len(), branch.b_uses.len()), (1, 1));
            assert!(branch.transverse_sine_lower > 0.99);
            let (n, g) = verify(a, b, branch);
            count += n;
            gap = gap.max(g);
        }
    }
    assert_eq!([a, b], imm);
    assert!(gap < 1e-12);
    println!("CYLINDER SIDE INTERSECTION two exact disconnected world branches, original stations {count}, gap {gap:e}");
}
#[test]
fn external_and_internal_tangent_contact_preserves_all_original_face_owners() {
    let a = cyl([0., 0.], 5., [0., 4.]);
    let mut count = 0;
    let mut gap = 0.0_f64;
    for cx in [8.75, 1.25] {
        let b = cyl([cx, 0.], 3.75, [1., 5.]);
        let r = intersect_parallel_native_cylinder_sides(&a, &b, 1e-7).unwrap();
        assert_eq!(r.kind, CylinderIntersectionKind::TangentContact);
        assert_eq!(r.branches.len(), 1);
        let branch = &r.branches[0];
        assert_eq!(branch.exact_world_endpoints, [[5., 0., 1.], [5., 0., 4.]]);
        assert_eq!(branch.transverse_sine_lower, 0.);
        assert_eq!(
            (
                branch.a_uses.len(),
                branch.b_uses.len(),
                branch.original_pair_evidence.len()
            ),
            (2, 2, 4)
        );
        let (n, g) = verify(&a, &b, branch);
        count += n;
        gap = gap.max(g);
    }
    assert!(gap < 1e-12);
    println!("CYLINDER SIDE INTERSECTION external/internal tangent actual all owner stations {count}, gap {gap:e}");
}
#[test]
fn no_curve_dispositions_and_nonrepresentable_root_are_not_false_successes() {
    use CylinderIntersectionKind::*;
    let a = cyl([0., 0.], 5., [0., 4.]);
    for (b, kind) in [
        (cyl([10., 0.], 3.75, [1., 5.]), Disjoint),
        (cyl([0.5, 0.], 3.75, [1., 5.]), NestedNoContact),
        (cyl([0., 0.], 5., [1., 5.]), CoincidentSurfaces),
        (cyl([6.25, 0.], 3.75, [4., 5.]), NoPositiveHeightOverlap),
    ] {
        let r = intersect_parallel_native_cylinder_sides(&a, &b, 1e-7).unwrap();
        assert_eq!(r.kind, kind);
        assert!(r.branches.is_empty());
    }
    let b = cyl([6.25, 0.5], 3.75, [1., 5.]);
    assert_eq!(
        intersect_parallel_native_cylinder_sides(&a, &b, 1e-7),
        Err(CylinderIntersectionError::UnsupportedAxisOffset)
    );
    let a = cyl([0., 0.], 2., [0., 4.]);
    let b = cyl([1., 0.], 2., [1., 5.]);
    assert_eq!(
        intersect_parallel_native_cylinder_sides(&a, &b, 1e-7),
        Err(CylinderIntersectionError::InexactAnalyticRoot)
    );
}

#[test]
fn arbitrary_xy_disconnected_native_side_intersection_preserves_original_charts() {
    use witness_x::cylinder_boolean::intersect_xy_offset_native_cylinder_sides;
    let mut count = 0;
    let mut gap = 0.0_f64;
    for (offset, expected) in [
        ([3., 4.], [[0., 3.125], [3., 0.875]]),
        ([-4., 3.], [[-3.125, 0.], [-0.875, 3.]]),
        ([4., -3.], [[0.875, -3.], [3.125, 0.]]),
        ([0., 5.], [[-1.875, 2.5], [1.875, 2.5]]),
    ] {
        let center = [2., -1.];
        let a = cyl(center, 3.125, [-1., 5.]);
        let b = cyl(
            [center[0] + offset[0], center[1] + offset[1]],
            3.125,
            [1., 6.],
        );
        let imm = [a.clone(), b.clone()];
        for (a, b) in [(&a, &b), (&b, &a)] {
            let result = intersect_xy_offset_native_cylinder_sides(a, b, 1e-7).unwrap();
            assert_eq!(result.kind, CylinderIntersectionKind::TwoTransverseBranches);
            assert_eq!(result.common_height_mm, Some([1., 5.]));
            assert_eq!(result.branches.len(), 2);
            for (branch, xy) in result.branches.iter().zip(expected) {
                let [x, y] = [xy[0] + center[0], xy[1] + center[1]];
                assert_eq!(branch.exact_world_endpoints, [[x, y, 1.], [x, y, 5.]]);
                assert!(branch.transverse_sine_lower <= 0.96);
                assert!(branch.transverse_sine_lower > 0.959999);
                // Cardinal seams retain both incident original side faces;
                // a non-cardinal branch retains its unique original face.
                let owner_count = |s: &EmbeddedNativeCylinder| {
                    let c = s.spec().center_mm;
                    if x == c[0] || y == c[1] {
                        2
                    } else {
                        1
                    }
                };
                assert_eq!(branch.a_uses.len(), owner_count(a));
                assert_eq!(branch.b_uses.len(), owner_count(b));
                let (n, g) = verify(a, b, branch);
                count += n;
                gap = gap.max(g);
            }
        }
        assert_eq!([a, b], imm);
    }
    assert!(gap < 1e-12);
    println!("XY OFFSET CYLINDER transverse: {count} original source stations, max gap {gap:e}");
}

#[test]
fn arbitrary_xy_external_and_internal_tangent_contact_retains_correct_owners() {
    use witness_x::cylinder_boolean::intersect_xy_offset_native_cylinder_sides;
    let mut count = 0;
    let mut gap = 0.0_f64;
    for (offset, radii, expected) in [
        ([3., 4.], [2.5, 2.5], [1.5, 2.]),
        ([3., 4.], [7.5, 2.5], [4.5, 6.]),
        ([-4., 3.], [2.5, 2.5], [-2., 1.5]),
        ([0., 5.], [2.5, 2.5], [0., 2.5]),
    ] {
        let a = cyl([0., 0.], radii[0], [0., 3.]);
        let b = cyl(offset, radii[1], [1., 4.]);
        for (a, b) in [(&a, &b), (&b, &a)] {
            let result = intersect_xy_offset_native_cylinder_sides(a, b, 1e-7).unwrap();
            assert_eq!(result.kind, CylinderIntersectionKind::TangentContact);
            assert_eq!(result.branches.len(), 1);
            let branch = &result.branches[0];
            assert_eq!(
                branch.exact_world_endpoints,
                [
                    [expected[0], expected[1], 1.],
                    [expected[0], expected[1], 3.],
                ]
            );
            assert_eq!(branch.transverse_sine_lower, 0.);
            let owners = if offset[0] == 0. || offset[1] == 0. {
                2
            } else {
                1
            };
            assert_eq!(branch.a_uses.len(), owners);
            assert_eq!(branch.b_uses.len(), owners);
            let (n, g) = verify(a, b, branch);
            count += n;
            gap = gap.max(g);
        }
    }
    assert!(gap < 1e-12);
    println!("XY OFFSET CYLINDER tangent: {count} original source stations, max gap {gap:e}");
}

#[test]
fn arbitrary_xy_no_curve_and_inexact_root_dispositions() {
    use witness_x::cylinder_boolean::intersect_xy_offset_native_cylinder_sides;
    use CylinderIntersectionKind::*;
    let a = cyl([0., 0.], 5., [0., 4.]);
    for (b, kind) in [
        (cyl([6., 8.], 2., [1., 5.]), Disjoint),
        (cyl([0.75, 1.], 2., [1., 5.]), NestedNoContact),
        (cyl([0., 0.], 5., [1., 5.]), CoincidentSurfaces),
        (cyl([3., 4.], 2., [4., 5.]), NoPositiveHeightOverlap),
    ] {
        let r = intersect_xy_offset_native_cylinder_sides(&a, &b, 1e-7).unwrap();
        assert_eq!(r.kind, kind);
        assert!(r.branches.is_empty());
    }
    let a = cyl([0., 0.], 2., [0., 4.]);
    let b = cyl([1., 1.], 2., [1., 5.]);
    assert_eq!(
        intersect_xy_offset_native_cylinder_sides(&a, &b, 1e-7),
        Err(CylinderIntersectionError::InexactAnalyticRoot)
    );
    assert_eq!(
        intersect_parallel_native_cylinder_sides(&a, &b, 1e-7),
        Err(CylinderIntersectionError::UnsupportedAxisOffset)
    );
}

#[test]
fn arbitrary_xy_exact_world_roots_with_nonbinary_projection_fraction() {
    use witness_x::cylinder_boolean::intersect_xy_offset_native_cylinder_sides;
    // Projection along the diagonal center vector is 16/25, but both
    // world-coordinate roots are exact. Avoid requiring that quotient
    // to be binary representable as an intermediate.
    // The same proportional pair at scale 100 mm has one source
    // refused by the original-input sewing certificate at this tolerance;
    // preserve that strict admission instead of relaxing the guard.
    use witness_x::{
        cylinder_boolean::CylinderBooleanError, intersection::PcurveError, sewing::NativeSewError,
    };
    let large = build_native_cylinder(
        NativeCylinderSpec {
            center_mm: [75., 100.],
            radius_mm: 75.,
            z_mm: [1., 5.],
        },
        1e-7,
    );
    assert!(matches!(
        large,
        Err(CylinderBooleanError::Sewing(NativeSewError::Seam {
            source: PcurveError::Tolerance { lift_gap_bound_mm, target_mm, .. },
            ..
        })) if lift_gap_bound_mm > 1e-7 && target_mm == 1e-7
    ));
    let a = cyl([0., 0.], 25., [0., 4.]);
    let b = cyl([18.75, 25.], 18.75, [1., 5.]);
    let mut count = 0;
    let mut gap = 0.0_f64;
    for (a, b) in [(&a, &b), (&b, &a)] {
        let r = intersect_xy_offset_native_cylinder_sides(a, b, 1e-7).unwrap();
        assert_eq!(r.kind, CylinderIntersectionKind::TwoTransverseBranches);
        assert_eq!(r.branches.len(), 2);
        for (branch, xy) in r.branches.iter().zip([[0., 25.], [24., 7.]]) {
            assert_eq!(
                branch.exact_world_endpoints,
                [[xy[0], xy[1], 1.], [xy[0], xy[1], 4.]]
            );
            assert!(branch.transverse_sine_lower > 0.999999);
            let (n, g) = verify(a, b, branch);
            assert!(g < 1e-12);
            count += n;
            gap = gap.max(g);
        }
    }
    println!("XY OFFSET CYLINDER unequal radii: {count} original source stations, max gap {gap:e}");
}
