use witness_x::cylinder_boolean::{
    build_native_cylinder, intersect_orthogonal_unequal_radius_native_cylinder_sides,
    place_native_cylinder_world_x, EmbeddedNativeCylinder, NativeCylinderSpec,
    UnequalOrthogonalCylinderError,
};
use witness_x::nurbs::Surface;

fn cyl(center: [f64; 2], radius_mm: f64, z_mm: [f64; 2]) -> EmbeddedNativeCylinder {
    build_native_cylinder(
        NativeCylinderSpec {
            center_mm: center,
            radius_mm,
            z_mm,
        },
        1e-7,
    )
    .unwrap()
}
fn gap(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.into_iter()
        .zip(b)
        .fold(0.0_f64, |m, (a, b)| m.hypot(a - b))
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| a[i] - b[i])
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn unit(a: [f64; 3]) -> [f64; 3] {
    let n = gap(a, [0.; 3]);
    a.map(|x| x / n)
}
fn normal(s: &Surface, p: [f64; 2]) -> [f64; 3] {
    let j = s.jet_ordered(p[0], p[1], 1).unwrap();
    unit(cross(j[1][0], j[0][1]))
}

#[test]
fn orthogonal_unequal_original_supports_return_two_bounded_nonplanar_closed_profiles() {
    let tol = 1e-7;
    let mut count = 0;
    let mut segments = 0;
    let mut max_pair = 0.0_f64;
    let mut max_pair_bound = 0.0_f64;
    let mut min_sampled_separation = f64::INFINITY;
    let mut max_z = 0.0_f64;
    let mut max_x = 0.0_f64;
    let mut max_true = 0.0_f64;
    let mut max_join = 0.0_f64;
    let mut max_radial = 0.0_f64;
    let mut max_normal = 0.0_f64;
    for (r, big, zheight, xheight) in [
        (1., 2., [-3., 3.], [-2., 3.]),
        (1.5, 2.5, [-4., 3.], [-3., 2.5]),
        (1.75, 2., [-3., 3.], [-3., 3.5]),
    ] {
        let z = cyl([0., 0.], r, zheight);
        let x = place_native_cylinder_world_x(&cyl([0., 0.], big, xheight), tol).unwrap();
        let originals = (z.clone(), x.clone());
        let result =
            intersect_orthogonal_unequal_radius_native_cylinder_sides(&z, &x, tol).unwrap();
        assert_eq!(result.branches.len(), 2);
        let exact_sine = (1. - (r / big).powi(2)).sqrt();
        assert!(result.transverse_sine_lower > 0.);
        assert!(result.transverse_sine_lower <= exact_sine);
        let minz = (big * big - r * r).sqrt();
        assert!(result.branch_separation_lower_mm > 0.);
        assert!(result.branch_separation_lower_mm <= 2. * minz);
        assert!((result.branch_separation_lower_mm - 2. * minz).abs() < 1e-6);
        for (bi, branch) in result.branches.iter().enumerate() {
            assert_eq!(branch.z_sign, [-1, 1][bi]);
            assert!(branch.segments.len() > 4);
            assert!(branch.max_join_gap_mm <= tol);
            max_join = max_join.max(branch.max_join_gap_mm);
            segments += branch.segments.len();
            let sign = f64::from(branch.z_sign);
            let mut prior = None;
            let mut first = None;
            let mut cardinal = Vec::new();
            let mut quarter_end = [0.; 4];
            let mut expected_quarter = 0;
            for seg in &branch.segments {
                let q = seg.quarter;
                let [lo, hi] = seg.source_parameter;
                assert!(q < 4 && lo >= 0. && hi <= 1. && hi > lo);
                assert_eq!(q, expected_quarter);
                assert_eq!(lo, quarter_end[q]);
                quarter_end[q] = hi;
                if hi == 1. {
                    expected_quarter += 1;
                }
                assert_eq!(seg.z_face_id, q as u64 + 1);
                let expected_x = match (branch.z_sign, q < 2) {
                    (-1, true) => 1,
                    (-1, false) => 4,
                    (1, true) => 2,
                    (1, false) => 3,
                    _ => unreachable!(),
                };
                assert_eq!(seg.x_face_id, expected_x);
                assert_eq!(seg.z_pcurve.axis().domain(), [lo, hi]);
                assert_eq!(seg.x_pcurve.axis().domain(), [lo, hi]);
                assert!(seg.z_pcurve.poles().windows(2).all(|w| w[0][0] < w[1][0]));
                assert!(seg.z_profile_bound_mm <= tol && seg.x_profile_bound_mm <= tol);
                assert!(seg.paired_evidence.lift_gap_bound_mm <= seg.x_profile_bound_mm);
                max_pair_bound = max_pair_bound.max(seg.paired_evidence.lift_gap_bound_mm);
                max_true = max_true
                    .max(seg.z_profile_bound_mm)
                    .max(seg.x_profile_bound_mm);
                let sa = z
                    .shell()
                    .faces()
                    .iter()
                    .find(|f| f.id == seg.z_face_id)
                    .unwrap()
                    .region
                    .surface();
                let sb = x
                    .shell()
                    .faces()
                    .iter()
                    .find(|f| f.id == seg.x_face_id)
                    .unwrap()
                    .region
                    .surface();
                let eval = |t: f64| {
                    let u = seg.z_pcurve.jet(t).unwrap()[0];
                    let v = seg.x_pcurve.jet(t).unwrap()[0];
                    let qa = sa.jet_ordered(u[0], u[1], 0).unwrap()[0][0];
                    let qb = sb.jet_ordered(v[0], v[1], 0).unwrap()[0][0];
                    (qa, qb, u, v)
                };
                let (starta, startb, _, _) = eval(lo);
                let (enda, endb, _, _) = eval(hi);
                for p in [starta, startb, enda, endb] {
                    min_sampled_separation = min_sampled_separation.min(2. * p[2].abs());
                    assert!(2. * p[2].abs() >= result.branch_separation_lower_mm);
                }
                if lo == 0. {
                    cardinal.push(starta);
                }
                if let Some((pa, pb)) = prior {
                    let join = gap(starta, pa).max(gap(startb, pb));
                    assert!(join <= branch.max_join_gap_mm);
                    max_join = max_join.max(join);
                } else {
                    first = Some((starta, startb));
                }
                prior = Some((enda, endb));
                for i in 0..11 {
                    let t = lo + (hi - lo) * (i as f64 + 0.31) / 11.;
                    let (qa, qb, u, v) = eval(t);
                    assert!(u.into_iter().chain(v).all(|x| (0.0..=1.0).contains(&x)));
                    let exact = [qa[0], qa[1], sign * (big * big - qa[1] * qa[1]).sqrt()];
                    let pa = gap(qa, exact);
                    let pb = gap(qb, exact);
                    let pair = gap(qa, qb);
                    assert!(pa <= seg.z_profile_bound_mm);
                    assert!(pb <= seg.x_profile_bound_mm);
                    assert!(pair <= seg.paired_evidence.lift_gap_bound_mm);
                    assert_eq!(qa[2].is_sign_positive(), sign > 0.);
                    assert_eq!(qb[2].is_sign_positive(), sign > 0.);
                    for p in [qa, qb] {
                        min_sampled_separation = min_sampled_separation.min(2. * p[2].abs());
                        assert!(2. * p[2].abs() >= result.branch_separation_lower_mm);
                    }
                    max_pair = max_pair.max(pair);
                    max_z = max_z.max(pa);
                    max_x = max_x.max(pb);
                    max_radial = max_radial
                        .max((qa[0].hypot(qa[1]) - r).abs())
                        .max((qb[1].hypot(qb[2]) - big).abs());
                    let sine = gap(cross(normal(sa, u), normal(sb, v)), [0.; 3]);
                    let exact = (1.0_f64 - (exact[1] * exact[1] / (r * big)).powi(2)).sqrt();
                    assert!(sine >= result.transverse_sine_lower - tol);
                    max_normal = max_normal.max((sine - exact).abs());
                    count += 3;
                }
            }
            assert_eq!(quarter_end, [1.; 4]);
            assert_eq!(cardinal.len(), 4);
            let (fa, fb) = first.unwrap();
            let (la, lb) = prior.unwrap();
            assert!(gap(fa, la).max(gap(fb, lb)) <= branch.max_join_gap_mm);
            // Four original cardinal positions are noncoplanar: the
            // unequal-radius curves are not two rational planar ellipses.
            let triple = dot(
                cross(sub(cardinal[1], cardinal[0]), sub(cardinal[2], cardinal[0])),
                sub(cardinal[3], cardinal[0]),
            )
            .abs();
            assert!(triple > 0.1);
        }
        assert_eq!((z, x), originals);
    }
    assert!(
        max_radial < 1e-12 && max_pair <= tol && max_z <= tol && max_x <= tol && max_normal <= tol
    );
    println!("UNEQUAL ORTHOGONAL {segments} native paired segments, {count} independent evaluations, pair {max_pair:e}, z truth {max_z:e}, x truth {max_x:e}, entire truth bound {max_true:e}, closure {max_join:e}, original radial {max_radial:e}, normal sine {max_normal:e}, whole-pair bound {max_pair_bound:e}, measured branch separation lower {min_sampled_separation:e}");
}

#[test]
fn orthogonal_unequal_intersection_scope_and_near_tangent_fail_closed() {
    use UnequalOrthogonalCylinderError as E;
    let z = cyl([0., 0.], 1., [-3., 3.]);
    let z_copy = z.clone();
    for (other, expected) in [
        (cyl([0., 0.], 1., [-2., 2.]), E::RadiusOrder),
        (cyl([0., 0.], 0.75, [-2., 2.]), E::RadiusOrder),
        (cyl([0., 0.25], 2., [-2., 2.]), E::UnsupportedCenter),
        (cyl([0., 0.], 2., [-1., 2.]), E::AxialExtentClipsCurve),
    ] {
        let x = place_native_cylinder_world_x(&other, 1e-7).unwrap();
        assert_eq!(
            intersect_orthogonal_unequal_radius_native_cylinder_sides(&z, &x, 1e-7),
            Err(expected)
        );
    }
    let near = place_native_cylinder_world_x(&cyl([0., 0.], 1. + 2f64.powi(-50), [-2., 2.]), 1e-7)
        .unwrap();
    assert!(matches!(
        intersect_orthogonal_unequal_radius_native_cylinder_sides(&z, &near, 1e-7),
        Err(E::InsufficientSeparation { .. })
    ));
    let x = place_native_cylinder_world_x(&cyl([0., 0.], 2., [-2., 2.]), 1e-7).unwrap();
    let clipped = cyl([0., 0.], 1., [-2., 3.]);
    assert_eq!(
        intersect_orthogonal_unequal_radius_native_cylinder_sides(&clipped, &x, 1e-7),
        Err(E::AxialExtentClipsCurve)
    );
    assert!(intersect_orthogonal_unequal_radius_native_cylinder_sides(&z, &x, f64::NAN).is_err());
    assert!(matches!(
        intersect_orthogonal_unequal_radius_native_cylinder_sides(&z, &x, 1e-12),
        Err(E::AdaptiveLimit { .. })
    ));
    assert_eq!(z, z_copy);
}
