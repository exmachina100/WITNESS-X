use witness_x::{
    differential::{compare_ordered, NormalAlignment},
    graph_lens::{
        blend_native_spherical_corner, NativeCornerBlendError, NativeCornerBlendSpec,
        NativeCornerFace,
    },
    nurbs::{Axis, Surface},
    trim::TrimLocation,
    Point,
};
fn axes(i: usize) -> [usize; 2] {
    match i {
        0 => [1, 2],
        1 => [0, 2],
        _ => [0, 1],
    }
}
fn face(i: usize, origin: Point, world: [usize; 3], signs: [i8; 3], l: [f64; 3]) -> Surface {
    let [a, b] = axes(i);
    let mut p = vec![];
    for v in [0., l[b]] {
        for u in [0., l[a]] {
            let mut q = origin;
            q[world[a]] += u * f64::from(signs[a]);
            q[world[b]] += v * f64::from(signs[b]);
            p.push(q);
        }
    }
    Surface::new(
        Axis::new(1, vec![0., 0., l[a], l[a]]).unwrap(),
        Axis::new(1, vec![0., 0., l[b], l[b]]).unwrap(),
        p,
        vec![1.; 4],
    )
    .unwrap()
}
fn spec(axes: [usize; 3], signs: [i8; 3], r: f64) -> NativeCornerBlendSpec {
    NativeCornerBlendSpec {
        axes,
        signs,
        radius_mm: r,
        position_tolerance_mm: 1e-4,
        normal_tolerance_deg: 1e-7,
        shape_diagnostic_tolerance_per_mm: 1e-7,
    }
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn norm(a: Point) -> f64 {
    a.into_iter().fold(0.0_f64, f64::hypot)
}
#[test]
fn exact_native_sphere_octant_joins_three_cylinders_and_original_planes() {
    let r = 482205. / 65536.;
    for (origin, world, signs, r) in [
        ([2., -1., 3.], [0, 1, 2], [1, 1, 1], r),
        ([-2., 4., 1.], [2, 0, 1], [-1, 1, -1], r / 2.),
    ] {
        let l = [16., 20., 24.];
        let originals = std::array::from_fn::<_, 3, _>(|i| face(i, origin, world, signs, l));
        let result = blend_native_spherical_corner(
            [&originals[0], &originals[1], &originals[2]],
            spec(world, signs, r),
        )
        .unwrap();
        assert!(result.certificate.exact_g1_all_nine_seams);
        assert_eq!(result.certificate.exact_sphere_gauge_coefficients, 15);
        assert_eq!(result.seams.len(), 10);
        assert!(result.face(NativeCornerFace::Original(3)).is_none());
        assert_eq!(result.evidence.edge_stations, 351);
        assert!(result.evidence.max_edge_radius_gap_mm < 1e-10);
        assert!(
            result.evidence.minimum_edge_jacobian_area_mm2_per_native_uv
                >= result
                    .certificate
                    .edge_jacobian_area_lower_mm2_per_native_uv
        );
        assert_eq!(result.cap.surface().axes().0.degree(), 4);
        assert_eq!(result.cap.surface().axes().1.degree(), 2);
        for (i, original) in originals.iter().enumerate() {
            assert_eq!(result.retained[i].surface(), original);
            assert_eq!(
                result.retained[i].classify([r / 2., r / 2.]).unwrap(),
                TrimLocation::Outside
            );
            let [a, b] = axes(i);
            assert_eq!(
                result.retained[i]
                    .classify([(r + l[a]) / 2., (r + l[b]) / 2.])
                    .unwrap(),
                TrimLocation::Inside
            );
        }
        assert_eq!(
            result.cap.classify([3., 4.5]).unwrap(),
            TrimLocation::Inside
        );
        assert_eq!(
            result.cap.classify([13.5, 13.5]).unwrap(),
            TrimLocation::Outside
        );
        let mut gap = 0.0_f64;
        let mut angle = 0.0_f64;
        let mut shape_error = 0.0_f64;
        for seam in &result.seams {
            for (i, c) in [&seam.paired.a, &seam.paired.b].into_iter().enumerate() {
                let ring = &result.face(seam.faces[i]).unwrap().loops()[0][seam.ring_arcs[i]];
                let mut p = ring.poles().to_vec();
                let mut w = ring.weights().to_vec();
                if !seam.ring_forward[i] {
                    p.reverse();
                    w.reverse();
                }
                if seam.ring_spans[i] == [0., 1.] {
                    assert_eq!(c.poles(), p.as_slice());
                    assert_eq!(c.weights(), w.as_slice());
                } else {
                    assert_eq!(ring.axis().degree(), 1);
                    let [lo, hi] = ring.axis().domain();
                    for (j, f) in seam.ring_spans[i].into_iter().enumerate() {
                        let endpoint = ring.jet(lo + (hi - lo) * f).unwrap()[0];
                        assert_eq!(c.poles()[j], endpoint);
                    }
                }
            }
            for j in 0..29 {
                let f = (j as f64 + 0.683) / 29.;
                let jets = std::array::from_fn::<_, 2, _>(|i| {
                    let c = [&seam.paired.a, &seam.paired.b][i];
                    let [lo, hi] = c.axis().domain();
                    let uv = c.jet(lo + (hi - lo) * f).unwrap()[0];
                    result
                        .face(seam.faces[i])
                        .unwrap()
                        .surface()
                        .jet_ordered(uv[0], uv[1], 2)
                        .unwrap()
                });
                let n = cross(jets[0][1][0], jets[0][0][1]);
                let m = cross(jets[1][1][0], jets[1][0][1]);
                let same = n.iter().zip(m).map(|(x, y)| x * y).sum::<f64>() > 0.;
                let q = compare_ordered(
                    &jets[0],
                    &jets[1],
                    if same {
                        NormalAlignment::Same
                    } else {
                        NormalAlignment::Opposite
                    },
                    2,
                )
                .unwrap();
                gap = gap.max(q.position_gap_mm);
                angle = angle.max(q.normal_angle_deg.unwrap());
                shape_error = shape_error.max((q.shape_operator_gap.unwrap() - 1. / r).abs());
            }
        }
        let mut cap_error = 0.0_f64;
        let mut n = 0;
        for i in 0..19 {
            let u = (i as f64 + 0.21) / 19.;
            for j in 0..17 {
                let v = (j as f64 + 0.57) / 17.;
                if u * u + v * v >= 1. {
                    continue;
                }
                let q = result
                    .cap
                    .surface()
                    .jet_ordered(u * 15., v * 15., 1)
                    .unwrap();
                let local = std::array::from_fn(|k| {
                    (q[0][0][world[k]] - origin[world[k]]) * f64::from(signs[k])
                });
                cap_error = cap_error.max((norm(local.map(|x| x - r)) - r).abs());
                assert!(
                    norm(cross(q[1][0], q[0][1]))
                        >= result.certificate.cap_jacobian_area_lower_mm2_per_native_uv
                );
                n += 1;
            }
        }
        assert!(gap < 1e-10 && angle < 1e-8 && shape_error < 1e-8 && cap_error < 1e-10);
        assert!(result.seams.iter().all(|s| s.max_shape_gap_per_mm > 0.1));
        eprintln!("native exact sphere r={r}: {n} independent cap positions max gap {cap_error:.6e} mm, 290 original/cylinder-cap seam comparisons gap {gap:.6e} mm, normal {angle:.6e} deg, nonzero shape-gap error {shape_error:.6e}/mm, max full paired lift {:.6e} mm",result.evidence.max_paired_lift_bound_mm);
        eprintln!("internal regularity: cap {} full-square stations radius gap {:.6e}, Jacobian min {:.6e}; 3 cylinders {} stations radius gap {:.6e}, Jacobian min {:.6e}; conservative full-support lower bounds {:.6e}/{:.6e}",
            result.evidence.cap_stations,result.evidence.max_cap_radius_gap_mm,result.evidence.minimum_cap_jacobian_area_mm2_per_native_uv,
            result.evidence.edge_stations,result.evidence.max_edge_radius_gap_mm,result.evidence.minimum_edge_jacobian_area_mm2_per_native_uv,
            result.certificate.cap_jacobian_area_lower_mm2_per_native_uv,result.certificate.edge_jacobian_area_lower_mm2_per_native_uv);
        assert_eq!(
            result
                .seams
                .iter()
                .filter(|s| s.faces[1] == NativeCornerFace::Cap)
                .count(),
            4
        );
    }
}
#[test]
fn rejects_nonrepresentable_radius_overlap_noncoincident_and_bad_source() {
    let w = [0, 1, 2];
    let signs = [1, 1, 1];
    let l = [16., 20., 24.];
    let origin = [0.; 3];
    let originals = std::array::from_fn::<_, 3, _>(|i| face(i, origin, w, signs, l));
    let sources = [&originals[0], &originals[1], &originals[2]];
    // Exact admitted geometry still refuses a caller target that the
    // generic degree/weight floating guard cannot certify.
    let mut tight = spec(w, signs, 482205. / 65536.);
    tight.position_tolerance_mm = 1e-6;
    assert!(matches!(
        blend_native_spherical_corner(sources, tight),
        Err(NativeCornerBlendError::PairedTrim(
            witness_x::intersection::PcurveError::Tolerance { .. }
        ))
    ));

    assert!(matches!(
        blend_native_spherical_corner(sources, spec(w, signs, 1.)),
        Err(NativeCornerBlendError::InexactArithmetic)
    ));
    assert!(matches!(
        blend_native_spherical_corner(sources, spec(w, signs, 16.)),
        Err(NativeCornerBlendError::RadiusOverlap { .. })
    ));
    assert!(matches!(
        blend_native_spherical_corner(sources, spec(w, signs, 0.)),
        Err(NativeCornerBlendError::InvalidInput)
    ));
    let shifted = face(1, [0.5, 0., 0.], w, signs, l);
    assert!(matches!(
        blend_native_spherical_corner(
            [sources[0], &shifted, sources[2]],
            spec(w, signs, 482205. / 65536.)
        ),
        Err(NativeCornerBlendError::NoncoincidentCorner)
    ));
    let disjoint = face(1, origin, w, signs, [17., 20., 24.]);
    assert!(matches!(
        blend_native_spherical_corner(
            [sources[0], &disjoint, sources[2]],
            spec(w, signs, 482205. / 65536.)
        ),
        Err(NativeCornerBlendError::IncompatibleExtents { .. })
    ));
}
