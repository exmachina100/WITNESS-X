use std::{fs, io::Write, path::Path};
use witness_x::{
    graph_lens::{
        extrude_native_orthogonal_polygon_region, extrude_native_planar_region,
        NativePlanarExtrusionError, NativePlanarExtrusionSpec,
    },
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, TrimLocation, UvCurve},
    Point,
};

const U: [[f64; 2]; 8] = [
    [-4., -4.],
    [4., -4.],
    [4., 4.],
    [2., 4.],
    [2., -2.],
    [-2., -2.],
    [-2., 4.],
    [-4., 4.],
];

fn spec(axes: [usize; 3], signs: [i8; 2], length: f64) -> NativePlanarExtrusionSpec {
    NativePlanarExtrusionSpec {
        axes,
        uv_signs: signs,
        signed_distance_mm: length,
        interior_witness_uv: [0., -3.],
        position_tolerance_mm: 1e-6,
        jet_tolerance_mm_per_native_parameter: 1e-8,
        volume_relative_tolerance: 1e-3,
        max_area_subdivision_depth: 16,
    }
}

fn build(s: NativePlanarExtrusionSpec, points: &[[f64; 2]]) -> FreeTrimRegion {
    let mut poles = vec![];
    for v in [0., 12.] {
        for u in [0., 12.] {
            let mut p = [2., -3., 5.];
            p[s.axes[0]] += f64::from(s.uv_signs[0]) * u;
            p[s.axes[1]] += f64::from(s.uv_signs[1]) * v;
            poles.push(p);
        }
    }
    let a = Axis::new(1, vec![-6., -6., 6., 6.]).unwrap();
    let plane = Surface::new(a.clone(), a, poles, vec![1.; 4]).unwrap();
    let ring = (0..points.len())
        .map(|i| {
            let lo = 4. * i as f64 - 7.;
            let hi = lo + 0.5 * ((i % 3) + 1) as f64;
            UvCurve::new(
                Axis::new(1, vec![lo, lo, hi, hi]).unwrap(),
                vec![points[i], points[(i + 1) % points.len()]],
                vec![1.; 2],
            )
            .unwrap()
        })
        .collect();
    FreeTrimRegion::new(plane, ring, vec![]).unwrap()
}

fn world(src: &FreeTrimRegion, s: NativePlanarExtrusionSpec, uv: [f64; 2], f: f64) -> Point {
    // The fixture's original affine physical chart is exact on stored
    // dyadic coordinates. Do not feed a rounded sampled evaluation into
    // the exact-input classifier, especially for true boundary witnesses.
    let mut p = src.surface().poles()[0];
    let domains = [
        src.surface().axes().0.domain(),
        src.surface().axes().1.domain(),
    ];
    for k in 0..2 {
        p[s.axes[k]] += f64::from(s.uv_signs[k]) * (uv[k] - domains[k][0]);
    }
    p[s.axes[2]] += s.signed_distance_mm * f;
    p
}

fn xyz(p: Point) -> String {
    format!("{:.17e},{:.17e},{:.17e}", p[0], p[1], p[2])
}

#[test]
fn original_nonstar_u_region_is_an_actual_closed_prism() {
    let dump = std::env::var("WX_CONCAVE_PRISM_DUMP").ok().map(|p| {
        let p = Path::new(&p);
        fs::create_dir_all(p).unwrap();
        let mut profile = fs::File::create(p.join("profile.csv")).unwrap();
        let mut cases = fs::File::create(p.join("cases.csv")).unwrap();
        let mut points = fs::File::create(p.join("points.csv")).unwrap();
        let mut memberships = fs::File::create(p.join("membership.csv")).unwrap();
        writeln!(profile, "id,arc,u,v,lo,hi,x,y,z").unwrap();
        writeln!(
            cases,
            "id,dx,dy,dz,faces,edges,vertices,area_lo,area_hi,volume_lo,volume_hi"
        )
        .unwrap();
        writeln!(points, "id,kind,owner,x,y,z").unwrap();
        writeln!(memberships, "id,expected,x,y,z").unwrap();
        (profile, cases, points, memberships)
    });
    let mut dump = dump;
    for (id, s) in [
        ("positive", spec([0, 1, 2], [1, 1], 5.)),
        ("signed-permutation", spec([2, 0, 1], [-1, 1], -3.5)),
    ] {
        let src = build(s, &U);
        let immutable = src.clone();
        assert!(matches!(
            extrude_native_planar_region(&src, s),
            Err(NativePlanarExtrusionError::UnprovedStarRegularity { .. })
        ));
        let q = extrude_native_orthogonal_polygon_region(&src, s).unwrap();
        assert_eq!(src, immutable);
        assert_eq!(q.source(), &src);
        assert_eq!(q.shell().faces()[0].region, src);
        assert_eq!(
            (
                q.shell().faces().len(),
                q.shell().edges().len(),
                q.shell().vertex_count()
            ),
            (10, 24, 16)
        );
        assert_eq!(
            (q.shell().euler_characteristic(), q.shell().genus()),
            (2, 0)
        );
        let a = q.profile_area_bounds_mm2();
        let v = q.volume_bounds_mm3();
        let volume = 40. * s.signed_distance_mm.abs();
        assert!(a[0] <= 40. && 40. <= a[1] && v[0] <= volume && volume <= v[1]);
        assert!((v[1] - v[0]) / v[0] <= s.volume_relative_tolerance);
        assert!(q.enclosure_verified());
        let evidence = q.evidence();
        assert!(evidence.max_paired_lift_bound_mm <= s.position_tolerance_mm);
        assert!(
            evidence.max_original_first_jet_gap_mm_per_native_parameter
                <= s.jet_tolerance_mm_per_native_parameter
        );
        assert!(evidence.max_source_extrusion_gap_mm <= s.position_tolerance_mm);

        for (uv, f, expected) in [
            ([0., -3.], 0.5, TrimLocation::Inside),
            ([3., 1.], 0.5, TrimLocation::Inside),
            ([-3., 1.], 0.5, TrimLocation::Inside),
            ([0., 1.], 0.5, TrimLocation::Outside),
            ([0., -3.], 0., TrimLocation::Boundary),
            ([0., -3.], 1., TrimLocation::Boundary),
            ([2., 1.], 0.5, TrimLocation::Boundary),
            ([0., -3.], -0.125, TrimLocation::Outside),
        ] {
            let p = world(&src, s, uv, f);
            assert_eq!(q.classify_point(p).unwrap(), expected);
            if let Some((_, _, _, members)) = &mut dump {
                let l = match expected {
                    TrimLocation::Inside => "inside",
                    TrimLocation::Outside => "outside",
                    TrimLocation::Boundary => "boundary",
                };
                writeln!(members, "{id},{l},{}", xyz(p)).unwrap();
            }
        }
        if let Some((profile, cases, points, _)) = &mut dump {
            let mut d = [0.; 3];
            d[s.axes[2]] = s.signed_distance_mm;
            writeln!(
                cases,
                "{id},{},{},{},{},{},{},{},{}",
                xyz(d),
                10,
                24,
                16,
                a[0],
                a[1],
                v[0],
                v[1]
            )
            .unwrap();
            for (i, c) in src.loops()[0].iter().enumerate() {
                let [lo, hi] = c.axis().domain();
                let uv = c.poles()[0];
                writeln!(
                    profile,
                    "{id},{i},{},{},{lo},{hi},{}",
                    uv[0],
                    uv[1],
                    xyz(world(&src, s, uv, 0.))
                )
                .unwrap();
            }
            for face in q.shell().faces() {
                let prof = &face.region;
                let surf = prof.surface();
                let (u, v) = surf.axes();
                let [u0, u1] = u.domain();
                let [v0, v1] = v.domain();
                let mut stations = 0;
                for j in 0..13 {
                    for i in 0..13 {
                        let u = u0 + (u1 - u0) * (f64::from(i) + 0.37) / 13.;
                        let v = v0 + (v1 - v0) * (f64::from(j) + 0.61) / 13.;
                        if prof.classify([u, v]).unwrap() != TrimLocation::Inside {
                            continue;
                        }
                        writeln!(
                            points,
                            "{id},surface,{},{}",
                            face.id,
                            xyz(surf.jet_ordered(u, v, 0).unwrap()[0][0])
                        )
                        .unwrap();
                        stations += 1;
                    }
                }
                assert!(stations > 0);
            }
            for edge in q.shell().edges() {
                for side in edge.uses {
                    let face = q
                        .shell()
                        .faces()
                        .iter()
                        .find(|f| f.id == side.face_id)
                        .unwrap();
                    let arc = &face.region.loops()[0][side.arc_index];
                    let [lo, hi] = arc.axis().domain();
                    for i in 0..=16 {
                        let t = lo + (hi - lo) * f64::from(i) / 16.;
                        let uv = arc.jet(t).unwrap()[0];
                        let p = face.region.surface().jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                        writeln!(points, "{id},edge,{},{}", edge.id, xyz(p)).unwrap();
                    }
                }
            }
        }
        for m in q.side_sources() {
            let original = &src.loops()[0][m.original_arc];
            let side = q.shell().faces()[(m.face_id - 1) as usize].region.surface();
            assert_eq!(side.axes().0, original.axis());
            assert_eq!(&side.weights()[..2], original.weights());
            assert_eq!(&side.weights()[2..], original.weights());
            assert_eq!(m.original_ring, 0);
            assert_eq!(m.original_native_parameter, original.axis().domain());
            assert!(m.jacobian_lower_mm2_per_native_uv > 0.);
        }
    }
}

#[test]
fn new_profile_remains_fail_closed() {
    let s = spec([0, 1, 2], [1, 1], 5.);
    let src = build(s, &U);
    let mut zero = s;
    zero.signed_distance_mm = 0.;
    assert!(matches!(
        extrude_native_orthogonal_polygon_region(&src, zero),
        Err(NativePlanarExtrusionError::InvalidInput)
    ));
    let mut outside = s;
    outside.interior_witness_uv = [0., 1.];
    assert!(matches!(
        extrude_native_orthogonal_polygon_region(&src, outside),
        Err(NativePlanarExtrusionError::InvalidInteriorWitness)
    ));
    let cw: Vec<_> = U.into_iter().rev().collect();
    assert!(extrude_native_orthogonal_polygon_region(&build(s, &cw), s).is_err());
    // A valid non-orthogonal triangle is deliberately outside this new profile.
    let triangle = build(s, &[[-4., -4.], [4., -4.], [0., 4.]]);
    let mut t = s;
    t.interior_witness_uv = [0., 0.];
    assert!(extrude_native_planar_region(&triangle, t).is_ok());
    assert!(extrude_native_orthogonal_polygon_region(&triangle, t).is_err());
}
