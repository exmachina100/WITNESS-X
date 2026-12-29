use witness_x::{
    graph_lens::{
        extrude_native_planar_region, NativePlanarExtrusionError, NativePlanarExtrusionSpec,
    },
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, TrimLocation, UvCurve},
};
fn axis(d: usize, lo: f64, hi: f64) -> Axis {
    Axis::new(d, [vec![lo; d + 1], vec![hi; d + 1]].concat()).unwrap()
}
fn spec(axes: [usize; 3], signs: [i8; 2], length: f64) -> NativePlanarExtrusionSpec {
    NativePlanarExtrusionSpec {
        axes,
        uv_signs: signs,
        signed_distance_mm: length,
        interior_witness_uv: [0., 0.],
        position_tolerance_mm: 1e-6,
        jet_tolerance_mm_per_native_parameter: 1e-8,
        volume_relative_tolerance: 1e-3,
        max_area_subdivision_depth: 16,
    }
}
fn plane(s: NativePlanarExtrusionSpec) -> Surface {
    let mut poles = vec![];
    for v in [0., 12.] {
        for u in [0., 12.] {
            let mut p = [2., -3., 5.];
            p[s.axes[0]] += u * f64::from(s.uv_signs[0]);
            p[s.axes[1]] += v * f64::from(s.uv_signs[1]);
            poles.push(p);
        }
    }
    Surface::new(axis(1, -6., 6.), axis(1, -6., 6.), poles, vec![1.; 4]).unwrap()
}
fn arc(p: Vec<[f64; 2]>, w: Vec<f64>, k: usize) -> UvCurve {
    UvCurve::new(axis(p.len() - 1, 2. * k as f64, 2. * k as f64 + 1.5), p, w).unwrap()
}
fn ellipse(s: NativePlanarExtrusionSpec) -> FreeTrimRegion {
    let points = [
        [2., 0.],
        [2., 3.],
        [0., 3.],
        [-2., 3.],
        [-2., 0.],
        [-2., -3.],
        [0., -3.],
        [2., -3.],
        [2., 0.],
    ];
    let w = [0.5, 0.5, 1., 0.5, 0.5, 0.5, 1., 0.5, 0.5];
    let ring = (0..4)
        .map(|i| {
            arc(
                points[2 * i..=2 * i + 2].to_vec(),
                w[2 * i..=2 * i + 2].to_vec(),
                i,
            )
        })
        .collect();
    FreeTrimRegion::new(plane(s), ring, vec![]).unwrap()
}
fn rounded(s: NativePlanarExtrusionSpec) -> FreeTrimRegion {
    let ring = vec![
        arc(vec![[4., -2.], [4., 2.]], vec![1.; 2], 0),
        arc(vec![[4., 2.], [4., 3.], [3., 3.]], vec![0.5, 0.5, 1.], 1),
        arc(vec![[3., 3.], [-3., 3.]], vec![1.; 2], 2),
        arc(vec![[-3., 3.], [-4., 3.], [-4., 2.]], vec![0.5, 0.5, 1.], 3),
        arc(vec![[-4., 2.], [-4., -2.]], vec![1.; 2], 4),
        arc(
            vec![[-4., -2.], [-4., -3.], [-3., -3.]],
            vec![0.5, 0.5, 1.],
            5,
        ),
        arc(vec![[-3., -3.], [3., -3.]], vec![1.; 2], 6),
        arc(vec![[3., -3.], [4., -3.], [4., -2.]], vec![0.5, 0.5, 1.], 7),
    ];
    FreeTrimRegion::new(plane(s), ring, vec![]).unwrap()
}
#[test]
fn actual_closed_rational_region_extrusion_with_certified_volume_and_original_trims() {
    for (s, round) in [
        (spec([0, 1, 2], [1, 1], 5.), false),
        (spec([2, 0, 1], [-1, 1], -3.5), true),
    ] {
        let source = if round { rounded(s) } else { ellipse(s) };
        let clone = source.clone();
        let q = extrude_native_planar_region(&source, s).unwrap();
        assert_eq!(source, clone);
        assert_eq!(q.source(), &source);
        assert_eq!(q.shell().faces()[0].region, source);
        let n = source.loops()[0].len();
        assert_eq!(q.shell().faces().len(), n + 2);
        assert_eq!(q.shell().vertex_count(), 2 * n);
        assert_eq!(q.shell().edges().len(), 3 * n);
        assert_eq!(q.shell().genus(), 0);
        assert_eq!(q.shell().euler_characteristic(), 2);
        assert!(q.enclosure_verified());
        let area = if round {
            44. + std::f64::consts::PI
        } else {
            6. * std::f64::consts::PI
        };
        let volume = area * s.signed_distance_mm.abs();
        let ab = q.profile_area_bounds_mm2();
        let vb = q.volume_bounds_mm3();
        assert!(ab[0] <= area && area <= ab[1]);
        assert!(vb[0] <= volume && volume <= vb[1]);
        assert!((vb[1] - vb[0]) / vb[0] <= s.volume_relative_tolerance);
        let mut center = source.surface().jet_ordered(0., 0., 0).unwrap()[0][0];
        center[s.axes[2]] += s.signed_distance_mm / 2.;
        assert_eq!(q.classify_point(center).unwrap(), TrimLocation::Inside);
        center[s.axes[0]] += 10.;
        assert_eq!(q.classify_point(center).unwrap(), TrimLocation::Outside);
        assert_eq!(
            q.classify_point(source.surface().jet_ordered(0., 0., 0).unwrap()[0][0])
                .unwrap(),
            TrimLocation::Boundary
        );
        let e = q.evidence();
        assert!(
            e.max_source_extrusion_gap_mm < 1e-11
                && e.max_original_first_jet_gap_mm_per_native_parameter < 1e-10
                && e.max_seam_gap_mm < 1e-11
        );
        for face in q.side_sources() {
            let src = &source.loops()[0][face.original_arc];
            let side = q.shell().faces()[(face.face_id - 1) as usize]
                .region
                .surface();
            assert_eq!(side.axes().0, src.axis());
            let [lo, hi] = src.axis().domain();
            for j in 0..23 {
                let u = lo + (hi - lo) * (j as f64 + 0.371) / 23.;
                let a = source.boundary_jet(0, face.original_arc, u).unwrap();
                let b = side
                    .jet_ordered(u, s.signed_distance_mm.abs() * 0.431, 1)
                    .unwrap();
                let mut expected = a[0];
                expected[s.axes[2]] += s.signed_distance_mm * 0.431;
                assert!(expected
                    .iter()
                    .zip(b[0][0])
                    .all(|(x, y)| (x - y).abs() < 1e-10));
            }
        }
        eprintln!("actual rational extrusion rounded={round}: {}F/{}E/{}V, true volume {volume:.12}, certified {:?}, area {:?}, {} positive quadrature subintervals, {} original source stations, {} side stations, {} seam stations, max source {:.6e} mm, jet {:.6e}, seam {:.6e} mm, full lift {:.6e}",q.shell().faces().len(),q.shell().edges().len(),q.shell().vertex_count(),vb,ab,e.area_subintervals,e.source_boundary_stations,e.side_stations,e.seam_stations,e.max_source_extrusion_gap_mm,e.max_original_first_jet_gap_mm_per_native_parameter,e.max_seam_gap_mm,e.max_paired_lift_bound_mm);
    }
}
#[test]
fn nonstar_witness_zero_length_and_uncertified_volume_fail_closed() {
    let s = spec([0, 1, 2], [1, 1], 5.);
    let source = ellipse(s);
    let mut bad = s;
    bad.signed_distance_mm = 0.;
    assert!(matches!(
        extrude_native_planar_region(&source, bad),
        Err(NativePlanarExtrusionError::InvalidInput)
    ));
    bad = s;
    bad.interior_witness_uv = [5., 0.];
    assert!(matches!(
        extrude_native_planar_region(&source, bad),
        Err(NativePlanarExtrusionError::InvalidInteriorWitness)
    ));
    bad = s;
    bad.max_area_subdivision_depth = 2;
    bad.volume_relative_tolerance = 1e-10;
    assert!(matches!(
        extrude_native_planar_region(&source, bad),
        Err(NativePlanarExtrusionError::AreaResolution { .. })
    ));
    // Same original geometry reoriented clockwise. FreeTrimRegion still
    // validates the simple ring, but G20 will not invent source reversal.
    let ring = source.loops()[0]
        .iter()
        .rev()
        .map(|a| a.reversed_bezier().unwrap())
        .collect();
    let cw = FreeTrimRegion::new(source.surface().clone(), ring, vec![]).unwrap();
    assert!(matches!(
        extrude_native_planar_region(&cw, s),
        Err(NativePlanarExtrusionError::UnprovedStarRegularity { .. })
    ));
}
