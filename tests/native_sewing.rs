use witness_x::{
    intersection::{
        partition_surface_pair_by_pcurves, validate_paired_pcurves, PairedPcurveLoop,
        PairedPcurveSegment,
    },
    nurbs::{Axis, Surface},
    sewing::{sew_closed_native_trim_shell, NativeSewArc, NativeSewError, NativeSewFace},
    trim::{FreeTrimRegion, UvCurve},
};
fn fixture(r: f64, case: usize) -> (Surface, Surface, PairedPcurveLoop) {
    let a_axis = Axis::new(2, vec![-1., -1., -1., 1., 1., 1.]).unwrap();
    let b_axis = Axis::new(2, vec![0., 0., 0., 4., 4., 4.]).unwrap();
    let q = [1., -1., 1.];
    let build = |offset: bool| {
        (0..3)
            .flat_map(|j| {
                (0..3).map(move |i| {
                    let x = i as f64 - 1.;
                    let y = j as f64 - 1.;
                    let mut z = if case % 2 == 0 {
                        0.
                    } else {
                        0.3 * q[i] - 0.17 * q[j] + 0.2 * x * y
                    };
                    if offset {
                        z += q[i] + q[j] - r * r;
                    }
                    match case % 3 {
                        0 => [x, y, z],
                        1 => [z, x, y],
                        _ => [y, z, x],
                    }
                })
            })
            .collect()
    };
    let a = Surface::new(a_axis.clone(), a_axis, build(false), vec![1.; 9]).unwrap();
    let b = Surface::new(b_axis.clone(), b_axis, build(true), vec![1.; 9]).unwrap();
    let n = [[1., 0.], [0., 1.], [-1., 0.], [0., -1.]];
    let mut segments = vec![];
    for i in 0..4 {
        let p = n[i];
        let z = n[(i + 1) % 4];
        let points = [p, [p[0] + z[0], p[1] + z[1]], z].map(|v| v.map(|x| x * r));
        let weights = vec![1., 1. / 2.0_f64.sqrt(), 1.];
        let c = UvCurve::new(
            Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
            points.to_vec(),
            weights.clone(),
        )
        .unwrap();
        let d = UvCurve::new(
            Axis::new(2, vec![2., 2., 2., 5., 5., 5.]).unwrap(),
            points.map(|p| p.map(|x| 2. + 2. * x)).to_vec(),
            weights,
        )
        .unwrap();
        let evidence = validate_paired_pcurves(&a, &b, &c, &d, 0.01).unwrap();
        segments.push(PairedPcurveSegment {
            a: c,
            b: d,
            evidence,
        });
    }
    (
        a,
        b,
        PairedPcurveLoop {
            segments,
            max_lift_gap_bound_mm: 0.,
            max_sample_gap_mm: 0.,
            closure_adjustment_mm: 0.,
            normalized_closure_adjustment: 0.,
            max_join_derivative_gap: 0.,
        },
    )
}
fn lens(r: f64, case: usize) -> Vec<NativeSewFace> {
    let (a, b, lo) = fixture(r, case);
    let p = partition_surface_pair_by_pcurves(&a, &b, &lo, 0.01).unwrap();
    let arcs = (0..4)
        .map(|i| NativeSewArc {
            edge_id: 10 + i,
            vertices: [100 + i, 100 + (i + 1) % 4],
        })
        .collect::<Vec<_>>();
    vec![
        NativeSewFace {
            id: 1,
            region: p.a.inside,
            reversed: false,
            arcs: arcs.clone(),
        },
        NativeSewFace {
            id: 2,
            region: p.b.inside,
            reversed: true,
            arcs,
        },
    ]
}
#[test]
fn forty_curved_lenses_sew_as_closed_orientable_native_topology() {
    for i in 0..40 {
        let faces = lens(0.3 + 0.012 * i as f64, i);
        let shell = sew_closed_native_trim_shell(&faces, 0.01).unwrap();
        assert_eq!(shell.faces(), faces);
        assert_eq!(shell.edges().len(), 4);
        assert_eq!(shell.vertex_count(), 4);
        assert_eq!(shell.euler_characteristic(), 2);
        assert_eq!(shell.genus(), 0);
        assert!(!shell.enclosure_verified());
        for e in shell.edges() {
            assert!(e.evidence.lift_gap_bound_mm <= 1e-6);
            assert_eq!(
                e.uses[0].vertices,
                [e.uses[1].vertices[1], e.uses[1].vertices[0]]
            );
            assert_ne!(e.uses[0].face_id, e.uses[1].face_id);
        }
        let mut remapped = faces.clone();
        remapped.reverse();
        assert_eq!(
            sew_closed_native_trim_shell(&remapped, 0.01).unwrap(),
            shell
        );
    }
}
fn triangle(id: u64, vertices: [u64; 3], coords: &[[f64; 3]]) -> NativeSewFace {
    let p = coords[vertices[0] as usize];
    let q = coords[vertices[1] as usize];
    let r = coords[vertices[2] as usize];
    let s = std::array::from_fn(|i| q[i] + r[i] - p[i]);
    let axis = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    let surf = Surface::new(axis.clone(), axis.clone(), vec![p, q, r, s], vec![1.; 4]).unwrap();
    let uv = [[0., 0.], [1., 0.], [0., 1.]];
    let curves = (0..3)
        .map(|i| UvCurve::new(axis.clone(), vec![uv[i], uv[(i + 1) % 3]], vec![1., 1.]).unwrap())
        .collect();
    let region = FreeTrimRegion::new(surf, curves, vec![]).unwrap();
    let arcs = (0..3)
        .map(|i| {
            let a = vertices[i];
            let b = vertices[(i + 1) % 3];
            NativeSewArc {
                edge_id: 10 + a.min(b) * 10 + a.max(b),
                vertices: [100 + a, 100 + b],
            }
        })
        .collect();
    NativeSewFace {
        id,
        region,
        reversed: false,
        arcs,
    }
}
fn tetra() -> Vec<NativeSewFace> {
    let coords = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
    [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]
        .into_iter()
        .enumerate()
        .map(|(i, v)| triangle(1 + i as u64, v, &coords))
        .collect()
}
#[test]
fn four_faces_sew_and_reverse_native_pcurves_on_shared_edges() {
    let faces = tetra();
    let shell = sew_closed_native_trim_shell(&faces, 0.01).unwrap();
    assert_eq!(shell.edges().len(), 6);
    assert_eq!(shell.vertex_count(), 4);
    assert_eq!(shell.euler_characteristic(), 2);
    assert_eq!(shell.genus(), 0);
    assert!(shell
        .edges()
        .iter()
        .all(|e| e.evidence.lift_gap_bound_mm < 1e-6));
}
#[test]
fn open_nonmanifold_same_orientation_duplicate_and_stale_refuse() {
    let faces = tetra();
    assert!(matches!(
        sew_closed_native_trim_shell(&faces[..3], 0.01),
        Err(NativeSewError::EdgeIncidence { .. })
    ));
    let mut invalid = faces.clone();
    invalid[0].reversed = true;
    assert!(matches!(
        sew_closed_native_trim_shell(&invalid, 0.01),
        Err(NativeSewError::Orientation { .. })
    ));
    let mut invalid = faces.clone();
    let mut third = faces[0].clone();
    third.id = 100;
    invalid.push(third.clone());
    assert!(sew_closed_native_trim_shell(&invalid, 0.01).is_err());
    let old = third.region.surface();
    let mut poles = old.poles().to_vec();
    poles[3][2] += 0.2;
    let altered = Surface::new(
        old.axes().0.clone(),
        old.axes().1.clone(),
        poles,
        old.weights().to_vec(),
    )
    .unwrap();
    third.region = FreeTrimRegion::new(altered, third.region.loops()[0].clone(), vec![]).unwrap();
    invalid = faces.clone();
    invalid.push(third.clone());
    assert!(matches!(
        sew_closed_native_trim_shell(&invalid, 0.01),
        Err(NativeSewError::EdgeIncidence { count: 3, .. })
    ));
    invalid = faces.clone();
    third.id = invalid[0].id;
    invalid[0] = third;
    assert!(matches!(
        sew_closed_native_trim_shell(&invalid, 0.01),
        Err(NativeSewError::Seam { .. })
    ));
    let mut invalid = faces.clone();
    invalid[1].id = invalid[0].id;
    assert!(sew_closed_native_trim_shell(&invalid, 0.01).is_err());
    let mut invalid = faces.clone();
    let old = invalid[1].region.surface();
    let new = Surface::new(
        old.axes().0.clone(),
        old.axes().1.clone(),
        old.poles()
            .iter()
            .map(|p| [p[0] + 0.1, p[1], p[2]])
            .collect(),
        old.weights().to_vec(),
    )
    .unwrap();
    invalid[1].region =
        FreeTrimRegion::new(new, invalid[1].region.loops()[0].clone(), vec![]).unwrap();
    assert!(sew_closed_native_trim_shell(&invalid, 0.01).is_err());
    assert!(sew_closed_native_trim_shell(&faces, f64::NAN).is_err());
}
#[test]
fn disconnected_shells_and_pinched_vertex_links_refuse() {
    let mut faces = tetra();
    let shifted = [[3., 0., 0.], [4., 0., 0.], [3., 1., 0.], [3., 0., 1.]];
    for (i, v) in [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]
        .into_iter()
        .enumerate()
    {
        let mut f = triangle(11 + i as u64, v, &shifted);
        for a in &mut f.arcs {
            a.edge_id += 100;
            a.vertices = a.vertices.map(|v| v + 100);
        }
        faces.push(f);
    }
    assert!(matches!(
        sew_closed_native_trim_shell(&faces, 0.01),
        Err(NativeSewError::Disconnected)
    ));
    let mut faces = tetra();
    let pinch = [[0., 0., 0.], [-1., 0., 0.], [0., -1., 0.], [0., 0., -1.]];
    for (i, v) in [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]
        .into_iter()
        .enumerate()
    {
        let mut f = triangle(11 + i as u64, v, &pinch);
        for a in &mut f.arcs {
            a.edge_id += 100;
            a.vertices = a.vertices.map(|v| if v == 100 { v } else { v + 100 });
        }
        faces.push(f);
    }
    assert!(matches!(
        sew_closed_native_trim_shell(&faces, 0.01),
        Err(NativeSewError::VertexLink { .. })
    ));
}
