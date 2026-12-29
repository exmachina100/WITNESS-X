use witness_x::{
    subd_conversion::{
        convert_regular_subd, regular_subd_limit_jet, subdivide_regular_grid, RegularSubdGrid,
        SubdError, SubdQuad, SubdVertex,
    },
    Point,
};
fn grid(cols: usize, rows: usize) -> RegularSubdGrid {
    let vertices: Vec<_> = (0..cols * rows)
        .map(|k| {
            let i = (k % cols) as f64;
            let j = (k / cols) as f64;
            SubdVertex {
                id: 100 + k as u64,
                point: [
                    10. * i + 0.125 * j * j,
                    7. * j + 0.125 * i * i,
                    0.125 * i * i + 0.0625 * j * j * j + 0.25 * i * j + 0.03125 * i * i * j * j,
                ],
            }
        })
        .collect();
    let faces = (0..(rows - 1) * (cols - 1))
        .map(|k| {
            let i = k % (cols - 1);
            let j = k / (cols - 1);
            let a = j * cols + i;
            SubdQuad {
                id: 500 + k as u64,
                vertex_ids: [a, a + 1, a + 1 + cols, a + cols].map(|x| vertices[x].id),
            }
        })
        .collect();
    RegularSubdGrid::new(cols, rows, vertices, faces, [2., -4.], [0.5, 1.25]).unwrap()
}
fn dist(a: Point, b: Point) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2])
}
fn jet(s: &witness_x::nurbs::Surface, uv: [f64; 2]) -> [Point; 6] {
    let j = s.jet_ordered(uv[0], uv[1], 2).unwrap();
    [j[0][0], j[1][0], j[0][1], j[2][0], j[1][1], j[0][2]]
}
#[test]
fn exact_regular_original_and_actual_catmull_clark_child_limit_surface() {
    let g = grid(6, 5);
    let conversion = convert_regular_subd(&g).unwrap();
    assert_eq!(
        (
            conversion.patches.len(),
            conversion.seams.len(),
            conversion.excluded_boundary_face_ids.len()
        ),
        (6, 7, 14)
    );
    let fine = subdivide_regular_grid(&g).unwrap();
    assert_eq!((fine.grid.columns(), fine.grid.rows()), (11, 9));
    let child = convert_regular_subd(&fine.grid).unwrap();
    let mut comparisons = 0;
    let mut max_pos = 0.0_f64;
    let mut max_jet = 0.0_f64;
    for p in &conversion.patches {
        let [i, j] = p.face_grid;
        assert_eq!(p.original_control_vertex_ids.len(), 16);
        assert_eq!(p.surface.weights(), &[1.; 16]);
        for dy in 0..2 {
            for dx in 0..2 {
                let [a, b] = [2 * i + dx, 2 * j + dy];
                let q = child
                    .patches
                    .iter()
                    .find(|q| q.face_grid == [a, b])
                    .unwrap();
                assert_eq!(
                    fine.parent_face_ids[b * (fine.grid.columns() - 1) + a],
                    p.original_face_id
                );
                let [u, v] = [q.surface.axes().0.domain(), q.surface.axes().1.domain()];
                for t in [0.013, 0.173, 0.421, 0.733, 0.987] {
                    for s in [0.027, 0.217, 0.493, 0.681, 0.961] {
                        let uv = [u[0] + (u[1] - u[0]) * t, v[0] + (v[1] - v[0]) * s];
                        let original = regular_subd_limit_jet(&g, [i, j], uv).unwrap();
                        let a = jet(&p.surface, uv);
                        let b = jet(&q.surface, uv);
                        for k in 0..6 {
                            let err = dist(a[k], b[k]).max(dist(original[k], b[k]));
                            if k == 0 {
                                max_pos = max_pos.max(err);
                            } else {
                                max_jet = max_jet.max(err);
                            }
                        }
                        comparisons += 1;
                    }
                }
            }
        }
    }
    assert_eq!(comparisons, 600);
    assert!(max_pos < 1e-8 && max_jet < 1e-7);
    for (i, v) in g.vertices().iter().enumerate() {
        let x = i % g.columns();
        let y = i / g.columns();
        assert_eq!(
            fine.grid.vertices()[(2 * y) * fine.grid.columns() + 2 * x].id,
            v.id
        );
    }
    assert!(conversion
        .seams
        .iter()
        .all(|s| s.max_position_gap_mm < 1e-8 && s.max_first_second_jet_gap < 1e-7));
    println!("original patches={} seams={} child patches={} independent original-child stations={comparisons} max_position_mm={max_pos:.12e} max_first_second_jet={max_jet:.12e} source_gap={:.12e}",conversion.patches.len(),conversion.seams.len(),child.patches.len(),conversion.max_source_position_gap_mm);
}
#[test]
fn extraordinary_reordered_and_degenerate_refused_and_boundary_not_claimed() {
    let g = grid(5, 5);
    let mut bad = g.quads().to_vec();
    bad[0].vertex_ids.swap(1, 2);
    assert_eq!(
        RegularSubdGrid::new(5, 5, g.vertices().to_vec(), bad, [0.; 2], [1.; 2]),
        Err(SubdError::UnsupportedTopology)
    );
    let mut bad = g.vertices().to_vec();
    bad[0].id = bad[1].id;
    assert_eq!(
        RegularSubdGrid::new(5, 5, bad, g.quads().to_vec(), [0.; 2], [1.; 2]),
        Err(SubdError::InvalidGrid)
    );
    let mut flat = g.vertices().to_vec();
    for v in &mut flat {
        v.point = [0.; 3];
    }
    let bad = RegularSubdGrid::new(5, 5, flat, g.quads().to_vec(), [0.; 2], [1.; 2]).unwrap();
    assert!(convert_regular_subd(&bad).is_err());
    assert_eq!(
        regular_subd_limit_jet(&g, [0, 1], [2., -2.]),
        Err(SubdError::InvalidGrid)
    );
    assert_eq!(
        convert_regular_subd(&g)
            .unwrap()
            .excluded_boundary_face_ids
            .len(),
        12
    );
}

#[test]
fn exact_boundary_and_corner_patches_from_actual_repeated_source_subdivision() {
    use witness_x::subd_conversion::{
        convert_open_boundary_subd, open_boundary_subd_limit_jet, open_subd_control_vertex_limit,
    };
    let g = grid(6, 5);
    let conversion = convert_open_boundary_subd(&g).unwrap();
    assert_eq!(
        (
            conversion.patches.len(),
            conversion.seams.len(),
            conversion.original_boundary_edge_vertex_ids.len()
        ),
        (20, 31, 18)
    );
    assert!(conversion
        .patches
        .iter()
        .all(|p| p.projected_cross_lower > 0.));
    let min_proof = conversion
        .patches
        .iter()
        .map(|p| p.projected_cross_lower)
        .fold(f64::INFINITY, f64::min);
    let original_ids = g
        .vertices()
        .iter()
        .map(|p| p.id)
        .collect::<std::collections::BTreeSet<_>>();
    for p in &conversion.patches {
        assert_eq!(
            p.original_face_vertex_ids,
            g.quads()[p.face_grid[1] * 5 + p.face_grid[0]].vertex_ids
        );
        for s in &p.original_stencils {
            assert_eq!(s.iter().map(|t| t.weight).sum::<f64>(), 1.);
            assert!(s
                .iter()
                .all(|t| original_ids.contains(&t.original_vertex_id)));
        }
    }
    assert!(conversion.patches[0].original_stencils[0]
        .iter()
        .any(|t| t.weight == 4.));
    let first = subdivide_regular_grid(&g).unwrap();
    let refined = convert_open_boundary_subd(&first.grid).unwrap();
    assert_eq!(refined.patches.len(), 80);
    let mut count = 0;
    let mut max_pos = 0.0_f64;
    let mut max_jet = 0.0_f64;
    for (k, child) in refined.patches.iter().enumerate() {
        let [i, j] = child.face_grid;
        let parent = &conversion.patches[(j / 2) * 5 + i / 2];
        assert_eq!(first.parent_face_ids[k], parent.original_face_id);
        let [u, v] = [
            child.surface.axes().0.domain(),
            child.surface.axes().1.domain(),
        ];
        for s in [0.019, 0.193, 0.427, 0.769, 0.981] {
            for t in [0.031, 0.241, 0.501, 0.693, 0.957] {
                let uv = [u[0] + (u[1] - u[0]) * s, v[0] + (v[1] - v[0]) * t];
                let a = jet(&parent.surface, uv);
                let b = jet(&child.surface, uv);
                let c = open_boundary_subd_limit_jet(&g, parent.face_grid, uv).unwrap();
                for k in 0..6 {
                    let gap = dist(a[k], b[k]).max(dist(b[k], c[k]));
                    if k == 0 {
                        max_pos = max_pos.max(gap);
                    } else {
                        max_jet = max_jet.max(gap);
                    }
                }
                count += 1;
            }
        }
    }
    assert_eq!(count, 2000);
    let twice = subdivide_regular_grid(&first.grid).unwrap();
    let third = subdivide_regular_grid(&twice.grid).unwrap();
    let mut vertex_stations = 0;
    let mut boundary_stations = 0;
    let mut limit_gap = 0.0_f64;
    for y in 0..third.grid.rows() {
        for x in 0..third.grid.columns() {
            let original_i = (x / 8).min(4);
            let original_j = (y / 8).min(3);
            let p = &conversion.patches[original_j * 5 + original_i];
            let uv = [2. + 0.5 * x as f64 / 8., -4. + 1.25 * y as f64 / 8.];
            let native = jet(&p.surface, uv)[0];
            let source = open_subd_control_vertex_limit(&third.grid, [x, y]).unwrap();
            limit_gap = limit_gap.max(dist(native, source));
            vertex_stations += 1;
            if x == 0 || y == 0 || x + 1 == third.grid.columns() || y + 1 == third.grid.rows() {
                boundary_stations += 1;
            }
        }
    }
    assert_eq!((vertex_stations, boundary_stations), (1353, 144));
    assert!(limit_gap < 1e-8 && max_pos < 1e-8 && max_jet < 1e-7);
    // True fixed original corners, open material; not a claimed closed solid.
    for [i, j] in [[0, 0], [5, 0], [0, 4], [5, 4]] {
        let p = &conversion.patches[j.min(3) * 5 + i.min(4)];
        let uv = [2. + 0.5 * i as f64, -4. + 1.25 * j as f64];
        assert!(dist(jet(&p.surface, uv)[0], g.vertices()[j * 6 + i].point) < 1e-10);
    }
    let seam = conversion
        .seams
        .iter()
        .map(|s| s.position_coefficient_gap_mm)
        .fold(0., f64::max);
    let seam_jet = conversion
        .seams
        .iter()
        .map(|s| {
            s.cross_first_coefficient_gap
                .max(s.cross_second_coefficient_gap)
        })
        .fold(0., f64::max);
    assert!(seam < 1e-8 && seam_jet < 1e-7);
    eprintln!("actual open source: {} original native patches, {} C2 seams, {} boundary edges; {} actual children, {count} source-child jet stations (max pos {max_pos:.12e} mm jet {max_jet:.12e}); {vertex_stations} independent level-three limit vertices incl {boundary_stations} boundary (max pos {limit_gap:.12e} mm); coefficient seam gap {seam:.12e} mm cross jets {seam_jet:.12e}, positive projected cross bound {min_proof:.12e}",conversion.patches.len(),conversion.seams.len(),conversion.original_boundary_edge_vertex_ids.len(),refined.patches.len());
}

#[test]
fn open_boundary_conversion_refuses_folded_and_invalid_source() {
    use witness_x::subd_conversion::{convert_open_boundary_subd, open_boundary_subd_limit_jet};
    let g = grid(5, 5);
    let mut folded = g.vertices().to_vec();
    for (k, p) in folded.iter_mut().enumerate() {
        p.point = [
            if k % 5 == 0 { 30. } else { (k % 5) as f64 },
            (k / 5) as f64,
            0.,
        ];
    }
    let bad =
        RegularSubdGrid::new(5, 5, folded, g.quads().to_vec(), [2., -4.], [0.5, 1.25]).unwrap();
    assert!(matches!(
        convert_open_boundary_subd(&bad),
        Err(SubdError::UnprovedRegularity) | Err(SubdError::Geometry)
    ));
    assert_eq!(
        open_boundary_subd_limit_jet(&g, [4, 2], [2., -4.]),
        Err(SubdError::InvalidGrid)
    );
}
