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
