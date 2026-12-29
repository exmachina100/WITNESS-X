use witness_x::{
    graph_lens::{
        build_graph_slab, fuse_graph_slab_cells, fuse_graph_slabs, graph_slab_partial_boolean,
        EmbeddedGraphSlab, FusedGraphSlab, GraphLensBooleanOp, GraphSlabFusionError,
    },
    nurbs::{Axis, Surface},
};

fn slab(
    rect: [[f64; 2]; 2],
    axes: [usize; 3],
    reverse: [bool; 2],
    raise: f64,
) -> EmbeddedGraphSlab {
    let oriented = std::array::from_fn::<_, 2, _>(|k| {
        if reverse[k] {
            [rect[k][1], rect[k][0]]
        } else {
            rect[k]
        }
    });
    let [x0, x1] = oriented[0];
    let [y0, y1] = oriented[1];
    let x = [x0, (x0 + x1) * 0.5, x1];
    let y = [y0, (y0 + y1) * 0.5, y1];
    let xx = [x0 * x0, x0 * x1, x1 * x1];
    let yy = [y0 * y0, y0 * y1, y1 * y1];
    let mut a = Vec::new();
    let mut b = Vec::new();
    for j in 0..3 {
        for i in 0..3 {
            // Exact dyadic quadratic graph with constant positive thickness.
            let z = 1. + xx[i] / 16. + yy[j] / 8. + x[i] * y[j] / 32. + raise;
            let mut p = [0.; 3];
            p[axes[0]] = x[i];
            p[axes[1]] = y[j];
            p[axes[2]] = z;
            let mut q = p;
            q[axes[2]] += 2.;
            a.push(p);
            b.push(q);
        }
    }
    let u = Axis::new(2, vec![-2., -2., -2., 5., 5., 5.]).unwrap();
    let v = Axis::new(2, vec![10., 10., 10., 22., 22., 22.]).unwrap();
    let a = Surface::new(u.clone(), v.clone(), a, vec![1.; 9]).unwrap();
    let b = Surface::new(u, v, b, vec![1.; 9]).unwrap();
    build_graph_slab(&a, &b, axes, 1e-8).unwrap()
}
fn check(
    cells: &[EmbeddedGraphSlab],
    result: &FusedGraphSlab,
    faces: usize,
    edges: usize,
    vertices: usize,
    removed: usize,
    volume: f64,
) {
    assert!(result.enclosure_verified());
    let s = result.shell();
    assert_eq!(
        (s.faces().len(), s.edges().len(), s.vertex_count()),
        (faces, edges, vertices)
    );
    assert_eq!((s.euler_characteristic(), s.genus()), (2, 0));
    assert_eq!(result.removed_wall_pairs().len(), removed);
    let v = result.volume_bounds_mm3();
    assert!(v[0] <= volume && volume <= v[1] && v[1] - v[0] <= 1e-8);
    assert_eq!(result.face_sources().len(), faces);
    for m in result.face_sources() {
        let source = cells[m.cell_index]
            .shell()
            .faces()
            .iter()
            .find(|f| f.id == m.source_face_id)
            .unwrap();
        let output = s.faces().iter().find(|f| f.id == m.output_face_id).unwrap();
        assert_eq!(source.region, output.region);
        assert_eq!(source.reversed, output.reversed);
        assert_eq!(source.arcs.len(), output.arcs.len());
        for (old, new) in source.arcs.iter().zip(&output.arcs) {
            let edge = result
                .edge_sources()
                .iter()
                .find(|e| e.cell_index == m.cell_index && e.source_edge_id == old.edge_id)
                .unwrap();
            assert_eq!(edge.output_edge_id, new.edge_id);
            for (a, b) in old.vertices.into_iter().zip(new.vertices) {
                let vertex = result
                    .vertex_sources()
                    .iter()
                    .find(|v| v.cell_index == m.cell_index && v.source_vertex_id == a)
                    .unwrap();
                assert_eq!(vertex.output_vertex_id, b);
            }
        }
    }
    for pair in result.removed_wall_pairs() {
        for (cell, face) in pair.cells.into_iter().zip(pair.source_face_ids) {
            assert!(!result
                .face_sources()
                .iter()
                .any(|m| m.cell_index == cell && m.source_face_id == face));
        }
    }
    for a in result.vertex_sources() {
        assert!(a.output_vertex_id > 0 && a.source_vertex_id > 0);
    }
    for a in result.edge_sources() {
        assert!(a.output_edge_id > 0 && a.source_edge_id > 0);
    }
    let mut max_bound = 0.0_f64;
    let mut max_offgrid = 0.0_f64;
    for e in s.edges() {
        assert_eq!(
            e.uses[0].vertices,
            [e.uses[1].vertices[1], e.uses[1].vertices[0]]
        );
        assert!(e.evidence.lift_gap_bound_mm <= 1e-8);
        max_bound = max_bound.max(e.evidence.lift_gap_bound_mm);
        let [a, b] = e.uses;
        let fa = s.faces().iter().find(|f| f.id == a.face_id).unwrap();
        let fb = s.faces().iter().find(|f| f.id == b.face_id).unwrap();
        let ca = &fa.region.loops()[0][a.arc_index];
        let cb = &fb.region.loops()[0][b.arc_index];
        let reverse = fa.arcs[a.arc_index].vertices != fb.arcs[b.arc_index].vertices;
        let [a0, a1] = ca.axis().domain();
        let [b0, b1] = cb.axis().domain();
        for k in 0..7 {
            let t = (k as f64 + 0.37) / 7.;
            let u = ca.jet(a0 + (a1 - a0) * t).unwrap()[0];
            let w = cb
                .jet(b0 + (b1 - b0) * if reverse { 1. - t } else { t })
                .unwrap()[0];
            let p = fa.region.surface().jet_ordered(u[0], u[1], 0).unwrap()[0][0];
            let q = fb.region.surface().jet_ordered(w[0], w[1], 0).unwrap()[0][0];
            max_offgrid = max_offgrid.max(
                p.into_iter()
                    .zip(q)
                    .fold(0.0_f64, |m, (x, y)| m.hypot(x - y)),
            );
        }
    }
    assert!(max_offgrid <= 1e-8);
    println!("SLAB-FUSION cells={} removed={} faces={} edges={} vertices={} exact_volume_mm3={volume:.8} volume_width_mm3={:.12e} max_certified_lift_gap_mm={max_bound:.12e} offgrid_stations={} max_offgrid_gap_mm={max_offgrid:.12e}",cells.len(),removed,faces,edges,vertices,v[1]-v[0],7*edges);
}

#[test]
fn rectangular_and_l_shape_full_wall_fusions_preserve_native_faces() {
    for axes in [[0, 1, 2], [2, 1, 0]] {
        let c = vec![
            slab([[0., 1.], [0., 1.]], axes, [false, false], 0.),
            slab([[1., 3.], [0., 1.]], axes, [true, false], 0.),
            slab([[0., 1.], [1., 2.]], axes, [false, true], 0.),
            slab([[1., 3.], [1., 2.]], axes, [true, true], 0.),
        ];
        let immutable = c.clone();
        let x = fuse_graph_slabs(&c[..2], 1e-8).unwrap();
        check(&c[..2], &x, 10, 20, 12, 1, 6.);
        let y = fuse_graph_slabs(&c[..3], 1e-8).unwrap();
        check(&c[..3], &y, 14, 28, 16, 2, 8.);
        let z = fuse_graph_slabs(&c, 1e-8).unwrap();
        check(&c, &z, 16, 32, 18, 4, 12.);
        assert_eq!(c, immutable);
    }
}
#[test]
fn actual_partial_union_cells_are_fused_and_bad_footprint_is_refused() {
    let a = slab([[0., 2.], [0., 1.]], [0, 1, 2], [false, false], 0.);
    let b = slab([[1., 3.], [0., 1.]], [0, 1, 2], [false, false], 0.);
    let result = graph_slab_partial_boolean(&a, &b, GraphLensBooleanOp::Union, 1e-8).unwrap();
    assert_eq!(result.components.len(), 3);
    let before = result.clone();
    let fused = fuse_graph_slab_cells(&result.components, 1e-8).unwrap();
    let originals: Vec<_> = result.components.iter().map(|c| c.solid.clone()).collect();
    check(&originals, &fused, 14, 28, 16, 2, 6.);
    assert_eq!(result, before);
    let mut inconsistent = result.components.clone();
    inconsistent[0].footprint[0][1] += 0.125;
    assert!(matches!(
        fuse_graph_slab_cells(&inconsistent, 1e-8),
        Err(GraphSlabFusionError::DeclaredFootprint { .. })
    ));
}
#[test]
fn rejects_partial_touch_overlap_nonmanifold_corner_and_inexact_wall() {
    let a = slab([[0., 2.], [0., 1.]], [0, 1, 2], [false, false], 0.);
    let partial = slab([[2., 3.], [0., 0.5]], [0, 1, 2], [false, false], 0.);
    assert!(matches!(
        fuse_graph_slabs(&[a.clone(), partial], 1e-8),
        Err(GraphSlabFusionError::PartialWall { .. })
    ));
    let overlap = slab([[1., 3.], [0., 1.]], [0, 1, 2], [false, false], 100.);
    assert!(matches!(
        fuse_graph_slabs(&[a.clone(), overlap], 1e-8),
        Err(GraphSlabFusionError::ProjectedOverlap { .. })
    ));
    let corner = slab([[2., 3.], [1., 2.]], [0, 1, 2], [false, false], 0.);
    assert!(matches!(
        fuse_graph_slabs(&[a.clone(), corner], 1e-8),
        Err(GraphSlabFusionError::NonmanifoldCorner { .. })
    ));
    let different = slab([[2., 3.], [0., 1.]], [0, 1, 2], [false, false], 1e-10);
    assert!(matches!(
        fuse_graph_slabs(&[a.clone(), different], 0.001),
        Err(GraphSlabFusionError::WallMismatch { .. })
    ));
    let distant = slab([[3., 4.], [0., 1.]], [0, 1, 2], [false, false], 0.);
    assert!(matches!(
        fuse_graph_slabs(&[a, distant], 1e-8),
        Err(GraphSlabFusionError::Disconnected)
    ));
}

#[test]
fn rejects_hole_genus_outside_bounded_fusion_profile() {
    let cells: Vec<_> = (0..3)
        .flat_map(|x| (0..3).map(move |y| (x, y)))
        .filter(|&(x, y)| (x, y) != (1, 1))
        .map(|(x, y)| {
            slab(
                [[x as f64, x as f64 + 1.], [y as f64, y as f64 + 1.]],
                [0, 1, 2],
                [false, false],
                0.,
            )
        })
        .collect();
    assert!(matches!(
        fuse_graph_slabs(&cells, 1e-8),
        Err(GraphSlabFusionError::Topology)
    ));
}
