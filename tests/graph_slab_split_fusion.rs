use witness_x::{
    graph_lens::{
        build_graph_slab, fuse_split_graph_slabs, EmbeddedGraphSlab, GraphSlabSplitFusionError,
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

#[test]
fn split_t_junction_exact_curved_slabs() {
    for axes in [[0, 1, 2], [2, 0, 1]] {
        let a = slab([[0., 2.], [0., 2.]], axes, [false, true], 0.);
        let b = slab([[2., 3.], [0., 1.]], axes, [true, false], 0.);
        let originals = [a, b];
        let r = fuse_split_graph_slabs(&originals, 1e-8).unwrap();
        assert_eq!(r.cells().len(), 3);
        assert_eq!(r.fused().removed_wall_pairs().len(), 2);
        assert_eq!(r.fused().shell().faces().len(), 14);
        assert_eq!(r.fused().shell().euler_characteristic(), 2);
        assert!(r.fused().enclosure_verified());
        let [lo, hi] = r.fused().volume_bounds_mm3();
        assert!(lo <= 10. && hi >= 10. && hi - lo < 1e-8);
        assert_eq!(r.face_sources().len(), 14);
        for c in r.cells() {
            assert_eq!(c.max_source_fidelity_bound_mm, 0.);
        }
        let mut max_gap = 0.0_f64;
        let mut stations = 0;
        for m in r.face_sources() {
            assert_eq!(
                m.original_cell_index,
                r.cells()[m.split_cell_index].original_cell_index
            );
            let source = &originals[m.original_cell_index];
            let sf = source
                .shell()
                .faces()
                .iter()
                .find(|f| f.id == m.original_face_id)
                .unwrap()
                .region
                .surface();
            let of = r
                .fused()
                .shell()
                .faces()
                .iter()
                .find(|f| f.id == m.output_face_id)
                .unwrap()
                .region
                .surface();
            let [u0, u1] = of.axes().0.domain();
            let [v0, v1] = of.axes().1.domain();
            for i in 0..5 {
                for j in 0..5 {
                    let u = u0 + (u1 - u0) * (i as f64 + 0.27) / 5.;
                    let v = v0 + (v1 - v0) * (j as f64 + 0.64) / 5.;
                    let p = of.jet_ordered(u, v, 0).unwrap()[0][0];
                    let su = if m.original_face_id <= 2 {
                        u
                    } else {
                        let endpoint = sf.axes().0.pole_count() - 1;
                        let d = axes[..2]
                            .iter()
                            .copied()
                            .find(|&d| sf.poles()[0][d] != sf.poles()[endpoint][d])
                            .unwrap();
                        let a = sf.poles()[0][d];
                        let b = sf.poles()[endpoint][d];
                        (p[d] - a) / (b - a)
                    };
                    let q = sf.jet_ordered(su, v, 0).unwrap()[0][0];
                    max_gap = max_gap.max(
                        p.into_iter()
                            .zip(q)
                            .fold(0.0_f64, |m, (a, b)| m.hypot(a - b)),
                    );
                    stations += 1;
                }
            }
        }
        assert!(max_gap < 1e-12);
        println!("SPLIT-SLAB-FUSION cells={} retained_faces={} stations={stations} max_source_gap_mm={max_gap:.12e} volume_width_mm3={:.12e}",r.cells().len(),r.face_sources().len(),hi-lo);
    }
}

#[test]
fn refuses_inexact_subdivision_and_nonconformal_height() {
    let axes = [0, 1, 2];
    let a = slab([[0., 2.], [0., 3.]], axes, [false, false], 0.);
    let b = slab([[2., 3.], [0., 1.]], axes, [false, false], 0.);
    assert!(matches!(
        fuse_split_graph_slabs(&[a, b], 1e-8),
        Err(GraphSlabSplitFusionError::Restriction { .. })
    ));
    let a = slab([[0., 2.], [0., 2.]], axes, [false, false], 0.);
    let b = slab([[2., 3.], [0., 1.]], axes, [false, false], 0.5);
    assert!(matches!(
        fuse_split_graph_slabs(&[a, b], 1e-8),
        Err(GraphSlabSplitFusionError::Fusion(_))
    ));
    let a = slab([[0., 2.], [0., 2.]], axes, [false, false], 0.);
    let b = slab([[1., 3.], [0., 1.]], axes, [false, false], 0.);
    assert!(matches!(
        fuse_split_graph_slabs(&[a, b], 1e-8),
        Err(GraphSlabSplitFusionError::ProjectedOverlap { .. })
    ));
}

#[test]
fn refuses_nonlinear_projection_and_near_coincident_wall() {
    let axes = [0, 1, 2];
    let a = slab([[0., 2.], [0., 2.]], axes, [false, false], 0.);
    let b = slab([[2., 3.], [0., 1.]], axes, [false, false], 2_f64.powi(-40));
    assert!(matches!(
        fuse_split_graph_slabs(&[a.clone(), b], 1e-8),
        Err(GraphSlabSplitFusionError::Fusion(_))
    ));
    let make = |id| {
        let s = a
            .shell()
            .faces()
            .iter()
            .find(|f| f.id == id)
            .unwrap()
            .region
            .surface();
        let mut p = s.poles().to_vec();
        for point in &mut p[3..6] {
            point[1] = 0.75;
        }
        Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            p,
            s.weights().to_vec(),
        )
        .unwrap()
    };
    let a = build_graph_slab(&make(1), &make(2), axes, 1e-8).unwrap();
    let b = slab([[2., 3.], [0., 1.]], axes, [false, false], 0.);
    assert!(matches!(
        fuse_split_graph_slabs(&[a, b], 1e-8),
        Err(GraphSlabSplitFusionError::Footprint { .. })
    ));
}
