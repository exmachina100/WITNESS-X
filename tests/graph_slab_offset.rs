use witness_x::{
    graph_lens::{
        build_graph_slab, offset_graph_slab, shell_graph_surface, EmbeddedGraphSlab,
        GraphOffsetMode, GraphSlabOffsetError, GraphSlabOffsetSpec,
    },
    nurbs::{Axis, Surface},
};
fn surface(axes: [usize; 3], flat: bool) -> Surface {
    let k = Axis::new(2, vec![-2., -2., -2., 3., 3., 3.]).unwrap();
    let v = Axis::new(2, vec![4., 4., 4., 8., 8., 8.]).unwrap();
    let x = [0., 0.75, 2.];
    let y = [0., 1.25, 2.];
    Surface::new(
        k,
        v,
        (0..3)
            .flat_map(|j| {
                (0..3).map(move |i| {
                    let mut p = [0.; 3];
                    p[axes[0]] = x[i];
                    p[axes[1]] = y[j];
                    p[axes[2]] = if flat {
                        2.
                    } else {
                        1. + (i * i) as f64 / 8. + (j * j) as f64 / 16. + (i * j) as f64 / 32.
                    };
                    p
                })
            })
            .collect(),
        vec![1.; 9],
    )
    .unwrap()
}
fn face(s: &EmbeddedGraphSlab, upper: bool) -> &Surface {
    s.shell()
        .faces()
        .iter()
        .find(|f| f.id == if upper { 2 } else { 1 })
        .unwrap()
        .region
        .surface()
}
fn spec(lo: f64, hi: f64, mode: GraphOffsetMode) -> GraphSlabOffsetSpec {
    GraphSlabOffsetSpec {
        lower_delta_mm: lo,
        upper_delta_mm: hi,
        mode,
    }
}
#[test]
fn curved_directional_shell_and_planar_true_normal_shell() {
    use GraphOffsetMode::*;
    for (axes, flat, mode) in [
        ([0, 1, 2], false, ProjectionAxis),
        ([2, 0, 1], false, ProjectionAxis),
        ([1, 2, 0], true, AxisAlignedNormal),
    ] {
        let src = surface(axes, flat);
        let r = shell_graph_surface(&src, axes, spec(-0.25, 0.5, mode), 1e-8).unwrap();
        assert!(r.solid.enclosure_verified());
        let shell = r.solid.shell();
        assert_eq!(
            (
                shell.faces().len(),
                shell.edges().len(),
                shell.vertex_count()
            ),
            (6, 12, 8)
        );
        assert_eq!((shell.euler_characteristic(), shell.genus()), (2, 0));
        let [lo, hi] = r.solid.volume_bounds_mm3();
        assert!(lo <= 3. && 3. <= hi && hi - lo < 1e-8);
        assert!(r.vertical_gap_lower_bound_mm > 0.749999999);
        assert!(
            r.support_clearance_lower_bound_mm > 0. && r.support_clearance_lower_bound_mm <= 0.75
        );
        if flat {
            assert!(r.normal_thickness_lower_bound_mm.unwrap() > 0.749999999);
        } else {
            assert!(r.normal_thickness_lower_bound_mm.is_none());
        }
        let l = face(&r.solid, false);
        let h = face(&r.solid, true);
        let mut gap = 0.0_f64;
        let mut points = Vec::new();
        for i in 0..9 {
            for j in 0..9 {
                let u = -2. + 5. * (i as f64 + 0.37) / 9.;
                let v = 4. + 4. * (j as f64 + 0.29) / 9.;
                for (k, s) in [l, h].into_iter().enumerate() {
                    let j = s.jet_ordered(u, v, 1).unwrap();
                    let dx = (j[1][0][axes[2]] / j[1][0][axes[0]]).abs();
                    let dy = (j[0][1][axes[2]] / j[0][1][axes[1]]).abs();
                    assert!(dx <= r.max_height_gradient[k][0] + 1e-12);
                    assert!(dy <= r.max_height_gradient[k][1] + 1e-12);
                }
                let p = src.jet_ordered(u, v, 0).unwrap()[0][0];
                let q = l.jet_ordered(u, v, 0).unwrap()[0][0];
                let t = h.jet_ordered(u, v, 0).unwrap()[0][0];
                let mut q0 = p;
                q0[axes[2]] -= 0.25;
                let mut t0 = p;
                t0[axes[2]] += 0.5;
                gap = gap
                    .max(
                        q.into_iter()
                            .zip(q0)
                            .fold(0.0_f64, |m, (a, b)| m.hypot(a - b)),
                    )
                    .max(
                        t.into_iter()
                            .zip(t0)
                            .fold(0.0_f64, |m, (a, b)| m.hypot(a - b)),
                    );
                points.push((q, t));
            }
        }
        assert!(gap < 1e-12);
        let mut min = f64::INFINITY;
        for (p, _) in &points {
            for (_, q) in &points {
                min = min.min(p.iter().zip(q).fold(0.0_f64, |m, (a, b)| m.hypot(a - b)));
            }
        }
        assert!(min + 1e-12 >= r.support_clearance_lower_bound_mm);
        let mut seam_gap = 0.0_f64;
        for e in shell.edges() {
            let [x, y] = e.uses;
            let a = shell.faces().iter().find(|f| f.id == x.face_id).unwrap();
            let b = shell.faces().iter().find(|f| f.id == y.face_id).unwrap();
            let ca = &a.region.loops()[0][x.arc_index];
            let cb = &b.region.loops()[0][y.arc_index];
            let [la, ha] = ca.axis().domain();
            let [lb, hb] = cb.axis().domain();
            let rev = a.arcs[x.arc_index].vertices != b.arcs[y.arc_index].vertices;
            for k in 0..9 {
                let t = (k as f64 + 0.43) / 9.;
                let p = a
                    .region
                    .boundary_jet(0, x.arc_index, la + (ha - la) * t)
                    .unwrap()[0];
                let q = b
                    .region
                    .boundary_jet(
                        0,
                        y.arc_index,
                        lb + (hb - lb) * if rev { 1. - t } else { t },
                    )
                    .unwrap()[0];
                seam_gap = seam_gap.max(
                    p.into_iter()
                        .zip(q)
                        .fold(0.0_f64, |m, (a, b)| m.hypot(a - b)),
                );
            }
        }
        assert!(seam_gap < 1e-8);
        println!("GRAPH-OFFSET mode={mode:?} volume=3 width={:.12e} source_gap={gap:.12e} seam_gap={seam_gap:.12e} vertical_bound={:.12e} clearance_bound={:.12e} independent_sample_min={min:.12e}",hi-lo,r.vertical_gap_lower_bound_mm,r.support_clearance_lower_bound_mm);
    }
}
#[test]
fn existing_curved_slab_expands_and_contracts_with_independent_volume() {
    let axes = [0, 1, 2];
    let plane = surface(axes, true);
    let tilted = Surface::new(
        plane.axes().0.clone(),
        plane.axes().1.clone(),
        plane
            .poles()
            .iter()
            .map(|p| [p[0], p[1], p[2] + 0.5 * p[0]])
            .collect(),
        plane.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        shell_graph_surface(
            &tilted,
            axes,
            spec(0., 0.5, GraphOffsetMode::AxisAlignedNormal),
            1e-8
        ),
        Err(GraphSlabOffsetError::UnsupportedNormal)
    ));
    let l = surface(axes, false);
    let mut p = l.poles().to_vec();
    for q in &mut p {
        q[2] += 1. + q[0] * 0.5;
    }
    let h = Surface::new(
        l.axes().0.clone(),
        l.axes().1.clone(),
        p,
        l.weights().to_vec(),
    )
    .unwrap();
    let old = build_graph_slab(&l, &h, axes, 1e-8).unwrap();
    for (lo_delta, hi_delta, volume) in [(-0.125, 0.25, 7.5), (0.25, -0.25, 4.)] {
        let r = offset_graph_slab(
            &old,
            spec(lo_delta, hi_delta, GraphOffsetMode::ProjectionAxis),
            1e-8,
        )
        .unwrap();
        assert!(r.solid.enclosure_verified());
        let [lo, hi] = r.solid.volume_bounds_mm3();
        assert!(lo <= volume && volume <= hi);
        for (source, out, delta) in [
            (&l, face(&r.solid, false), lo_delta),
            (&h, face(&r.solid, true), hi_delta),
        ] {
            for (a, b) in source.poles().iter().zip(out.poles()) {
                assert_eq!([a[0], a[1], a[2] + delta], *b);
            }
        }
        assert!(r.support_clearance_lower_bound_mm > 0.);
    }
    assert!(
        offset_graph_slab(&old, spec(0.5, -0.5, GraphOffsetMode::ProjectionAxis), 1e-8).is_err()
    );
    assert!(matches!(
        shell_graph_surface(
            &l,
            axes,
            spec(0., 0.5, GraphOffsetMode::AxisAlignedNormal),
            1e-8
        ),
        Err(GraphSlabOffsetError::UnsupportedNormal)
    ));
    assert!(matches!(
        shell_graph_surface(
            &l,
            axes,
            spec(0., 0.1, GraphOffsetMode::ProjectionAxis),
            1e-8
        ),
        Err(GraphSlabOffsetError::InexactTranslation { .. })
    ));
}
