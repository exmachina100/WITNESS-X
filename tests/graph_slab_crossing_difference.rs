use witness_x::{
    graph_lens::{
        build_graph_slab, build_graph_wedge, graph_slab_crossing_difference, EmbeddedGraphSlab,
        GraphWedgeError,
    },
    nurbs::{Axis, Surface},
};
fn pair(axis: usize, axes: [usize; 3], offset: f64) -> (EmbeddedGraphSlab, EmbeddedGraphSlab) {
    let k = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let x = [0., 1., 2.];
    let sq = [0., 0., 4.];
    let make = |height: f64, dir: f64| {
        Surface::new(
            k.clone(),
            k.clone(),
            (0..3)
                .flat_map(|j| {
                    (0..3).map(move |i| {
                        let mut p = [0.; 3];
                        p[axes[0]] = x[i];
                        p[axes[1]] = x[j];
                        p[axes[2]] = height
                            + sq[i] / 8.
                            + sq[j] / 16.
                            + dir * 0.5 * (if axis == 0 { x[i] } else { x[j] } - 1.)
                            + offset * dir;
                        p
                    })
                })
                .collect(),
            vec![1.; 9],
        )
        .unwrap()
    };
    let lower = make(0., 0.);
    (
        build_graph_slab(&lower, &make(2., 1.), axes, 1e-8).unwrap(),
        build_graph_slab(&lower, &make(2., -1.), axes, 1e-8).unwrap(),
    )
}

#[test]
fn true_positive_curved_crossing_difference_wedge() {
    for (axis, axes) in [(0, [0, 1, 2]), (1, [2, 0, 1])] {
        let (a, b) = pair(axis, axes, 0.);
        for (a, b) in [(&a, &b), (&b, &a)] {
            let r = graph_slab_crossing_difference(a, b, axis, 1., 1e-8).unwrap();
            let w = &r.solid;
            assert!(w.enclosure_verified());
            assert_eq!(
                (
                    w.shell().faces().len(),
                    w.shell().edges().len(),
                    w.shell().vertex_count()
                ),
                (5, 9, 6)
            );
            assert_eq!(
                (w.shell().euler_characteristic(), w.shell().genus()),
                (2, 0)
            );
            let [lo, hi] = w.volume_bounds_mm3();
            assert!(lo <= 1. && 1. <= hi && hi - lo < 1e-8);
            assert_eq!((r.lower.operand, r.upper.operand), (1, 0));
            let faces = w.shell().faces();
            assert_eq!(
                faces
                    .iter()
                    .filter(|f| f.region.loops()[0].len() == 3)
                    .count(),
                2
            );
            assert_eq!(faces.iter().filter(|f| f.id > 2).count(), 3);
            for f in faces.iter().filter(|f| f.id > 2) {
                let support = f.region.surface();
                assert_eq!(
                    (support.axes().0.degree(), support.axes().1.degree()),
                    (1, 1)
                );
                let ring = &f.region.loops()[0];
                let top_index = if ring.len() == 4 || ring[1].axis().degree() == 1 {
                    2
                } else {
                    1
                };
                let lp = ring[0].jet(0.37).unwrap()[0];
                let up = ring[top_index].jet(0.63).unwrap()[0];
                let uv = [(lp[0] + up[0]) * 0.5, (lp[1] + up[1]) * 0.5];
                assert_eq!(
                    f.region.classify(uv).unwrap(),
                    witness_x::trim::TrimLocation::Inside
                );
                let m = support.jet_ordered(uv[0], uv[1], 1).unwrap();
                assert!(
                    m[1][0].iter().any(|v| v.abs() > 0.5) && m[0][1].iter().any(|v| v.abs() > 0.5)
                );
            }
            let mut gap = 0.0_f64;
            let mut stations = 0;
            let mut integral = 0.0_f64;
            for (f, source) in [(w.lower_face_id(), b), (w.upper_face_id(), a)] {
                let src = source
                    .shell()
                    .faces()
                    .iter()
                    .find(|q| q.id == 2)
                    .unwrap()
                    .region
                    .surface();
                let dst = faces.iter().find(|q| q.id == f).unwrap().region.surface();
                let [u0, u1] = dst.axes().0.domain();
                let [v0, v1] = dst.axes().1.domain();
                for i in 0..7 {
                    for j in 0..7 {
                        let u = u0 + (u1 - u0) * (i as f64 + 0.31) / 7.;
                        let v = v0 + (v1 - v0) * (j as f64 + 0.47) / 7.;
                        let p = src.jet_ordered(u, v, 0).unwrap()[0][0];
                        let q = dst.jet_ordered(u, v, 0).unwrap()[0][0];
                        gap = gap.max(
                            p.into_iter()
                                .zip(q)
                                .fold(0.0_f64, |m, (a, b)| m.hypot(a - b)),
                        );
                        stations += 1;
                    }
                }
                let p = dst.jet_ordered((u0 + u1) / 2., (v0 + v1) / 2., 0).unwrap()[0][0];
                integral += if f == w.upper_face_id() {
                    p[axes[2]] * 2.
                } else {
                    -p[axes[2]] * 2.
                };
            }
            assert!(gap < 1e-12 && (integral - 1.).abs() < 1e-12);
            let mut max_seam = 0.0_f64;
            for e in w.shell().edges() {
                let [x, y] = e.uses;
                let a = faces.iter().find(|f| f.id == x.face_id).unwrap();
                let b = faces.iter().find(|f| f.id == y.face_id).unwrap();
                let c = &a.region.loops()[0][x.arc_index];
                let d = &b.region.loops()[0][y.arc_index];
                let [l, h] = c.axis().domain();
                let [m, n] = d.axis().domain();
                let rev = a.arcs[x.arc_index].vertices != b.arcs[y.arc_index].vertices;
                for k in 0..11 {
                    let t = (k as f64 + 0.32) / 11.;
                    let p = a
                        .region
                        .boundary_jet(0, x.arc_index, l + (h - l) * t)
                        .unwrap()[0];
                    let q = b
                        .region
                        .boundary_jet(0, y.arc_index, m + (n - m) * if rev { 1. - t } else { t })
                        .unwrap()[0];
                    max_seam = max_seam.max(
                        p.into_iter()
                            .zip(q)
                            .fold(0.0_f64, |m, (a, b)| m.hypot(a - b)),
                    );
                }
                assert!(e.evidence.lift_gap_bound_mm <= 1e-8);
            }
            assert!(max_seam < 1e-8);
            println!("CROSS-DIFFERENCE axis={axis} collapsed_side={} volume=1 width={:.12e} source_stations={stations} source_gap={gap:.12e} seam_stations=99 seam_gap={max_seam:.12e}",w.collapsed_side(),hi-lo);
        }
    }
}
#[test]
fn rejects_nonexact_section_and_zero_thickness_faces() {
    let (a, b) = pair(0, [0, 1, 2], 0.);
    assert!(graph_slab_crossing_difference(&a, &b, 0, 0.5, 1e-8).is_err());
    let s = a
        .shell()
        .faces()
        .iter()
        .find(|f| f.id == 2)
        .unwrap()
        .region
        .surface();
    assert!(matches!(
        build_graph_wedge(s, s, [0, 1, 2], 1e-8),
        Err(GraphWedgeError::CollapsedSection)
    ));
    let (a, b) = pair(0, [0, 1, 2], 2_f64.powi(-40));
    assert!(graph_slab_crossing_difference(&a, &b, 0, 1., 1e-8).is_err());
}
