use witness_x::{
    graph_lens::{
        build_clipped_offset_shell, ClippedOffsetError, ClippedOffsetSpec, GraphOffsetMode,
    },
    nurbs::{Axis, Surface},
    trim::TrimLocation,
};
fn graph() -> Surface {
    let q = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let p = [0., 0.5, 1.];
    let sq = [0., 0., 1.];
    Surface::new(
        q.clone(),
        q,
        (0..3)
            .flat_map(|j| (0..3).map(move |i| [p[i], p[j], 0.25 * sq[i] + 0.125 * sq[j]]))
            .collect(),
        vec![1.; 9],
    )
    .unwrap()
}
fn side(cut: f64) -> Surface {
    Surface::new(
        Axis::new(1, vec![0., 0., 1., 1.]).unwrap(),
        Axis::new(1, vec![-1., -1., 2., 2.]).unwrap(),
        vec![[1., cut, -1.], [cut, 1., -1.], [1., cut, 2.], [cut, 1., 2.]],
        vec![1.; 4],
    )
    .unwrap()
}
fn spec(cut: f64, delta: f64) -> ClippedOffsetSpec {
    ClippedOffsetSpec {
        cut,
        delta_mm: delta,
        mode: GraphOffsetMode::ProjectionAxis,
        tolerance_mm: 1e-6,
    }
}
#[test]
fn real_clipped_nonplanar_offset_is_seven_face_closed_shell() {
    let g = graph();
    for (cut, delta) in [(0.5, 0.25), (0.75, -0.125)] {
        let s = side(cut);
        let before = (g.clone(), s.clone());
        let r = build_clipped_offset_shell(&g, &s, spec(cut, delta)).unwrap();
        assert!(r.enclosure_verified());
        let shell = r.shell();
        assert_eq!(
            (
                shell.faces().len(),
                shell.edges().len(),
                shell.vertex_count(),
                shell.euler_characteristic(),
                shell.genus()
            ),
            (7, 15, 10, 2, 0)
        );
        let face = |id| shell.faces().iter().find(|f| f.id == id).unwrap();
        assert_eq!(face(r.original_graph_face_id()).region.surface(), &g);
        assert_eq!(face(r.original_cut_side_face_id()).region.surface(), &s);
        for id in [1, 2] {
            let f = face(id);
            assert_eq!(f.region.loops()[0].len(), 5);
            assert_eq!(
                f.region.classify([0.25, 0.25]).unwrap(),
                TrimLocation::Inside
            );
            assert_eq!(
                f.region.classify([0.99, 0.99]).unwrap(),
                TrimLocation::Outside
            );
        }
        assert_eq!(
            face(4).region.classify([(1. + cut) * 0.5, 0.5]).unwrap(),
            TrimLocation::Outside
        );
        assert_eq!(
            face(6).region.classify([(1. - cut) * 0.5, 0.5]).unwrap(),
            TrimLocation::Outside
        );
        let area = 1. - 0.5 * (1. - cut) * (1. - cut);
        let volume = area * delta.abs();
        assert_eq!(r.projected_area_mm2(), area);
        let b = r.volume_bounds_mm3();
        assert!(b[0] <= volume && volume <= b[1] && b[0] > 0.);
        assert!(b[1] - b[0] < 1e-12);
        assert!(r.trace_correspondence_stations >= 10);
        assert!(r.max_trace_correspondence_gap < 1e-8);
        for seam in &r.cut_seams {
            assert_eq!(seam.a.axis().degree(), 1);
            assert_eq!(seam.b.axis().degree(), 2);
            assert!(seam.evidence.lift_gap_bound_mm < 1e-6);
        }
        for e in shell.edges() {
            assert_ne!(e.uses[0].face_id, e.uses[1].face_id);
            assert_eq!(
                e.uses[0].vertices,
                [e.uses[1].vertices[1], e.uses[1].vertices[0]]
            );
            assert!(e.evidence.lift_gap_bound_mm < 1e-6);
        }
        let max_bound = shell
            .edges()
            .iter()
            .map(|e| e.evidence.lift_gap_bound_mm)
            .fold(0., f64::max);
        eprintln!("cut {cut}, delta {delta}: area {area}, volume {:?}, seam bound {:.6e} mm, independently traced {} stations, max UV correspondence {:.6e}",b,max_bound,r.trace_correspondence_stations,r.max_trace_correspondence_gap);
        assert_eq!((g.clone(), s), before);
    }
}
#[test]
fn wrong_original_side_and_nonseparable_graph_refuse() {
    let g = graph();
    let s = side(0.5);
    assert!(matches!(
        build_clipped_offset_shell(&g, &side(0.75), spec(0.5, 0.25)),
        Err(ClippedOffsetError::UnsupportedOriginalSide)
    ));
    let mut p = g.poles().to_vec();
    p[4][2] += 0.125;
    let bad = Surface::new(
        g.axes().0.clone(),
        g.axes().1.clone(),
        p,
        g.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        build_clipped_offset_shell(&bad, &s, spec(0.5, 0.25)),
        Err(ClippedOffsetError::UnsupportedGraph)
    ));
    assert!(matches!(
        build_clipped_offset_shell(&g, &s, spec(0., 0.25)),
        Err(ClippedOffsetError::InvalidInput)
    ));
}
