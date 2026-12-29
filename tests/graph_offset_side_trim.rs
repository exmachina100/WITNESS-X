use witness_x::{
    graph_lens::{
        trim_offset_graph_against_side, GraphOffsetMode, GraphSlabOffsetError, OffsetSideTrimError,
        OffsetSideTrimSpec, OffsetTrimKeep,
    },
    intersection::{OpenPcurveOptions, PcurveOptions, TraceAxis, TraceOptions},
    nurbs::{Axis, Surface},
    trim::TrimLocation,
};
fn sources() -> (Surface, Surface) {
    let quadratic = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let linear = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    let p = [0., 0.5, 1.];
    let q = [0., 0., 1.];
    let graph = Surface::new(
        quadratic.clone(),
        quadratic,
        (0..3)
            .flat_map(|j| (0..3).map(move |i| [p[i], p[j], 0.25 * (q[i] + q[j])]))
            .collect(),
        vec![1.; 9],
    )
    .unwrap();
    let side = Surface::new(
        linear.clone(),
        linear,
        vec![[0.5, 0., -1.], [0.5, 1., -1.], [0.5, 0., 1.], [0.5, 1., 1.]],
        vec![1.; 4],
    )
    .unwrap();
    (graph, side)
}
fn spec(delta: f64, reverse: bool) -> OffsetSideTrimSpec {
    let start = if reverse { 1. } else { 0. };
    let z = 0.25 * (0.25 + start * start) + delta;
    OffsetSideTrimSpec {
        projection_axes: [0, 1, 2],
        delta_mm: delta,
        mode: GraphOffsetMode::ProjectionAxis,
        seed: [0.5, start, start, (z + 1.) / 2.],
        gauge: TraceAxis::AV,
        target: 1. - start,
        keep_offset: OffsetTrimKeep::Lower,
        keep_side: OffsetTrimKeep::Upper,
        options: OpenPcurveOptions {
            trace: TraceOptions {
                max_step: 0.2,
                ..TraceOptions::default()
            },
            curves: PcurveOptions {
                tolerance_mm: 1e-6,
                max_segments: 128,
                ..PcurveOptions::default()
            },
        },
    }
}
#[test]
fn actual_curved_directional_offset_and_original_side_are_trimmed() {
    let (a, b) = sources();
    let original = (a.clone(), b.clone());
    for (delta, reverse) in [(0.125, false), (-0.125, true)] {
        let r = trim_offset_graph_against_side(&a, &b, spec(delta, reverse))
            .unwrap_or_else(|e| panic!("delta {delta}, reverse {reverse}: {e:?}"));
        let sheet = r.selected_offset_region();
        let side = r.selected_original_side_region();
        assert_eq!(side.surface(), &b);
        assert_eq!(sheet.surface().axes(), a.axes());
        assert_eq!(sheet.classify([0.2, 0.37]).unwrap(), TrimLocation::Inside);
        assert_eq!(sheet.classify([0.8, 0.37]).unwrap(), TrimLocation::Outside);
        assert_eq!(side.classify([0.37, 0.9]).unwrap(), TrimLocation::Inside);
        assert_eq!(side.classify([0.37, 0.1]).unwrap(), TrimLocation::Outside);
        assert_eq!(r.off_grid_stations, 7 * r.intersection.segments.len());
        assert!(r.max_original_translation_gap_mm < 1e-12);
        assert!(r.max_original_side_lift_gap_mm < 1e-8);
        eprintln!("offset {delta} reverse {reverse}: {} spans, {} off-grid stations, original translation {:.6e} mm, original side {:.6e} mm, full lift bound {:.6e} mm", r.intersection.segments.len(), r.off_grid_stations, r.max_original_translation_gap_mm, r.max_original_side_lift_gap_mm, r.intersection.max_lift_gap_bound_mm);
        for (i, segment) in r.intersection.segments.iter().enumerate() {
            let [lo, hi] = segment.a.axis().domain();
            let t = lo + 0.413 * (hi - lo);
            let u = segment.a.jet(t).unwrap()[0];
            let v = segment.b.jet(t).unwrap()[0];
            let mut p = a.jet_ordered(u[0], u[1], 0).unwrap()[0][0];
            p[2] += delta;
            let q = b.jet_ordered(v[0], v[1], 0).unwrap()[0][0];
            let gap = p
                .into_iter()
                .zip(q)
                .fold(0.0_f64, |d, (x, y)| d.hypot(x - y));
            assert!(gap < r.partition.evidence[i].lift_gap_bound_mm);
        }
    }
    assert_eq!((a, b), original);
}
#[test]
fn curved_normal_or_nonintersecting_side_is_refused() {
    let (a, b) = sources();
    let mut request = spec(0.125, false);
    request.mode = GraphOffsetMode::AxisAlignedNormal;
    assert!(matches!(
        trim_offset_graph_against_side(&a, &b, request),
        Err(OffsetSideTrimError::Offset(
            GraphSlabOffsetError::UnsupportedNormal
        ))
    ));
    let far = Surface::new(
        b.axes().0.clone(),
        b.axes().1.clone(),
        b.poles().iter().map(|p| [2., p[1], p[2]]).collect(),
        b.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        trim_offset_graph_against_side(&a, &far, spec(0.125, false)),
        Err(OffsetSideTrimError::Trace(_))
    ));
}

#[test]
fn curved_original_side_is_not_replaced_by_a_plane() {
    let (a, _) = sources();
    let u = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let v = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    let x = [0.375, 0.375, 0.625];
    let ys = [0., 0.5, 1.];
    let b = Surface::new(
        u,
        v,
        (0..2)
            .flat_map(|j| (0..3).map(move |i| [x[i], ys[i], -1. + 2. * j as f64]))
            .collect(),
        vec![1.; 6],
    )
    .unwrap();
    let mut request = spec(0.125, false);
    request.seed = [0.375, 0., 0., (1. + 0.25 * 0.375_f64.powi(2) + 0.125) / 2.];
    let r = trim_offset_graph_against_side(&a, &b, request).unwrap();
    assert_eq!(r.selected_original_side_region().surface(), &b);
    assert!(r.intersection.refinement_samples > 0);
    for s in &r.intersection.segments {
        let [lo, hi] = s.a.axis().domain();
        let t = lo + 0.317 * (hi - lo);
        let u = s.a.jet(t).unwrap()[0];
        assert!((u[0] - (0.375 + 0.25 * u[1] * u[1])).abs() < 1e-6);
    }
    assert!(r.max_original_side_lift_gap_mm < 1e-6);
    eprintln!("curved side: {} spans, {} off-grid stations, {} refinement solves, original translation {:.6e} mm, original side {:.6e} mm, lift bound {:.6e} mm",r.intersection.segments.len(),r.off_grid_stations,r.intersection.refinement_samples,r.max_original_translation_gap_mm,r.max_original_side_lift_gap_mm,r.intersection.max_lift_gap_bound_mm);
}
