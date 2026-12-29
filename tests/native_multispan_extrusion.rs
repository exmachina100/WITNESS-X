use witness_x::{
    graph_lens::{
        extrude_native_multispan_sketch, NativePlanarExtrusionError, NativePlanarExtrusionSpec,
    },
    nurbs::{Axis, Surface},
    trim::UvCurve,
};
fn source() -> (Surface, UvCurve, NativePlanarExtrusionSpec) {
    let axis = Axis::new(1, vec![-6., -6., 6., 6.]).unwrap();
    let sf = Surface::new(
        axis.clone(),
        axis,
        vec![[-6., -6., 2.], [6., -6., 2.], [-6., 6., 2.], [6., 6., 2.]],
        vec![1.; 4],
    )
    .unwrap();
    let c = UvCurve::new(
        Axis::new(2, vec![-3., -3., -3., 0., 0., 2., 2., 5., 5., 9., 9., 9.]).unwrap(),
        vec![
            [3., 0.],
            [3., 2.],
            [0., 2.],
            [-3., 2.],
            [-3., 0.],
            [-3., -2.],
            [0., -2.],
            [3., -2.],
            [3., 0.],
        ],
        vec![0.5, 0.5, 1., 0.5, 0.5, 0.5, 1., 0.5, 0.5],
    )
    .unwrap();
    let spec = NativePlanarExtrusionSpec {
        axes: [0, 1, 2],
        uv_signs: [1, 1],
        signed_distance_mm: 5.,
        interior_witness_uv: [0., 0.],
        position_tolerance_mm: 1e-6,
        jet_tolerance_mm_per_native_parameter: 1e-8,
        volume_relative_tolerance: 1e-3,
        max_area_subdivision_depth: 16,
    };
    (sf, c, spec)
}
#[test]
fn true_original_single_multispan_native_ellipse_extrudes_closed_solid() {
    let (sf, c, spec) = source();
    let q = extrude_native_multispan_sketch(&sf, std::slice::from_ref(&c), spec).unwrap();
    assert_eq!(q.original_outer_sketch, vec![c]);
    assert_eq!(q.original_support, sf);
    assert_eq!(q.side_sources.len(), 4);
    assert_eq!(q.extrusion.shell().faces().len(), 6);
    assert_eq!(q.extrusion.shell().edges().len(), 12);
    assert_eq!(q.extrusion.shell().vertex_count(), 8);
    for (i, m) in q.side_sources.iter().enumerate() {
        assert_eq!(m.original_curve_index, 0);
        assert_eq!(m.original_span_index, i);
    }
    let vol = std::f64::consts::PI * 3. * 2. * 5.;
    let bounds = q.extrusion.volume_bounds_mm3();
    assert!(bounds[0] <= vol && vol <= bounds[1]);
    assert!(q.maximum_original_position_gap_mm < 1e-10 && q.maximum_original_first_jet_gap < 1e-10);
    println!("actual original one 4-span native rational ellipse, closed 6F12E8V, {} original unsplit positions gap {:.6e} mm, {} original unsplit jets gap {:.6e}, analytic volume {vol:.12} in {bounds:?}",q.actual_original_position_stations,q.maximum_original_position_gap_mm,q.actual_original_first_jet_stations,q.maximum_original_first_jet_gap);
}
#[test]
fn unsupported_non_bezier_native_knot_multiplicity_refuses() {
    let (sf, c, spec) = source();
    let axis = Axis::new(2, vec![-3., -3., -3., 0., 1., 2., 3., 4., 5., 9., 9., 9.]).unwrap();
    let c = UvCurve::new(axis, c.poles().to_vec(), c.weights().to_vec()).unwrap();
    assert!(matches!(
        extrude_native_multispan_sketch(&sf, &[c], spec),
        Err(NativePlanarExtrusionError::UnsupportedArc { .. })
    ));
}
