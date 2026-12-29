use witness_x::{
    brep_boolean::{
        classify_ordered_graph_lens_parts, make_ordered_graph_lens_parts,
        reconstruct_native_boolean_shell, reconstruct_ordered_graph_lens_boolean,
        NativeBooleanArcOrigin, NativeBooleanOperation, NativeBooleanPartLocation,
        NativeBooleanReconstructionError,
    },
    graph_lens::{graph_lens_boolean, EmbeddedGraphLens, GraphLensBooleanOp},
    trim::TrimLocation,
};
#[path = "support/graph_lens_step.rs"]
mod fixture;
use fixture::{curved_lens, layers, lens};

fn gap(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.into_iter()
        .zip(b)
        .fold(0.0_f64, |m, (x, y)| m.hypot(x - y))
}
fn native_pair(case: usize) -> [EmbeddedGraphLens; 2] {
    let (a, b) = layers(0);
    [curved_lens(case, a), curved_lens(case, b)]
}

#[test]
fn actual_curved_original_partitions_reconstruct_union_intersection_and_difference() {
    use NativeBooleanOperation::*;
    for (case, grid) in [(0, [2, 2]), (7, [4, 2])] {
        let [a, b] = native_pair(case);
        let parts = make_ordered_graph_lens_parts(&a, &b, grid).unwrap();
        let cells = grid[0] * grid[1];
        assert_eq!(parts.len(), 4 * cells);
        let validated = classify_ordered_graph_lens_parts(&a, &b, &parts, 0.001).unwrap();
        assert_eq!(validated.coverage().len(), 4);
        assert!(validated
            .coverage()
            .iter()
            .all(|c| c.part_count == cells && c.cell_count == cells));
        for shell in validated.split_operands() {
            assert_eq!(shell.faces().len(), 2 * cells);
            assert_eq!(shell.euler_characteristic(), 2);
            assert!(!shell.enclosure_verified());
        }
        let operands = [&a, &b];
        let mut lineage_uv_gap = 0.0_f64;
        let mut lineage_stations = 0;
        for p in validated.parts() {
            let f = &p.part.face;
            let src = p.part.source;
            let original = operands[src.operand]
                .shell()
                .faces()
                .iter()
                .find(|f| f.id == src.face_id)
                .unwrap();
            assert_eq!(f.region.surface(), original.region.surface());
            assert_eq!(f.reversed, original.reversed);
            let role_upper = src.face_id == operands[src.operand].upper_face_id();
            let expected = if (src.operand == 0 && role_upper) || (src.operand == 1 && !role_upper)
            {
                NativeBooleanPartLocation::Inside
            } else {
                NativeBooleanPartLocation::Outside
            };
            assert_eq!(p.relation.location, expected);
            assert!(p.relation.min_nonzero_coefficient_gap_mm > 0.);
            for (i, ev) in p.arcs.iter().enumerate() {
                let c = &f.region.loops()[0][i];
                assert_eq!(c.poles(), ev.native_uv);
                if let NativeBooleanArcOrigin::OriginalBoundary {
                    source_edge_id,
                    original_arc_index,
                    source_parameters,
                    source_vertices,
                } = ev.origin
                {
                    let original_curve = &original.region.loops()[0][original_arc_index];
                    let original_arc = original.arcs[original_arc_index];
                    assert_eq!(source_edge_id, original_arc.edge_id);
                    let [lo, hi] = original_curve.axis().domain();
                    for (k, vertex) in source_vertices.into_iter().enumerate() {
                        if let Some(id) = vertex {
                            assert_eq!(
                                id,
                                original_arc.vertices[usize::from(source_parameters[k] == hi)]
                            );
                            assert!([lo, hi].contains(&source_parameters[k]));
                        }
                    }
                    for t in [0., 0.13, 0.5, 0.83, 1.] {
                        let x = c.jet(t).unwrap()[0];
                        let s = source_parameters[0]
                            + (source_parameters[1] - source_parameters[0]) * t;
                        let y = original_curve.jet(s).unwrap()[0];
                        lineage_uv_gap = lineage_uv_gap.max((x[0] - y[0]).hypot(x[1] - y[1]));
                        lineage_stations += 1;
                    }
                }
            }
        }
        assert!(lineage_uv_gap < 1e-12);
        assert!(lineage_stations > 0);
        for (op, analytic_multiplier, old_op) in [
            (Union, 5., GraphLensBooleanOp::Union),
            (Intersection, 1., GraphLensBooleanOp::Intersection),
            (Difference, 2., GraphLensBooleanOp::Difference),
        ] {
            let assembly = reconstruct_native_boolean_shell(&validated, op, 0.001).unwrap();
            assert!(!assembly.enclosure_verified()); // abstract generic sewing only
            let embedded =
                reconstruct_ordered_graph_lens_boolean(&a, &b, &parts, op, 0.001).unwrap();
            assert!(embedded.enclosure_verified());
            assert_eq!(embedded.assembly(), &assembly);
            let shell = embedded.shell();
            assert_eq!(shell.faces().len(), 2 * cells);
            assert_eq!(shell.euler_characteristic(), 2);
            assert_eq!(shell.genus(), 0);
            assert_eq!(shell.vertex_count(), 2 + 2 * cells);
            assert_eq!(shell.edges().len(), 4 * cells);
            let reference = graph_lens_boolean(&a, &b, old_op, 0.001).unwrap();
            let c = &reference.components[0];
            assert_eq!(embedded.volume_bounds_mm3(), c.solid.volume_bounds_mm3());
            let width = 3. * (1. + (case % 4) as f64 * 0.25);
            let height = 3. * (1. + (case % 5) as f64 * 0.25);
            let exact = analytic_multiplier * width * height / 4.;
            let [lo, hi] = embedded.volume_bounds_mm3();
            assert!(lo <= exact + 1e-12 && hi >= exact - 1e-12 && hi - lo < 1e-10);
            let expected = [c.lower, c.upper];
            for (r, s) in embedded.source_faces().iter().zip(expected) {
                assert_eq!((r.operand, r.face_id), (s.operand, s.face_id));
            }
            let mut source_samples = 0;
            for f in shell.faces() {
                let s = assembly.face_source(f.id).unwrap();
                let original = operands[s.source.operand]
                    .shell()
                    .faces()
                    .iter()
                    .find(|f| f.id == s.source.face_id)
                    .unwrap();
                assert_eq!(f.region.surface(), original.region.surface());
                assert_eq!(f.reversed, original.reversed ^ s.reversed_from_source);
                assert_eq!(
                    s.reversed_from_source,
                    op == Difference && s.source.operand == 1
                );
                let bounds: [[f64; 2]; 2] = std::array::from_fn(|k| {
                    [
                        f.region.loops()[0]
                            .iter()
                            .map(|c| c.poles()[0][k])
                            .fold(f64::INFINITY, f64::min),
                        f.region.loops()[0]
                            .iter()
                            .map(|c| c.poles()[0][k])
                            .fold(f64::NEG_INFINITY, f64::max),
                    ]
                });
                for j in [0.17, 0.53, 0.81] {
                    for i in [0.23, 0.57, 0.89] {
                        let uv = [
                            bounds[0][0] + (bounds[0][1] - bounds[0][0]) * i,
                            bounds[1][0] + (bounds[1][1] - bounds[1][0]) * j,
                        ];
                        assert_eq!(f.region.classify(uv).unwrap(), TrimLocation::Inside);
                        assert_eq!(original.region.classify(uv).unwrap(), TrimLocation::Inside);
                        assert_eq!(
                            f.region.surface().jet_ordered(uv[0], uv[1], 1).unwrap(),
                            original
                                .region
                                .surface()
                                .jet_ordered(uv[0], uv[1], 1)
                                .unwrap()
                        );
                        source_samples += 1;
                    }
                }
            }
            let mut edge_gap = 0.0_f64;
            let mut edge_stations = 0;
            let mut max_bound = 0.0_f64;
            for edge in shell.edges() {
                let es = assembly.edge_sources(edge.id).unwrap();
                assert_eq!(es.len(), 2);
                let [u, v] = edge.uses;
                assert_eq!(u.vertices, [v.vertices[1], v.vertices[0]]);
                let fa = shell.faces().iter().find(|f| f.id == u.face_id).unwrap();
                let fb = shell.faces().iter().find(|f| f.id == v.face_id).unwrap();
                let ca = &fa.region.loops()[0][u.arc_index];
                let cb = &fb.region.loops()[0][v.arc_index];
                let rev = fa.arcs[u.arc_index].vertices != fb.arcs[v.arc_index].vertices;
                for t in [0., 0.11, 0.29, 0.5, 0.71, 0.89, 1.] {
                    let uv = ca.jet(t).unwrap()[0];
                    let vv = cb.jet(if rev { 1. - t } else { t }).unwrap()[0];
                    let x = fa.region.surface().jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                    let y = fb.region.surface().jet_ordered(vv[0], vv[1], 0).unwrap()[0][0];
                    edge_gap = edge_gap.max(gap(x, y));
                    edge_stations += 1;
                }
                max_bound = max_bound.max(edge.evidence.lift_gap_bound_mm);
            }
            assert!(edge_gap < 1e-12 && max_bound <= 0.001);
            println!("case={case} {op:?}; actual F/E/V={}/{}/{} Euler={} source_samples={source_samples} original_boundary_stations={lineage_stations} original_uv_gap={lineage_uv_gap:e} paired_stations={edge_stations} paired_gap_mm={edge_gap:e} whole_span_bound_mm={max_bound:e} volume=[{lo:.17e},{hi:.17e}]",shell.faces().len(),shell.edges().len(),shell.vertex_count(),shell.euler_characteristic());
        }
    }
}

#[test]
fn invalid_native_cover_source_orientation_and_lineage_fail_before_selection() {
    use NativeBooleanReconstructionError::*;
    let [a, b] = native_pair(0);
    let parts = make_ordered_graph_lens_parts(&a, &b, [2, 2]).unwrap();
    let mut missing = parts.clone();
    missing.remove(0);
    assert!(matches!(
        classify_ordered_graph_lens_parts(&a, &b, &missing, 0.001),
        Err(Coverage(_))
    ));
    let mut overlap = parts.clone();
    let mut copy = overlap[0].clone();
    copy.face.id = 9999;
    overlap.push(copy);
    assert!(matches!(
        classify_ordered_graph_lens_parts(&a, &b, &overlap, 0.001),
        Err(Coverage(_))
    ));
    let mut wrong = parts.clone();
    wrong[0].source.operand = 1;
    assert!(matches!(
        classify_ordered_graph_lens_parts(&a, &b, &wrong, 0.001),
        Err(InvalidPart(_))
    ));
    let mut reversed = parts.clone();
    reversed[0].face.reversed = !reversed[0].face.reversed;
    assert!(matches!(
        classify_ordered_graph_lens_parts(&a, &b, &reversed, 0.001),
        Err(InvalidPart(_))
    ));
    let mut broken = parts.clone();
    broken[0].face.arcs[0].edge_id = 9999;
    assert!(matches!(
        classify_ordered_graph_lens_parts(&a, &b, &broken, 0.001),
        Err(Lineage { .. })
    ));
    let validated = classify_ordered_graph_lens_parts(&a, &b, &parts, 0.001).unwrap();
    assert_eq!(
        reconstruct_native_boolean_shell(&validated, NativeBooleanOperation::Union, 0.01),
        Err(InvalidInput)
    );
}

#[test]
fn coincident_unresolved_incompatible_empty_and_multicomponent_refuse() {
    use NativeBooleanOperation::*;
    use NativeBooleanReconstructionError::*;
    let [a, _] = native_pair(0);
    assert!(matches!(
        make_ordered_graph_lens_parts(&a, &a, [2, 2]),
        Err(Coincident(_))
    ));
    let a = lens(3, [0., 3.], 0., 0., 0.);
    let b = lens(3, [1., 6.], 0., 0., 3.);
    assert!(matches!(
        make_ordered_graph_lens_parts(&a, &b, [2, 2]),
        Err(Unresolved(_))
    ));
    let b = lens(3, [1., 6.], 0., 0.5, 0.);
    assert_eq!(
        make_ordered_graph_lens_parts(&a, &b, [2, 2]),
        Err(IncompatibleProjection)
    );
    let b = lens(3, [1., 6.], 1., 0., 0.);
    assert_eq!(
        make_ordered_graph_lens_parts(&a, &b, [2, 2]),
        Err(IncompatibleBoundary)
    );
    let a = curved_lens(0, [0., 1.]);
    let b = curved_lens(0, [3., 4.]);
    let parts = make_ordered_graph_lens_parts(&a, &b, [2, 2]).unwrap();
    let c = classify_ordered_graph_lens_parts(&a, &b, &parts, 0.001).unwrap();
    assert_eq!(
        reconstruct_native_boolean_shell(&c, Intersection, 0.001),
        Err(EmptyResult)
    );
    assert!(matches!(
        reconstruct_native_boolean_shell(&c, Union, 0.001),
        Err(Sewing { .. })
    ));
    // A−B has two components with a shared lower-dimensional perimeter.
    // It must not be emitted as one apparently closed solid.
    let a = curved_lens(0, [0., 5.]);
    let b = curved_lens(0, [1., 3.]);
    let parts = make_ordered_graph_lens_parts(&a, &b, [2, 2]).unwrap();
    assert!(matches!(
        reconstruct_ordered_graph_lens_boolean(&a, &b, &parts, Difference, 0.001),
        Err(Sewing { .. } | NonSingleComponent)
    ));
}
