use witness_x::graph_lens::{
    graph_lens_boolean, GraphLensBooleanError, GraphLensBooleanOp, GraphLensPointLocation,
};
#[path = "support/graph_lens_step.rs"]
mod fixture;
use fixture::{curved_lens, layers, lens};
// Independent 1D interval regularization for the analytic fixture.
fn reference(a: [f64; 2], b: [f64; 2], op: GraphLensBooleanOp) -> Vec<[f64; 2]> {
    use GraphLensBooleanOp::*;
    let mut ends = [a[0], a[1], b[0], b[1]];
    ends.sort_by(f64::total_cmp);
    let mut out: Vec<[f64; 2]> = vec![];
    for w in ends.windows(2) {
        if w[0] == w[1] {
            continue;
        }
        let m = (w[0] + w[1]) * 0.5;
        let x = m > a[0] && m < a[1];
        let y = m > b[0] && m < b[1];
        let keep = match op {
            Union => x || y,
            Intersection => x && y,
            Difference => x && !y,
        };
        if keep {
            if let Some(last) = out.last_mut() {
                if last[1] == w[0] {
                    last[1] = w[1];
                    continue;
                }
            }
            out.push([w[0], w[1]]);
        }
    }
    out
}
#[test]
fn forty_graph_lens_pairs_regularized_union_intersection_and_difference() {
    use GraphLensBooleanOp::*;
    for i in 0..40 {
        let (la, lb) = layers(i);
        let a = lens(i, la, 0., 0., 0.);
        let b = lens(i, lb, 0., 0., 0.);
        let axes = a.projection_axes();
        let width = 3. * (1. + (i % 4) as f64 * 0.25);
        let height = 3. * (1. + (i % 5) as f64 * 0.25);
        for op in [Union, Intersection, Difference] {
            let result = graph_lens_boolean(&a, &b, op, 0.01).unwrap();
            let expected = reference(la, lb, op);
            assert_eq!(result.components.len(), expected.len(), "case {i} {op:?}");
            let [lo, hi] = result.volume_bounds_mm3;
            let volume = expected.iter().map(|w| w[1] - w[0]).sum::<f64>() * width * height / 4.;
            assert!(lo <= volume + 1e-10 && hi >= volume - 1e-10 && hi - lo < 1e-10);
            assert_eq!(result.boundary_contact_possible, expected.len() > 1);
            for (component, span) in result.components.iter().zip(&expected) {
                assert!(component.solid.enclosure_verified());
                for (source, id) in [
                    (component.lower, component.solid.lower_face_id()),
                    (component.upper, component.solid.upper_face_id()),
                ] {
                    let input = if source.operand == 0 { &a } else { &b };
                    let original = input
                        .shell()
                        .faces()
                        .iter()
                        .find(|f| f.id == source.face_id)
                        .unwrap();
                    let output = component
                        .solid
                        .shell()
                        .faces()
                        .iter()
                        .find(|f| f.id == id)
                        .unwrap();
                    assert_eq!(output.region, original.region);
                }
                // At u=v=1/2 the interior bump is (3/4)^2=9/16.
                let mut q = [0.; 3];
                q[axes[0]] = width * 0.5;
                q[axes[1]] = height * 0.5;
                q[axes[2]] = 0.140625 + (span[0] + span[1]) * 0.5 * 0.5625;
                assert_eq!(
                    component.solid.classify_point(q, 1e-6).unwrap().location,
                    GraphLensPointLocation::Inside
                );
            }
        }
    }
}
#[test]
fn separated_perimeters_have_two_independent_solids_and_no_contact() {
    use GraphLensBooleanOp::*;
    let a = lens(3, [0., 2.], 0., 0., 0.);
    let b = lens(3, [0., 2.], 4., 0., 0.);
    let result = graph_lens_boolean(&a, &b, Union, 0.01).unwrap();
    assert_eq!(result.components.len(), 2);
    assert!(!result.boundary_contact_possible);
    assert!(graph_lens_boolean(&a, &b, Intersection, 0.01)
        .unwrap()
        .components
        .is_empty());
    let r = graph_lens_boolean(&a, &b, Difference, 0.01).unwrap();
    assert_eq!(r.components.len(), 1);
    assert_eq!(
        r.components[0].solid.volume_bounds_mm3(),
        a.volume_bounds_mm3()
    );
}
#[test]
fn unproven_graph_order_and_mismatched_projection_fail_closed() {
    use GraphLensBooleanOp::*;
    let a = lens(3, [0., 3.], 0., 0., 0.);
    let b = lens(3, [1., 6.], 0., 0., 3.);
    assert!(matches!(
        graph_lens_boolean(&a, &b, Union, 0.01),
        Err(GraphLensBooleanError::IndeterminateOrder { .. })
    ));
    let b = lens(3, [1., 6.], 0., 0.5, 0.);
    assert!(matches!(
        graph_lens_boolean(&a, &b, Difference, 0.01),
        Err(GraphLensBooleanError::IncompatibleProjection)
    ));
    assert!(graph_lens_boolean(&a, &a, Union, f64::NAN).is_err());
}

#[test]
fn forty_native_boolean_pairs_export_and_reimport_certified_step_solids() {
    use witness_x::step::{export_graph_lens, StepFile};
    for i in 0..40 {
        let (la, lb) = layers(i);
        let a = curved_lens(i, la);
        let b = curved_lens(i, lb);
        for op in [
            GraphLensBooleanOp::Union,
            GraphLensBooleanOp::Intersection,
            GraphLensBooleanOp::Difference,
        ] {
            let result = graph_lens_boolean(&a, &b, op, 0.001).unwrap();
            for component in result.components {
                let source = &component.solid;
                let out = export_graph_lens(source).unwrap();
                let parsed = StepFile::parse(&out.text).unwrap();
                assert_eq!(parsed.length_scale_mm().unwrap(), 1.);
                let round = parsed
                    .graph_lens_solid(out.solid_id, source.projection_axes())
                    .unwrap();
                assert_eq!(round.volume_bounds_mm3(), source.volume_bounds_mm3());
                assert_eq!(round.shell().edges().len(), 4);
                assert_eq!(round.shell().vertex_count(), 4);
                for f in source.shell().faces() {
                    let target = round
                        .shell()
                        .faces()
                        .iter()
                        .find(|q| q.id == out.faces[&f.id])
                        .unwrap();
                    assert_eq!(target.region.surface(), f.region.surface());
                    let s = f.region.surface();
                    let t = target.region.surface();
                    for j in 0..=8 {
                        for i in 0..=8 {
                            let u = s.axes().0.domain();
                            let v = s.axes().1.domain();
                            let u = if i == 8 {
                                u[1]
                            } else {
                                u[0] + (u[1] - u[0]) * i as f64 / 8.
                            };
                            let v = if j == 8 {
                                v[1]
                            } else {
                                v[0] + (v[1] - v[0]) * j as f64 / 8.
                            };
                            assert_eq!(
                                s.jet_ordered(u, v, 1).unwrap(),
                                t.jet_ordered(u, v, 1).unwrap()
                            );
                        }
                    }
                    for a in &f.arcs {
                        let imported = parsed
                            .nurbs_pcurve(out.pcurves[&(f.id, a.edge_id)], out.edges[&a.edge_id])
                            .unwrap();
                        assert!(imported.position_bound_mm() <= 0.001);
                    }
                }
                if op == GraphLensBooleanOp::Union {
                    assert_eq!(export_graph_lens(source).unwrap(), out);
                }
            }
        }
    }
}

#[test]
fn graph_lens_step_rejects_reversed_face_and_missing_pcurve() {
    use witness_x::step::{export_graph_lens, StepFile};
    let src = curved_lens(0, [0., 3.]);
    let out = export_graph_lens(&src).unwrap();
    let parsed = StepFile::parse(&out.text).unwrap();
    let id = out.faces[&src.lower_face_id()];
    let line = out
        .text
        .lines()
        .find(|s| s.starts_with(&format!("#{id}=")))
        .unwrap();
    let reversed = if line.ends_with(".T.);") {
        line.replace(".T.);", ".F.);")
    } else {
        line.replace(".F.);", ".T.);")
    };
    let malformed = out.text.replace(line, &reversed);
    assert!(StepFile::parse(&malformed)
        .unwrap()
        .graph_lens_solid(out.solid_id, src.projection_axes())
        .is_err());
    let id = *out.pcurves.values().next().unwrap();
    let line = out
        .text
        .lines()
        .find(|s| s.starts_with(&format!("#{id}=")))
        .unwrap();
    let missing = out.text.replace(line, "");
    assert!(StepFile::parse(&missing).is_err());
    assert!(parsed.graph_lens_solid(out.solid_id, [0, 0, 2]).is_err());
}
