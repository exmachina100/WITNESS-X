use witness_x::{
    graph_lens::{
        certify_graph_lens, graph_lens_boolean, EmbeddedGraphLens, GraphLensBooleanError,
        GraphLensBooleanOp, GraphLensPointLocation,
    },
    nurbs::{Axis, Surface},
    sewing::{sew_closed_native_trim_shell, NativeSewArc, NativeSewFace},
    trim::{FreeTrimRegion, UvCurve},
};
fn lens(
    case: usize,
    layer: [f64; 2],
    offset: f64,
    projection_shift: f64,
    extra_lower: f64,
) -> EmbeddedGraphLens {
    let degree = 3;
    let p = degree;
    let axes = match case % 3 {
        0 => [0, 1, 2],
        1 => [2, 0, 1],
        _ => [1, 0, 2],
    };
    let forward_x = case % 4 != 0;
    let forward_y = case % 5 != 0;
    let permutation = case % 3 != 2;
    let positive = permutation == (forward_x == forward_y);
    let width = 3. * (1. + (case % 4) as f64 * 0.25);
    let height = 3. * (1. + (case % 5) as f64 * 0.25);
    let make = |upper: bool| {
        let domains = if upper {
            [[2., 7.], [-4., 3.]]
        } else {
            [[-2., 3.], [1., 5.]]
        };
        let axis = |d: usize, [a, b]: [f64; 2]| {
            Axis::new(d, [vec![a; d + 1], vec![b; d + 1]].concat()).unwrap()
        };
        let mut poles = Vec::new();
        for j in 0..=p {
            for i in 0..=p {
                let x = if forward_x { i } else { p - i };
                let y = if forward_y { j } else { p - j };
                let mut point = [0.; 3];
                point[axes[0]] = width * x as f64 / 3. + projection_shift;
                point[axes[1]] = height * y as f64 / 3.;
                point[axes[2]] = offset + (i * j) as f64 * 0.0625;
                if i > 0 && i < p && j > 0 && j < p {
                    point[axes[2]] += layer[usize::from(upper)];
                    if !upper && i == 1 && j == 1 {
                        point[axes[2]] += extra_lower;
                    }
                }
                poles.push(point);
            }
        }
        let surface = Surface::new(
            axis(p, domains[0]),
            axis(p, domains[1]),
            poles,
            vec![1.; 16],
        )
        .unwrap();
        let [[u0, u1], [v0, v1]] = domains;
        let uv = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]];
        let mut curves = vec![];
        let mut arcs = vec![];
        for k in 0..4 {
            let i = (k + if upper { 2 } else { 0 }) % 4;
            let j = (i + 1) % 4;
            curves.push(UvCurve::new(axis(1, [0., 1.]), vec![uv[i], uv[j]], vec![1.; 2]).unwrap());
            arcs.push(NativeSewArc {
                edge_id: 10 + i as u64,
                vertices: [100 + i as u64, 100 + j as u64],
            });
        }
        NativeSewFace {
            id: if upper { 42 } else { 41 },
            region: FreeTrimRegion::new(surface, curves, vec![]).unwrap(),
            reversed: if upper { !positive } else { positive },
            arcs,
        }
    };
    let shell = sew_closed_native_trim_shell(&[make(false), make(true)], 0.01).unwrap();
    certify_graph_lens(&shell, axes).unwrap()
}
fn layers(i: usize) -> ([f64; 2], [f64; 2]) {
    match i % 5 {
        0 => ([0., 3.], [2., 5.]),
        1 => ([0., 5.], [1., 3.]),
        2 => ([0., 2.], [2., 4.]),
        3 => ([0., 1.], [3., 4.]),
        _ => ([0., 4.], [0., 4.]),
    }
}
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
