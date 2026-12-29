use std::time::Instant;
use witness_x::{
    graph_lens::{
        certify_graph_lens, graph_lens_boolean, EmbeddedGraphLens, GraphLensBooleanOp,
        GraphLensPointLocation,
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
#[derive(Default)]
struct Evidence {
    cases: usize,
    operations: usize,
    bodies: usize,
    empty: usize,
    contact: usize,
    max_relative_volume_width: f64,
    max_absolute_reference_error: f64,
}
fn trial() -> Evidence {
    use GraphLensBooleanOp::*;
    let mut e = Evidence::default();
    for i in 0..40 {
        let (la, lb) = layers(i);
        let a = lens(i, la, 0., 0., 0.);
        let b = lens(i, lb, 0., 0., 0.);
        let width = 3. * (1. + (i % 4) as f64 * 0.25);
        let height = 3. * (1. + (i % 5) as f64 * 0.25);
        let axes = a.projection_axes();
        for op in [Union, Intersection, Difference] {
            let r = graph_lens_boolean(&a, &b, op, 0.01).unwrap();
            let expected = reference(la, lb, op);
            assert_eq!(r.components.len(), expected.len());
            assert_eq!(r.boundary_contact_possible, expected.len() > 1);
            let [lo, hi] = r.volume_bounds_mm3;
            let v = expected.iter().map(|w| w[1] - w[0]).sum::<f64>() * width * height / 4.;
            assert!(lo <= v + 1e-10 && hi >= v - 1e-10);
            if v > 0. {
                e.max_relative_volume_width = e.max_relative_volume_width.max((hi - lo) / v);
            } else {
                e.empty += 1;
                assert_eq!([lo, hi], [0., 0.]);
            }
            e.max_absolute_reference_error = e
                .max_absolute_reference_error
                .max((lo + (hi - lo) * 0.5 - v).abs());
            if r.boundary_contact_possible {
                e.contact += 1;
            }
            for (component, span) in r.components.iter().zip(&expected) {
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
                let mut q = [0.; 3];
                q[axes[0]] = width * 0.5;
                q[axes[1]] = height * 0.5;
                q[axes[2]] = 0.140625 + (span[0] + span[1]) * 0.5 * 0.5625;
                assert_eq!(
                    component.solid.classify_point(q, 1e-6).unwrap().location,
                    GraphLensPointLocation::Inside
                );
                e.bodies += 1;
            }
            e.operations += 1;
        }
        e.cases += 1;
    }
    e
}
fn main() {
    for _ in 0..3 {
        trial();
    }
    let mut e = Evidence::default();
    let mut times = Vec::new();
    for _ in 0..10 {
        let t = Instant::now();
        e = trial();
        times.push(t.elapsed().as_secs_f64() * 1000.);
    }
    times.sort_by(f64::total_cmp);
    println!("SOLID-BOOL001 native_lens_pairs={} operations={} certified_output_components={} empty_results={} contact_flagged_results={} max_relative_volume_width={:.12e} max_absolute_reference_error_mm3={:.12e} warmups=3 trials=10 median_ms={:.6} p95_nearest_rank_ms={:.6}",e.cases,e.operations,e.bodies,e.empty,e.contact,e.max_relative_volume_width,e.max_absolute_reference_error,(times[4]+times[5])*0.5,times[9]);
}
