use witness_x::{
    graph_lens::{certify_graph_lens, EmbeddedGraphLens},
    nurbs::{Axis, Surface},
    sewing::{sew_closed_native_trim_shell, NativeSewArc, NativeSewFace},
    trim::{FreeTrimRegion, UvCurve},
};
pub fn lens(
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
pub fn layers(i: usize) -> ([f64; 2], [f64; 2]) {
    match i % 5 {
        0 => ([0., 3.], [2., 5.]),
        1 => ([0., 5.], [1., 3.]),
        2 => ([0., 2.], [2., 4.]),
        3 => ([0., 1.], [3., 4.]),
        _ => ([0., 4.], [0., 4.]),
    }
}
// A shared nonlinear boundary height makes the exported world curves
// genuinely curved, rather than merely polynomial straight edges.
pub fn curved_lens(case: usize, layers: [f64; 2]) -> EmbeddedGraphLens {
    let original = lens(case, layers, case as f64 * 0.125, 0., 0.);
    let axes = original.projection_axes();
    let faces: Vec<_> = original
        .shell()
        .faces()
        .iter()
        .map(|f| {
            let s = f.region.surface();
            let mut poles = s.poles().to_vec();
            for (i, p) in poles.iter_mut().enumerate() {
                p[axes[2]] += ((i % 4).pow(2) + (i / 4).pow(2)) as f64 * 0.03125;
            }
            NativeSewFace {
                id: f.id,
                region: FreeTrimRegion::new(
                    Surface::new(
                        s.axes().0.clone(),
                        s.axes().1.clone(),
                        poles,
                        s.weights().to_vec(),
                    )
                    .unwrap(),
                    f.region.loops()[0].clone(),
                    vec![],
                )
                .unwrap(),
                arcs: f.arcs.clone(),
                reversed: f.reversed,
            }
        })
        .collect();
    certify_graph_lens(&sew_closed_native_trim_shell(&faces, 0.001).unwrap(), axes).unwrap()
}
