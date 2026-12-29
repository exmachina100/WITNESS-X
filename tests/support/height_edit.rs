use witness_x::{
    graph_lens::{certify_graph_lens, EmbeddedGraphLens, GraphLensHeightEdit},
    nurbs::{Axis, Surface},
    sewing::{sew_closed_native_trim_shell, NativeSewArc, NativeSewFace},
    trim::{FreeTrimRegion, UvCurve},
};
pub fn fixture(case: usize) -> (EmbeddedGraphLens, GraphLensHeightEdit, f64) {
    let order = case % 3;
    let p = 2 * order + 2 + usize::from(order < 2 && case % 2 == 0);
    let q = 2 * order + 2 + usize::from(order < 2 && case % 4 == 0);
    let axes = [
        [0, 1, 2],
        [1, 2, 0],
        [2, 0, 1],
        [1, 0, 2],
        [0, 2, 1],
        [2, 1, 0],
    ][case % 6];
    let forward_x = case % 4 != 0;
    let forward_y = case % 5 != 0;
    let positive = ((usize::from(axes[0] > axes[1])
        + usize::from(axes[0] > axes[2])
        + usize::from(axes[1] > axes[2]))
        % 2
        == 0)
        == (forward_x == forward_y);
    let shift = case as f64 * 0.125;
    let axis = |d: usize, [a, b]: [f64; 2]| {
        Axis::new(d, [vec![a; d + 1], vec![b; d + 1]].concat()).unwrap()
    };
    let make = |upper: bool| {
        let d = if upper {
            [[2. + shift, 7. + shift], [-4., 3.]]
        } else {
            [[-2., 3.], [1. + shift, 5. + shift]]
        };
        let mut poles = Vec::new();
        for j in 0..=q {
            for i in 0..=p {
                let x = if forward_x { i } else { p - i };
                let y = if forward_y { j } else { q - j };
                let mut point = [0.; 3];
                point[axes[0]] = x as f64 * 0.5 + shift;
                point[axes[1]] = y as f64 * 0.75 - shift;
                point[axes[2]] = (i * i + j * j + i * j) as f64 * 0.03125 + shift;
                if i > 0 && i < p && j > 0 && j < q && upper {
                    point[axes[2]] += 3. + (case % 7) as f64 * 0.125;
                }
                poles.push(point);
            }
        }
        let s = Surface::new(
            axis(p, d[0]),
            axis(q, d[1]),
            poles,
            vec![1.; (p + 1) * (q + 1)],
        )
        .unwrap();
        let [[u0, u1], [v0, v1]] = d;
        let uv = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]];
        let mut arcs = Vec::new();
        let mut curves = Vec::new();
        for k in 0..4 {
            let i = (k + if upper { 2 } else { 0 }) % 4;
            let j = (i + 1) % 4;
            curves.push(
                UvCurve::new(
                    axis(1, [shift, shift + 2.]),
                    vec![uv[i], uv[j]],
                    vec![1.; 2],
                )
                .unwrap(),
            );
            arcs.push(NativeSewArc {
                edge_id: 10 + i as u64,
                vertices: [100 + i as u64, 100 + j as u64],
            });
        }
        NativeSewFace {
            id: if upper { 42 } else { 41 },
            region: FreeTrimRegion::new(s, curves, vec![]).unwrap(),
            reversed: if upper { !positive } else { positive },
            arcs,
        }
    };
    let solid = certify_graph_lens(
        &sew_closed_native_trim_shell(&[make(false), make(true)], 0.001).unwrap(),
        axes,
    )
    .unwrap();
    let upper = case % 2 == 0;
    let delta = if case % 4 < 2 { 0.25 } else { -0.5 };
    let edit = GraphLensHeightEdit {
        face_id: if upper {
            solid.upper_face_id()
        } else {
            solid.lower_face_id()
        },
        u: order + 1,
        v: order + 1,
        displacement_mm: delta,
        locked_order: order,
        tolerance_mm: 0.001,
    };
    let expected_delta = if upper { delta } else { -delta } * (p as f64 * 0.5) * (q as f64 * 0.75)
        / ((p + 1) * (q + 1)) as f64;
    (solid, edit, expected_delta)
}
