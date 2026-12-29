use witness_x::{
    graph_lens::{certify_graph_lens, EmbeddedGraphLens},
    nurbs::{Axis, Surface},
    sewing::{sew_closed_native_trim_shell, NativeSewArc, NativeSewFace},
    trim::{FreeTrimRegion, UvCurve},
};

pub fn lens(case: usize) -> EmbeddedGraphLens {
    let [p, q] = [
        [4, 4],
        [4, 5],
        [5, 4],
        [5, 5],
        [4, 6],
        [6, 4],
        [5, 6],
        [6, 5],
        [6, 6],
        [3, 6],
    ][case % 10];
    let axes = [
        [0, 1, 2],
        [1, 2, 0],
        [2, 0, 1],
        [1, 0, 2],
        [0, 2, 1],
        [2, 1, 0],
    ][case % 6];
    let fx = case % 4 != 0;
    let fy = case % 5 != 0;
    let parity = (usize::from(axes[0] > axes[1])
        + usize::from(axes[0] > axes[2])
        + usize::from(axes[1] > axes[2]))
        % 2
        == 0;
    let positive = parity == (fx == fy);
    let axis = |d: usize, [a, b]: [f64; 2]| {
        Axis::new(d, [vec![a; d + 1], vec![b; d + 1]].concat()).unwrap()
    };
    let make = |upper: bool| {
        let shift = case as f64 * 0.125;
        let d = if upper {
            [[2. + shift, 7. + shift], [-4., 3.]]
        } else {
            [[-2., 3.], [1. + shift, 5. + shift]]
        };
        let mut poles = Vec::new();
        for j in 0..=q {
            for i in 0..=p {
                let x = if fx { i } else { p - i };
                let y = if fy { j } else { q - j };
                let mut point = [0.; 3];
                // Strict nonlinear, separable world projection; dyadic controls.
                point[axes[0]] = x as f64 * 0.5 + (x * x) as f64 * 0.03125 + shift;
                point[axes[1]] = y as f64 * 0.75 + (y * y) as f64 * 0.015625 - shift;
                // True curved perimeter, with a same-sign interior separation.
                point[axes[2]] = (i * i + j * j + i * j) as f64 * 0.03125 + shift;
                if i > 0 && i < p && j > 0 && j < q && upper {
                    point[axes[2]] += 1. + (case % 7) as f64 * 0.125 + (i + j) as f64 * 0.03125;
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
            // Use distinct original pcurve parameter domains and ring orders.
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
    certify_graph_lens(
        &sew_closed_native_trim_shell(&[make(false), make(true)], 0.001).unwrap(),
        axes,
    )
    .unwrap()
}
