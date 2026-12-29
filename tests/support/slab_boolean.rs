#[path = "graph_slab.rs"]
mod base;
pub use base::{point, quadrature, side_uv};
use witness_x::{
    graph_lens::{build_graph_slab, EmbeddedGraphSlab, GraphLensBooleanOp},
    nurbs::Surface,
};
pub fn layers(case: usize) -> ([f64; 2], [f64; 2]) {
    match case % 8 {
        0 => ([0., 3.], [2., 5.]),
        1 => ([0., 5.], [1., 3.]),
        2 => ([0., 2.], [2., 4.]),
        3 => ([0., 1.], [3., 4.]),
        4 => ([0., 4.], [0., 4.]),
        5 => ([2., 5.], [0., 3.]),
        6 => ([1., 2.], [0., 3.]),
        _ => ([3., 4.], [0., 1.]),
    }
}
pub fn slab(case: usize, layer: [f64; 2]) -> EmbeddedGraphSlab {
    let (l, u, axes) = base::fixture(case);
    let make = |s: &Surface, z: f64| {
        let mut poles = l.poles().to_vec();
        for p in &mut poles {
            p[axes[2]] += z;
        }
        Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            poles,
            s.weights().to_vec(),
        )
        .unwrap()
    };
    build_graph_slab(&make(&l, layer[0]), &make(&u, layer[1]), axes, 0.001).unwrap()
}
pub fn reference(a: [f64; 2], b: [f64; 2], op: GraphLensBooleanOp) -> Vec<[f64; 2]> {
    use GraphLensBooleanOp::*;
    let mut ends = [a[0], a[1], b[0], b[1]];
    ends.sort_by(f64::total_cmp);
    let mut out: Vec<[f64; 2]> = vec![];
    for w in ends.windows(2) {
        if w[0] == w[1] {
            continue;
        }
        let mid = w[0] + (w[1] - w[0]) * 0.5;
        let x = mid > a[0] && mid < a[1];
        let y = mid > b[0] && mid < b[1];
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
pub fn surface(s: &EmbeddedGraphSlab, face: u64) -> &Surface {
    s.shell()
        .faces()
        .iter()
        .find(|f| f.id == face)
        .unwrap()
        .region
        .surface()
}
pub fn area(s: &EmbeddedGraphSlab) -> f64 {
    let l = surface(s, s.lower_face_id());
    let [x, y, _] = s.projection_axes();
    let a = point(l, 0., 0.);
    let b = point(l, 1., 1.);
    (a[x] - b[x]).abs() * (a[y] - b[y]).abs()
}
