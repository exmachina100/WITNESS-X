use witness_x::{
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, TrimBoundaryPoint, UvCurve},
};
fn bezier(p: usize, domain: [f64; 2]) -> Axis {
    Axis::new(p, [vec![domain[0]; p + 1], vec![domain[1]; p + 1]].concat()).unwrap()
}
fn curve(a: [f64; 2], m: [f64; 2], b: [f64; 2], w: f64, domain: [f64; 2]) -> UvCurve {
    UvCurve::new(bezier(2, domain), vec![a, m, b], vec![1., w, 1.]).unwrap()
}
fn curved_ring(
    vertices: [[f64; 2]; 4],
    controls: [[f64; 2]; 4],
    weights: [f64; 4],
) -> Vec<UvCurve> {
    let domains = [[2., 6.], [-4., 2.], [10., 14.], [1., 11.]];
    (0..4)
        .map(|i| {
            curve(
                vertices[i],
                controls[i],
                vertices[(i + 1) % 4],
                weights[i],
                domains[i],
            )
        })
        .collect()
}
fn hole(center: [f64; 2], r: f64) -> Vec<UvCurve> {
    let [x, y] = center;
    curved_ring(
        [[x - r, y], [x, y - r], [x + r, y], [x, y + r]],
        [
            [x - r, y - r],
            [x + r, y - r],
            [x + r, y + r],
            [x - r, y + r],
        ],
        [0.75; 4],
    )
}
pub fn source() -> FreeTrimRegion {
    let mut poles = vec![];
    for (j, y) in [0., 5., 10.].into_iter().enumerate() {
        for (i, x) in [0., 5., 10.].into_iter().enumerate() {
            poles.push([x, y, 0.04 * x + 0.07 * y + 0.22 * ((i * j) % 3) as f64]);
        }
    }
    let s = Surface::new(
        bezier(2, [0., 10.]),
        bezier(2, [0., 10.]),
        poles,
        vec![1., 0.8, 1.2, 0.9, 1.1, 0.7, 1., 0.8, 1.3],
    )
    .unwrap();
    let outer = curved_ring(
        [[1., 1.], [9., 2.], [8., 9.], [0.8, 8.]],
        [[4.5, 0.5], [9.5, 5.5], [4.5, 9.5], [0.4, 4.8]],
        [0.8, 0.65, 0.75, 0.9],
    );
    FreeTrimRegion::new(s, outer, vec![hole([2.4, 4.4], 0.55), hole([7., 5.7], 0.6)]).unwrap()
}
fn endpoint(source: &FreeTrimRegion, arc: usize, t: f64) -> [f64; 2] {
    *source.loops()[0][arc]
        .split_bezier(t)
        .unwrap()
        .0
        .poles()
        .last()
        .unwrap()
}
pub fn open_path(source: &FreeTrimRegion) -> (Vec<UvCurve>, [TrimBoundaryPoint; 2]) {
    let picks = [
        TrimBoundaryPoint {
            arc_index: 0,
            native_parameter: 4.,
        },
        TrimBoundaryPoint {
            arc_index: 2,
            native_parameter: 12.5,
        },
    ];
    let a = endpoint(source, 0, 4.);
    let b = endpoint(source, 2, 12.5);
    let m = [4.8, 5.];
    let path = vec![
        curve(a, [5.6, 3.4], m, 0.7, [-5., -2.]),
        curve(m, [4.4, 7.2], b, 0.6, [7., 12.]),
    ];
    (path, picks)
}

pub fn closed_path() -> Vec<UvCurve> {
    curved_ring(
        [[1.45, 3.], [3.6, 3.1], [3.7, 5.8], [1.4, 5.6]],
        [[2.5, 2.9], [3.9, 4.5], [2.5, 5.9], [1.3, 4.4]],
        [0.8, 0.7, 0.85, 0.9],
    )
}
