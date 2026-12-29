use witness_x::{
    graph_lens::{build_graph_slab, EmbeddedGraphSlab, GraphLensBooleanOp},
    nurbs::{Axis, Surface},
};
pub type Rect = [[f64; 2]; 2];
pub fn fixture(case: usize) -> (EmbeddedGraphSlab, EmbeddedGraphSlab, Rect, Rect) {
    let p = 2 + case % 5;
    let q = 2 + (case / 5) % 5;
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
    let wx = p as f64 * 8.;
    let wy = q as f64 * 8.;
    let a = [[0., wx], [0., wy]];
    let b = match case % 8 {
        0 => [[wx * 0.5, wx * 1.5], [wy * 0.5, wy * 1.5]],
        1 => [[-wx * 0.5, wx * 0.5], [0., wy]],
        2 => [[0., wx], [-wy * 0.5, wy * 0.5]],
        3 => [[wx, wx * 2.], [0., wy]],
        4 => [[wx * 1.5, wx * 2.5], [0., wy]],
        5 => [[0., wx], [0., wy]],
        6 => [[wx * 0.5, wx * 1.5], [-wy * 0.5, wy * 0.5]],
        _ => [[-wx * 0.5, wx * 0.5], [-wy * 0.5, wy * 0.5]],
    };
    let axis = |d: usize, [a, b]: [f64; 2]| {
        Axis::new(d, [vec![a; d + 1], vec![b; d + 1]].concat()).unwrap()
    };
    let make = |r: Rect, operand: usize| {
        let layer = match (case % 3, operand) {
            (0, 0) => [0., 3.],
            (0, 1) => [1., 5.],
            (1, 0) => [0., 5.],
            (1, 1) => [1., 3.],
            (_, 0) => [0., 2.],
            (_, 1) => [3., 5.],
            _ => unreachable!("only two operands"),
        };
        let support = |upper: bool| {
            let d = if upper {
                [[2., 10.], [-4., 4.]]
            } else {
                [[-2., 2.], [1., 9.]]
            };
            let mut poles = Vec::new();
            for j in 0..=q {
                for i in 0..=p {
                    let ix = if fx { i } else { p - i };
                    let iy = if fy { j } else { q - j };
                    let mut point = [0.; 3];
                    point[axes[0]] = r[0][0] + ix as f64 * 8.;
                    point[axes[1]] = r[1][0] + iy as f64 * 8.;
                    // Distinct smooth low-amplitude nonlinear height fields;
                    // large strict cross-operand height margins remain.
                    point[axes[2]] = layer[usize::from(upper)]
                        + (i * i + j * j + i * j) as f64 / 1024.
                        + operand as f64 * 0.125
                        + if case % 2 == 1 {
                            (i + 2 * j) as f64 * 0.0013
                        } else {
                            0.
                        };
                    poles.push(point);
                }
            }
            Surface::new(
                axis(p, d[0]),
                axis(q, d[1]),
                poles,
                vec![1.; (p + 1) * (q + 1)],
            )
            .unwrap()
        };
        build_graph_slab(&support(false), &support(true), axes, 0.001).unwrap()
    };
    (make(a, 0), make(b, 1), a, b)
}
pub fn surface(s: &EmbeddedGraphSlab, id: u64) -> &Surface {
    s.shell()
        .faces()
        .iter()
        .find(|f| f.id == id)
        .unwrap()
        .region
        .surface()
}
pub fn at_world(s: &EmbeddedGraphSlab, id: u64, xy: [f64; 2]) -> [f64; 3] {
    let f = surface(s, id);
    let [x, y, _] = s.projection_axes();
    let first = f.poles()[0];
    let last = *f.poles().last().unwrap();
    let a = f.axes().0.domain();
    let b = f.axes().1.domain();
    let u = a[0] + (a[1] - a[0]) * (xy[0] - first[x]) / (last[x] - first[x]);
    let v = b[0] + (b[1] - b[0]) * (xy[1] - first[y]) / (last[y] - first[y]);
    f.jet_ordered(u.clamp(a[0], a[1]), v.clamp(b[0], b[1]), 0)
        .unwrap()[0][0]
}
fn inside(r: Rect, x: f64, y: f64) -> bool {
    r[0][0] < x && x < r[0][1] && r[1][0] < y && y < r[1][1]
}
/// Independent volume integration: partition projected endpoints, evaluate
/// original uncut source heights at 8x8 Gaussian points and regularize
/// scalar intervals. No restricted/native output data is used.
pub fn reference(
    a: &EmbeddedGraphSlab,
    b: &EmbeddedGraphSlab,
    ar: Rect,
    br: Rect,
    op: GraphLensBooleanOp,
) -> f64 {
    const X: [f64; 8] = [
        -0.9602898564975363,
        -0.7966664774136267,
        -0.525532409916329,
        -0.1834346424956498,
        0.1834346424956498,
        0.525532409916329,
        0.7966664774136267,
        0.9602898564975363,
    ];
    const W: [f64; 8] = [
        0.1012285362903763,
        0.2223810344533745,
        0.3137066458778873,
        0.362683783378362,
        0.362683783378362,
        0.3137066458778873,
        0.2223810344533745,
        0.1012285362903763,
    ];
    let mut xs = vec![ar[0][0], ar[0][1], br[0][0], br[0][1]];
    let mut ys = vec![ar[1][0], ar[1][1], br[1][0], br[1][1]];
    xs.sort_by(f64::total_cmp);
    xs.dedup();
    ys.sort_by(f64::total_cmp);
    ys.dedup();
    let mut ans = 0.;
    let z = a.projection_axes()[2];
    for x in xs.windows(2) {
        for y in ys.windows(2) {
            let dx = (x[1] - x[0]) * 0.5;
            let dy = (y[1] - y[0]) * 0.5;
            let cx = x[0] + dx;
            let cy = y[0] + dy;
            let ha = inside(ar, cx, cy);
            let hb = inside(br, cx, cy);
            for (i, &u) in X.iter().enumerate() {
                for (j, &v) in X.iter().enumerate() {
                    let xy = [cx + u * dx, cy + v * dy];
                    let height = |s: &EmbeddedGraphSlab| {
                        [
                            at_world(s, s.lower_face_id(), xy)[z],
                            at_world(s, s.upper_face_id(), xy)[z],
                        ]
                    };
                    let a = if ha { height(a) } else { [0., 0.] };
                    let b = if hb { height(b) } else { [0., 0.] };
                    let av = a[1] - a[0];
                    let bv = b[1] - b[0];
                    let overlap = if ha && hb {
                        (a[1].min(b[1]) - a[0].max(b[0])).max(0.)
                    } else {
                        0.
                    };
                    let h = match op {
                        GraphLensBooleanOp::Union => av + bv - overlap,
                        GraphLensBooleanOp::Intersection => overlap,
                        GraphLensBooleanOp::Difference => av - overlap,
                    };
                    ans += W[i] * W[j] * dx * dy * h;
                }
            }
        }
    }
    ans
}
