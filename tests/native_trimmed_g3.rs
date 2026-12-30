use witness_x::{
    g3_transition::{bridge_trimmed_g3, TrimG3Side},
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, UvCurve},
};
fn axis(p: usize) -> Axis {
    Axis::new(p, [vec![0.; p + 1], vec![1.; p + 1]].concat()).unwrap()
}
fn face(right: bool) -> FreeTrimRegion {
    let (p, q) = if right { (2, 1) } else { (1, 2) };
    let mut pts = vec![];
    let mut w = vec![];
    for j in 0..=q {
        for i in 0..=p {
            let x = i as f64 / p as f64 * 4.;
            let y = j as f64 / q as f64 * 3. + if right { 2. } else { -3. };
            pts.push([x, y, 0.03 * x * x + 0.025 * y * y + 0.02 * x * y]);
            w.push(1. + 0.002 * x + 0.003 * y + 0.0005 * x * y);
        }
    }
    let s = Surface::new(axis(p), axis(q), pts, w).unwrap();
    let corners = if right {
        [[0.1, 0.2], [0.9, 0.2], [0.9, 0.9], [0.1, 0.9]]
    } else {
        [[0.1, 0.1], [0.9, 0.1], [0.9, 0.8], [0.1, 0.8]]
    };
    let mut outer = vec![];
    for i in 0..4 {
        let a = corners[i];
        let b = corners[(i + 1) % 4];
        if i == if right { 0 } else { 2 } {
            let mid = [0.5, if right { 0.24 } else { 0.76 }];
            outer.push(
                UvCurve::new(
                    axis(2),
                    vec![a, mid, b],
                    vec![1., if right { 0.97 } else { 0.98 }, 1.],
                )
                .unwrap(),
            );
        } else {
            outer.push(UvCurve::new(axis(1), vec![a, b], vec![1.; 2]).unwrap());
        }
    }
    FreeTrimRegion::new(s, outer, vec![]).unwrap()
}
#[test]
fn original_curved_trim_g3() {
    let a = face(false);
    let b = face(true);
    let left = TrimG3Side {
        face: &a,
        ring: 0,
        arc: 2,
        span: [0.1, 0.9],
        reverse: true,
        inward: [0., -0.15],
    };
    let right = TrimG3Side {
        face: &b,
        ring: 0,
        arc: 0,
        span: [0.05, 0.95],
        reverse: false,
        inward: [0., 0.15],
    };
    let r = bridge_trimmed_g3(left, right, [0., 0., 1.]).unwrap();
    println!(
        "{:?}, normal lower {}, pairs {}",
        r.max_original_residuals, r.bridge.normal_lower_bound, r.bridge.normal_pair_count
    );
    assert!(r.matches_faces(&a, &b));
    assert!(!r.matches_faces(&b, &a));
    assert_eq!(r.original_stations, 258);
    assert!(r.max_original_residuals[3] < 1e-8);
    let wrong = TrimG3Side {
        inward: [0., 0.15],
        ..left
    };
    assert!(bridge_trimmed_g3(wrong, right, [0., 0., 1.]).is_err());
    assert!(bridge_trimmed_g3(left, right, [0., 0., -1.]).is_err());
}
