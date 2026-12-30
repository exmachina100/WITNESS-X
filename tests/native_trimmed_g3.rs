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

fn multicell_face(right: bool, repeated: bool) -> FreeTrimRegion {
    let knot = if right { 0.65 } else { 0.35 };
    let mut knots = vec![0.; 5];
    knots.push(knot);
    if repeated {
        knots.push(knot);
    }
    knots.extend(vec![1.; 5]);
    let u = Axis::new(4, knots).unwrap();
    let n = u.pole_count();
    let mut points = vec![];
    let mut weights = vec![];
    for j in 0..2 {
        for i in 0..n {
            let x = u.knots()[i + 1..=i + 4].iter().sum::<f64>();
            let y = 3. * j as f64 + if right { 2. } else { -3. };
            points.push([
                x,
                y,
                0.025 * x * x + 0.01 * x * y + 0.01 * (i as f64 * 0.7).sin(),
            ]);
            weights.push(1. + 0.002 * x + 0.003 * y + 0.0005 * x * y);
        }
    }
    let surface = Surface::new(u, axis(1), points, weights).unwrap();
    let corners = if right {
        [[0.1, 0.2], [0.9, 0.28], [0.9, 0.9], [0.1, 0.9]]
    } else {
        [[0.1, 0.1], [0.9, 0.1], [0.9, 0.8], [0.1, 0.72]]
    };
    let outer = (0..4)
        .map(|i| {
            UvCurve::new(axis(1), vec![corners[i], corners[(i + 1) % 4]], vec![1.; 2]).unwrap()
        })
        .collect();
    FreeTrimRegion::new(surface, outer, vec![]).unwrap()
}

#[test]
fn independently_knotted_original_trim_bridge() {
    use witness_x::differential::{compare_ordered, NormalAlignment};
    let a = multicell_face(false, false);
    let b = multicell_face(true, false);
    let left = TrimG3Side {
        face: &a,
        ring: 0,
        arc: 2,
        span: [0., 1.],
        reverse: true,
        inward: [0., -0.15],
    };
    let right = TrimG3Side {
        face: &b,
        ring: 0,
        arc: 0,
        span: [0., 1.],
        reverse: false,
        inward: [0., 0.15],
    };
    let r = bridge_trimmed_g3(left, right, [0., 0., 1.]).unwrap();
    assert!(r.matches_faces(&a, &b));
    let u = r.bridge.surface.axes().0;
    let mut breaks: Vec<_> = u
        .knots()
        .iter()
        .copied()
        .filter(|&t| 0. < t && t < 1.)
        .collect();
    breaks.dedup();
    assert_eq!(breaks.len(), 2);
    for t in &breaks {
        assert!(u.degree() - u.knots().iter().filter(|x| *x == t).count() >= 3);
    }
    assert!(r.original_stations > 258);
    let mut maxima = [0.0_f64; 4];
    let mut stations = 0;
    for (side, v) in [(left, 0.), (right, 1.)] {
        let trim = &side.face.loops()[side.ring][side.arc];
        for span in u.knots().windows(2).filter(|w| w[0] < w[1]) {
            for i in 0..=33 {
                let f = span[0] + (span[1] - span[0]) * i as f64 / 33.;
                let t = if side.reverse { 1. - f } else { f };
                let uv = trim.jet(t).unwrap()[0];
                let original = side.face.surface().jet_ordered(uv[0], uv[1], 3).unwrap();
                let result = r.bridge.surface.jet_ordered(f, v, 3).unwrap();
                let report = compare_ordered(&original, &result, NormalAlignment::Same, 3).unwrap();
                for (m, q) in maxima.iter_mut().zip([
                    report.position_gap_mm,
                    report.normal_angle_deg.unwrap(),
                    report.shape_operator_gap.unwrap(),
                    report.curvature_gradient_gap.unwrap(),
                ]) {
                    *m = m.max(q);
                }
                stations += 1;
            }
        }
    }
    println!(
        "genuine original C3 knot crossings {:?}, independent stations {}, residuals {:?}, rank lower {}, pairs {}",
        breaks, stations, maxima, r.bridge.normal_lower_bound, r.bridge.normal_pair_count
    );
    assert!(maxima[0] < 1e-8 && maxima[1] < 0.1 && maxima[2] < 1e-7 && maxima[3] < 1e-8);
    let crease = multicell_face(false, true);
    let bad = TrimG3Side {
        face: &crease,
        ..left
    };
    assert!(bridge_trimmed_g3(bad, right, [0., 0., 1.]).is_err());
}
