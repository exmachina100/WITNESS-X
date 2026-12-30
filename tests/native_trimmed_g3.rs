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

#[test]
fn exact_rational_interior_guide_preserves_two_original_multicell_g3_seams() {
    use witness_x::{
        differential::{compare_ordered, NormalAlignment},
        g3_transition::guide_trimmed_g3,
        nurbs::IsoCurve,
        refine::Direction,
    };
    let a = multicell_face(false, false);
    let b = multicell_face(true, false);
    let snapshot = (a.clone(), b.clone());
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
    let base = bridge_trimmed_g3(left, right, [0., 0., 1.]).unwrap();
    let v = 0.43;
    let old = base.bridge.surface.iso_curve(Direction::U, v).unwrap();
    let mut points = old.poles().to_vec();
    let mut weights = old.weights().to_vec();
    for (i, (p, w)) in points.iter_mut().zip(&mut weights).enumerate() {
        p[2] += 0.045 + 0.018 * (i as f64 * 0.8).sin();
        *w *= 1. + 0.0007 * (i as f64 * 0.55).cos();
    }
    let guide = IsoCurve::new(old.axis().clone(), points, weights).unwrap();
    let out = guide_trimmed_g3(left, right, &guide, v, [0., 0., 1.]).unwrap();
    assert!(out.matches_faces(&a, &b));
    assert!(out.matches_guide(&guide));
    assert!(!out.matches_guide(&old));
    assert_eq!((a.clone(), b.clone()), snapshot);
    assert_eq!(out.surface.axes().1.degree(), 8);
    assert!(out.max_sampled_movement_mm > 0.025);
    let mut max_guides = [0.0_f64; 4];
    let mut max_boundaries = [0.0_f64; 4];
    let mut stations = 0;
    for span in out
        .surface
        .axes()
        .0
        .knots()
        .windows(2)
        .filter(|w| w[0] < w[1])
    {
        for i in 0..=37 {
            let t = span[0] + (span[1] - span[0]) * i as f64 / 37.;
            let expected = guide.jet(t).unwrap();
            let got = out.surface.jet_ordered(t, v, 3).unwrap();
            for (d, m) in max_guides.iter_mut().enumerate() {
                let d = (0..3)
                    .map(|k| (expected[d][k] - got[d][0][k]).powi(2))
                    .sum::<f64>()
                    .sqrt();
                *m = m.max(d);
            }
            for (source, tv) in [(left, 0.), (right, 1.)] {
                let trim = &source.face.loops()[source.ring][source.arc];
                let uv = trim.jet(if source.reverse { 1. - t } else { t }).unwrap()[0];
                let original = source.face.surface().jet_ordered(uv[0], uv[1], 3).unwrap();
                let bridge = out.surface.jet_ordered(t, tv, 3).unwrap();
                let r = compare_ordered(&original, &bridge, NormalAlignment::Same, 3).unwrap();
                for (m, x) in max_boundaries.iter_mut().zip([
                    r.position_gap_mm,
                    r.normal_angle_deg.unwrap(),
                    r.shape_operator_gap.unwrap(),
                    r.curvature_gradient_gap.unwrap(),
                ]) {
                    *m = m.max(x);
                }
            }
            stations += 1;
        }
    }
    println!(
        "multicell guided G3 {} independent guide stations, {} source stations, guide {:?}, original {:?}, movement {}, boundary jets {}, rank lower {}, pairs {}",
        stations, 2 * stations, max_guides, max_boundaries, out.max_sampled_movement_mm,
        out.max_boundary_jet_gap, out.normal_lower_bound, out.normal_pair_count
    );
    assert!(max_guides[0] < 1e-8 && max_guides[1..].iter().all(|x| *x < 1e-7));
    assert!(
        max_boundaries[0] < 1e-8
            && max_boundaries[1] < 0.1
            && max_boundaries[2] < 1e-7
            && max_boundaries[3] < 1e-8
    );
    let mut impossible_weights = guide.weights().to_vec();
    impossible_weights[0] = 0.001;
    let impossible = IsoCurve::new(
        guide.axis().clone(),
        guide.poles().to_vec(),
        impossible_weights,
    )
    .unwrap();
    assert!(guide_trimmed_g3(left, right, &impossible, v, [0., 0., 1.]).is_err());
    assert!(guide_trimmed_g3(left, right, &guide, 0.01, [0., 0., 1.]).is_err());
    let wrong_axis = IsoCurve::new(axis(1), vec![[0.; 3], [1.; 3]], vec![1.; 2]).unwrap();
    assert!(guide_trimmed_g3(left, right, &wrong_axis, v, [0., 0., 1.]).is_err());
}

#[test]
fn two_and_three_complete_rational_guides_keep_original_g3() {
    use witness_x::{
        differential::{compare_ordered, NormalAlignment},
        g3_transition::{guide_trimmed_g3_multi, G3GuideSection},
        nurbs::IsoCurve,
        refine::Direction,
    };
    let a = multicell_face(false, false);
    let b = multicell_face(true, false);
    let snapshot = (a.clone(), b.clone());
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
    let base = bridge_trimmed_g3(left, right, [0., 0., 1.]).unwrap();
    for stations in [vec![0.34, 0.66], vec![0.27, 0.51, 0.74]] {
        let curves: Vec<_> = stations
            .iter()
            .enumerate()
            .map(|(s, &t)| {
                let old = base.bridge.surface.iso_curve(Direction::U, t).unwrap();
                let mut p = old.poles().to_vec();
                let mut w = old.weights().to_vec();
                for (i, (point, weight)) in p.iter_mut().zip(&mut w).enumerate() {
                    let sign = if s == 1 { -1. } else { 1. };
                    point[2] += sign * (0.025 + 0.008 * (i as f64 * 0.7 + s as f64).sin());
                    *weight *= 1. + 0.0002 * (i as f64 * 0.59 + s as f64).cos();
                }
                IsoCurve::new(old.axis().clone(), p, w).unwrap()
            })
            .collect();
        let guides: Vec<_> = curves
            .iter()
            .zip(&stations)
            .map(|(curve, &parameter)| G3GuideSection { curve, parameter })
            .collect();
        let out = guide_trimmed_g3_multi(left, right, &guides, [0., 0., 1.]).unwrap();
        assert!(out.matches_faces(&a, &b));
        assert!(out.matches_guides(&guides));
        assert_eq!((a.clone(), b.clone()), snapshot);
        assert_eq!(out.surface.axes().1.degree(), 7 + guides.len());
        assert!(out.max_sampled_movement_mm > 0.02);
        let mut guide_max = vec![[0.0_f64; 4]; guides.len()];
        let mut original_max = [0.0_f64; 4];
        let mut original_stations = 0;
        for span in out
            .surface
            .axes()
            .0
            .knots()
            .windows(2)
            .filter(|w| w[0] < w[1])
        {
            for k in 0..=39 {
                let t = span[0] + (span[1] - span[0]) * k as f64 / 39.;
                for (i, g) in guides.iter().enumerate() {
                    let j = g.curve.jet(t).unwrap();
                    let p = out.surface.jet_ordered(t, g.parameter, 3).unwrap();
                    for (d, m) in guide_max[i].iter_mut().enumerate() {
                        let err = (0..3)
                            .map(|c| (j[d][c] - p[d][0][c]).powi(2))
                            .sum::<f64>()
                            .sqrt();
                        *m = m.max(err);
                    }
                }
                for (src, v) in [(left, 0.), (right, 1.)] {
                    let trim = &src.face.loops()[src.ring][src.arc];
                    let uv = trim.jet(if src.reverse { 1. - t } else { t }).unwrap()[0];
                    let original = src.face.surface().jet_ordered(uv[0], uv[1], 3).unwrap();
                    let got = out.surface.jet_ordered(t, v, 3).unwrap();
                    let r = compare_ordered(&original, &got, NormalAlignment::Same, 3).unwrap();
                    for (m, c) in original_max.iter_mut().zip([
                        r.position_gap_mm,
                        r.normal_angle_deg.unwrap(),
                        r.shape_operator_gap.unwrap(),
                        r.curvature_gradient_gap.unwrap(),
                    ]) {
                        *m = m.max(c);
                    }
                    original_stations += 1;
                }
            }
        }
        println!("{} guide sections, {} independent original stations, guide jets {:?}, original {:?}, condition {}, movement {}, seam jets {}, rank {} pairs {}",guides.len(),original_stations,guide_max,original_max,out.interpolation_condition,out.max_sampled_movement_mm,out.max_boundary_jet_gap,out.normal_lower_bound,out.normal_pair_count);
        assert!(guide_max
            .iter()
            .all(|r| r[0] < 1e-8 && r[1..].iter().all(|x| *x < 1e-7)));
        assert!(
            original_max[0] < 1e-8
                && original_max[1] < 0.1
                && original_max[2] < 1e-7
                && original_max[3] < 1e-8
        );
        let close = [
            guides[0],
            G3GuideSection {
                parameter: stations[0] + 0.001,
                ..guides[1]
            },
        ];
        assert!(guide_trimmed_g3_multi(left, right, &close, [0., 0., 1.]).is_err());
        let old = base
            .bridge
            .surface
            .iso_curve(Direction::U, stations[0])
            .unwrap();
        let constant = IsoCurve::new(
            old.axis().clone(),
            vec![old.poles()[0]; old.poles().len()],
            old.weights().to_vec(),
        )
        .unwrap();
        let singular = [
            G3GuideSection {
                curve: &constant,
                parameter: stations[0],
            },
            guides[1],
        ];
        assert!(guide_trimmed_g3_multi(left, right, &singular, [0., 0., 1.]).is_err());
        let mut bad_w = curves[0].weights().to_vec();
        bad_w[0] = 0.0001;
        let bad =
            IsoCurve::new(curves[0].axis().clone(), curves[0].poles().to_vec(), bad_w).unwrap();
        let negative = [
            G3GuideSection {
                curve: &bad,
                parameter: stations[0],
            },
            guides[1],
        ];
        assert!(guide_trimmed_g3_multi(left, right, &negative, [0., 0., 1.]).is_err());
    }
}
