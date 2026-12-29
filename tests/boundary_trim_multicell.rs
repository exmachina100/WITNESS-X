use witness_x::{
    boundary::{match_trimmed_neighbors, trim_edge_strip, TrimEdgeMatch},
    network::Edge,
    nurbs::{Axis, Surface},
    refine::{elevate_degree, reparameterize, Direction, UvAffineMap},
    trim::{FreeTrimRegion, UvCurve},
};

fn bezier(p: usize, [a, b]: [f64; 2]) -> Axis {
    Axis::new(p, [vec![a; p + 1], vec![b; p + 1]].concat()).unwrap()
}
fn arc(p: Vec<[f64; 2]>, rational: bool) -> UvCurve {
    let mut w = vec![1.; p.len()];
    if rational {
        w[1] = 0.72;
    }
    UvCurve::new(bezier(p.len() - 1, [-2., 4.]), p, w).unwrap()
}
fn fixture(rational: bool, reverse_arc: bool, shift: f64) -> FreeTrimRegion {
    // Two genuine simple U knot lines; nontrivial C2 spline shape,
    // not a single polynomial to which redundant knots were added.
    let u = Axis::new(
        3,
        vec![2., 2., 2., 2., 4. + shift, 6. + shift, 8., 8., 8., 8.],
    )
    .unwrap();
    let v = bezier(1, [10., 20.]);
    let nu = u.pole_count();
    let mut p = vec![];
    let mut w = vec![];
    for j in 0..2 {
        for i in 0..nu {
            let x = u.knots()[i + 1..=i + 3].iter().sum::<f64>() / 3.;
            let z = [0.1, 0.42, -0.19, 0.8, 1.2, 0.6][i];
            p.push([x, 10. + 10. * j as f64, z + j as f64 * (0.1 + 0.02 * x)]);
            w.push(if rational { 1. + i as f64 * 0.02 } else { 1. });
        }
    }
    let surface = Surface::new(u, v, p, w).unwrap();
    let mut vertices = [[3., 13.], [7., 13.], [7., 18.], [3., 18.]];
    if reverse_arc {
        vertices = [vertices[1], vertices[0], vertices[3], vertices[2]];
    }
    let mut outer: Vec<_> = (0..4)
        .map(|i| arc(vec![vertices[i], vertices[(i + 1) % 4]], false))
        .collect();
    outer[0] = arc(vec![vertices[0], [5., 12.], vertices[1]], rational);
    FreeTrimRegion::new(surface, outer, vec![]).unwrap()
}

fn near(a: [f64; 3], b: [f64; 3], tol: f64) {
    assert!(
        a.into_iter().zip(b).all(|(x, y)| (x - y).abs() < tol),
        "{a:?} {b:?}"
    );
}

#[test]
fn forty_multicell_curved_trim_matches_g1_g2_preserve_native_geometry() {
    // 20 G1 and 20 G2 actual matches, rational and polynomial; each
    // crosses both distinct native knots and also verifies original
    // source jets off the boundary across independent 9x3 grid.
    let mut maxima = [0.0_f64; 4];
    let mut stations = 0;
    for order in [1, 2] {
        for i in 0..20 {
            let rational = i % 2 == 1;
            let reverse_arc = i % 4 >= 2;
            let reverse = i % 5 >= 3;
            let face = fixture(rational, reverse_arc, (i as f64 - 10.) * 0.015);
            let original = face.clone();
            let span = [-1.85 + i as f64 * 0.006, 3.85 - i as f64 * 0.005];
            let delta = 0.4 + i as f64 * 0.004;
            let strip = trim_edge_strip(&face, 0, 0, span, [0., delta])
                .unwrap_or_else(|e| panic!("strip order={order} case={i}: {e:?}"));
            assert!(strip
                .axes()
                .0
                .knots()
                .iter()
                .any(|x| *x > span[0] && *x < span[1]));
            for a in 0..=8 {
                let t = if a == 8 {
                    span[1]
                } else {
                    span[0] + (span[1] - span[0]) * a as f64 / 8.
                };
                let curve = face.loops()[0][0].jet(t).unwrap();
                for b in 0..=2 {
                    let s = b as f64 / 2.;
                    let uv = [curve[0][0], curve[0][1] + delta * s];
                    let x = strip.jet_ordered(t, s, 2).unwrap();
                    let y = face.surface().jet_ordered(uv[0], uv[1], 2).unwrap();
                    near(x[0][0], y[0][0], 1e-8);
                    near(
                        x[1][0],
                        std::array::from_fn(|k| {
                            y[1][0][k] * curve[1][0] + y[0][1][k] * curve[1][1]
                        }),
                        1e-8,
                    );
                    near(x[0][1], y[0][1].map(|v| v * delta), 1e-8);
                    near(x[0][2], y[0][2].map(|v| v * delta * delta), 1e-8);
                }
            }

            let mut candidate = trim_edge_strip(&face, 0, 0, span, [0., -delta]).unwrap();
            while candidate.axes().1.degree() < 5 {
                candidate = elevate_degree(&candidate, Direction::V).unwrap();
            }
            let nu = candidate.axes().0.pole_count();
            let mut p = candidate.poles().to_vec();
            p[nu + 2][2] += 0.005;
            p[2 * nu + 2][2] -= 0.003;
            candidate = Surface::new(
                candidate.axes().0.clone(),
                candidate.axes().1.clone(),
                p,
                candidate.weights().to_vec(),
            )
            .unwrap();
            if reverse {
                let map = UvAffineMap::new(
                    [span, [0., 1.]],
                    [[5., 12.], [0., 1.]],
                    false,
                    [true, false],
                )
                .unwrap();
                candidate = reparameterize(&candidate, &map).unwrap();
            }
            let saved = candidate.clone();
            let direction = if reverse ^ reverse_arc {
                [0., 0., 1.]
            } else {
                [0., 0., -1.]
            };
            let m = TrimEdgeMatch::new(Edge::VMin, &face, 0, 0, span, reverse, order, [0., delta]);
            let r = match_trimmed_neighbors(&candidate, &[m], direction)
                .unwrap_or_else(|e| panic!("match order={order} case={i}: {e:?}"));
            assert_eq!(candidate, saved);
            assert_eq!(face, original);
            assert!(r.edges[0].max_gap_mm < 1e-8);
            assert!(r.edges[0].max_normal_angle_deg.unwrap() < 0.1);
            assert!(r.max_protected_edge_gap_mm < 1e-8);
            maxima[0] = maxima[0].max(r.edges[0].max_gap_mm);
            maxima[1] = maxima[1].max(r.edges[0].max_normal_angle_deg.unwrap());
            maxima[2] = maxima[2].max(r.edges[0].max_shape_operator_gap.unwrap_or(0.));
            maxima[3] = maxima[3].max(r.max_protected_edge_gap_mm);
            stations += r.edges[0].stations;
            if order == 2 {
                assert!(r.edges[0].max_shape_operator_gap.unwrap() < 1e-7);
            }
        }
    }
    println!("BOUNDARY-T002 multicell_matches=40 source_stations={stations} max_gap_mm={:.12e} max_angle_deg={:.12e} max_shape_gap={:.12e} max_protected_gap_mm={:.12e}", maxima[0], maxima[1], maxima[2], maxima[3]);
}

#[test]
fn refuses_knot_crossing_in_transverse_strip_direction() {
    let face = fixture(false, false, 0.);
    assert!(trim_edge_strip(&face, 0, 0, [-1.8, 3.8], [0.2, 0.5]).is_err());
}

#[test]
fn c1_source_break_is_not_silently_promoted_to_g2() {
    // Cubic source with doubled knot, genuinely C1 but not C2.
    let u = Axis::new(3, vec![2., 2., 2., 2., 5., 5., 8., 8., 8., 8.]).unwrap();
    let v = bezier(1, [10., 20.]);
    let nu = u.pole_count();
    let mut p = vec![];
    let z = [0.2, 0.3, -0.1, 0.7, 0.5, 1.1];
    for j in 0..2 {
        for (i, &zi) in z.iter().enumerate().take(nu) {
            let x = u.knots()[i + 1..=i + 3].iter().sum::<f64>() / 3.;
            p.push([x, 10. + 10. * j as f64, zi + 0.1 * j as f64]);
        }
    }
    let surface = Surface::new(u, v, p, vec![1.; nu * 2]).unwrap();
    let vertices = [[3., 13.], [7., 13.], [7., 18.], [3., 18.]];
    let outer = (0..4)
        .map(|i| arc(vec![vertices[i], vertices[(i + 1) % 4]], false))
        .collect();
    let face = FreeTrimRegion::new(surface, outer, vec![]).unwrap();
    let span = [-1.9, 3.9];
    let mut candidate = trim_edge_strip(&face, 0, 0, span, [0., -0.5]).unwrap();
    while candidate.axes().1.degree() < 5 {
        candidate = elevate_degree(&candidate, Direction::V).unwrap();
    }
    let m = TrimEdgeMatch::new(Edge::VMin, &face, 0, 0, span, false, 1, [0., 0.5]);
    assert!(match_trimmed_neighbors(&candidate, &[m], [0., 0., -1.]).is_ok());
    let m = TrimEdgeMatch { order: 2, ..m };
    assert!(matches!(
        match_trimmed_neighbors(&candidate, &[m], [0., 0., -1.]),
        Err(witness_x::boundary::TrimMatchError::Unsupported(
            witness_x::boundary::TrimStripIssue::KnotContinuity {
                required: 2,
                available: 1
            }
        ))
    ));
}

#[test]
fn native_v_knot_crossings_with_transverse_u_offset_match_g2() {
    let original = fixture(true, false, 0.);
    let source = original.surface();
    let domains = [source.axes().0.domain(), source.axes().1.domain()];
    let map = UvAffineMap::new(domains, [domains[1], domains[0]], true, [false, false]).unwrap();
    let swapped = reparameterize(source, &map).unwrap();
    let ring = original.loops()[0]
        .iter()
        .map(|c| {
            UvCurve::new(
                c.axis().clone(),
                c.poles().iter().map(|p| [p[1], p[0]]).collect(),
                c.weights().to_vec(),
            )
            .unwrap()
        })
        .collect();
    let face = FreeTrimRegion::new(swapped, ring, vec![]).unwrap();
    let span = [-1.8, 3.8];
    let candidate = trim_edge_strip(&face, 0, 0, span, [-0.55, 0.]).unwrap();
    let m = TrimEdgeMatch::new(Edge::VMin, &face, 0, 0, span, false, 2, [0.55, 0.]);
    let r = match_trimmed_neighbors(&candidate, &[m], [0., 0., -1.]).unwrap();
    assert!(r.edges[0].max_shape_operator_gap.unwrap() < 1e-7);
    assert!(r.edges[0].stations > 33);
}
