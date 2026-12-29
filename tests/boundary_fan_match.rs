use witness_x::{
    boundary::{
        fill_n_sided, match_corner_fan_neighbors, smooth_corner_fan, EdgeMatch, FanEdgeMatch,
        FanMatchError, NSidedFill,
    },
    network::Edge,
    nurbs::{Axis, IsoCurve, Surface},
};
fn base(n: usize, phase: f64) -> NSidedFill {
    let vertices: Vec<_> = (0..n)
        .map(|i| {
            let theta = std::f64::consts::TAU * i as f64 / n as f64;
            [10. * theta.cos(), 10. * theta.sin(), 0.]
        })
        .collect();
    let a = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let edges: Vec<_> = (0..n)
        .map(|i| {
            let p = vertices[i];
            let q = vertices[(i + 1) % n];
            IsoCurve::new(
                a.clone(),
                vec![
                    p,
                    [
                        (p[0] + q[0]) * 0.5,
                        (p[1] + q[1]) * 0.5,
                        0.09 * (1. + phase + i as f64 * 0.1),
                    ],
                    q,
                ],
                vec![1.; 3],
            )
            .unwrap()
        })
        .collect();
    fill_n_sided(&edges, [0., 0., 1.]).unwrap()
}
fn choose(n: usize, k: usize) -> f64 {
    (0..k).fold(1., |x, j| x * (n - j) as f64 / (j + 1) as f64)
}
// Exactly extend a single-span polynomial support beyond its native
// VMin/UMin at negative normalized transverse coordinate -delta*w.
// Bezier blossom identity yields fixed neighbor control rows, not fit.
fn neighbor(s: &Surface, edge: Edge, delta: f64, reverse: bool, domain: [f64; 2]) -> Surface {
    let (u, v) = s.axes();
    let (nu, nv) = (u.pole_count(), v.pole_count());
    let along_u = edge == Edge::VMin;
    let (a, b) = if along_u { (nu, nv) } else { (nv, nu) };
    let along = if along_u { u } else { v };
    let across = if along_u { v } else { u };
    let mut p = Vec::new();
    // Neighbor always VMin: U varies along selected boundary, V outward.
    for j in 0..b {
        for i in 0..a {
            let k = if reverse { a - 1 - i } else { i };
            let point = std::array::from_fn(|d| {
                (0..=j)
                    .map(|l| {
                        let index = if along_u { l * nu + k } else { k * nu + l };
                        choose(j, l)
                            * (-delta).powi(l as i32)
                            * (1. + delta).powi((j - l) as i32)
                            * s.poles()[index][d]
                    })
                    .sum::<f64>()
            });
            p.push(point);
        }
    }
    Surface::new(
        Axis::new(
            along.degree(),
            [vec![domain[0]; a], vec![domain[1]; a]].concat(),
        )
        .unwrap(),
        Axis::new(across.degree(), [vec![0.; b], vec![1.; b]].concat()).unwrap(),
        p,
        vec![1.; a * b],
    )
    .unwrap()
}
#[test]
fn mixed_n_sided_neighbor_solves_in_one_network() {
    let mut max_gap = 0.0_f64;
    let mut max_angle = 0.0_f64;
    let mut max_shape = 0.0_f64;
    let mut max_neighbor = 0.0_f64;
    let mut independent_samples = 0;
    for n in [3, 4, 5, 6] {
        let fill = base(n, 0.3);
        let target = smooth_corner_fan(&fill, 1, [0., 0., 1.]).unwrap();
        let before = fill.clone();
        for k in 0..3 {
            let delta = 0.14 + 0.01 * k as f64;
            let mut pair = Vec::new();
            for edge in 0..n {
                let reverse = (edge + k) % 2 == 1;
                let domain = [-1.3 + 0.1 * k as f64, 2.1 + edge as f64 * 0.17];
                let a = neighbor(
                    &target.patches[edge].surface,
                    Edge::VMin,
                    delta,
                    reverse,
                    domain,
                );
                let b = neighbor(
                    &target.patches[(edge + 1) % n].surface,
                    Edge::UMin,
                    delta,
                    !reverse,
                    domain,
                );
                pair.push([a, b]);
            }
            let saved = pair.clone();
            let matches: Vec<_> = pair
                .iter()
                .enumerate()
                .map(|(i, [a, b])| {
                    let order = (i + k) % 3;
                    let reverse = (i + k) % 2 == 1;
                    let mut first = EdgeMatch::new(
                        Edge::VMin,
                        a,
                        Edge::VMin,
                        a.axes().0.domain(),
                        reverse,
                        order,
                    );
                    let mut second = EdgeMatch::new(
                        Edge::UMin,
                        b,
                        Edge::VMin,
                        b.axes().0.domain(),
                        !reverse,
                        order,
                    );
                    first.map.scale = 1. / delta;
                    second.map.scale = 1. / delta;
                    FanEdgeMatch {
                        boundary_index: i,
                        halves: [first, second],
                    }
                })
                .collect();
            let spoke_orders: Vec<_> = (0..n).map(|i| usize::from(k != 1 || i % 2 != 0)).collect();
            let solved = match_corner_fan_neighbors(&fill, &matches, &spoke_orders, [0., 0., 1.])
                .unwrap_or_else(|e| panic!("n={n} k={k}: {e:?}"));
            assert_eq!(fill, before);
            assert_eq!(pair, saved);
            assert_eq!(solved.patches.len(), n);
            assert_eq!(solved.edges.len(), n);
            assert_eq!(solved.spokes.len(), n);
            assert!(solved.max_boundary_gap_mm <= 1e-8 && solved.max_center_gap_mm <= 1e-8);
            max_neighbor = max_neighbor.max(solved.max_neighbor_pole_gap_mm);
            for r in &solved.edges {
                assert_eq!(r.requested_order, (r.boundary_index + k) % 3);
                let m = &matches[r.boundary_index];
                for (h, x) in m.halves.iter().enumerate() {
                    let s = &solved.patches[(r.boundary_index + h) % n].surface;
                    let (ua, va) = s.axes();
                    let along = if h == 0 { ua.domain() } else { va.domain() };
                    for j in 0..11 {
                        let f = (j as f64 + 0.37) / 11.;
                        let t = along[0] + (along[1] - along[0]) * f;
                        let (u, v) = if h == 0 {
                            (t, va.domain()[0])
                        } else {
                            (ua.domain()[0], t)
                        };
                        let kf = if x.reverse { 1. - f } else { f };
                        let nt =
                            x.neighbor_span[0] + (x.neighbor_span[1] - x.neighbor_span[0]) * kf;
                        let a = s.jet_ordered(u, v, x.order).unwrap();
                        let b = x
                            .neighbor
                            .jet_ordered(nt, x.neighbor.axes().1.domain()[0], x.order)
                            .unwrap();
                        let cross = |u: [f64; 3], v: [f64; 3]| {
                            [
                                u[1] * v[2] - u[2] * v[1],
                                u[2] * v[0] - u[0] * v[2],
                                u[0] * v[1] - u[1] * v[0],
                            ]
                        };
                        let same = cross(a[1][0], a[0][1])
                            .into_iter()
                            .zip(cross(b[1][0], b[0][1]))
                            .map(|(x, y)| x * y)
                            .sum::<f64>()
                            >= 0.;
                        let alignment = if same {
                            witness_x::differential::NormalAlignment::Same
                        } else {
                            witness_x::differential::NormalAlignment::Opposite
                        };
                        let r =
                            witness_x::differential::compare_ordered(&a, &b, alignment, x.order)
                                .unwrap();
                        max_gap = max_gap.max(r.position_gap_mm);
                        max_angle = max_angle.max(r.normal_angle_deg.unwrap_or(0.));
                        max_shape = max_shape.max(r.shape_operator_gap.unwrap_or(0.));
                        independent_samples += 1;
                    }
                }
                for h in &r.halves {
                    assert!(h.max_gap_mm <= 1e-8);
                    assert_eq!(h.max_normal_angle_deg.is_some(), r.requested_order > 0);
                    assert_eq!(h.max_shape_operator_gap.is_some(), r.requested_order > 1);
                    assert!(h.max_normal_angle_deg.unwrap_or(0.) <= 0.1);
                    assert!(h.max_shape_operator_gap.unwrap_or(0.) <= 1e-7);
                }
            }
            for r in &solved.spokes {
                assert_eq!(r.requested_order, spoke_orders[r.spoke_index]);
                assert_eq!(r.max_normal_angle_deg.is_some(), r.requested_order > 0);
                assert!(r.max_gap_mm <= 1e-8 && r.max_normal_angle_deg.unwrap_or(0.) <= 0.1);
            }
        }
    }
    assert!(max_gap <= 1e-8 && max_angle <= 0.1 && max_shape <= 1e-7 && max_neighbor <= 1e-8);
    println!("FAN-MIXED native_cases=12 independent_samples={independent_samples} max_gap_mm={max_gap:.12e} max_angle_deg={max_angle:.12e} max_shape_gap={max_shape:.12e} max_fixed_neighbor_pole_gap_mm={max_neighbor:.12e}");
}
#[test]
fn bad_boundary_and_duplicate_order_are_refused_without_mutation() {
    let fill = base(4, 0.3);
    let a = neighbor(&fill.patches[0].surface, Edge::VMin, 0.1, false, [0., 1.]);
    let b = neighbor(&fill.patches[1].surface, Edge::UMin, 0.1, false, [0., 1.]);
    let saved = fill.clone();
    let first = EdgeMatch::new(Edge::VMin, &a, Edge::VMin, [0., 1.], false, 0);
    let second = EdgeMatch::new(Edge::UMin, &b, Edge::VMin, [0., 1.], false, 0);
    let m = FanEdgeMatch {
        boundary_index: 0,
        halves: [first, second],
    };
    assert!(match_corner_fan_neighbors(&fill, &[m, m], &[1; 4], [0., 0., 1.]).is_err());
    let mut bad = m;
    bad.halves[1].reverse = true;
    assert!(
        matches!(match_corner_fan_neighbors(&fill,&[bad],&[1;4],[0.,0.,1.]),Err(FanMatchError::BoundaryGap{gap_mm,..}) if gap_mm>0.1)
    );
    assert_eq!(fill, saved);
}

#[test]
fn two_native_spans_of_one_fixed_neighbor_match_one_original_edge() {
    let p = [[0., 0., 0.], [4., 0., 0.], [4., 4., 0.], [0., 4., 0.]];
    let a = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    let edges: Vec<_> = (0..4)
        .map(|i| IsoCurve::new(a.clone(), vec![p[i], p[(i + 1) % 4]], vec![1.; 2]).unwrap())
        .collect();
    let fill = fill_n_sided(&edges, [0., 0., 1.]).unwrap();
    for reverse in [false, true] {
        let corners = if reverse {
            vec![[4., 0., 0.], [0., 0., 0.], [4., -2., 0.], [0., -2., 0.]]
        } else {
            vec![[0., 0., 0.], [4., 0., 0.], [0., -2., 0.], [4., -2., 0.]]
        };
        let face = Surface::new(
            Axis::new(1, vec![2., 2., 8., 8.]).unwrap(),
            a.clone(),
            corners,
            vec![1.; 4],
        )
        .unwrap();
        let original = face.clone();
        let m =
            FanEdgeMatch::from_single_neighbor(0, &face, Edge::VMin, [2., 8.], reverse, 2).unwrap();
        assert_eq!(
            m.halves[0].neighbor_span,
            if reverse { [5., 8.] } else { [2., 5.] }
        );
        assert_eq!(
            m.halves[1].neighbor_span,
            if reverse { [2., 5.] } else { [5., 8.] }
        );
        let result = match_corner_fan_neighbors(&fill, &[m], &[2, 1, 0, 2], [0., 0., 1.]).unwrap();
        assert_eq!(face, original);
        assert!(result.edges[0]
            .halves
            .iter()
            .all(|h| h.max_shape_operator_gap.unwrap() <= 1e-7));
    }
}

#[test]
fn incompatible_extraordinary_g2_is_refused_without_downgrade() {
    let fill = base(3, 0.3);
    let a = neighbor(&fill.patches[0].surface, Edge::VMin, 0.1, false, [0., 1.]);
    let b = neighbor(&fill.patches[1].surface, Edge::UMin, 0.1, false, [0., 1.]);
    let m = FanEdgeMatch {
        boundary_index: 0,
        halves: [
            EdgeMatch::new(Edge::VMin, &a, Edge::VMin, [0., 1.], false, 0),
            EdgeMatch::new(Edge::UMin, &b, Edge::VMin, [0., 1.], false, 0),
        ],
    };
    let snapshot = fill.clone();
    assert!(match_corner_fan_neighbors(&fill, &[m], &[2; 3], [0., 0., 1.]).is_err());
    assert_eq!(fill, snapshot);
}
