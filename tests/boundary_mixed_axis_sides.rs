//! Genuine inner knots and order changes on U edges and V edges at once.
#[path = "support/knotted_fixture.rs"]
mod domains;
#[path = "support/trim_dump.rs"]
mod dump;
#[path = "support/mixed_axis_fixture.rs"]
mod fixture;

use domains::{bezier, on_domain, turned};
use fixture::*;
use witness_x::{
    boundary::{
        certify_neighbor_side, match_certified_knotted_sides, match_certified_mixed_axis_sides,
        CertifiedMixedAxisSides, CornerCause, KnottedSideError, MixedAxisError, NeighborSegment,
        NeighborSideError, NeighborSideMatch, TrimCorrespondence, TrimSideSegment, NETWORK_POLES,
    },
    network::Edge,
    nurbs::{Axis, Surface},
    refine::{insert_knot, Direction},
    trim::FreeTrimRegion,
};

const DOMAIN: [[f64; 2]; 2] = [[-2., 6.], [3., 3.5]];

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(a, b)| (a - b).powi(2))
        .sum::<f64>()
        .sqrt()
}
fn start(s: &Source) -> Surface {
    on_domain(&bent(&s.exact(), 0.5), DOMAIN)
}
fn solve(s: &Source) -> Result<CertifiedMixedAxisSides, MixedAxisError> {
    let f = Faces::new(s);
    match_certified_mixed_axis_sides(&start(s), &sides(&f.segments(), 1), UP)
}
fn with_orders(orders: [[[usize; 2]; 2]; 2]) -> Source {
    Source { orders, ..SOURCE }
}
/// Every claim of a result apart from its poles.
fn check(s: &Source, r: &CertifiedMixedAxisSides) {
    assert_eq!(r.sides.len(), 4);
    for (i, side) in r.sides.iter().enumerate() {
        for (k, p) in side.proved.iter().enumerate() {
            assert!(p.within_gates(), "{i} {k} {p:?}");
            let order = s.orders[i / 2][i % 2][k];
            assert_eq!(p.normal_angle_deg.is_some(), order >= 1);
            assert_eq!(p.shape_operator_gap.is_some(), order == 2);
            assert!(p.normal_angle_deg.unwrap_or(0.) < 1e-3, "{i} {k} {p:?}");
        }
        assert!(side.junction_continuity.iter().all(|c| *c >= 1));
    }
    assert!(r.boundary.max_protected_edge_gap_mm < 1e-10);
    assert!(r.boundary.patch.projected_normal_lower_bound > 0.);
    assert!(r.cell_poles.iter().all(|p| *p <= NETWORK_POLES));
    assert!(r.corners.iter().all(|c| c.pole_gap_mm < 1e-9));
    // Limits counted on the stored knots of the returned patch.
    let (u, v) = r.boundary.patch.surface.axes();
    let spans = [u, v].map(|a| a.knots().windows(2).filter(|w| w[0] < w[1]).count());
    assert_eq!(r.spans, spans);
    assert_eq!(r.normal_pairs, spans[0] * spans[1] * 156 * 156);
    assert_eq!(r.cell_poles.len(), spans[0] * spans[1]);
    for (axis, lines) in r.lines.iter().enumerate() {
        let found: Vec<f64> = lines.iter().map(|l| l.fraction).collect();
        assert!(found
            .iter()
            .zip(s.breaks(axis))
            .all(|(a, b)| (a - b).abs() < 1e-12));
        assert_eq!(found.len(), s.breaks(axis).len());
    }
}

/// The source is compatible: its own exact patch passes every proof.
#[test]
fn the_source_satisfies_all_sides() {
    let f = Faces::new(&SOURCE);
    let s = f.segments();
    let e = on_domain(&SOURCE.exact(), DOMAIN);
    for m in sides(&s, 1) {
        let r = certify_neighbor_side(&e, &m, UP).unwrap();
        assert!(r.proved.iter().all(|b| b.within_gates()));
    }
}

#[test]
fn compatible_knots_in_both_directions_are_solved() {
    let r = solve(&SOURCE).unwrap();
    check(&SOURCE, &r);
    let f = Faces::new(&SOURCE);
    let case = dump::mixed_axis(
        "compatible",
        &start(&SOURCE),
        &sides(&f.segments(), 1),
        Ok(&r),
    );
    dump::write_mixed_axis("compatible.json", &[case]);
    // Order 2 meets order 2 at two corners, order 1 meets order 1 at two.
    let orders: Vec<_> = r.corners.iter().map(|c| c.orders).collect();
    assert_eq!(orders[0], [Some(2); 2]);
    assert_eq!(orders[3], [Some(2); 2]);
    assert_eq!(orders[1..3], [[Some(1); 2]; 2]);
    // The redundant knot of one face does not enter the patch.
    assert!(r.eliminated.iter().any(|e| e.side == Some(3)));

    let (patch, candidate) = (&r.boundary.patch.surface, start(&SOURCE));
    assert_eq!(patch.axes(), candidate.axes());
    for (a, b) in patch.weights().iter().zip(candidate.weights()) {
        assert!((a / b - 1.).abs() < 1e-14 && *a > 0.);
    }
    // Everything a side prescribes is the closed-form value, whichever side
    // gives it. Everything else, the boundaries included, is the candidate's.
    let exact = SOURCE.exact();
    let (nu, nv) = (patch.axes().0.pole_count(), patch.axes().1.pole_count());
    let mut moved = 0;
    for (k, p) in patch.poles().iter().enumerate() {
        let (i, j) = (k % nu, k / nu);
        let inner = (1..nu - 1).contains(&i) && (1..nv - 1).contains(&j);
        let from_candidate = distance(*p, candidate.poles()[k]);
        if inner && from_candidate > 1e-9 {
            moved += 1;
            assert!(distance(*p, exact.poles()[k]) < 1e-9, "{i} {j}");
        }
        assert!(inner || from_candidate < 1e-11);
    }
    assert!(moved >= 2 * (nu + nv) - 8, "{moved}");
}

/// The edges keep their refusal in the older function, with its numbers.
#[test]
fn the_single_axis_function_is_unchanged() {
    let f = Faces::new(&SOURCE);
    let s = f.segments();
    assert_eq!(
        match_certified_knotted_sides(&start(&SOURCE), &sides(&s, 1), UP).unwrap_err(),
        KnottedSideError::TransverseKnots { side: None }
    );
}

/// G1 meets G2 and G0 at a corner, in both roles.
#[test]
fn unequal_orders_at_a_corner_are_solved() {
    let mut cases = vec![];
    for orders in [
        [[[2, 1], [1, 2]], [[1, 2], [2, 1]]],
        [[[1, 2], [2, 1]], [[2, 1], [2, 1]]],
        [[[0, 2], [2, 1]], [[2, 1], [1, 0]]],
    ] {
        let s = with_orders(orders);
        let r = solve(&s).unwrap();
        check(&s, &r);
        let f = Faces::new(&s);
        cases.push(dump::mixed_axis(
            &format!("orders {orders:?}"),
            &start(&s),
            &sides(&f.segments(), 1),
            Ok(&r),
        ));
        for c in &r.corners {
            let end = [
                usize::from(c.corner[0] == Edge::UMax),
                usize::from(c.corner[1] == Edge::VMax),
            ];
            let want = [orders[1][end[0]][end[1]], orders[0][end[1]][end[0]]];
            assert_eq!(c.orders, want.map(Some));
        }
    }
    dump::write_mixed_axis("orders.json", &cases);
}

/// Knots of the candidate that carry nothing do not enter the patch.
#[test]
fn redundant_candidate_knots_are_removed() {
    let mut c = start(&SOURCE);
    for (d, t) in [
        (Direction::U, 1.3),
        (Direction::V, 3.1),
        (Direction::U, 1.3),
    ] {
        c = insert_knot(&c, d, t).unwrap();
    }
    let f = Faces::new(&SOURCE);
    let s = f.segments();
    let r = match_certified_mixed_axis_sides(&c, &sides(&s, 1), UP).unwrap();
    check(&SOURCE, &r);
    let own = r.eliminated.iter().filter(|e| e.side.is_none());
    assert_eq!(own.map(|e| e.count).sum::<usize>(), 3);
    let case = dump::mixed_axis("redundant knots", &c, &sides(&s, 1), Ok(&r));
    dump::write_mixed_axis("redundant.json", &[case]);
}

/// The same problem with U and V exchanged has the same patch.
#[test]
fn exchanged_parameters_give_the_same_patch() {
    let f = Faces::new(&SOURCE);
    let s = f.segments();
    let one = solve(&SOURCE).unwrap();
    let other: Vec<_> = sides(&s, 1)
        .into_iter()
        .map(|m| NeighborSideMatch {
            candidate_edge: match m.candidate_edge {
                Edge::UMin => Edge::VMin,
                Edge::UMax => Edge::VMax,
                Edge::VMin => Edge::UMin,
                Edge::VMax => Edge::UMax,
            },
            ..m
        })
        .collect();
    let two = match_certified_mixed_axis_sides(&turned(&start(&SOURCE)), &other, [0., 0., -1.]);
    let two = two.unwrap();
    let case = dump::mixed_axis("exchanged", &turned(&start(&SOURCE)), &other, Ok(&two));
    dump::write_mixed_axis("exchanged.json", &[case]);
    assert_eq!(one.lines[0], two.lines[1]);
    assert_eq!(one.lines[1], two.lines[0]);
    let back = turned(&two.boundary.patch.surface);
    let one = &one.boundary.patch.surface;
    assert_eq!(one.axes(), back.axes());
    for (a, b) in one.poles().iter().zip(back.poles()) {
        assert!(distance(*a, *b) < 1e-9);
    }
}

/// Each defect changes one corner derivative of one face and nothing else.
#[test]
fn contradictions_are_named_by_their_first_derivative() {
    use CornerCause::*;
    let mut cases = vec![];
    for (defect, want, cause_wanted) in [
        ((1, 0, 5e-3), None, Normal),
        ((1, 1, 1e-5), Some(0), Twist),
        ((2, 0, 1e-5), None, Curvature),
        ((2, 1, 1e-6), Some(0), HigherOrder),
        ((2, 2, 1e-8), Some(0), HigherOrder),
    ] {
        let s = Source { defect, ..SOURCE };
        let e = solve(&s).unwrap_err();
        let MixedAxisError::Corner {
            corner,
            side,
            against,
            derivative,
            gap_mm,
            pole_gap_mm,
            cause,
            measure,
            ..
        } = e
        else {
            panic!("{e:?}")
        };
        assert_eq!(corner, [Edge::UMin, Edge::VMin]);
        assert_eq!((side, against, cause), (2, want, cause_wanted));
        assert_eq!(derivative, [defect.0, defect.1]);
        // c x^a y^b with x and y linear through second order at the corner.
        let f = [1., 1., 2.];
        let exact = defect.2
            * f[defect.0]
            * f[defect.1]
            * speed(0).powi(defect.0 as i32)
            * speed(1).powi(defect.1 as i32);
        assert!((gap_mm / exact - 1.).abs() < 1e-3, "{gap_mm} {exact}");
        assert!(pole_gap_mm > 1e-8 && pole_gap_mm.is_finite());
        cases.push(dump::mixed_axis(
            &format!("{cause:?} {derivative:?}"),
            &start(&s),
            &sides(&Faces::new(&s).segments(), 1),
            Err(([0, 0], derivative, gap_mm)),
        ));
        if cause == Twist {
            // II of the two unit tangents for the graph z(x, y).
            let j = SOURCE.exact().jet(0., 0.).unwrap();
            let [p, q] = [j[1][0][2] / j[1][0][0], j[0][1][2] / j[0][1][1]];
            let size = (1. + p * p + q * q) * (1. + p * p) * (1. + q * q);
            let g = measure.twist_gap.unwrap() * size.sqrt();
            assert!((g / defect.2 - 1.).abs() < 1e-6, "{g}");
        }
    }
    dump::write_mixed_axis("refused.json", &cases);
}

/// Right at the gate: a defect below it is absorbed and still proved, one
/// above it is refused although every second-order invariant agrees.
#[test]
fn nearly_compatible_corners_follow_the_unchanged_gate() {
    let size = |c: f64| Source {
        defect: (2, 2, c),
        ..SOURCE
    };
    let Err(MixedAxisError::Corner { pole_gap_mm, .. }) = solve(&size(1e-8)) else {
        panic!()
    };
    let gate = 1e-8 * 1e-8 / pole_gap_mm;
    let r = solve(&size(0.9 * gate)).unwrap();
    let s = size(0.9 * gate);
    let case = dump::mixed_axis(
        "near gate",
        &start(&s),
        &sides(&Faces::new(&s).segments(), 1),
        Ok(&r),
    );
    dump::write_mixed_axis("near_gate.json", &[case]);
    assert!(r.corners[0].pole_gap_mm > 0.8e-8);
    assert!(r
        .sides
        .iter()
        .all(|s| s.proved.iter().all(|p| p.within_gates())));
    let e = solve(&size(1.1 * gate)).unwrap_err();
    assert!(matches!(
        e,
        MixedAxisError::Corner {
            derivative: [2, 2],
            cause: CornerCause::HigherOrder,
            ..
        }
    ));
}

/// Differences below the gate in lower derivatives enter the next ones, here
/// with the first knots at 0.01 and 0.02 of the edges. With x and y linear
/// through second order, x y has no derivative (2, 2) and x none (2, 0), but
/// both move that pole.
#[test]
fn reported_gaps_include_lower_differences() {
    let mut near = SOURCE;
    near.knot = [[0.01; 2], [0.02, 0.3125]];
    let pole = |d: (usize, usize, f64)| match solve(&Source { defect: d, ..near }) {
        Err(MixedAxisError::Corner { pole_gap_mm, .. }) => pole_gap_mm / d.2,
        other => panic!("{other:?}"),
    };
    let mut cases = vec![];
    for (low, high) in [((1, 1), (2, 2)), ((1, 0), (2, 0))] {
        let offset = (low.0, low.1, 0.45e-8 / pole((low.0, low.1, 1e-3)));
        let defect = (high.0, high.1, 1e-8 / pole((high.0, high.1, 1e-3)));
        let s = Source {
            defect,
            offset,
            ..near
        };
        let Err(MixedAxisError::Corner {
            derivative,
            gap_mm,
            pole_gap_mm,
            ..
        }) = solve(&s)
        else {
            panic!()
        };
        assert_eq!(derivative, [high.0, high.1]);
        let [x, y] = [speed(0), speed(1)];
        let size = |(a, b, c): (usize, usize, f64)| {
            let f = [1., 1., 2.];
            c * f[a] * f[b] * x.powi(a as i32) * y.powi(b as i32)
        };
        let error = (gap_mm / size(defect) - 1.).abs();
        assert!(error < 2e-3, "{gap_mm} {} {pole_gap_mm}", size(defect));
        // At a tenth of both
        // all poles are within the gate. The report shows both derivatives.
        let tenth = |(a, b, c): (usize, usize, f64)| (a, b, c / 10.);
        let r = solve(&Source {
            defect: tenth(defect),
            offset: tenth(offset),
            ..near
        });
        let all = r.unwrap().corners[0].derivative_gaps_mm;
        for (a, b, c) in [tenth(defect), tenth(offset)] {
            let found = all[a][b].unwrap();
            assert!((found / size((a, b, c)) - 1.).abs() < 2e-2, "{found}");
        }
        cases.push(dump::mixed_axis(
            &format!("lower {low:?} below {high:?}"),
            &start(&s),
            &sides(&Faces::new(&s).segments(), 1),
            Err(([0, 0], derivative, gap_mm)),
        ));
    }
    dump::write_mixed_axis("lower_offsets.json", &cases);
}

/// The candidate with every knot at one fraction moved to another place.
fn moved(c: &Surface, from: f64, to: f64) -> Surface {
    let axis = |a: &Axis| {
        let k = a.knots().iter();
        let k = k.map(|k| if *k == from { to } else { *k }).collect();
        Axis::new(a.degree(), k).unwrap()
    };
    let (u, v) = c.axes();
    Surface::new(axis(u), axis(v), c.poles().to_vec(), c.weights().to_vec()).unwrap()
}

/// The patch keeps the candidate's knot, and the proof sees the order of the
/// original segment up to the original junction. One unit in the last place
/// is enough for a refusal.
#[test]
fn a_knot_beside_a_junction_is_not_taken_for_it() {
    let f = Faces::new(&SOURCE);
    let s = f.segments();
    let c = bent(&SOURCE.exact(), 0.5);
    for t in [
        0.5_f64.next_up(),
        0.5_f64.next_down(),
        0.5 + 3e-13,
        0.5 - 9e-13,
    ] {
        let e = match_certified_mixed_axis_sides(&moved(&c, 0.5, t), &sides(&s, 1), UP);
        let e = e.unwrap_err();
        assert!(
            matches!(
                e,
                MixedAxisError::Knotted(KnottedSideError::Neighbor(
                    NeighborSideError::ContinuityNotProved { .. }
                ))
            ),
            "{t} {e:?}"
        );
    }
}

/// Two more knots of full multiplicity in U, and poles between them that no
/// single knot can give.
fn pair(c: &Surface, t: f64, gap: f64) -> Surface {
    let mut c = c.clone();
    for t in [t, t + gap] {
        for _ in 0..4 {
            c = insert_knot(&c, Direction::U, t).unwrap();
        }
    }
    let (u, v) = c.axes();
    let n = u.pole_count();
    let at = u.knots().iter().position(|k| *k == t).unwrap();
    let mut q = c.poles().to_vec();
    for j in 4..v.pole_count() - 4 {
        q[j * n + at][2] += 0.25;
    }
    Surface::new(u.clone(), v.clone(), q, c.weights().to_vec()).unwrap()
}

#[test]
fn near_but_distinct_knots_are_not_merged() {
    let f = Faces::new(&SOURCE);
    let s = f.segments();
    let m = sides(&s, 1);
    let c = bent(&SOURCE.exact(), 0.5);
    for gap in [f64::EPSILON, 5e-13] {
        let e = match_certified_mixed_axis_sides(&pair(&c, 0.375, gap), &m, UP).unwrap_err();
        let fractions = [0.375, 0.375 + gap];
        assert_eq!(
            e,
            MixedAxisError::NearKnots {
                side: None,
                direction: Direction::U,
                fractions
            }
        );
    }
    // Beyond that distance every span counts in full, however short.
    let e = match_certified_mixed_axis_sides(&pair(&c, 0.375, 3e-12), &m, UP).unwrap_err();
    assert_eq!(
        e,
        MixedAxisError::Knotted(KnottedSideError::NormalBudget {
            pairs: 5 * 3 * 156 * 156,
            limit: 262_144
        })
    );
    // Knots that carry nothing go by the checked bound, and are reported.
    let mut c = c;
    for t in [0.375, 0.375_f64.next_up()] {
        c = insert_knot(&c, Direction::U, t).unwrap();
    }
    let r = match_certified_mixed_axis_sides(&c, &m, UP).unwrap();
    check(&SOURCE, &r);
    let own = r.eliminated.iter().filter(|e| e.side.is_none());
    assert_eq!(own.map(|e| e.count).sum::<usize>(), 2);
}

/// Knots of two faces 4e-13 apart share one line. That is reported, and the
/// proofs still use each face with its own knot.
#[test]
fn knots_of_different_faces_on_one_line_are_reported() {
    let mut s = SOURCE;
    s.knot[0][1] += 4e-13;
    let f = Faces::new(&s);
    let c = start(&SOURCE);
    let r = match_certified_mixed_axis_sides(&c, &sides(&f.segments(), 1), UP).unwrap();
    check(&SOURCE, &r);
    assert!((3e-13..5e-13).contains(&r.line_spread), "{}", r.line_spread);
    assert!(solve(&SOURCE).unwrap().line_spread < 1e-15);
    let case = dump::mixed_axis("near knots", &c, &sides(&f.segments(), 1), Ok(&r));
    dump::write_mixed_axis("near_knots.json", &[case]);
}

/// The candidate's knot at 0.25, one face 8e-13 before it and one 8e-13 after
/// it. The two faces are 1.6e-12 apart, twice the distance to the candidate.
#[test]
fn line_spread_is_the_largest_distance_of_any_two_sources() {
    let c = start(&SOURCE);
    let mut cases = vec![];
    for (name, d) in [("before and after", 8e-13), ("after and before", -8e-13)] {
        let mut s = SOURCE;
        s.knot[0] = [0.25 - d, 0.25 + d];
        let f = Faces::new(&s);
        let r = match_certified_mixed_axis_sides(&c, &sides(&f.segments(), 1), UP).unwrap();
        check(&SOURCE, &r);
        assert!((r.line_spread - 1.6e-12).abs() < 1e-14, "{}", r.line_spread);
        cases.push(dump::mixed_axis(name, &c, &sides(&f.segments(), 1), Ok(&r)));
    }
    dump::write_mixed_axis("three_sources.json", &cases);
}

/// A wrong speed keeps the geometry and contradicts the crossing boundary.
#[test]
fn a_wrong_speed_is_a_parametrization_conflict() {
    let f = Faces::new(&SOURCE);
    let mut s = f.segments();
    for c in &mut s[1][0] {
        c.scale *= 1.01;
    }
    let e = match_certified_mixed_axis_sides(&start(&SOURCE), &sides(&s, 1), UP).unwrap_err();
    assert!(matches!(
        e,
        MixedAxisError::Corner {
            side: 2,
            against: None,
            derivative: [1, 0],
            cause: CornerCause::Parametrization,
            ..
        }
    ));
}

#[test]
fn weights_that_do_not_continue_a_face_are_refused() {
    let f = Faces::new(&SOURCE);
    let c = start(&SOURCE);
    let (u, v) = c.axes();
    let n = u.pole_count();
    let mut w = c.weights().to_vec();
    w[4 * n + 1] *= 1.001;
    let c = Surface::new(u.clone(), v.clone(), c.poles().to_vec(), w).unwrap();
    let e = match_certified_mixed_axis_sides(&c, &sides(&f.segments(), 1), UP).unwrap_err();
    assert_eq!(
        e,
        MixedAxisError::Weights {
            side: 2,
            segment: 0
        }
    );
}

#[test]
fn limits_hold_before_anything_is_solved() {
    // Twelve cells of degree six by six.
    let mut s = SOURCE;
    s.jump[1][1] = 5e-5;
    assert_eq!(
        solve(&s).unwrap_err(),
        MixedAxisError::Knotted(KnottedSideError::NormalBudget {
            pairs: 12 * 156 * 156,
            limit: 262_144
        })
    );
}

#[test]
fn unusable_numbers_are_refused() {
    let f = Faces::new(&SOURCE);
    let c = start(&SOURCE);
    for x in [f64::NAN, f64::INFINITY, 1e308] {
        let mut s = f.segments();
        s[1][0][0].uv_offset[1] = x;
        assert!(match_certified_mixed_axis_sides(&c, &sides(&s, 1), UP).is_err());
        let mut s = f.segments();
        s[0][1][1].scale = x;
        assert!(match_certified_mixed_axis_sides(&c, &sides(&s, 1), UP).is_err());
        let s = f.segments();
        let up = [0., x, f64::NAN];
        assert!(match_certified_mixed_axis_sides(&c, &sides(&s, 1), up).is_err());
    }
    let s = f.segments();
    assert!(match_certified_mixed_axis_sides(&c, &[], UP).is_err());
    let m = sides(&s, 1);
    assert!(match_certified_mixed_axis_sides(&c, &[m[0], m[0]], UP).is_err());
    // Poles near the largest number. No panic and no patch.
    let (u, v) = c.axes();
    let q = c.poles().iter().map(|p| p.map(|x| x * 1e306)).collect();
    if let Ok(huge) = Surface::new(u.clone(), v.clone(), q, c.weights().to_vec()) {
        assert!(match_certified_mixed_axis_sides(&huge, &m, UP).is_err());
    }
}

/// A knot one hundredth of an edge away from a corner.
#[test]
fn a_knot_close_to_a_corner() {
    let mut s = SOURCE;
    s.knot[0] = [0.01; 2];
    check(&s, &solve(&s).unwrap());
}

/// The layout that `boundary_knotted_u_edge_sides.rs` keeps refused in the
/// single-axis function: order changes on both axes beside one plane.
#[test]
fn order_changes_beside_a_plane_are_solved() {
    let plane = |x: [f64; 2], y: [f64; 2], d: usize| {
        let q = (0..=d)
            .flat_map(|j| (0..=d).map(move |i| [i, j].map(|k| k as f64 / d as f64)))
            .map(|[u, v]| [x[0] + (x[1] - x[0]) * u, y[0] + (y[1] - y[0]) * v, 0.])
            .collect();
        Surface::new(bezier(d), bezier(d), q, vec![1.; (d + 1) * (d + 1)]).unwrap()
    };
    let c = plane([0., 100.], [0., 100.], 5);
    let map = TrimCorrespondence::new(vec![0., 1.], vec![1.; 2]).unwrap();
    let ring = |x: [f64; 2]| {
        let p = [[x[0], 0.5], [x[1], 0.5], [x[1], 0.], [x[0], 0.]];
        (0..4)
            .map(|i| segment(p[i], p[(i + 1) % 4]))
            .collect::<Vec<_>>()
    };
    let low = HALVES.map(|h| {
        let s = plane([0., 100.], [-50., 50.], 1);
        FreeTrimRegion::new(s, ring(h), vec![]).unwrap()
    });
    let left = HALVES.map(|h| {
        let s = plane([0., 100.], [-50., 50.], 1);
        let q = s.poles().iter().map(|p| [p[1], p[0], 0.]).collect();
        let s = Surface::new(bezier(1), bezier(1), q, vec![1.; 4]).unwrap();
        FreeTrimRegion::new(s, ring(h), vec![]).unwrap()
    });
    let parts = |faces: &'static [FreeTrimRegion; 2], orders: [usize; 2]| {
        [0, 1].map(|k| NeighborSegment {
            segment: TrimSideSegment {
                neighbor: &faces[k],
                ring: 0,
                arc: 0,
                span: [0., 1.],
                order: orders[k],
            },
            side_interval: HALVES[k],
            correspondence: Box::leak(Box::new(map.clone())),
            reverse: false,
            uv_offset: [0., -0.1],
            scale: 10.,
        })
    };
    let (low, left) = (Box::leak(Box::new(low)), Box::leak(Box::new(left)));
    let (a, b) = (parts(low, [2, 1]), parts(left, [1, 2]));
    let on = |candidate_edge, segments| NeighborSideMatch {
        candidate_edge,
        segments,
        junction_order: 1,
    };
    let m = [on(Edge::VMin, &a), on(Edge::UMin, &b)];
    assert_eq!(
        match_certified_knotted_sides(&c, &m, UP).unwrap_err(),
        NeighborSideError::MixedOrderLayout { side: 1 }.into()
    );
    let r = match_certified_mixed_axis_sides(&c, &m, UP).unwrap();
    assert_eq!(r.corners.len(), 3);
    assert_eq!(r.corners[0].orders, [Some(1), Some(2)]);
    assert!(r.boundary.patch.surface.poles().iter().all(|p| p[2] == 0.));

    // The same points over weights 1 + v / 5. A side of order 0 prescribes
    // no derivative and hence no weight, a side of order 1 does.
    let w: Vec<f64> = (0..36).map(|k| 1. + 0.2 * (k / 6) as f64 / 5.).collect();
    let q = (0..36)
        .map(|k| {
            let j = (k / 6) as f64;
            [
                20. * (k % 6) as f64,
                100. * (j / 5. + 0.2 * j * (j - 1.) / 20.) / w[k],
                0.,
            ]
        })
        .collect();
    let c = Surface::new(bezier(5), bezier(5), q, w).unwrap();
    let e = match_certified_mixed_axis_sides(&c, &m, UP).unwrap_err();
    assert_eq!(
        e,
        MixedAxisError::Weights {
            side: 1,
            segment: 0
        }
    );
    let b = parts(left, [0, 0]);
    let m = [on(Edge::VMin, &a), on(Edge::UMin, &b)];
    let r = match_certified_mixed_axis_sides(&c, &m, UP).unwrap();
    assert!(r.sides[0].proved.iter().all(|p| p.within_gates()));
}
