//! The transposed profile: knotted original faces on `UMin` and `UMax`.
#[path = "support/knotted_fixture.rs"]
mod fixture;
#[path = "support/trim_dump.rs"]
mod trim_dump;

use fixture::*;
use witness_x::{
    boundary::{
        certify_neighbor_side, match_certified_knotted_sides, measure_corner_conflict,
        CornerConflict, KnottedSideError, NeighborSegment, NeighborSideError, NeighborSideMatch,
        SegmentedSideIssue, TrimCorrespondence, TrimMatchError, TrimSideSegment, NETWORK_POLES,
    },
    differential::analyze,
    network::{Edge, NetworkError},
    nurbs::Surface,
    refine::{elevate_degree, insert_knot, restrict_surface, Direction},
    trim::FreeTrimRegion,
};

const ORIGINAL: Layout = Layout {
    knot: [[0.125, 0.75], [0.3125, 0.875]],
    jump: [[2e-4, -3e-4], [-2.5e-4, 1.5e-4]],
    reversed: [[true, false], [false, false]],
};
/// One redundant knot, two faces with a knot at the same fraction, and the
/// other trims stored backwards.
const UNEQUAL: Layout = Layout {
    knot: [[0.25, 0.8125], [0.40625, 0.8125]],
    jump: [[-2e-4, 2.5e-4], [0., -1.5e-4]],
    reversed: [[false, true], [true, true]],
};
const ORDERS: [([[usize; 2]; 2], usize); 5] = [
    ([[2, 1], [1, 2]], 1),
    ([[1, 2], [2, 1]], 1),
    ([[2, 0], [0, 1]], 1),
    ([[1, 1], [1, 1]], 1),
    ([[0, 2], [2, 0]], 0),
];
const DOWN: [f64; 3] = [0., 0., -1.];

fn on_u(edge: Edge) -> Edge {
    match edge {
        Edge::UMin => Edge::VMin,
        Edge::UMax => Edge::VMax,
        Edge::VMin => Edge::UMin,
        Edge::VMax => Edge::UMax,
    }
}
fn turn(m: NeighborSideMatch<'_>) -> NeighborSideMatch<'_> {
    NeighborSideMatch {
        candidate_edge: on_u(m.candidate_edge),
        ..m
    }
}

/// Closed-form audit of the U edge itself, without exchanging parameters:
/// position, normal sine and principal curvature gaps of one segment.
fn audit_u(l: &Layout, s: &Surface, end: usize, k: usize) -> [f64; 3] {
    // The patch's own stored knots, which may be rounded from the nominal.
    let mut cuts = s.axes().1.knots().to_vec();
    cuts.dedup();
    assert_eq!(cuts.len(), breaks(l).len() + 2);
    let mut worst = [0_f64; 3];
    for w in cuts
        .windows(2)
        .filter(|w| usize::from(w[0] > G - 1e-9) == k)
    {
        let [a, b] = [w[0], w[1]];
        let part = restrict_surface(s, [[0., 1.], [a, b]]).unwrap();
        let c = profile(l, end, k, a > l.knot[end][k] - 1e-9);
        for i in 0..=251 {
            let f = if i == 251 {
                b
            } else {
                a + (b - a) * i as f64 / 251.
            };
            let j = part.jet(end as f64, f).unwrap();
            let x = x_at(k, f);
            let q = [x, at(height(end, k), f) / at(position(k).1, f), at(c, x)];
            let d1 = c[1] + 2. * c[2] * x + 3. * c[3] * x * x;
            let d2 = 2. * c[2] + 6. * c[3] * x;
            let size = d1.hypot(1.);
            let n = [-d1 / size, 0., 1. / size];
            let g = analyze(&j).unwrap();
            let m = g.normal;
            let e = [m[1] * n[2], m[2] * n[0] - m[0] * n[2], m[1] * n[0]];
            let mut p = g.principal.map(f64::abs);
            p.sort_by(f64::total_cmp);
            let length = |v: [f64; 3]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
            let gap: [f64; 3] = std::array::from_fn(|i| j[0][0][i] - q[i]);
            worst[0] = worst[0].max(length(gap));
            worst[1] = worst[1].max(length(e));
            worst[2] = worst[2]
                .max(p[0])
                .max((p[1] - d2.abs() / size.powi(3)).abs());
        }
    }
    worst
}

#[test]
fn transposed_originals_give_the_transposed_patch_bit_for_bit() {
    let mut cases = vec![];
    for (name, l) in [("original", ORIGINAL), ("unequal", UNEQUAL)] {
        let n = Faces::new(&l);
        let before = n.faces.clone();
        let start = bent(&exact(&l), 0.5);
        let start_u = turned(&start);
        for (orders, junction) in ORDERS {
            let s = [n.segments(&l, 0, orders[0]), n.segments(&l, 1, orders[1])];
            let m = [side(0, &s[0], junction), side(1, &s[1], junction)];
            let v = match_certified_knotted_sides(&start, &m, UP).unwrap();
            let mu = m.map(turn);
            let u = match_certified_knotted_sides(&start_u, &mu, DOWN)
                .unwrap_or_else(|e| panic!("{name} {orders:?}: {e:?}"));
            let out = &u.boundary.patch.surface;
            assert_eq!(*out, turned(&v.boundary.patch.surface), "{name} {orders:?}");
            assert_eq!(v.cut_direction(), Some(Direction::U));
            assert_eq!(u.cut_direction(), Some(Direction::V));
            assert_eq!(u.lines, v.lines);
            assert_eq!(u.network_poles, v.network_poles);
            assert!(u.network_poles.iter().all(|p| *p <= NETWORK_POLES));
            assert_eq!(u.eliminated, v.eliminated);
            // Only the redundant knot is gone, and no genuine one.
            assert_eq!(u.eliminated.is_empty(), name == "original");
            let fractions: Vec<f64> = u.lines.iter().map(|l| l.fraction).collect();
            assert_eq!(fractions.len(), breaks(&l).len());
            for (x, y) in fractions.iter().zip(breaks(&l)) {
                assert!((x - y).abs() < 1e-12);
            }
            assert!(u
                .lines
                .iter()
                .all(|i| i.continuity >= if i.fraction == G { junction } else { 2 }));
            assert!(u.boundary.max_protected_edge_gap_mm <= 1e-8);
            for (end, s) in u.sides.iter().enumerate() {
                assert_eq!(s.candidate_edge, [Edge::UMin, Edge::UMax][end]);
                assert_eq!(s.junctions, v.sides[end].junctions);
                for k in 0..2 {
                    let (x, b, order) = (audit_u(&l, out, end, k), &s.proved[k], orders[end][k]);
                    let w = &v.sides[end].proved[k];
                    println!("{name} {orders:?} end {end} face {k}: actual={x:?} U={b:?} V={w:?}");
                    assert!(b.within_gates() && x[0] < 1e-10 && b.position_mm + 1e-12 > x[0]);
                    assert_eq!(b.normal_angle_deg.is_some(), order > 0);
                    assert_eq!(b.shape_operator_gap.is_some(), order > 1);
                    assert!(order == 0 || x[1] < 1e-9);
                    assert!(order < 2 || x[2] < 1e-9);
                    assert!(order > 0 || x[1] > 1e-3, "{x:?}");
                    assert!(order > 1 || x[2] > 1e-4, "{x:?}");
                }
                assert!(certify_neighbor_side(out, &mu[end], DOWN).is_ok());
            }
            assert_eq!(n.faces, before);
            if name == "unequal" {
                cases.push(dump(
                    &format!("{name} {orders:?} C{junction}"),
                    &start_u,
                    &mu,
                    &u,
                ));
            }
        }
    }
    trim_dump::write_u_edge("transposed.json", &cases);
}
fn dump(
    name: &str,
    start: &Surface,
    m: &[NeighborSideMatch<'_>],
    r: &witness_x::boundary::CertifiedKnottedSides,
) -> String {
    let lines: Vec<_> = r.lines.iter().map(|l| (l.fraction, l.continuity)).collect();
    trim_dump::u_edge(
        name,
        start,
        &r.boundary.patch.surface,
        m,
        &r.sides,
        &lines,
        r.boundary.max_protected_edge_gap_mm,
    )
}

fn is_solve(e: KnottedSideError) -> bool {
    matches!(
        e,
        KnottedSideError::Neighbor(NeighborSideError::Match(TrimMatchError::Network(
            NetworkError::Solve(_)
        )))
    )
}
fn whole() -> TrimCorrespondence {
    TrimCorrespondence::new(vec![0., 1.], vec![1.; 2]).unwrap()
}
fn size(x: [f64; 3]) -> f64 {
    x.iter().map(|c| c * c).sum::<f64>().sqrt()
}
/// One G1 segment against a lateral face, stated before transposition. The
/// scale is that of the unaltered lateral face of `patch`.
fn lateral_segment<'a>(
    patch: &Surface,
    face: &'a FreeTrimRegion,
    map: &'a TrimCorrespondence,
    last: bool,
) -> [NeighborSegment<'a>; 1] {
    let own = lateral(patch, last);
    let d = patch.jet(f64::from(u8::from(last)), 0.5).unwrap()[1][0];
    let g = own.surface().jet(1., 0.5).unwrap()[1][0];
    [NeighborSegment {
        segment: TrimSideSegment {
            neighbor: face,
            ring: 0,
            arc: 0,
            span: [0., 1.],
            order: 1,
        },
        side_interval: [0., 1.],
        correspondence: map,
        reverse: false,
        uv_offset: [-0.1, 0.],
        scale: size(d) / (0.1 * size(g)),
    }]
}
fn end_side<'a>(last: bool, segments: &'a [NeighborSegment<'a>]) -> NeighborSideMatch<'a> {
    NeighborSideMatch {
        candidate_edge: if last { Edge::UMax } else { Edge::UMin },
        segments,
        junction_order: 0,
    }
}

#[test]
fn transposed_face_charts_and_all_four_sides() {
    let l = ORIGINAL;
    let e = exact(&l);
    let start = turned(&bent(&e, 0.5));
    // Every original face also stated in exchanged native parameters.
    let mut n = Faces::new(&l);
    n.faces = n.faces.map(|f| f.map(|f| turned_face(&f)));
    let before = n.faces.clone();
    let orders = [[2, 1], [1, 2]];
    let s = [0, 1].map(|end| {
        n.segments(&l, end, orders[end]).map(|mut c| {
            c.uv_offset.swap(0, 1);
            c
        })
    });
    let map = whole();
    let faces = [lateral(&e, false), lateral(&e, true)];
    let ends = [false, true].map(|b| lateral_segment(&e, &faces[usize::from(b)], &map, b));
    let m = [
        side(0, &s[0], 1),
        end_side(false, &ends[0]),
        side(1, &s[1], 1),
        end_side(true, &ends[1]),
    ]
    .map(turn);
    let r = match_certified_knotted_sides(&start, &m, DOWN).unwrap();
    assert_eq!(r.cut_direction(), Some(Direction::V));
    assert!(r
        .sides
        .iter()
        .flat_map(|s| &s.proved)
        .all(|b| b.within_gates()));
    for (end, o) in orders.iter().enumerate() {
        for (k, order) in o.iter().enumerate() {
            let x = audit_u(&l, &r.boundary.patch.surface, end, k);
            assert!(
                x[0] < 1e-10 && x[1] < 1e-9 && (*order < 2 || x[2] < 1e-9),
                "{x:?}"
            );
        }
    }
    assert_eq!(n.faces, before);
    trim_dump::write_u_edge("four_sides.json", &[dump("four sides", &start, &m, &r)]);
}

#[test]
fn limits_are_the_same_numbers_in_both_profiles() {
    let l = ORIGINAL;
    let n = Faces::new(&l);
    let e = exact(&l);
    let mixed = [n.segments(&l, 0, [2, 1]), n.segments(&l, 1, [1, 2])];
    let plain = [n.segments(&l, 0, [1, 1]), n.segments(&l, 1, [1, 1])];
    let run = |c: &Surface, s: &[[NeighborSegment<'_>; 2]; 2]| {
        let m = [side(0, &s[0], 1), side(1, &s[1], 1)];
        let v = match_certified_knotted_sides(c, &m, UP).unwrap_err();
        let u = match_certified_knotted_sides(&turned(c), &m.map(turn), DOWN).unwrap_err();
        assert_eq!(u, v);
        u
    };
    let insert = |t: &[f64]| {
        t.iter()
            .fold(e.clone(), |s, t| insert_knot(&s, Direction::U, *t).unwrap())
    };
    let high = (0..4).fold(e.clone(), |s, _| elevate_degree(&s, Direction::U).unwrap());
    assert_eq!(
        run(&high, &mixed),
        KnottedSideError::NetworkBudget {
            cell: 2,
            poles: 260,
            limit: 256
        }
    );
    assert_eq!(
        run(&high, &plain),
        KnottedSideError::NormalBudget {
            pairs: 341_550,
            limit: 262_144
        }
    );
    let many: Vec<f64> = (1..=12).map(|i| i as f64 / 13.).collect();
    assert_eq!(
        run(&bent(&insert(&many), 0.5), &mixed),
        KnottedSideError::CellLimit {
            cells: 18,
            limit: 17
        }
    );
    assert_eq!(
        run(&bent(&insert(&[0.625; 8]), 0.5), &mixed),
        KnottedSideError::InteriorContinuity {
            fraction: 0.625,
            required: 1,
            available: 0
        }
    );
    // Knots or order changes in both directions have no common cut.
    let crossed = insert_knot(&e, Direction::V, 0.5).unwrap();
    assert_eq!(
        run(&crossed, &mixed),
        KnottedSideError::TransverseKnots { side: None }
    );
    let face = lateral(&e, false);
    let map = whole();
    let [one] = lateral_segment(&e, &face, &map, false);
    let halves = [0, 1].map(|k| NeighborSegment {
        segment: TrimSideSegment {
            span: HALVES[k],
            order: 1 - k,
            ..one.segment
        },
        side_interval: HALVES[k],
        ..one
    });
    // The refusal names what blocks the first direction tried, a cut in U.
    let m = [side(0, &mixed[0], 1), end_side(false, &halves)];
    assert_eq!(
        match_certified_knotted_sides(&e, &m, UP).unwrap_err(),
        NeighborSideError::MixedOrderLayout { side: 1 }.into()
    );
    assert_eq!(
        match_certified_knotted_sides(&turned(&e), &m.map(turn), DOWN).unwrap_err(),
        KnottedSideError::TransverseKnots { side: None }
    );
}

#[test]
fn incompatible_junctions_and_altered_faces_are_refused_with_numbers() {
    let l = ORIGINAL;
    let mut n = Faces::new(&l);
    let start = turned(&bent(&exact(&l), 0.5));
    for end in 0..2 {
        let s = n.segments(&l, end, [2, 2]);
        let e = match_certified_knotted_sides(&start, &[turn(side(end, &s, 1))], DOWN).unwrap_err();
        // Normal curvature jump along the edge at x = 50, from closed form.
        let (a, b) = (profile(&l, end, 0, true), profile(&l, end, 1, false));
        let d1 = a[1] + 2. * a[2] * 50. + 3. * a[3] * 2500.;
        let bend = |c: P| 2. * c[2] + 6. * c[3] * 50.;
        let y = height(end, 0);
        let t = [100., y[1] + 2. * y[2] * G, 100. * d1];
        let gap = (bend(a) - bend(b)).abs() * 1e4 / size(t).powi(2) / d1.hypot(1.);
        assert!(
            matches!(
                e,
                KnottedSideError::Neighbor(NeighborSideError::JunctionIncompatible {
                    side: 0, joint: 0, required: 2, available: Some(1), measure
                }) if (measure.edge_curvature_gap - gap).abs() < 1e-10
            ),
            "{gap} {e:?}"
        );
    }
    // One original pole pair moved by 1e-4 mm.
    let f = &n.faces[0][1];
    let (u, v) = f.surface().axes();
    let mut q = f.surface().poles().to_vec();
    q[2][2] += 1e-4;
    q[7][2] += 1e-4;
    let w = f.surface().weights().to_vec();
    let moved = Surface::new(u.clone(), v.clone(), q, w).unwrap();
    n.faces[0][1] = FreeTrimRegion::new(moved, f.loops()[0].clone(), vec![]).unwrap();
    let s = n.segments(&l, 0, [2, 1]);
    // The face now leaves its neighbor at the junction, measured there.
    let e = match_certified_knotted_sides(&start, &[turn(side(0, &s, 1))], DOWN).unwrap_err();
    assert!(
        matches!(
            e,
            KnottedSideError::Neighbor(NeighborSideError::Side {
                side: 0,
                issue: SegmentedSideIssue::SegmentGap { joint: 0, gap_mm }
            }) if gap_mm > 1e-6 && gap_mm < 1e-4
        ),
        "{e:?}"
    );
}

#[test]
fn incompatible_corners_and_rails_are_measured_in_both_profiles() {
    let l = ORIGINAL;
    let n = Faces::new(&l);
    let e = exact(&l);
    let s = n.segments(&l, 0, [2, 1]);
    let dz = 1e-3;
    // (corner derivative in U and V, gap, against a side, angle) of both.
    let run = |c: &Surface, m: &[NeighborSideMatch<'_>]| {
        let t: Vec<_> = m.iter().map(|m| turn(*m)).collect();
        // The solve keeps its own typed error in both profiles.
        let v = match_certified_knotted_sides(c, m, UP).unwrap_err();
        let u = match_certified_knotted_sides(&turned(c), &t, DOWN).unwrap_err();
        assert!(is_solve(v) && is_solve(u), "{v:?} {u:?}");
        let v = measure_corner_conflict(c, m, UP).unwrap().unwrap();
        let u = measure_corner_conflict(&turned(c), &t, DOWN)
            .unwrap()
            .unwrap();
        // Parameter domains do not enter the numbers.
        let d = [[-2., 6.], [3., 3.5]];
        assert_eq!(
            measure_corner_conflict(&on_domain(c, d), m, UP),
            Ok(Some(v))
        );
        let read = |e: CornerConflict| {
            assert_eq!(e.corner, [Edge::UMin, Edge::VMin]);
            let angle = e.angle_deg.unwrap();
            assert!(e.gap_mm.is_finite() && angle.is_finite());
            (e.derivative, e.gap_mm, e.side, e.against, angle)
        };
        let (v, u) = (read(v), read(u));
        assert_eq!((u.0, u.1), ([v.0[1], v.0[0]], v.1));
        assert!((u.4 - v.4).abs() < 1e-9);
        v
    };
    // The locked boundary u = 0 leaves the G2 face: its second pole of six
    // is moved, so its end derivative changes by 5 dz.
    let nu = e.axes().0.pole_count();
    let mut q = e.poles().to_vec();
    q[nu][2] += dz;
    let (a, b) = e.axes();
    let c = Surface::new(a.clone(), b.clone(), q, e.weights().to_vec()).unwrap();
    let r = run(&c, &[side(0, &s, 1)]);
    let slope = profile(&l, 0, 0, false)[1];
    let angle = (5. * dz / slope.hypot(1.) / SPEED.hypot(5. * dz))
        .asin()
        .to_degrees();
    assert_eq!((r.0, r.2, r.3), ([0, 1], 0, None));
    assert!(
        (r.1 - 5. * dz).abs() < 1e-11 && (r.4 - angle).abs() < 1e-9,
        "{r:?} {angle}"
    );

    // A lateral face turned away from the boundary v = 0, then one that only
    // twists. Its far row is 1/32 of the patch derivative away.
    let map = whole();
    let own = lateral(&e, false);
    let altered = |rows: std::ops::Range<usize>| {
        let s = own.surface();
        let mut q = s.poles().to_vec();
        rows.for_each(|j| q[2 * j][2] += dz);
        let (u, v) = s.axes();
        let s = Surface::new(u.clone(), v.clone(), q, s.weights().to_vec()).unwrap();
        FreeTrimRegion::new(s, own.loops()[0].clone(), vec![]).unwrap()
    };
    let face = altered(0..6);
    let end = lateral_segment(&e, &face, &map, false);
    let r = run(&e, &[side(0, &s, 1), end_side(false, &end)]);
    assert_eq!((r.0, r.2, r.3), ([1, 0], 1, None));
    assert!((r.1 - 32. * dz).abs() < 1e-10 && r.4 > 1e-3, "{r:?}");
    let face = altered(1..2);
    let end = lateral_segment(&e, &face, &map, false);
    let r = run(&e, &[side(0, &s, 1), end_side(false, &end)]);
    assert_eq!((r.0, r.2, r.3), ([1, 1], 1, Some(0)));
    assert!((r.1 - 5. * 32. * dz).abs() < 1e-10 && r.4 < 1e-9, "{r:?}");
    // Unaltered, the same corner is compatible.
    let end = lateral_segment(&e, &own, &map, false);
    let m = [side(0, &s, 1), end_side(false, &end)].map(turn);
    assert!(match_certified_knotted_sides(&turned(&e), &m, DOWN).is_ok());
    assert_eq!(measure_corner_conflict(&turned(&e), &m, DOWN), Ok(None));
}

/// The last corner examined is at `UMax` and `VMax`. Its conflict is reported
/// only if the three compatible corners before it are read with right signs.
#[test]
fn a_twist_at_the_last_of_four_corners_is_found_there() {
    let l = ORIGINAL;
    let n = Faces::new(&l);
    let e = exact(&l);
    let dz = 1e-3;
    let s = [n.segments(&l, 0, [2, 1]), n.segments(&l, 1, [1, 2])];
    let map = whole();
    let first = lateral(&e, false);
    let own = lateral(&e, true);
    let mut q = own.surface().poles().to_vec();
    q[2 * 4][2] += dz;
    let (u, v) = own.surface().axes();
    let w = own.surface().weights().to_vec();
    // A far pole acts on a rational end derivative by its weight ratio.
    let expected = 5. * 32. * dz * w[2 * 4] / w[2 * 4 + 1];
    let twisted = Surface::new(u.clone(), v.clone(), q, w).unwrap();
    let twisted = FreeTrimRegion::new(twisted, own.loops()[0].clone(), vec![]).unwrap();
    let ends = [
        lateral_segment(&e, &first, &map, false),
        lateral_segment(&e, &twisted, &map, true),
    ];
    let m = [
        side(0, &s[0], 1),
        end_side(false, &ends[0]),
        side(1, &s[1], 1),
        end_side(true, &ends[1]),
    ];
    let t = m.map(turn);
    for (c, m, d, at) in [
        (e.clone(), &m, UP, [Some(3), Some(2)]),
        (turned(&e), &t, DOWN, [Some(2), Some(3)]),
    ] {
        assert!(is_solve(
            match_certified_knotted_sides(&c, m, d).unwrap_err()
        ));
        let r = measure_corner_conflict(&c, m, d).unwrap().unwrap();
        assert_eq!(r.corner, [Edge::UMax, Edge::VMax]);
        assert_eq!(([Some(r.side), r.against], r.derivative), (at, [1, 1]));
        assert!((r.gap_mm - expected).abs() < 1e-9, "{r:?}");
    }
}

/// Asymmetric parameter domains of the candidate and of every face, dyadic and
/// general. Every proof is repeated. Both profiles agree bit for bit. Stating
/// trims on other domains rounds them, so the patch agrees with the one on
/// unit domains to a measured distance only.
#[test]
fn asymmetric_domains_are_solved_and_proved_in_both_profiles() {
    let l = UNEQUAL;
    let n = Faces::new(&l);
    let mut far = Faces::new(&l);
    let native = [[2., 6.], [-1., -0.75]];
    far.faces = far.faces.map(|f| f.map(|f| face_on_domain(&f, native)));
    let before = far.faces.clone();
    let start = bent(&exact(&l), 0.5);
    let orders = [[2, 1], [1, 2]];
    let s = [0, 1].map(|end| n.segments(&l, end, orders[end]));
    let t = [0, 1].map(|end| {
        far.segments(&l, end, orders[end]).map(|mut c| {
            c.uv_offset = std::array::from_fn(|i| c.uv_offset[i] * (native[i][1] - native[i][0]));
            c
        })
    });
    let unit = match_certified_knotted_sides(&start, &[side(0, &s[0], 1), side(1, &s[1], 1)], UP);
    let unit = unit.unwrap();
    let mut cases = vec![];
    for (name, domain) in [
        ("dyadic", [[-2., 6.], [3., 3.5]]),
        ("general", [[-1.7, 3.1], [10., 10.3]]),
    ] {
        let c = on_domain(&start, domain);
        let m = [side(0, &t[0], 1), side(1, &t[1], 1)];
        let v = match_certified_knotted_sides(&c, &m, UP).unwrap();
        let mu = m.map(turn);
        let u = match_certified_knotted_sides(&turned(&c), &mu, DOWN).unwrap();
        let out = &u.boundary.patch.surface;
        assert_eq!(*out, turned(&v.boundary.patch.surface), "{name}");
        assert_eq!(out.axes().0.domain(), domain[1]);
        // As in X55, the cut axis of the patch is stated in edge fractions.
        assert_eq!(out.axes().1.domain(), [0., 1.]);
        assert_eq!(u.cut_direction(), Some(Direction::V));
        let back = on_domain(out, [[0., 1.]; 2]);
        let same = turned(&unit.boundary.patch.surface);
        assert_eq!(back.axes().0, same.axes().0);
        assert_eq!(back.poles().len(), same.poles().len());
        let far = back.poles().iter().zip(same.poles());
        let far = far.map(|(p, q)| size(std::array::from_fn(|i| p[i] - q[i])));
        let far = far.fold(0., f64::max);
        println!("{name} pole distance {far:e}");
        assert!(far < 1e-9, "{far}");
        for (x, y) in u.lines.iter().zip(&unit.lines) {
            assert!((x.fraction - y.fraction).abs() < 1e-12 && x.continuity == y.continuity);
        }
        assert_eq!(u.lines.len(), unit.lines.len());
        assert!(u.boundary.max_protected_edge_gap_mm <= 1e-8);
        for (end, o) in orders.iter().enumerate() {
            for (k, order) in o.iter().enumerate() {
                let (x, b) = (audit_u(&l, &back, end, k), &u.sides[end].proved[k]);
                println!("{name} {end} {k} {x:?} {b:?}");
                assert!(b.within_gates() && x[0] < 1e-10 && x[1] < 1e-9);
                assert!(*order < 2 || x[2] < 1e-9);
            }
        }
        if name == "dyadic" {
            cases.push(dump("unequal, asymmetric domains", &turned(&c), &mu, &u));
        }
    }
    assert_eq!(far.faces, before);
    trim_dump::write_u_edge("domains.json", &cases);
}

/// A plane needs no cuts, so here the order changes of the sides alone ask
/// for both directions. Each side by itself is solved.
#[test]
fn order_changes_on_both_axes_are_refused() {
    let plane = |x: [f64; 2], y: [f64; 2], d: usize| {
        let q = (0..=d)
            .flat_map(|j| (0..=d).map(move |i| [i, j].map(|k| k as f64 / d as f64)))
            .map(|[u, v]| [x[0] + (x[1] - x[0]) * u, y[0] + (y[1] - y[0]) * v, 0.])
            .collect();
        Surface::new(bezier(d), bezier(d), q, vec![1.; (d + 1) * (d + 1)]).unwrap()
    };
    let c = plane([0., 100.], [0., 100.], 5);
    let map = whole();
    let ring = |x: [f64; 2]| {
        let p = [[x[0], 0.5], [x[1], 0.5], [x[1], 0.], [x[0], 0.]];
        (0..4)
            .map(|i| line(p[i], p[(i + 1) % 4]))
            .collect::<Vec<_>>()
    };
    // Faces below y = 0, cut at native v = 1/2, and their mirror at x = 0.
    let low = HALVES.map(|h| {
        let s = plane([0., 100.], [-50., 50.], 1);
        FreeTrimRegion::new(s, ring(h), vec![]).unwrap()
    });
    let left = low.clone().map(|f| {
        let s = f.surface();
        let q = s.poles().iter().map(|p| [p[1], p[0], 0.]).collect();
        let s = Surface::new(bezier(1), bezier(1), q, vec![1.; 4]).unwrap();
        FreeTrimRegion::new(s, f.loops()[0].clone(), vec![]).unwrap()
    });
    let segments = |faces: &'static [FreeTrimRegion; 2], orders: [usize; 2]| {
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
    let (a, b) = (segments(low, [2, 1]), segments(left, [1, 2]));
    let v = NeighborSideMatch {
        candidate_edge: Edge::VMin,
        segments: &a,
        junction_order: 1,
    };
    let u = NeighborSideMatch {
        candidate_edge: Edge::UMin,
        segments: &b,
        junction_order: 1,
    };
    for (m, cut) in [(v, Direction::U), (u, Direction::V)] {
        let r = match_certified_knotted_sides(&c, &[m], UP).unwrap();
        assert_eq!(r.cut_direction(), Some(cut));
    }
    // The refusal names the side that blocks the cut in U, in any order.
    for (m, side) in [([v, u], 1), ([u, v], 0)] {
        assert_eq!(
            match_certified_knotted_sides(&c, &m, UP).unwrap_err(),
            NeighborSideError::MixedOrderLayout { side }.into()
        );
        assert_eq!(measure_corner_conflict(&c, &m, UP), Ok(None));
    }
}

/// On a domain so narrow that third derivatives overflow, the measurement
/// fails with an error. The solve does not depend on it.
#[test]
fn an_unmeasurable_corner_is_an_error_and_not_a_number() {
    let l = ORIGINAL;
    let n = Faces::new(&l);
    let e = exact(&l);
    let nu = e.axes().0.pole_count();
    let mut q = e.poles().to_vec();
    q[nu][2] += 1e-3;
    let (a, b) = e.axes();
    let c = Surface::new(a.clone(), b.clone(), q, e.weights().to_vec()).unwrap();
    let s = n.segments(&l, 0, [2, 1]);
    for width in [1e-90, 1e-110, 1e-160] {
        let c = on_domain(&c, [[0., 1.], [0., width]]);
        let m = [side(0, &s, 1)];
        let solve = match_certified_knotted_sides(&c, &m, UP);
        let found = measure_corner_conflict(&c, &m, UP);
        println!("{width:e}: {solve:?} | {found:?}");
        assert!(solve.is_err());
        match found {
            Ok(Some(f)) => assert!((f.gap_mm - 5e-3).abs() < 1e-11),
            Ok(None) => panic!("lost at {width:e}"),
            Err(_) => assert!(width < 1e-90),
        }
    }
}
