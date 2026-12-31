//! False proofs reported by independent review of the standalone certifier:
//! collapsed native intervals, caller-selected support side, folded charts.
use witness_x::{
    boundary::{
        certify_segmented_continuity, certify_trimmed_continuity, SegmentedMatchError,
        SegmentedSideIssue, SegmentedTrimMatch, TrimEdgeMatch, TrimMatchError, TrimSideSegment,
        TrimStripIssue,
    },
    network::{Edge, NetworkError},
    nurbs::{Axis, Surface},
    refine::{elevate_degree, Direction},
    trim::{FreeTrimRegion, UvCurve},
};

fn axis(p: usize, [lo, hi]: [f64; 2]) -> Axis {
    Axis::new(p, [vec![lo; p + 1], vec![hi; p + 1]].concat()).unwrap()
}
fn line(a: [f64; 2], b: [f64; 2]) -> UvCurve {
    UvCurve::new(axis(1, [0., 1.]), vec![a, b], vec![1.; 2]).unwrap()
}
fn polygon(p: &[[f64; 2]]) -> Vec<UvCurve> {
    (0..p.len())
        .map(|i| line(p[i], p[(i + 1) % p.len()]))
        .collect()
}
fn bilinear(u: [f64; 2], v: [f64; 2], p: [[f64; 3]; 4]) -> Surface {
    Surface::new(axis(1, u), axis(1, v), p.to_vec(), vec![1.; 4]).unwrap()
}
const UNIT: [f64; 2] = [0., 1.];
fn plane() -> Surface {
    bilinear(
        UNIT,
        UNIT,
        [
            [0., 0., 0.],
            [100., 0., 0.],
            [0., 100., 0.],
            [100., 100., 0.],
        ],
    )
}
fn segments(face: &FreeTrimRegion, arcs: [usize; 2], order: usize) -> [TrimSideSegment<'_>; 2] {
    arcs.map(|arc| TrimSideSegment {
        neighbor: face,
        ring: 0,
        arc,
        span: UNIT,
        order,
    })
}

#[test]
fn collapsed_native_interval_cannot_omit_a_segment() {
    // Right side of u <= 1/2 split at v = 1/4. In the along domain
    // [1e16, 1e16 + 2] the break rounds onto the start.
    let ring = polygon(&[[0., 0.], [0.5, 0.], [0.5, 0.25], [0.5, 1.], [0., 1.]]);
    let face = FreeTrimRegion::new(plane(), ring, vec![]).unwrap();
    let huge = [1e16, 1e16 + 2.];
    // Follows ONLY the second segment: the first 25 mm are not there.
    let partial = bilinear(
        UNIT,
        huge,
        [
            [50., 25., 0.],
            [100., 25., 0.],
            [50., 100., 0.],
            [100., 100., 0.],
        ],
    );
    let complete = |v| {
        bilinear(
            UNIT,
            v,
            [
                [50., 0., 0.],
                [100., 0., 0.],
                [50., 100., 0.],
                [100., 100., 0.],
            ],
        )
    };
    for order in 0..=2 {
        let s = segments(&face, [1, 2], order);
        let m = SegmentedTrimMatch::new(Edge::UMin, &s, false, [-0.5, 0.]);
        for bad in [&partial, &complete(huge)] {
            assert_eq!(
                certify_segmented_continuity(bad, &m).unwrap_err(),
                SegmentedMatchError::Side {
                    side: 0,
                    issue: SegmentedSideIssue::DegenerateSegment { segment: 0 }
                }
            );
        }
        // A representable break in an equally remote domain still works.
        let far = [1e16, 1e16 + 16.];
        assert!(certify_segmented_continuity(&complete(far), &m).is_ok());
    }
}

/// Crease on v = 1/2: slope +0.2 below, -0.2 above.
fn roof() -> Surface {
    let v = Axis::new(1, vec![0., 0., 0.5, 1., 1.]).unwrap();
    let mut p = vec![];
    for (y, z) in [(0., 0.), (5., 1.), (10., 0.)] {
        p.extend([[0., y, z], [10., y, z]]);
    }
    Surface::new(axis(1, UNIT), v, p, vec![1.; 6]).unwrap()
}
/// Plate through the crease line, extending to y = 5 + dy at slope s.
fn plate(s: f64, dy: f64) -> Surface {
    let z = 1. + s * dy;
    let p = bilinear(
        UNIT,
        UNIT,
        [
            [2., 5., 1.],
            [8., 5., 1.],
            [2., 5. + dy, z],
            [8., 5. + dy, z],
        ],
    );
    elevate_degree(&p, Direction::V).unwrap()
}

#[test]
fn only_the_actually_retained_crease_side_can_be_certified() {
    let upper = [[0.2, 0.5], [0.5, 0.5], [0.8, 0.5], [0.8, 1.], [0.2, 1.]];
    let lower = [[0.8, 0.5], [0.5, 0.5], [0.2, 0.5], [0.2, 0.], [0.8, 0.]];
    let wrong_side =
        SegmentedMatchError::Match(TrimMatchError::Unsupported(TrimStripIssue::TransverseSide));
    // (ring, retained direction in v, slope of the retained half)
    for (ring, side, slope) in [(upper, 1., -0.2), (lower, -1., 0.2)] {
        let mut clockwise = ring;
        clockwise.reverse();
        for (ring, arcs, flip) in [(ring, [0, 1], false), (clockwise, [2, 3], true)] {
            let face = FreeTrimRegion::new(roof(), polygon(&ring), vec![]).unwrap();
            let s = segments(&face, arcs, 1);
            // The plate runs in +x; list the arcs accordingly.
            let forward = (side > 0.) != flip;
            let ordered = if forward { s } else { [s[1], s[0]] };
            let m = |d: f64| SegmentedTrimMatch::new(Edge::VMin, &ordered, !forward, [0., d]);
            // Correct continuation of the retained half.
            assert!(
                certify_segmented_continuity(&plate(slope, -2. * side), &m(0.2 * side)).is_ok()
            );
            // Reviewer's adversary: the caller points at the DISCARDED half
            // and supplies a surface that continues that half.
            for y in [2. * side, -2. * side] {
                assert_eq!(
                    certify_segmented_continuity(&plate(-slope, y), &m(-0.2 * side)).unwrap_err(),
                    wrong_side
                );
            }
            // Pointing the right way, the discarded tangent is not proved.
            assert!(matches!(
                certify_segmented_continuity(&plate(-slope, -2. * side), &m(0.2 * side)),
                Err(SegmentedMatchError::ContinuityNotProved { .. })
            ));
        }
    }
}

#[test]
fn hole_boundary_on_a_crease_retains_the_outside_of_the_hole() {
    let outer = polygon(&[[0., 0.], [1., 0.], [1., 1.], [0., 1.]]);
    // Hole above the crease, so the material at v = 1/2 is the LOWER half.
    for reverse in [false, true] {
        let mut hole = vec![[0.2, 0.5], [0.5, 0.5], [0.8, 0.5], [0.8, 0.7], [0.2, 0.7]];
        if reverse {
            hole.reverse();
        }
        let arcs = if reverse { [3, 2] } else { [0, 1] };
        let face = FreeTrimRegion::new(roof(), outer.clone(), vec![polygon(&hole)]).unwrap();
        let s = arcs.map(|arc| TrimSideSegment {
            neighbor: &face,
            ring: 1,
            arc,
            span: UNIT,
            order: 1,
        });
        let m = |d: f64| SegmentedTrimMatch::new(Edge::VMin, &s, reverse, [0., d]);
        assert!(certify_segmented_continuity(&plate(0.2, 2.), &m(-0.2)).is_ok());
        assert!(certify_segmented_continuity(&plate(-0.2, -2.), &m(0.2)).is_err());
        assert!(certify_segmented_continuity(&plate(-0.2, 2.), &m(-0.2)).is_err());
    }
}

#[test]
fn folded_or_invalid_seam_charts_are_refused() {
    let ring = polygon(&[[0.2, 0.5], [0.5, 0.5], [0.8, 0.5], [0.8, 1.], [0.2, 1.]]);
    let face = FreeTrimRegion::new(plane(), ring, vec![]).unwrap();
    let s = segments(&face, [0, 1], 1);
    let on_top = bilinear(
        UNIT,
        UNIT,
        [
            [20., 50., 0.],
            [80., 50., 0.],
            [20., 70., 0.],
            [80., 70., 0.],
        ],
    );
    let good = SegmentedTrimMatch::new(Edge::VMin, &s, false, [0., 0.2]);
    let mut bad = [good; 4];
    bad[0].map.scale = -1.;
    bad[1].widths[0] = f64::NAN;
    bad[2].shear[1] = -2.;
    bad[3].map.acceleration = 5.;
    for m in &bad {
        assert_eq!(
            certify_segmented_continuity(&on_top, m).unwrap_err(),
            SegmentedMatchError::Match(TrimMatchError::Network(NetworkError::InvalidInput))
        );
    }
    assert!(certify_segmented_continuity(&on_top, &good).is_err());
}

/// z = 1.5 (2u-1)_+^2: C1, with a curvature jump on u = 1/2.
fn jump() -> Surface {
    let u = Axis::new(2, vec![0., 0., 0., 0.5, 1., 1., 1.]).unwrap();
    let mut p = vec![];
    for y in [0., 10.] {
        for (x, z) in [(0., 0.), (2.5, 0.), (7.5, 0.), (10., 1.5)] {
            p.push([x, y, z]);
        }
    }
    Surface::new(u, axis(1, UNIT), p, vec![1.; 8]).unwrap()
}

#[test]
fn a_cell_touched_only_at_an_arc_end_counts_when_the_face_enters_it() {
    // Right-hand cylinder continued below y = 5 over x in [5, 9].
    let t = |x: f64| x / 5. - 1.;
    let (a, b) = (t(5.), t(9.));
    let mut p = vec![];
    for y in [5., 3.] {
        for (x, z) in [(5., a * a), (7., a * b), (9., b * b)] {
            p.push([x, y, 1.5 * z]);
        }
    }
    let e = Surface::new(axis(2, UNIT), axis(1, UNIT), p, vec![1.; 6]).unwrap();
    let run = |top_left: f64, order| {
        let ring = polygon(&[[0.5, 0.5], [0.9, 0.5], [0.9, 1.], [top_left, 1.]]);
        let face = FreeTrimRegion::new(jump(), ring, vec![]).unwrap();
        let m = TrimEdgeMatch::new(Edge::VMin, &face, 0, 0, UNIT, false, order, [0., 0.2]);
        certify_trimmed_continuity(&e, &m)
    };
    // The face stays in the right cell: one-sided curvature is the face's.
    assert!(run(0.5, 2).is_ok());
    assert!(run(0.6, 2).is_ok());
    // The face leans into the left cell from that corner, where its
    // curvature differs. No single G2 statement holds at the endpoint.
    assert!(run(0.3, 2).is_err());
    // Position and normal are continuous across the knot.
    assert!(run(0.3, 1).is_ok());
}

#[test]
fn review_rounded_noncollapsed_break_changes_affine_global_fraction() {
    use witness_x::boundary::certify_trim_side;
    let ring = polygon(&[
        [0., 0.],
        [0.5, 0.],
        [0.5, 0.25],
        [0.5, 0.375],
        [0.5, 0.75],
        [0.5, 1.],
        [0., 1.],
    ]);
    let face = FreeTrimRegion::new(plane(), ring, vec![]).unwrap();
    let a = 1e16;
    let v_axis = Axis::new(1, vec![a, a, a + 2., a + 4., a + 6., a + 8., a + 8.]).unwrap();
    let candidate = |y| {
        let points: Vec<_> = [0., 25., y, 75., 100.]
            .iter()
            .flat_map(|y| [[50., *y, 0.], [100., *y, 0.]])
            .collect();
        Surface::new(axis(1, UNIT), v_axis.clone(), points, vec![1.; 10]).unwrap()
    };
    let c = candidate(37.5);
    let s = [1, 2, 3, 4].map(|arc| TrimSideSegment {
        neighbor: &face,
        ring: 0,
        arc,
        span: UNIT,
        order: 0,
    });
    let m = SegmentedTrimMatch::new(Edge::UMin, &s, false, [-0.5, 0.]);
    let side = certify_trim_side(&s, false).unwrap();
    println!("maps={:?}", side.maps());
    let result = certify_segmented_continuity(&c, &m);
    println!("proof={result:?}");
    // Global affine normalized fraction 1/2 is representable precisely.
    let actual = c.jet_ordered(0., a + 4., 0).unwrap()[0][0];
    let map = side
        .maps()
        .iter()
        .find(|s| {
            let [a, b] = s.side_interval();
            a <= 0.5 && 0.5 <= b
        })
        .unwrap();
    let t = map.native_parameter(0.5).unwrap();
    let uv = face.loops()[0][3].jet(t).unwrap()[0];
    let expected = face.surface().jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
    println!("actual={actual:?}, expected={expected:?}");
    assert_eq!((actual[1] - expected[1]).abs(), 12.5);
    assert!(matches!(
        result,
        Err(SegmentedMatchError::ContinuityNotProved { .. })
    ));
    // The original side has no error against a uniformly parameterized
    // candidate at the same remote offset, even though its .375 break is
    // not representable as a native binary64 value. The proof must work
    // over the affine mathematical parameter, not the rounded break.
    for order in 0..=2 {
        let s = s.map(|mut segment| {
            segment.order = order;
            segment
        });
        let m = SegmentedTrimMatch::new(Edge::UMin, &s, false, [-0.5, 0.]);
        let good = certify_segmented_continuity(&candidate(50.), &m).unwrap();
        assert!(good.iter().all(|b| b.within_gates()));
    }
}
