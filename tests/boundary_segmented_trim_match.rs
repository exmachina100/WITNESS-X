//! One logical candidate side composed of several original trim segments.
//! Expected values come from closed-form geometry or from an unsplit
//! parent arc fixed before splitting, never from the merged result.
use witness_x::{
    boundary::{
        certify_trim_side, match_segmented_neighbors, match_trimmed_neighbors, trim_edge_strip,
        EdgeMatch, SegmentedMatchError, SegmentedSideIssue, SegmentedTrimMatch, TrimEdgeMatch,
        TrimMatchError, TrimSideSegment, TrimStripIssue,
    },
    differential::analyze,
    network::Edge,
    nurbs::{Axis, Surface},
    refine::{elevate_degree, reparameterize, restrict_surface, Direction, UvAffineMap},
    trim::{FreeTrimRegion, UvCurve},
};

const Z: [f64; 3] = [0., 0., 1.];

fn bezier(p: usize, [lo, hi]: [f64; 2]) -> Axis {
    Axis::new(p, [vec![lo; p + 1], vec![hi; p + 1]].concat()).unwrap()
}
fn line(a: [f64; 2], b: [f64; 2]) -> UvCurve {
    UvCurve::new(bezier(1, [0., 1.]), vec![a, b], vec![1.; 2]).unwrap()
}
/// Consecutive straight arcs through the given vertices, closed.
fn polygon(p: &[[f64; 2]]) -> Vec<UvCurve> {
    (0..p.len())
        .map(|i| line(p[i], p[(i + 1) % p.len()]))
        .collect()
}
fn bilinear(p: [[f64; 3]; 4]) -> Surface {
    Surface::new(
        bezier(1, [0., 1.]),
        bezier(1, [0., 1.]),
        p.to_vec(),
        vec![1.; 4],
    )
    .unwrap()
}
fn plane() -> Surface {
    bilinear([
        [0., 0., 0.],
        [100., 0., 0.],
        [0., 100., 0.],
        [100., 100., 0.],
    ])
}
fn seg(face: &FreeTrimRegion, arc: usize, order: usize) -> TrimSideSegment<'_> {
    TrimSideSegment {
        neighbor: face,
        ring: 0,
        arc,
        span: face.loops()[0][arc].axis().domain(),
        order,
    }
}
fn right_side(breaks: &[f64]) -> FreeTrimRegion {
    let mut p = vec![[0., 0.], [0.5, 0.]];
    p.extend(breaks.iter().map(|&v| [0.5, v]));
    p.extend([[0.5, 1.], [0., 1.]]);
    FreeTrimRegion::new(plane(), polygon(&p), vec![]).unwrap()
}
/// Exact x in [50,100], y in [0,100] with a deliberately bent interior.
fn bent_plate(first_row: bool) -> Surface {
    let mut s = bilinear([
        [50., 0., 0.],
        [100., 0., 0.],
        [50., 100., 0.],
        [100., 100., 0.],
    ]);
    for d in [Direction::U, Direction::V] {
        while [s.axes().0, s.axes().1][usize::from(d == Direction::V)].degree() < 5 {
            s = elevate_degree(&s, d).unwrap();
        }
    }
    let mut p = s.poles().to_vec();
    p[2 * 6 + if first_row { 1 } else { 2 }][2] += 1.5;
    p[3 * 6 + if first_row { 2 } else { 3 }][2] -= 1.;
    p[2 * 6 + 3][2] += 2.;
    Surface::new(s.axes().0.clone(), s.axes().1.clone(), p, vec![1.; 36]).unwrap()
}
fn unit_normal(s: &Surface, u: f64, v: f64) -> [f64; 3] {
    analyze(&s.jet(u, v).unwrap()).unwrap().normal
}
fn cross_len(a: [f64; 3], b: [f64; 3]) -> f64 {
    let c = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    c.iter().map(|x| x * x).sum::<f64>().sqrt()
}
fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt()
}

#[test]
fn two_segment_plane_side_meets_every_order_against_the_analytic_plane() {
    let face = right_side(&[0.5]);
    let before = face.clone();
    for order in 0..=2 {
        let candidate = bent_plate(true);
        let original = candidate.clone();
        // The unmatched candidate visibly violates G1, so G1 is not vacuous.
        assert!(cross_len(unit_normal(&candidate, 0., 0.45), Z) > 0.02);
        let segments = [seg(&face, 1, order), seg(&face, 2, order)];
        let side = SegmentedTrimMatch::new(Edge::UMin, &segments, false, [-0.5, 0.]);
        let r = match_segmented_neighbors(&candidate, &[], &[], &[side], Z).unwrap();
        assert_eq!(face, before);
        assert_eq!(candidate, original);
        let s = &r.sides[0];
        assert_eq!(s.solved_order, order);
        assert_eq!(s.segments.len(), 2);
        assert_eq!(s.segments[0].candidate_interval, [0., 0.5]);
        assert_eq!(s.segments[1].candidate_interval, [0.5, 1.]);
        assert!(s.certified_boundary_gap_bound_mm < 1e-10);
        assert!(r.boundary.max_protected_edge_gap_mm < 1e-10);
        let out = &r.boundary.patch.surface;
        let (mut gap, mut sine, mut bend) = (0_f64, 0_f64, 0_f64);
        for i in 0..=1009 {
            let v = i as f64 / 1009.;
            let j = out.jet(0., v).unwrap();
            gap = gap.max(dist(j[0][0], [50., 100. * v, 0.]));
            let d = analyze(&j).unwrap();
            sine = sine.max(cross_len(d.normal, Z));
            bend = bend.max(d.principal[0].abs()).max(d.principal[1].abs());
        }
        println!("plane G{order}: gap={gap:e} mm sin={sine:e} curvature={bend:e}/mm");
        assert!(gap < 1e-10);
        assert!(order == 0 || sine < 1e-10);
        assert!(order < 2 || bend < 1e-10);
        // Only the solved rows move: the interior bend is not flattened.
        assert!(out.poles().iter().any(|p| p[2].abs() > 0.5));
    }
}

#[test]
fn unequal_splits_recover_the_true_native_parameter_map() {
    let face = right_side(&[0.125, 0.7]);
    let segments = [seg(&face, 1, 1), seg(&face, 2, 0), seg(&face, 3, 2)];
    let cert = certify_trim_side(&segments, false).unwrap();
    let known = [[0., 0.125], [0.125, 0.7], [0.7, 1.]];
    for (m, k) in cert.maps().iter().zip(known) {
        for i in 0..=20 {
            let f = k[0] + (k[1] - k[0]) * i as f64 / 20.;
            let t = m.native_parameter(f).unwrap();
            assert!((t - i as f64 / 20.).abs() < 1e-14);
            assert!(m.native_derivative(f).unwrap() > 0.);
        }
        assert!(m.native_parameter(k[1] + 0.01).is_err());
    }
    let side = SegmentedTrimMatch::new(Edge::UMin, &segments, false, [-0.5, 0.]);
    let r = match_segmented_neighbors(&bent_plate(true), &[], &[], &[side], Z).unwrap();
    let s = &r.sides[0];
    // One surface side is solved at its strictest order; each segment
    // keeps and reports its own request.
    assert_eq!(s.solved_order, 2);
    let q: Vec<_> = s
        .segments
        .iter()
        .map(|x| x.report.requested_order)
        .collect();
    assert_eq!(q, [1, 0, 2]);
    assert!(s.segments[0].report.max_normal_angle_deg.unwrap() < 1e-9);
    assert!(s.segments[0].report.max_shape_operator_gap.is_none());
    assert!(s.segments[1].report.max_normal_angle_deg.is_none());
    assert!(s.segments[2].report.max_shape_operator_gap.unwrap() < 1e-9);
}

#[test]
fn split_and_unsplit_sides_give_the_same_surface() {
    let whole = right_side(&[]);
    let split = right_side(&[0.5]);
    let segments = [seg(&split, 1, 2), seg(&split, 2, 2)];
    let side = SegmentedTrimMatch::new(Edge::UMin, &segments, false, [-0.5, 0.]);
    let a = match_segmented_neighbors(&bent_plate(true), &[], &[], &[side], Z).unwrap();
    let m = TrimEdgeMatch::new(Edge::UMin, &whole, 0, 1, [0., 1.], false, 2, [-0.5, 0.]);
    let b = match_trimmed_neighbors(&bent_plate(true), &[m], Z).unwrap();
    assert_eq!(a.boundary.patch, b.patch);
}

#[test]
fn reversed_traversal_is_explicit_and_never_inferred() {
    let face = right_side(&[0.3]);
    // Same plate with its V axis reversed: candidate runs from y=100 to 0.
    let map = UvAffineMap::new([[0., 1.]; 2], [[0., 1.], [5., 9.]], false, [false, true]).unwrap();
    let candidate = reparameterize(&bent_plate(true), &map).unwrap();
    let down = [seg(&face, 2, 2), seg(&face, 1, 2)];
    let side = SegmentedTrimMatch::new(Edge::UMin, &down, true, [-0.5, 0.]);
    let r = match_segmented_neighbors(&candidate, &[], &[], &[side], [0., 0., -1.]).unwrap();
    let s = &r.sides[0].segments;
    assert!((s[0].candidate_interval[1] - 0.7).abs() < 1e-14);
    assert!((s[0].candidate_parameter_interval[1] - 7.8).abs() < 1e-13);
    assert!(s.iter().all(|x| x.report.reverse));
    assert!(s
        .iter()
        .all(|x| x.report.max_shape_operator_gap.unwrap() < 1e-9));

    let up = [seg(&face, 1, 1), seg(&face, 2, 1)];
    // Wrong flag, and wrong listing order, are both disconnected chains.
    for (segments, reverse, gap) in [(&up, true, 100.), (&down, false, 100.)] {
        let e = certify_trim_side(segments, reverse).unwrap_err();
        assert!(
            matches!(e, SegmentedSideIssue::SegmentGap { joint: 0, gap_mm } if (gap_mm - gap).abs() < 1e-9),
            "{e:?}"
        );
    }
    // A consistently reversed chain on an unreversed candidate is a
    // measured position conflict, not something to flip silently.
    let side = SegmentedTrimMatch::new(Edge::UMin, &down, true, [-0.5, 0.]);
    assert!(matches!(
        match_segmented_neighbors(&bent_plate(true), &[], &[], &[side], Z),
        Err(SegmentedMatchError::Match(TrimMatchError::BoundaryGap { gap_mm, .. }))
            if (gap_mm - 100.).abs() < 1e-9
    ));
}

#[test]
fn missing_middle_segment_and_tiny_gap_are_never_merged() {
    let face = right_side(&[0.25, 0.75]);
    let e = certify_trim_side(&[seg(&face, 1, 1), seg(&face, 3, 1)], false).unwrap_err();
    assert!(
        matches!(e, SegmentedSideIssue::SegmentGap { joint: 0, gap_mm } if (gap_mm - 50.).abs() < 1e-9)
    );
    // Two faces of one support whose corners differ by 1e-9 mm, below
    // the 1e-8 mm position gate: still a gap, still refused.
    let v = 0.5 + 1e-11;
    let low = right_side(&[0.5]);
    let high = right_side(&[v]);
    let e = certify_trim_side(&[seg(&low, 1, 0), seg(&high, 2, 0)], false).unwrap_err();
    assert!(
        matches!(e, SegmentedSideIssue::SegmentGap { gap_mm, .. } if gap_mm > 5e-10 && gap_mm < 2e-9)
    );
    // Partial spans of an original arc must also abut.
    let mut a = seg(&low, 1, 0);
    a.span = [0., 0.9];
    assert!(matches!(
        certify_trim_side(&[a, seg(&low, 2, 0)], false),
        Err(SegmentedSideIssue::SegmentGap { gap_mm, .. }) if (gap_mm - 5.).abs() < 1e-9
    ));
}

#[test]
fn separate_faces_need_the_identical_support() {
    let low = right_side(&[0.5]);
    let high = right_side(&[0.5]);
    assert!(certify_trim_side(&[seg(&low, 1, 2), seg(&high, 2, 2)], false).is_ok());
    // Same boundary curve in space, different surface away from it.
    let twisted = bilinear([
        [0., 0., 0.],
        [100., 0., 0.],
        [0., 100., 0.],
        [100., 100., 1e-6],
    ]);
    let other = FreeTrimRegion::new(twisted, high.loops()[0].clone(), vec![]).unwrap();
    assert_eq!(
        certify_trim_side(&[seg(&low, 1, 0), seg(&other, 2, 0)], false).unwrap_err(),
        SegmentedSideIssue::MismatchedSupport { segment: 1 }
    );
}

#[test]
fn corner_curvature_jump_closed_and_degenerate_chains_refuse_with_measurements() {
    // 45 degree corner.
    let p = [[0., 0.], [0.5, 0.], [0.5, 0.5], [0.25, 0.75], [0., 0.75]];
    let face = FreeTrimRegion::new(plane(), polygon(&p), vec![]).unwrap();
    assert!(matches!(
        certify_trim_side(&[seg(&face, 1, 1), seg(&face, 2, 1)], false),
        Err(SegmentedSideIssue::TangentBreak { joint: 0, angle_deg }) if (angle_deg - 45.).abs() < 1e-9
    ));
    // Tangent line then parabola: G1, analytic curvature jump.
    // C(t)=(50-10t^2, 50+40t) mm bends at |x''|/|y'|^2 = 20/1600.
    let mut ring = polygon(&[[0., 0.], [0.5, 0.], [0.5, 0.5], [0.4, 0.9], [0., 0.9]]);
    ring[2] = UvCurve::new(
        bezier(2, [0., 1.]),
        vec![[0.5, 0.5], [0.5, 0.7], [0.4, 0.9]],
        vec![1.; 3],
    )
    .unwrap();
    let face = FreeTrimRegion::new(plane(), ring, vec![]).unwrap();
    assert!(matches!(
        certify_trim_side(&[seg(&face, 1, 1), seg(&face, 2, 1)], false),
        Err(SegmentedSideIssue::CurvatureBreak { joint: 0, gap_per_mm }) if (gap_per_mm - 0.0125).abs() < 1e-12
    ));
    // Tangent and curvature agree at the inflection, third derivative does
    // not: two genuinely different cubics are not one native arc.
    let mut ring = polygon(&[[0., 0.], [0.5, 0.], [0.5, 0.5], [0.4, 0.8], [0., 0.8]]);
    ring[2] = UvCurve::new(
        bezier(3, [0., 1.]),
        vec![[0.5, 0.5], [0.5, 0.6], [0.5, 0.7], [0.4, 0.8]],
        vec![1.; 4],
    )
    .unwrap();
    let face = FreeTrimRegion::new(plane(), ring, vec![]).unwrap();
    assert!(matches!(
        certify_trim_side(&[seg(&face, 1, 1), seg(&face, 2, 1)], false),
        Err(SegmentedSideIssue::NotOneRationalArc { deviation_uv, .. }) if deviation_uv > 1e-3
    ));

    let square = right_side(&[0.5]);
    let all: Vec<_> = (0..5).map(|i| seg(&square, i, 0)).collect();
    assert_eq!(
        certify_trim_side(&all, false).unwrap_err(),
        SegmentedSideIssue::ClosedSide
    );
    // 1e-7 of the side, still a valid native loop, is near-degenerate.
    let sliver = right_side(&[0.5, 0.5 + 1e-7]);
    let s: Vec<_> = (1..4).map(|i| seg(&sliver, i, 0)).collect();
    assert_eq!(
        certify_trim_side(&s, false).unwrap_err(),
        SegmentedSideIssue::DegenerateSegment { segment: 1 }
    );
    for bad in [
        vec![],
        vec![seg(&square, 1, 0)],
        vec![seg(&square, 1, 0); 9],
    ] {
        assert_eq!(
            certify_trim_side(&bad, false).unwrap_err(),
            SegmentedSideIssue::SegmentCount
        );
    }
    let mut third = seg(&square, 2, 0);
    third.order = 3;
    assert_eq!(
        certify_trim_side(&[seg(&square, 1, 0), third], false).unwrap_err(),
        SegmentedSideIssue::UnsupportedOrder { segment: 1 }
    );
}

#[test]
fn incompatible_candidate_and_wrong_transverse_side_refuse() {
    let face = right_side(&[0.5]);
    let segments = [seg(&face, 1, 1), seg(&face, 2, 1)];
    let run = |candidate: &Surface, offset| {
        let side = SegmentedTrimMatch::new(Edge::UMin, &segments, false, offset);
        match_segmented_neighbors(candidate, &[], &[], &[side], Z).unwrap_err()
    };
    assert!(matches!(
        run(&bent_plate(true), [0.3, 0.]),
        SegmentedMatchError::Match(TrimMatchError::Unsupported(TrimStripIssue::TransverseSide))
    ));
    // Bow the candidate edge 1e-6 mm off the true line. The gate is 1e-8.
    let good = bent_plate(true);
    let mut p = good.poles().to_vec();
    p[2 * 6][2] += 1e-6;
    let bowed = Surface::new(
        good.axes().0.clone(),
        good.axes().1.clone(),
        p,
        vec![1.; 36],
    )
    .unwrap();
    assert!(matches!(
        run(&bowed, [-0.5, 0.]),
        SegmentedMatchError::Match(TrimMatchError::BoundaryGap { gap_mm, .. }) if gap_mm > 1e-7
    ));
    // Same point set but a genuinely nonlinear speed is not refitted.
    let mut p = good.poles().to_vec();
    p[2 * 6][1] += 3.;
    let paced = Surface::new(
        good.axes().0.clone(),
        good.axes().1.clone(),
        p,
        vec![1.; 36],
    )
    .unwrap();
    assert!(matches!(
        run(&paced, [-0.5, 0.]),
        SegmentedMatchError::Match(TrimMatchError::BoundaryGap { gap_mm, .. }) if gap_mm > 0.1
    ));
    let side = SegmentedTrimMatch::new(Edge::UMin, &segments, false, [-0.5, 0.]);
    assert!(match_segmented_neighbors(&good, &[], &[], &[side, side], Z).is_err());
    assert!(match_segmented_neighbors(&good, &[], &[], &[], Z).is_err());
}

#[test]
fn skewed_planar_side_and_mixed_native_edge_share_one_solve() {
    // Sheared, tilted plane and an oblique trim line, split unevenly.
    let at = |u: f64, v: f64| [100. * u + 30. * v, 100. * v, 20. * u + 10. * v];
    let support = bilinear([at(0., 0.), at(1., 0.), at(0., 1.), at(1., 1.)]);
    let n = {
        let c = [-2000., -400., 10000.0_f64];
        let l = c.iter().map(|x| x * x).sum::<f64>().sqrt();
        c.map(|x| x / l)
    };
    let (a, b) = ([0.4, 0.], [0.6, 1.]);
    let mid = |t: f64| [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])];
    let ring = polygon(&[[0., 0.], a, mid(0.375), b, [0., 1.]]);
    let face = FreeTrimRegion::new(support, ring, vec![]).unwrap();
    for order in [1, 2] {
        // Parallelogram continuation of the plane, bent in its interior.
        let mut s = bilinear([at(0.4, 0.), at(0.7, 0.), at(0.6, 1.), at(0.9, 1.)]);
        for d in [Direction::U, Direction::V] {
            for _ in 0..4 {
                s = elevate_degree(&s, d).unwrap();
            }
        }
        let far = restrict_surface(&s, [[0.5, 1.], [0., 1.]]).unwrap();
        let mut p = s.poles().to_vec();
        p[2 * 6 + 1][2] += 1.;
        p[3 * 6 + 2][2] -= 1.;
        let s = Surface::new(s.axes().0.clone(), s.axes().1.clone(), p, vec![1.; 36]).unwrap();
        let segments = [seg(&face, 1, order), seg(&face, 2, order)];
        let side = SegmentedTrimMatch::new(Edge::UMin, &segments, false, [-0.3, 0.]);
        let native = EdgeMatch::new(Edge::UMax, &far, Edge::UMax, [0., 1.], false, 0);
        let r = match_segmented_neighbors(&s, &[native], &[], &[side], n).unwrap();
        assert_eq!(r.boundary.native_edges.len(), 1);
        assert!((r.sides[0].segments[0].candidate_interval[1] - 0.375).abs() < 1e-14);
        for i in 0..=400 {
            let v = i as f64 / 400.;
            let j = r.boundary.patch.surface.jet(0., v).unwrap();
            let q = mid(v);
            assert!(dist(j[0][0], at(q[0], q[1])) < 1e-10);
            let d = analyze(&j).unwrap();
            assert!(cross_len(d.normal, n) < 1e-9);
            if order == 2 {
                assert!(d.principal.iter().all(|k| k.abs() < 1e-9));
            }
        }
    }
}

// Nonplanar biquadratic support with non-normalized native UV.
fn curved_support() -> Surface {
    let mut p = vec![];
    for j in 0..3 {
        for i in 0..3 {
            p.push([
                2. + 3. * i as f64,
                10. + 5. * j as f64,
                0.25 * (i * j) as f64 + if j == 2 { 0.2 } else { 0. },
            ]);
        }
    }
    Surface::new(bezier(2, [2., 8.]), bezier(2, [10., 20.]), p, vec![1.; 9]).unwrap()
}
/// Same curve under t -> c t/(1-t+c t); used to author fixtures only.
fn regauge(c: &UvCurve, factor: f64, domain: [f64; 2]) -> UvCurve {
    let w = c
        .weights()
        .iter()
        .enumerate()
        .map(|(i, w)| w * factor.powi(i as i32))
        .collect();
    UvCurve::new(bezier(c.axis().degree(), domain), c.poles().to_vec(), w).unwrap()
}
fn curved_face(arcs: Vec<UvCurve>) -> FreeTrimRegion {
    let mut ring = arcs;
    ring.extend([
        line([7., 13.], [7., 18.]),
        line([7., 18.], [3., 18.]),
        line([3., 18.], [3., 13.]),
    ]);
    FreeTrimRegion::new(curved_support(), ring, vec![]).unwrap()
}

#[test]
fn curved_rational_split_is_recombined_against_its_known_parent() {
    let mut worst = [0_f64; 5];
    for weight in [1., 0.65] {
        let parent = UvCurve::new(
            bezier(2, [0., 1.]),
            vec![[3., 13.], [5., 12.], [7., 13.]],
            vec![1., weight, 1.],
        )
        .unwrap();
        for cut in [0.3, 0.5, 0.8] {
            // Pieces carry unrelated domains and, when rational, unrelated
            // projective gauges: natural speeds at the joint disagree.
            for gauge in if weight == 1. { [1., 1.] } else { [1.7, 0.6] }
                .into_iter()
                .zip([0.8, 1.4])
                .map(|(a, b)| if weight == 1. { [1., 1.] } else { [a, b] })
            {
                let (l, r) = parent.split_bezier(cut).unwrap();
                let face = curved_face(vec![
                    regauge(&l, gauge[0], [-2., 4.]),
                    regauge(&r, gauge[1], [7., 7.5]),
                ]);
                let whole = curved_face(vec![parent.clone()]);
                for (order, reverse) in [(0, false), (1, false), (2, false), (1, true), (2, true)] {
                    let mut s = trim_edge_strip(&whole, 0, 0, [0., 1.], [0., -0.6]).unwrap();
                    while s.axes().1.degree() < 5 {
                        s = elevate_degree(&s, Direction::V).unwrap();
                    }
                    let mut p = s.poles().to_vec();
                    let nu = s.axes().0.pole_count();
                    p[2 * nu + 2][2] += 0.03;
                    p[nu + 2][2] -= 0.025;
                    s = Surface::new(
                        s.axes().0.clone(),
                        s.axes().1.clone(),
                        p,
                        s.weights().to_vec(),
                    )
                    .unwrap();
                    let mut up = [0., 0., -1.];
                    if reverse {
                        let m =
                            UvAffineMap::new([[0., 1.]; 2], [[0., 1.]; 2], false, [true, false])
                                .unwrap();
                        s = reparameterize(&s, &m).unwrap();
                        up = Z;
                    }
                    let mut segments = [seg(&face, 0, order), seg(&face, 1, order)];
                    if reverse {
                        segments.reverse();
                    }
                    let side = SegmentedTrimMatch::new(Edge::VMin, &segments, reverse, [0., 0.6]);
                    let r = match_segmented_neighbors(&s, &[], &[], &[side], up)
                        .unwrap_or_else(|e| panic!("{weight} {cut} {gauge:?} G{order}: {e:?}"));
                    let known = if reverse { 1. - cut } else { cut };
                    let rs = &r.sides[0];
                    worst[0] = worst[0].max((rs.segments[0].candidate_interval[1] - known).abs());
                    worst[1] = worst[1].max(rs.certified_boundary_gap_bound_mm);
                    worst[2] = worst[2].max(rs.certified_source_bound_mm);
                    // Independent oracle: the unsplit parent and original support.
                    for i in 0..=257 {
                        let f = i as f64 / 257.;
                        let t = if reverse { 1. - f } else { f };
                        let q = parent.jet(t).unwrap()[0];
                        let x = r.boundary.patch.surface.jet(f, 0.).unwrap();
                        let y = whole.surface().jet(q[0], q[1]).unwrap();
                        worst[3] = worst[3].max(dist(x[0][0], y[0][0]));
                        let (dx, dy) = (analyze(&x).unwrap(), analyze(&y).unwrap());
                        if order > 0 {
                            worst[4] = worst[4].max(cross_len(dx.normal, dy.normal));
                        }
                        if order == 2 {
                            // Normals oppose or agree with orientation; Gauss
                            // curvature is orientation independent.
                            assert!((dx.gaussian - dy.gaussian).abs() < 1e-8);
                            assert!((dx.mean.abs() - dy.mean.abs()).abs() < 1e-8);
                        }
                    }
                }
            }
        }
    }
    println!("curved: [break, edge bound mm, source bound mm, parent gap mm, sin]={worst:?}");
    assert!(worst[0] < 1e-12 && worst[1] < 1e-8 && worst[2] < 1e-8);
    assert!(worst[3] < 1e-9 && worst[4] < 1e-9);
}

#[test]
fn two_standard_eighth_circles_form_the_standard_quarter_circle() {
    // Independent circle: radius 60 mm about (35, 35) mm.
    // The two halves use endpoint weights 1, unlike de Casteljau halves.
    let r = 0.6;
    let (s, c) = std::f64::consts::FRAC_PI_4.sin_cos();
    let half = std::f64::consts::FRAC_PI_8;
    let m = r / half.cos();
    let joint = [r * c, r * s];
    let o = |p: [f64; 2]| [p[0] + 0.35, p[1] + 0.35];
    let mk = |p: [[f64; 2]; 3]| {
        UvCurve::new(
            bezier(2, [0., 1.]),
            p.map(o).to_vec(),
            vec![1., half.cos(), 1.],
        )
        .unwrap()
    };
    let ring = vec![
        line(o([0., 0.]), o([r, 0.])),
        mk([[r, 0.], [r, r * half.tan()], joint]),
        mk([joint, [m * (3. * half).cos(), r], [0., r]]),
        line(o([0., r]), o([0., 0.])),
    ];
    let face = FreeTrimRegion::new(plane(), ring, vec![]).unwrap();
    let segments = [seg(&face, 1, 1), seg(&face, 2, 1)];
    let cert = certify_trim_side(&segments, false).unwrap();
    assert!(cert.maps().iter().all(|m| m.projective_factor() > 0.));
    // Standard quarter in weight 1/sqrt(2), offset outward by (30,30) mm.
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let arc = [[95., 35., 0.], [95., 95., 0.], [35., 95., 0.]];
    let mut p = arc.to_vec();
    p.extend(arc.map(|q| [q[0] + 30., q[1] + 30., 0.]));
    let mut cand = Surface::new(
        bezier(2, [0., 1.]),
        bezier(1, [0., 1.]),
        p,
        [1., w, 1., 1., w, 1.].to_vec(),
    )
    .unwrap();
    for _ in 0..4 {
        cand = elevate_degree(&cand, Direction::V).unwrap();
    }
    let mut p = cand.poles().to_vec();
    p[3 + 1][2] += 1.;
    let cand = Surface::new(
        cand.axes().0.clone(),
        cand.axes().1.clone(),
        p,
        cand.weights().to_vec(),
    )
    .unwrap();
    let side = SegmentedTrimMatch::new(Edge::VMin, &segments, false, [-0.3, -0.3]);
    let out = match_segmented_neighbors(&cand, &[], &[], &[side], [0., 0., -1.]).unwrap();
    // Symmetry fixes the break at exactly half of the standard quarter.
    let k = out.sides[0].segments[0].candidate_interval[1];
    assert!((k - 0.5).abs() < 1e-13, "{k}");
    for i in 0..=500 {
        let j = out.boundary.patch.surface.jet(i as f64 / 500., 0.).unwrap();
        assert!(((j[0][0][0] - 35.).hypot(j[0][0][1] - 35.) - 60.).abs() < 1e-10);
        assert!(j[0][0][2].abs() < 1e-10);
        assert!(cross_len(analyze(&j).unwrap().normal, Z) < 1e-9);
    }
}

#[test]
fn cylinder_circumference_split_has_analytic_radius_g2() {
    // Exact quarter cylinder of radius 50 mm about the Y axis, v along Y.
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let quarter = |y0: f64, y1: f64| {
        let row = |y: f64| [[50., y, 0.], [50., y, 50.], [0., y, 50.]];
        Surface::new(
            bezier(2, [0., 1.]),
            bezier(1, [0., 1.]),
            [row(y0), row(y1)].concat(),
            vec![1., w, 1., 1., w, 1.],
        )
        .unwrap()
    };
    let ring = polygon(&[[0., 0.], [1., 0.], [1., 0.5], [0.35, 0.5], [0., 0.5]]);
    let face = FreeTrimRegion::new(quarter(0., 100.), ring, vec![]).unwrap();
    // Ring travels in -u here, the candidate in +u.
    let segments = [seg(&face, 3, 2), seg(&face, 2, 2)];
    let mut cand = quarter(50., 100.);
    for _ in 0..4 {
        cand = elevate_degree(&cand, Direction::V).unwrap();
    }
    let mut p = cand.poles().to_vec();
    p[3 + 1] = [51.5, 60., 51.5];
    p[6 + 1] = [49., 70., 49.];
    let cand = Surface::new(
        cand.axes().0.clone(),
        cand.axes().1.clone(),
        p,
        cand.weights().to_vec(),
    )
    .unwrap();
    let side = SegmentedTrimMatch::new(Edge::VMin, &segments, true, [0., -0.5]);
    let out = match_segmented_neighbors(&cand, &[], &[], &[side], [-1., 0., -1.]).unwrap();
    assert!((out.sides[0].segments[0].candidate_interval[1] - 0.35).abs() < 1e-14);
    let mut worst = [0_f64; 3];
    for i in 0..=500 {
        let j = out.boundary.patch.surface.jet(i as f64 / 500., 0.).unwrap();
        let q = j[0][0];
        worst[0] = worst[0]
            .max((q[0].hypot(q[2]) - 50.).abs())
            .max((q[1] - 50.).abs());
        let d = analyze(&j).unwrap();
        worst[1] = worst[1].max(cross_len(d.normal, [q[0] / 50., 0., q[2] / 50.]));
        let mut k = d.principal.map(f64::abs);
        k.sort_by(f64::total_cmp);
        worst[2] = worst[2].max(k[0]).max((k[1] - 0.02).abs());
    }
    println!("cylinder [radius mm, sin, curvature/mm] = {worst:?}");
    assert!(worst.iter().all(|x| *x < 1e-9));
}

#[test]
fn support_knots_crossed_inside_and_between_segments_stay_exact() {
    // z = 0 below y = 50 mm, then a C2 cubic: a knot of the support that
    // is not a segment joint. Reference is the closed form on y itself.
    let knots = vec![0., 0., 0., 0., 0.5, 1., 1., 1., 1.];
    let greville = [0., 1. / 6., 0.5, 5. / 6., 1.];
    let u = bezier(1, [0., 1.]);
    let mut p = vec![];
    for (j, g) in greville.iter().enumerate() {
        for x in [0., 100.] {
            p.push([x, 100. * g, if j == 4 { 8. } else { 0. }]);
        }
    }
    let s = Surface::new(u, Axis::new(3, knots).unwrap(), p, vec![1.; 10]).unwrap();
    // N(v) = (2v-1)^3 on v >= 1/2, hence z = 8 (2v-1)^3 exactly.
    let z = |v: f64| {
        let q = (2. * v - 1.).max(0.);
        [8. * q.powi(3), 0.48 * q * q, 0.0192 * q]
    };
    let ring = polygon(&[[0., 0.], [0.5, 0.], [0.5, 0.3], [0.5, 1.], [0., 1.]]);
    let face = FreeTrimRegion::new(s.clone(), ring, vec![]).unwrap();
    let mut cand = restrict_surface(&s, [[0.5, 1.], [0., 1.]]).unwrap();
    for _ in 0..4 {
        cand = elevate_degree(&cand, Direction::U).unwrap();
    }
    let mut p = cand.poles().to_vec();
    p[6 + 1][2] += 2.;
    p[2 * 6 + 2][2] -= 2.;
    let cand = Surface::new(
        cand.axes().0.clone(),
        cand.axes().1.clone(),
        p,
        vec![1.; 30],
    )
    .unwrap();
    let segments = [seg(&face, 1, 2), seg(&face, 2, 2)];
    let side = SegmentedTrimMatch::new(Edge::UMin, &segments, false, [-0.5, 0.]);
    let r = match_segmented_neighbors(&cand, &[], &[], &[side], Z).unwrap();
    assert!(r.sides[0].certified_boundary_gap_bound_mm < 1e-10);
    for i in 0..=1000 {
        let v = i as f64 / 1000.;
        let j = r.boundary.patch.surface.jet(0.5, v).unwrap();
        let [h, d, dd] = z(v);
        assert!(dist(j[0][0], [50., 100. * v, h]) < 1e-10);
        let g = analyze(&j).unwrap();
        let l = d.hypot(1.);
        assert!(cross_len(g.normal, [0., -d / l, 1. / l]) < 1e-10);
        let k = g.principal[0].abs().max(g.principal[1].abs());
        assert!((k - dd / l.powi(3)).abs() < 1e-10, "{v}: {k}");
        assert!(g.gaussian.abs() < 1e-10);
    }
}

#[test]
fn unsplit_trims_and_segmented_sides_coexist_and_edges_stay_unique() {
    let left = right_side(&[0.5]);
    // Mirror face retained on u >= 0.5 of a plane shifted by 50 mm, so the
    // plate has a trimmed neighbor on both of its U edges.
    let shifted = bilinear([
        [50., 0., 0.],
        [150., 0., 0.],
        [50., 100., 0.],
        [150., 100., 0.],
    ]);
    let ring = polygon(&[[0.5, 0.], [1., 0.], [1., 1.], [0.5, 1.]]);
    let right = FreeTrimRegion::new(shifted, ring, vec![]).unwrap();
    let segments = [seg(&left, 1, 2), seg(&left, 2, 2)];
    let side = SegmentedTrimMatch::new(Edge::UMin, &segments, false, [-0.5, 0.]);
    let trim = |edge| TrimEdgeMatch::new(edge, &right, 0, 3, [0., 1.], true, 1, [0.5, 0.]);
    let r =
        match_segmented_neighbors(&bent_plate(true), &[], &[trim(Edge::UMax)], &[side], Z).unwrap();
    assert_eq!((r.boundary.edges.len(), r.sides.len()), (1, 1));
    let out = &r.boundary.patch.surface;
    for i in 0..=100 {
        for u in [0., 1.] {
            assert!(cross_len(unit_normal(out, u, i as f64 / 100.), Z) < 1e-9);
        }
    }
    assert!(
        match_segmented_neighbors(&bent_plate(true), &[], &[trim(Edge::UMin)], &[side], Z).is_err()
    );
}

#[test]
fn abutting_partial_spans_of_original_arcs_form_one_side() {
    let face = right_side(&[0.6]);
    let part = |arc, span| TrimSideSegment {
        span,
        ..seg(&face, arc, 1)
    };
    // Arc 1 covers y = 0..60 mm and is itself used in two spans.
    let segments = [
        part(1, [0., 1. / 3.]),
        part(1, [1. / 3., 1.]),
        part(2, [0., 1.]),
    ];
    let side = SegmentedTrimMatch::new(Edge::UMin, &segments, false, [-0.5, 0.]);
    let r = match_segmented_neighbors(&bent_plate(true), &[], &[], &[side], Z).unwrap();
    let k: Vec<_> = r.sides[0]
        .segments
        .iter()
        .map(|s| s.candidate_interval[1])
        .collect();
    assert!((k[0] - 0.2).abs() < 1e-14 && (k[1] - 0.6).abs() < 1e-14 && k[2] == 1.);
    // Overlapping spans of the same arc fold back on themselves.
    let overlap = [part(1, [0., 0.5]), part(1, [0.4, 1.])];
    assert!(matches!(
        certify_trim_side(&overlap, false),
        Err(SegmentedSideIssue::SegmentGap { gap_mm, .. }) if (gap_mm - 6.).abs() < 1e-9
    ));
}
