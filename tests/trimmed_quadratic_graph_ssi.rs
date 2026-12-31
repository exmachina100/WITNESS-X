use witness_x::{
    intersection::quadratic_graph::{
        certify_trimmed_quadratic_graph_ssi, TrimmedConicArc, TrimmedConicProof,
        TrimmedConicUnresolved,
    },
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, TrimLocation, UvCurve},
};
fn axis(d: usize, [a, b]: [f64; 2]) -> Axis {
    Axis::new(d, [vec![a; d + 1], vec![b; d + 1]].concat()).unwrap()
}
fn pair(radius: f64) -> (Surface, Surface) {
    let d = [0.25, -0.25, 0.25];
    let mut a = vec![];
    let mut b = vec![];
    for j in 0..3 {
        for i in 0..3 {
            a.push([i as f64 / 2., j as f64 / 2., d[i] + d[j] - radius * radius]);
            b.push([1. - j as f64 / 2., i as f64 / 2., 0.]);
        }
    }
    (
        Surface::new(axis(2, [-2., 2.]), axis(2, [4., 8.]), a, vec![1.; 9]).unwrap(),
        Surface::new(axis(2, [10., 14.]), axis(2, [-5., -1.]), b, vec![1.; 9]).unwrap(),
    )
}
fn ring(s: &Surface, b: [[f64; 2]; 2], cw: bool) -> Vec<UvCurve> {
    let map = |p: [f64; 2]| {
        let [u, v] = [s.axes().0.domain(), s.axes().1.domain()];
        [u[0] + (u[1] - u[0]) * p[0], v[0] + (v[1] - v[0]) * p[1]]
    };
    let mut p = [
        [b[0][0], b[1][0]],
        [b[0][1], b[1][0]],
        [b[0][1], b[1][1]],
        [b[0][0], b[1][1]],
    ];
    if cw {
        p.reverse();
    }
    (0..4)
        .map(|i| {
            UvCurve::new(
                axis(1, [0., 1.]),
                vec![map(p[i]), map(p[(i + 1) % 4])],
                vec![1.; 2],
            )
            .unwrap()
        })
        .collect()
}
fn trim(s: Surface, outer: [[f64; 2]; 2], holes: Vec<[[f64; 2]; 2]>) -> FreeTrimRegion {
    let outer = ring(&s, outer, false);
    let holes = holes.into_iter().map(|r| ring(&s, r, true)).collect();
    FreeTrimRegion::new(s, outer, holes).unwrap()
}
fn full(s: Surface) -> FreeTrimRegion {
    FreeTrimRegion::untrimmed(s).unwrap()
}
fn encloses(r: [f64; 2], x: f64) {
    assert!(r[0] <= x && x <= r[1], "{r:?} excludes {x}");
}
fn point(p: [[f64; 2]; 2], u: f64, v: f64) {
    encloses(p[0], u);
    encloses(p[1], v);
}
fn check_arcs(a: &FreeTrimRegion, b: &FreeTrimRegion, arcs: &[TrimmedConicArc], radius: f64) {
    let mid = |p: [[f64; 2]; 2]| p.map(|r| r[0] + 0.5 * (r[1] - r[0]));
    let native = |r: &FreeTrimRegion, q: [f64; 2]| {
        let ds = [r.surface().axes().0.domain(), r.surface().axes().1.domain()];
        std::array::from_fn(|k| ds[k][0] + (ds[k][1] - ds[k][0]) * q[k])
    };
    let mut gap = 0_f64;
    let mut positions = 0;
    for arc in arcs {
        for e in [&arc.start, &arc.end] {
            let ua = mid(e.point.a_uv);
            let ub = mid(e.point.b_uv);
            let pa = a.surface().jet_ordered(ua[0], ua[1], 0).unwrap()[0][0];
            let pb = b.surface().jet_ordered(ub[0], ub[1], 0).unwrap()[0][0];
            gap = gap.max(
                pa.into_iter()
                    .zip(pb)
                    .fold(0_f64, |r, (x, y)| r.hypot(x - y)),
            );
        }
        let p = mid(arc.start.point.normalized_uv);
        let q = mid(arc.end.point.normalized_uv);
        let theta = (p[1] - 0.5).atan2(p[0] - 0.5);
        let span = ((q[1] - 0.5).atan2(q[0] - 0.5) - theta).rem_euclid(std::f64::consts::TAU);
        assert!(span > 0.);
        for i in 1..100 {
            let t = theta + span * i as f64 / 100.;
            let u = 0.5 + radius * t.cos();
            let v = 0.5 + radius * t.sin();
            let ua = native(a, [u, v]);
            let ub = native(b, [v, 1. - u]);
            assert_eq!(a.classify(ua).unwrap(), TrimLocation::Inside);
            assert_eq!(b.classify(ub).unwrap(), TrimLocation::Inside);
            let pa = a.surface().jet_ordered(ua[0], ua[1], 0).unwrap()[0][0];
            let pb = b.surface().jet_ordered(ub[0], ub[1], 0).unwrap()[0][0];
            gap = gap.max(
                pa.into_iter()
                    .zip(pb)
                    .fold(0_f64, |r, (x, y)| r.hypot(x - y)),
            );
            positions += 1;
        }
    }
    println!(
        "trimmed arcs={} actual original interior positions={positions} max paired lift={gap:e}",
        arcs.len()
    );
    assert!(gap < 1e-11);
}
#[test]
fn half_ellipse_and_material_active_quarter_ellipse() {
    let (a, b) = pair(0.25);
    let ta = trim(a.clone(), [[0.5, 0.875], [0.125, 0.875]], vec![]);
    let tb = full(b.clone());
    let before = (ta.clone(), tb.clone());
    let r = certify_trimmed_quadratic_graph_ssi(&ta, &tb);
    let TrimmedConicProof::OpenArcs { arcs, .. } = r else {
        panic!("{r:?}")
    };
    assert_eq!(arcs.len(), 1);
    point(arcs[0].start.point.normalized_uv, 0.5, 0.25);
    point(arcs[0].end.point.normalized_uv, 0.5, 0.75);
    check_arcs(&ta, &tb, &arcs, 0.25);
    assert!(arcs[0].start.enters_material);
    assert!(!arcs[0].end.enters_material);
    assert_eq!(before, (ta.clone(), tb));
    // B normalized u = common v; B normalized v = 1-common u.
    let top = trim(b, [[0.5, 0.875], [0.125, 0.875]], vec![]);
    let r = certify_trimmed_quadratic_graph_ssi(&ta, &top);
    let TrimmedConicProof::OpenArcs { arcs, .. } = r else {
        panic!("{r:?}")
    };
    assert_eq!(arcs.len(), 1);
    point(arcs[0].start.point.normalized_uv, 0.75, 0.5);
    point(arcs[0].end.point.normalized_uv, 0.5, 0.75);
    check_arcs(&ta, &top, &arcs, 0.25);
    assert_eq!(arcs[0].start.sources[0].operand, 1);
    assert_eq!(arcs[0].end.sources[0].operand, 0);
}
#[test]
fn two_disconnected_arcs_band_and_hole() {
    let (a, b) = pair(0.25);
    let band = trim(a.clone(), [[0.125, 0.875], [0.375, 0.625]], vec![]);
    let fb = full(b.clone());
    let r = certify_trimmed_quadratic_graph_ssi(&band, &fb);
    let TrimmedConicProof::OpenArcs { arcs, .. } = r else {
        panic!("{r:?}")
    };
    assert_eq!(arcs.len(), 2);
    check_arcs(&band, &fb, &arcs, 0.25);
    let x = (0.25_f64.powi(2) - 0.125_f64.powi(2)).sqrt();
    for arc in &arcs {
        // Each arc connects upper/lower band on one side.
        let p = arc.start.point.normalized_uv;
        let q = arc.end.point.normalized_uv;
        let left = p[0][1] < 0.5;
        encloses(p[0], 0.5 + if left { -x } else { x });
        encloses(q[0], 0.5 + if left { -x } else { x });
        encloses(p[1], if left { 0.625 } else { 0.375 });
        encloses(q[1], if left { 0.375 } else { 0.625 });
    }
    // Common vertical hole strip, expressed in B's swapped/reversed chart.
    let tb = trim(b, [[0., 1.]; 2], vec![[[0.125, 0.875], [0.4375, 0.5625]]]);
    let fa = full(a);
    let r = certify_trimmed_quadratic_graph_ssi(&fa, &tb);
    let TrimmedConicProof::OpenArcs { arcs, .. } = r else {
        panic!("{r:?}")
    };
    assert_eq!(arcs.len(), 2);
    check_arcs(&fa, &tb, &arcs, 0.25);
    for arc in arcs {
        assert_eq!(arc.start.sources[0].ring, 1);
        assert_eq!(arc.end.sources[0].ring, 1);
    }
}
#[test]
fn exact_closed_disjoint_tangency_corner_and_duplicate() {
    let (a, b) = pair(0.25);
    assert!(matches!(
        certify_trimmed_quadratic_graph_ssi(&full(a.clone()), &full(b.clone())),
        TrimmedConicProof::ClosedLoop { .. }
    ));
    let q = trim(a.clone(), [[0., 0.125]; 2], vec![]);
    assert!(matches!(
        certify_trimmed_quadratic_graph_ssi(&q, &full(b.clone())),
        TrimmedConicProof::Disjoint
    ));
    let tangent = trim(a.clone(), [[0.75, 0.875], [0.125, 0.875]], vec![]);
    assert!(matches!(
        certify_trimmed_quadratic_graph_ssi(&tangent, &full(b.clone())),
        TrimmedConicProof::Unresolved {
            reason: TrimmedConicUnresolved::TrimTangencyOrCorner
        }
    ));
    let corner = trim(a.clone(), [[0.5, 0.75], [0.5, 0.875]], vec![]);
    assert!(matches!(
        certify_trimmed_quadratic_graph_ssi(&corner, &full(b.clone())),
        TrimmedConicProof::Unresolved {
            reason: TrimmedConicUnresolved::TrimTangencyOrCorner
        }
    ));
    let same_a = trim(a, [[0.5, 0.875], [0.125, 0.875]], vec![]);
    let same_b = trim(b, [[0.125, 0.875], [0.125, 0.5]], vec![]);
    let r = certify_trimmed_quadratic_graph_ssi(&same_a, &same_b);
    let TrimmedConicProof::OpenArcs { arcs, .. } = r else {
        panic!("{r:?}")
    };
    assert_eq!(arcs.len(), 1);
    assert_eq!(arcs[0].start.sources.len(), 2);
}
#[test]
fn rational_native_trim_and_tiny_exact_crossing() {
    let (a0, b) = pair(0.25);
    let a = Surface::new(
        axis(2, [-2., 1.]),
        a0.axes().1.clone(),
        a0.poles().to_vec(),
        a0.weights().to_vec(),
    )
    .unwrap();
    // Native u=-1 is an exact rational normalized 1/3, not stored 0.333...
    let line = |p: [f64; 2], q: [f64; 2]| {
        UvCurve::new(axis(1, [0., 1.]), vec![p, q], vec![1.; 2]).unwrap()
    };
    let p = [[-1., 4.5], [0.625, 4.5], [0.625, 7.5], [-1., 7.5]];
    let ta = FreeTrimRegion::new(
        a,
        (0..4).map(|i| line(p[i], p[(i + 1) % 4])).collect(),
        vec![],
    )
    .unwrap();
    let fb = full(b);
    let r = certify_trimmed_quadratic_graph_ssi(&ta, &fb);
    let TrimmedConicProof::OpenArcs { arcs, .. } = r else {
        panic!("{r:?}")
    };
    assert_eq!(arcs.len(), 1);
    check_arcs(&ta, &fb, &arcs, 0.25);
    let v = (5_f64).sqrt() / 12.;
    point(arcs[0].start.point.normalized_uv, 1. / 3., 0.5 - v);
    point(arcs[0].end.point.normalized_uv, 1. / 3., 0.5 + v);
    encloses(arcs[0].start.fixed.enclosure().unwrap(), 1. / 3.);
    let (a, b) = pair(2_f64.powi(-20));
    let a = trim(a, [[0.5, 0.875], [0.125, 0.875]], vec![]);
    let fb = full(b);
    let r = certify_trimmed_quadratic_graph_ssi(&a, &fb);
    let TrimmedConicProof::OpenArcs { arcs, .. } = r else {
        panic!("{r:?}")
    };
    assert_eq!(arcs.len(), 1);
    check_arcs(&a, &fb, &arcs, 2_f64.powi(-20));
    point(
        arcs[0].start.point.normalized_uv,
        0.5,
        0.5 - 2_f64.powi(-20),
    );
    point(arcs[0].end.point.normalized_uv, 0.5, 0.5 + 2_f64.powi(-20));
}
#[test]
fn isolated_contact_trim_classification() {
    let (a, b) = pair(0.);
    assert!(matches!(
        certify_trimmed_quadratic_graph_ssi(&full(a.clone()), &full(b.clone())),
        TrimmedConicProof::IsolatedTangency { .. }
    ));
    let q = trim(a.clone(), [[0., 0.125]; 2], vec![]);
    assert!(matches!(
        certify_trimmed_quadratic_graph_ssi(&q, &full(b.clone())),
        TrimmedConicProof::Disjoint
    ));
    let edge = trim(a, [[0.5, 0.875], [0.125, 0.875]], vec![]);
    assert!(matches!(
        certify_trimmed_quadratic_graph_ssi(&edge, &full(b)),
        TrimmedConicProof::Unresolved {
            reason: TrimmedConicUnresolved::TrimTangencyOrCorner
        }
    ));
}

#[test]
fn holes_without_crossings_multiple_holes_and_overlapping_cross_operand_holes() {
    let (a, b) = pair(0.25);
    let outer = trim(a.clone(), [[0., 1.]; 2], vec![[[0.125, 0.875]; 2]]);
    assert!(matches!(
        certify_trimmed_quadratic_graph_ssi(&outer, &full(b.clone())),
        TrimmedConicProof::Disjoint
    ));
    let inner = trim(a.clone(), [[0., 1.]; 2], vec![[[0.4375, 0.5625]; 2]]);
    assert!(matches!(
        certify_trimmed_quadratic_graph_ssi(&inner, &full(b.clone())),
        TrimmedConicProof::ClosedLoop { .. }
    ));
    let multi = trim(
        a.clone(),
        [[0., 1.]; 2],
        vec![
            [[0.125, 0.375], [0.4375, 0.5625]],
            [[0.625, 0.875], [0.4375, 0.5625]],
        ],
    );
    let fb = full(b.clone());
    let r = certify_trimmed_quadratic_graph_ssi(&multi, &fb);
    let TrimmedConicProof::OpenArcs { arcs, .. } = r else {
        panic!("{r:?}")
    };
    assert_eq!(arcs.len(), 2);
    check_arcs(&multi, &fb, &arcs, 0.25);
    // Union of overlapping holes across the two operands removes a wider strip.
    // Its interior ring-side crossings must NOT appear in the result.
    let ta = trim(a, [[0., 1.]; 2], vec![[[0.375, 0.5625], [0.125, 0.875]]]);
    let tb = trim(b, [[0., 1.]; 2], vec![[[0.125, 0.875], [0.375, 0.5625]]]);
    let r = certify_trimmed_quadratic_graph_ssi(&ta, &tb);
    let TrimmedConicProof::OpenArcs { arcs, .. } = r else {
        panic!("{r:?}")
    };
    assert_eq!(arcs.len(), 2);
    check_arcs(&ta, &tb, &arcs, 0.25);
    for arc in arcs {
        let left = arc.start.point.normalized_uv[0][1] < 0.5;
        let x = if left { 0.375 } else { 0.625 };
        encloses(arc.start.point.normalized_uv[0], x);
        encloses(arc.end.point.normalized_uv[0], x);
        assert_eq!(arc.start.sources[0].operand, usize::from(!left));
    }
}
#[test]
fn true_curved_trim_domain_is_explicitly_unsupported() {
    let (a, b) = pair(0.25);
    let [u, v] = [a.axes().0.domain(), a.axes().1.domain()];
    let map = |p: [f64; 2]| [u[0] + (u[1] - u[0]) * p[0], v[0] + (v[1] - v[0]) * p[1]];
    let dirs = [[1., 0.], [0., 1.], [-1., 0.], [0., -1.], [1., 0.]];
    let mut arcs = vec![];
    for i in 0..4 {
        let p = dirs[i];
        let q = dirs[i + 1];
        arcs.push(
            UvCurve::new(
                axis(2, [0., 1.]),
                vec![
                    map([0.5 + 0.375 * p[0], 0.5 + 0.375 * p[1]]),
                    map([0.5 + 0.375 * (p[0] + q[0]), 0.5 + 0.375 * (p[1] + q[1])]),
                    map([0.5 + 0.375 * q[0], 0.5 + 0.375 * q[1]]),
                ],
                vec![1., 0.5_f64.sqrt(), 1.],
            )
            .unwrap(),
        );
    }
    let ta = FreeTrimRegion::new(a, arcs, vec![]).unwrap();
    assert!(matches!(
        certify_trimmed_quadratic_graph_ssi(&ta, &full(b)),
        TrimmedConicProof::Unresolved {
            reason: TrimmedConicUnresolved::UnsupportedTrim
        }
    ));
}
