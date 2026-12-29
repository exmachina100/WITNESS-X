use witness_x::{
    boundary::{fill_closed_trim_ring_g2, ClosedTrimArc, ClosedTrimRingError, PlaneFrame},
    differential::{compare_ordered, NormalAlignment},
    nurbs::{Axis, IsoCurve, Surface},
    trim::{FreeTrimRegion, UvCurve},
};
fn axis(p: usize, [a, b]: [f64; 2]) -> Axis {
    Axis::new(p, [vec![a; p + 1], vec![b; p + 1]].concat()).unwrap()
}
fn uv(p: Vec<[f64; 2]>, range: [f64; 2]) -> UvCurve {
    UvCurve::new(axis(p.len() - 1, range), p.clone(), vec![1.; p.len()]).unwrap()
}
fn fixture(reverse: bool) -> (IsoCurve, FreeTrimRegion, Vec<ClosedTrimArc>, PlaneFrame) {
    let frame = PlaneFrame {
        origin_mm: [0.; 3],
        u_direction: [1., 0., 0.],
        v_direction: [0., 1., 0.],
    };
    let z = |x: f64, y: f64| 0.5 + 0.02 * x * y;
    let source = Surface::new(
        axis(1, [0., 10.]),
        axis(1, [0., 10.]),
        vec![
            [0., 0., z(0., 0.)],
            [10., 0., z(10., 0.)],
            [0., 10., z(0., 10.)],
            [10., 10., z(10., 10.)],
        ],
        vec![1.; 4],
    )
    .unwrap();
    let boxp = [[0., 0.], [10., 0.], [10., 10.], [0., 10.]];
    let outer = (0..4)
        .map(|i| uv(vec![boxp[i], boxp[(i + 1) % 4]], [0., 1.]))
        .collect();
    let p = [
        [[7., 5.], [7., 3.], [5., 3.]],
        [[5., 3.], [3., 3.], [3., 5.]],
        [[3., 5.], [3., 7.], [5., 7.]],
        [[5., 7.], [7., 7.], [7., 5.]],
    ];
    let holes = p
        .iter()
        .enumerate()
        .map(|(i, p)| uv(p.to_vec(), [-2. + i as f64, 4. + i as f64]))
        .collect();
    let face = FreeTrimRegion::new(source, outer, vec![holes]).unwrap();
    let mut poles = Vec::new();
    let mut maps = Vec::new();
    let weights = [1., 2., 1.];
    let denominator = [1., 4., 6., 4., 1.];
    let mut knots = vec![10.; 5];
    for i in 0..4 {
        let j = if reverse { 3 - i } else { i };
        let mut q = p[j];
        if reverse {
            q.reverse();
        }
        let mut poly = [[0.; 3]; 5];
        for (a, &wa) in weights.iter().enumerate() {
            for (b, &wb) in weights.iter().enumerate() {
                let k = a + b;
                let f = wa * wb / denominator[k];
                poly[k][0] += q[a][0] * f;
                poly[k][1] += q[a][1] * f;
                poly[k][2] += z(q[a][0], q[b][1]) * f;
            }
        }
        if i == 3 {
            poles.extend(poly);
        } else {
            poles.extend(&poly[..4]);
        }
        let span = [10. + 2. * i as f64, 12. + 2. * i as f64];
        maps.push(ClosedTrimArc {
            closed_span: span,
            source_arc: j,
            reverse,
        });
        if i < 3 {
            knots.extend([span[1]; 4]);
        } else {
            knots.extend([span[1]; 5]);
        }
    }
    let n = poles.len();
    (
        IsoCurve::new(Axis::new(4, knots).unwrap(), poles, vec![1.; n]).unwrap(),
        face,
        maps,
        frame,
    )
}
#[test]
fn native_closed_curve_g2_to_original_nonplanar_trim_and_all_spokes() {
    for reverse in [false, true] {
        let (curve, face, maps, frame) = fixture(reverse);
        let immutable = (curve.clone(), face.clone());
        let base =
            witness_x::boundary::fill_spatial_closed_curve(&curve, frame, [5., 5.], 0.4).unwrap();
        let solved =
            fill_closed_trim_ring_g2(&curve, &face, 1, &maps, frame, [5., 5.], 0.4).unwrap();
        assert_eq!((curve.clone(), face.clone()), immutable);
        assert_eq!(base.center, solved.closure.center);
        assert!(solved.max_spoke_shape_operator_gap < 1e-7);
        assert!(solved.closure.max_center_shape_operator_gap < 1e-7);
        let mut before = 0.0_f64;
        for ((r, report), old) in solved
            .closure
            .ring
            .iter()
            .zip(&solved.boundary)
            .zip(&base.ring)
        {
            assert_eq!(report.closed_span, r.source_range);
            let arc = &face.loops()[1][report.source_arc];
            let span = report.source_span;
            for f in [0., 0.193, 0.471, 0.847, 1.] {
                let t = r.source_range[0] + (r.source_range[1] - r.source_range[0]) * f;
                let g = if report.reverse { 1. - f } else { f };
                let p = arc.jet(span[0] + (span[1] - span[0]) * g).unwrap()[0];
                let a = r.patch.surface.jet_ordered(t, 0., 2).unwrap();
                let b = face.surface().jet_ordered(p[0], p[1], 2).unwrap();
                let prior = compare_ordered(
                    &old.patch.surface.jet_ordered(t, 0., 2).unwrap(),
                    &b,
                    if reverse {
                        NormalAlignment::Same
                    } else {
                        NormalAlignment::Opposite
                    },
                    2,
                )
                .unwrap();
                before = before.max(prior.normal_angle_deg.unwrap());
                let rep = compare_ordered(
                    &a,
                    &b,
                    if reverse {
                        NormalAlignment::Same
                    } else {
                        NormalAlignment::Opposite
                    },
                    2,
                )
                .unwrap();
                assert!(
                    rep.position_gap_mm < 1e-8
                        && rep.normal_angle_deg.unwrap() < 0.1
                        && rep.shape_operator_gap.unwrap() < 1e-7,
                    "{rep:?}"
                );
            }
        }
        assert!(before > 1.);
        println!("CLOSED TRIM G2 before={before} reverse={reverse} patches={} source shape={} spoke shape={} cap shape={}",solved.boundary.len(),solved.boundary.iter().map(|d|d.max_shape_operator_gap).fold(0.,f64::max),solved.max_spoke_shape_operator_gap,solved.closure.max_center_shape_operator_gap);
    }
}
#[test]
fn rejects_wrong_arc_correspondence() {
    let (curve, face, mut maps, frame) = fixture(false);
    maps[0].source_arc = 1;
    assert!(matches!(
        fill_closed_trim_ring_g2(&curve, &face, 1, &maps, frame, [5., 5.], 0.4),
        Err(ClosedTrimRingError::Unsupported(_))
    ));
    maps[1].source_arc = 0;
    assert!(matches!(
        fill_closed_trim_ring_g2(&curve, &face, 1, &maps, frame, [5., 5.], 0.4),
        Err(ClosedTrimRingError::Correspondence { .. })
    ));
    maps.swap(0, 1);
    assert!(fill_closed_trim_ring_g2(&curve, &face, 1, &maps, frame, [5., 5.], 0.4).is_err());
}
