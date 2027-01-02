use witness_x::{
    boundary::{
        fill_n_sided, match_certified_corresponded_fan_trims, match_corner_fan_mixed_neighbors,
        CorrespondedFanTrimEdgeMatch, CorrespondedTrimMatch, FanTrimEdgeMatch, NSidedFill,
        TrimCorrespondence,
    },
    differential::{compare_ordered, NormalAlignment},
    nurbs::{Axis, IsoCurve, Surface},
    trim::{FreeTrimRegion, UvCurve},
};
fn axis(p: usize, [lo, hi]: [f64; 2]) -> Axis {
    Axis::new(p, [vec![lo; p + 1], vec![hi; p + 1]].concat()).unwrap()
}
fn line(a: [f64; 3], b: [f64; 3]) -> IsoCurve {
    IsoCurve::new(axis(1, [0., 1.]), vec![a, b], vec![1.; 2]).unwrap()
}
fn fixture() -> (NSidedFill, FreeTrimRegion) {
    // Between the two physical midpoint endpoints the half's x coordinate
    // follows phi(f)=3/4*f+1/4*f^2 in opposite directions, not affine arc f.
    let edge = IsoCurve::new(
        Axis::new(2, vec![0., 0., 0., 0.5, 0.5, 1., 1., 1.]).unwrap(),
        [0., 1.5, 4., 6.5, 8.]
            .into_iter()
            .map(|x| [x, 0., 0.])
            .collect(),
        vec![1.; 5],
    )
    .unwrap();
    let fill = fill_n_sided(
        &[
            edge,
            line([8., 0., 0.], [8., 4., 0.]),
            line([8., 4., 0.], [0., 4., 0.]),
            line([0., 4., 0.], [0., 0., 0.]),
        ],
        [0., 0., 1.],
    )
    .unwrap();
    let support = Surface::new(
        axis(1, [-1., 9.]),
        axis(1, [-4., 2.]),
        vec![[-1., -4., 0.], [9., -4., 0.], [-1., 2., 0.], [9., 2., 0.]],
        vec![1.; 4],
    )
    .unwrap();
    let ring = [[0., 0.], [8., 0.], [8., -2.], [0., -2.]];
    let arcs = (0..4)
        .map(|i| {
            UvCurve::new(
                axis(1, [0., 1.]),
                vec![ring[i], ring[(i + 1) % 4]],
                vec![1.; 2],
            )
            .unwrap()
        })
        .collect();
    (fill, FreeTrimRegion::new(support, arcs, vec![]).unwrap())
}
fn map() -> TrimCorrespondence {
    TrimCorrespondence::new(vec![0., 0.375, 1.], vec![1.; 3]).unwrap()
}
fn affine() -> TrimCorrespondence {
    TrimCorrespondence::new(vec![0., 1.], vec![1.; 2]).unwrap()
}
fn legacy(face: &FreeTrimRegion, order: usize) -> FanTrimEdgeMatch<'_> {
    let mut m =
        FanTrimEdgeMatch::from_single_neighbor(0, face, 0, 0, [0., 1.], false, order, [0., -1.])
            .unwrap();
    for h in &mut m.halves {
        h.map.scale = 2.;
    }
    m
}
fn mapped<'a>(
    old: FanTrimEdgeMatch<'a>,
    maps: [&'a TrimCorrespondence; 2],
) -> CorrespondedFanTrimEdgeMatch<'a> {
    CorrespondedFanTrimEdgeMatch {
        boundary_index: old.boundary_index,
        halves: std::array::from_fn(|i| CorrespondedTrimMatch {
            edge: old.halves[i],
            correspondence: maps[i],
        }),
    }
}
#[test]
fn mapped_fan_trims_prove_each_actual_original_half() {
    let (fill, face) = fixture();
    let before = (fill.clone(), face.clone());
    let phi = map();
    for order in [1, 2] {
        let old = legacy(&face, order);
        assert!(
            match_corner_fan_mixed_neighbors(&fill, &[], &[old], &[0; 4], [0., 0., 1.]).is_err()
        );
        let m = mapped(old, [&phi, &phi]);
        let result =
            match_certified_corresponded_fan_trims(&fill, &[], &[m], &[0; 4], [0., 0., 1.])
                .unwrap_or_else(|e| panic!("order={order}, {e:?}"));
        assert_eq!(result.fan.patches.len(), 4);
        assert_eq!(result.trimmed_edges.len(), 1);
        let cert = &result.trimmed_edges[0];
        assert_eq!(cert.boundary_index, 0);
        assert_eq!(cert.requested_order, order);
        for h in 0..2 {
            let proof = cert.halves[h];
            assert!(proof.within_gates());
            assert!(proof.normal_angle_deg.is_some());
            assert_eq!(proof.shape_operator_gap.is_some(), order == 2);
            let s = &result.fan.patches[h].surface;
            for i in 0..=128 {
                let f = i as f64 / 128.;
                let (u, v) = s.axes();
                let uv = if h == 0 {
                    [
                        u.domain()[0] + f * (u.domain()[1] - u.domain()[0]),
                        v.domain()[0],
                    ]
                } else {
                    [
                        u.domain()[0],
                        v.domain()[0] + f * (v.domain()[1] - v.domain()[0]),
                    ]
                };
                let t = if h == 0 {
                    0.5 * phi.evaluate(f).unwrap()
                } else {
                    1. - 0.5 * phi.evaluate(f).unwrap()
                };
                let p = face.loops()[0][0].jet(t).unwrap()[0];
                let actual = s.jet_ordered(uv[0], uv[1], order).unwrap();
                let source = face.surface().jet_ordered(p[0], p[1], order).unwrap();
                let q = compare_ordered(&actual, &source, NormalAlignment::Same, order).unwrap();
                assert!(q.position_gap_mm <= 1e-8);
                assert!(q.normal_angle_deg.unwrap() <= 0.1);
                assert!(q.shape_operator_gap.is_none_or(|g| g <= 1e-7));
            }
            println!("mapped fan G{order} half {h} proof {proof:?}");
        }
        assert!(result.fan.max_boundary_gap_mm <= 1e-8);
        assert!(result.fan.max_center_gap_mm <= 1e-8);
        assert!(result.fan.max_neighbor_pole_gap_mm <= 1e-8);
        assert_eq!((fill.clone(), face.clone()), before);
    }
}
#[test]
fn mapped_fan_refuses_wrong_map_reverse_duplicate_and_mixed_half_order() {
    let (fill, face) = fixture();
    let phi = map();
    let wrong = affine();
    let old = legacy(&face, 1);
    let call = |m: &[CorrespondedFanTrimEdgeMatch<'_>]| {
        match_certified_corresponded_fan_trims(&fill, &[], m, &[0; 4], [0., 0., 1.])
    };
    assert!(call(&[mapped(old, [&phi, &wrong])]).is_err());
    let mut bad = mapped(old, [&phi, &phi]);
    bad.halves[1].edge.reverse = false;
    assert!(call(&[bad]).is_err());
    let good = mapped(old, [&phi, &phi]);
    assert!(call(&[good, good]).is_err());
    let mut uneven = good;
    uneven.halves[1].edge.order = 2;
    assert!(call(&[uneven]).is_err());
}
