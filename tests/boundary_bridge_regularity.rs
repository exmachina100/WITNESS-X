use witness_x::{
    boundary::certify_boundary_degenerate_bridge,
    differential::{certify_projected_normal, compare_ordered, NormalAlignment},
    nurbs::{Axis, Surface},
};
fn axis(p: usize, [a, b]: [f64; 2]) -> Axis {
    Axis::new(p, [vec![a; p + 1], vec![b; p + 1]].concat()).unwrap()
}
fn extrusion(controls: &[[f64; 2]], tangent: [f64; 2], weights: Option<Vec<f64>>) -> Surface {
    // Integer rotated transverse frame; exact f64 boundary geometry.
    let q = [-tangent[1], tangent[0]];
    let poles = controls
        .iter()
        .flat_map(|&[y, z]| {
            (0..=1).map(move |i| {
                [
                    4. + tangent[0] * i as f64 + q[0] * y,
                    -3. + tangent[1] * i as f64 + q[1] * y,
                    z,
                ]
            })
        })
        .collect();
    Surface::new(
        axis(1, [-2., 4.]),
        axis(controls.len() - 1, [3., 7.]),
        poles,
        weights.unwrap_or_else(|| vec![1.; 2 * controls.len()]),
    )
    .unwrap()
}
#[test]
fn vertical_wall_bridge_is_regular_even_when_reference_projection_is_zero_at_both_edges() {
    for (controls, order) in [
        (vec![[0., 0.], [0., 1.], [1., 1.], [1., 0.]], 1),
        (
            vec![[0., 0.], [0., 0.5], [0., 1.], [1., 1.], [1., 0.5], [1., 0.]],
            2,
        ),
    ] {
        for e in [[3., 4.], [-4., 3.]] {
            let bridge = extrusion(&controls, e, None);
            // Real neighboring planes have independent native domains,
            // straight boundary and vertical tangent/zero curvature.
            let lower = extrusion(&[[0., -2.], [0., 0.]], e, None);
            let upper = extrusion(&[[1., 0.], [1., -2.]], e, None);
            assert!(certify_projected_normal(&bridge, [0., 0., 1.]).is_err());
            let proof = certify_boundary_degenerate_bridge(&bridge, [0., 0., 1.]).unwrap();
            assert_eq!(proof.projected_normal_lower_bound, 0.);
            assert!(proof.spatial_normal_lower_bound > 0.);
            println!("vertical bridge order={order} orientation={e:?} spatial_lower={:.12e} projected_lower={} cells={} pairs={}", proof.spatial_normal_lower_bound, proof.projected_normal_lower_bound, proof.spatial_subcells, proof.spatial_pairs);
            assert_eq!(proof.zero_projected_normal_on_v_edges, [true, true]);
            for i in 0..=16 {
                let u = -2. + 6. * i as f64 / 16.;
                for (src, source_v, bridge_v) in [(&lower, 7., 3.), (&upper, 3., 7.)] {
                    let j = src.jet_ordered(u, source_v, order).unwrap();
                    let k = bridge.jet_ordered(u, bridge_v, order).unwrap();
                    let alignment = if k[0][1][2] * j[0][1][2] >= 0. {
                        NormalAlignment::Same
                    } else {
                        NormalAlignment::Opposite
                    };
                    let report = compare_ordered(&j, &k, alignment, order).unwrap();
                    assert!(report.position_gap_mm < 1e-8);
                    assert!(report.normal_angle_deg.unwrap() < 0.1);
                    if order == 2 {
                        assert!(report.shape_operator_gap.unwrap() < 1e-7);
                    }
                }
                for j in 1..=15 {
                    let v = 3. + 4. * j as f64 / 16.;
                    let jet = bridge.jet_ordered(u, v, 1).unwrap();
                    let n = [
                        jet[1][0][1] * jet[0][1][2] - jet[1][0][2] * jet[0][1][1],
                        jet[1][0][2] * jet[0][1][0] - jet[1][0][0] * jet[0][1][2],
                        jet[1][0][0] * jet[0][1][1] - jet[1][0][1] * jet[0][1][0],
                    ];
                    assert!(n[2] > 0.);
                    assert!(
                        n.iter().map(|x| x * x).sum::<f64>().sqrt()
                            >= proof.spatial_normal_lower_bound
                    );
                }
            }
        }
    }
}

#[test]
fn refuses_true_boundary_singularity_reversed_projection_fold_and_rational_input() {
    let singular = extrusion(&[[0., 0.], [0., 0.], [1., 1.], [1., 0.]], [1., 0.], None);
    assert!(certify_boundary_degenerate_bridge(&singular, [0., 0., 1.]).is_err());
    let fold = extrusion(
        &[[0., 0.], [-1e-14, 1.], [1., 1.], [1., 0.]],
        [1., 0.],
        None,
    );
    assert!(certify_boundary_degenerate_bridge(&fold, [0., 0., 1.]).is_err());
    let good = extrusion(&[[0., 0.], [0., 1.], [1., 1.], [1., 0.]], [1., 0.], None);
    assert!(certify_boundary_degenerate_bridge(&good, [0., 0., -1.]).is_err());
    let rational = extrusion(
        &[[0., 0.], [0., 1.], [1., 1.], [1., 0.]],
        [1., 0.],
        Some(vec![1., 1., 0.8, 0.8, 1., 1., 1., 1.]),
    );
    assert!(certify_boundary_degenerate_bridge(&rational, [0., 0., 1.]).is_err());
}
