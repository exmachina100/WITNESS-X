use witness_x::{
    graph_lens::{
        partition_two_circle_graphs, GraphCircleFootprint, GraphTwoCircleSpec, TwoCircleGraphError,
    },
    nurbs::{Axis, Surface},
    trim::TrimLocation,
};
const RADIUS: f64 = 15. / 4.;
const SCALE: f64 = 36. / 16777216.;
fn specification(c: f64) -> GraphTwoCircleSpec {
    GraphTwoCircleSpec {
        circles: [
            GraphCircleFootprint {
                center: [-c, 0.],
                radius_mm: RADIUS,
            },
            GraphCircleFootprint {
                center: [c, 0.],
                radius_mm: RADIUS,
            },
        ],
        height_factor_per_mm3: SCALE,
    }
}
fn axis([a, b]: [f64; 2]) -> Axis {
    Axis::new(4, [vec![a; 5], vec![b; 5]].concat()).unwrap()
}
fn pair(center: f64, perturb: f64) -> (Surface, Surface) {
    // Independent explicit power expansion: for symmetric centers,
    // product=(x²+y²+K)² - (2cx)², K=c²-r².
    // Degree-four x² coefficients multiplied by 3, and x⁴ coefficients.
    let square3 = [768., 0., -256., 0., 768.];
    let fourth = [65536., -65536., 65536., -65536., 65536.];
    let k = center * center - RADIUS * RADIUS;
    let make = |second: bool| {
        let mut p = Vec::new();
        for j in 0..5 {
            for i in 0..5 {
                let nine_product = 9. * (fourth[i] + fourth[j])
                    + 2. * square3[i] * square3[j]
                    + 3. * (2. * k - 4. * center * center) * square3[i]
                    + 6. * k * square3[j]
                    + 9. * k * k;
                let diff = nine_product * 4. / 16777216.;
                let base = 0.03125 * (i * j) as f64 + 0.0625 * ((i * 7 + j * 3) % 5) as f64;
                let z = if second {
                    base - diff + if i == 1 && j == 1 { perturb } else { 0. }
                } else {
                    base
                };
                p.push([-16. + 8. * i as f64, -16. + 8. * j as f64, z]);
            }
        }
        let (u, v) = if second {
            (axis([20., 36.]), axis([-8., 0.]))
        } else {
            (axis([-16., 16.]), axis([-16., 16.]))
        };
        Surface::new(u, v, p, vec![1.; 25]).unwrap()
    };
    (make(false), make(true))
}
#[test]
fn two_disconnected_original_closed_loops_create_real_two_hole_native_partitions() {
    let spec = specification(8.);
    let (a, b) = pair(8., 0.);
    let immutable = (a.clone(), b.clone());
    let out = partition_two_circle_graphs(&a, &b, spec, 1e-5).unwrap();
    assert_eq!(out.separation_axis, 0);
    assert_eq!(out.minimum_world_separation_mm, 8.5);
    assert_eq!(out.native_winding, [1, 1]);
    assert!(out
        .transverse_gradient_lower_bounds
        .iter()
        .all(|&g| g > 0.002));
    assert!(out.independent_min_crossing_angle_deg > 0.05);
    assert_eq!(out.independent_stations, 1040);
    assert!(
        out.max_independent_original_gap_mm < 1e-8 && out.max_independent_circle_residual < 1e-10
    );
    for (side, partition, source) in [(0, &out.a, &a), (1, &out.b, &b)] {
        assert_eq!(partition.outside.surface(), source);
        assert_eq!(partition.outside.loops().len(), 3);
        for i in 0..2 {
            let disk = &partition.disks[i];
            assert_eq!(disk.surface(), source);
            assert_eq!(disk.loops().len(), 1);
            let curves: Vec<_> = out.paired_loops[i]
                .segments
                .iter()
                .map(|p| if side == 0 { p.a.clone() } else { p.b.clone() })
                .collect();
            assert_eq!(disk.loops()[0], curves);
            assert_eq!(partition.outside.loops()[i + 1], curves);
        }
        for (world, expected) in [
            ([-8., 0.], Some(0)),
            ([8., 0.], Some(1)),
            ([0., 0.], None),
            ([0., 12.], None),
            ([-12., 0.], None),
            ([12., 0.], None),
        ] {
            let uv = if side == 0 {
                world
            } else {
                [28. + 0.5 * world[0], -4. + 0.25 * world[1]]
            };
            assert_eq!(
                partition.outside.classify(uv).unwrap(),
                if expected.is_none() {
                    TrimLocation::Inside
                } else {
                    TrimLocation::Outside
                }
            );
            for (i, disk) in partition.disks.iter().enumerate() {
                assert_eq!(
                    disk.classify(uv).unwrap(),
                    if expected == Some(i) {
                        TrimLocation::Inside
                    } else {
                        TrimLocation::Outside
                    }
                );
            }
        }
    }
    for (i, lp) in out.paired_loops.iter().enumerate() {
        assert_eq!(lp.segments.len(), 8);
        assert!(lp.max_lift_gap_bound_mm < 1e-5 && lp.max_join_derivative_gap < 1e-10);
        for p in &lp.segments {
            let [l, h] = p.a.axis().domain();
            for k in 0..=128 {
                let t = l + (h - l) * k as f64 / 128.;
                let x = p.a.jet(t).unwrap()[0];
                let y = p.b.jet(t).unwrap()[0];
                let p0 = a.jet_ordered(x[0], x[1], 0).unwrap()[0][0];
                let p1 = b.jet_ordered(y[0], y[1], 0).unwrap()[0][0];
                let gap = p0
                    .iter()
                    .zip(p1)
                    .map(|(x, y)| (x - y).powi(2))
                    .sum::<f64>()
                    .sqrt();
                assert!(gap <= p.evidence.lift_gap_bound_mm);
                let circle = spec.circles[i];
                assert!(
                    ((p0[0] - circle.center[0]).powi(2) + (p0[1] - circle.center[1]).powi(2)
                        - RADIUS.powi(2))
                    .abs()
                        < 1e-8
                );
            }
        }
    }
    // Check the analytical difference directly on original surfaces, not
    // merely the ring stations or coefficient construction.
    for j in 0..=8 {
        for i in 0..=8 {
            let x = -16. + 4. * i as f64;
            let y = -16. + 4. * j as f64;
            let za = a.jet_ordered(x, y, 0).unwrap()[0][0][2];
            let zb = b.jet_ordered(28. + x / 2., -4. + y / 4., 0).unwrap()[0][0][2];
            let expected = SCALE
                * ((x + 8.).powi(2) + y * y - RADIUS * RADIUS)
                * ((x - 8.).powi(2) + y * y - RADIUS * RADIUS);
            assert!((za - zb - expected).abs() < 1e-8);
        }
    }
    assert_eq!((a, b), immutable);
    println!("TWO-CIRCLE original_gap_mm={:.12e} circle_residual={:.12e} separation_mm={} crossing_angle_deg={:.12e} lift_bound_mm={:.12e}",out.max_independent_original_gap_mm,out.max_independent_circle_residual,out.minimum_world_separation_mm,out.independent_min_crossing_angle_deg,out.paired_loops.iter().map(|l|l.max_lift_gap_bound_mm).fold(0.,f64::max));
}
#[test]
fn exact_tangent_or_overlap_product_and_stale_coefficient_refuse() {
    for center in [RADIUS, 3.] {
        let (a, b) = pair(center, 0.);
        assert!(
            matches!(partition_two_circle_graphs(&a,&b,specification(center),1e-5),Err(TwoCircleGraphError::OverlapOrTangent{separation_mm})if separation_mm<=0.)
        );
    }
    let (a, b) = pair(8., 0.125);
    assert!(
        matches!(partition_two_circle_graphs(&a,&b,specification(8.),1e-5),Err(TwoCircleGraphError::CoefficientMismatch{actual,expected,..})if(actual-expected).abs()==0.125)
    );
}
