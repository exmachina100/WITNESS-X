use witness_x::{
    intersection::{discover_disconnected_quadratic_graph_branches, DisconnectedGraphError},
    nurbs::{Axis, Surface},
};

fn axis([a, b]: [f64; 2]) -> Axis {
    Axis::new(2, vec![a, a, a, b, b, b]).unwrap()
}
fn graphs(diff: [f64; 3], varying: f64) -> (Surface, Surface) {
    let make = |second: bool| {
        let mut poles = Vec::new();
        for j in 0..3 {
            for (i, &d) in diff.iter().enumerate() {
                let mut h = 0.125 * (i * j) as f64 + 0.0625 * (j * j) as f64;
                if second {
                    h += d;
                    if i == 1 && j == 1 {
                        h += varying;
                    }
                }
                poles.push([2. + 4. * i as f64, -3. + 3. * j as f64, h]);
            }
        }
        let (u, v) = if second {
            (axis([8., 13.]), axis([-7., 2.]))
        } else {
            (axis([-2., 2.]), axis([10., 30.]))
        };
        Surface::new(u, v, poles, vec![1.; 9]).unwrap()
    };
    (make(false), make(true))
}

#[test]
fn discovers_two_separate_transverse_branches_on_nonplanar_original_graphs() {
    let (a, b) = graphs([0.75, -1.25, 0.75], 0.);
    let immutable = (a.clone(), b.clone());
    let r = discover_disconnected_quadratic_graph_branches(&a, &b, 1e-8, 0.1).unwrap();
    assert_eq!(r.height_difference_bernstein_mm, [0.75, -1.25, 0.75]);
    assert_eq!(r.critical_normalized_u, 0.5);
    assert!((r.critical_height_mm + 0.25).abs() < 1e-14);
    assert!(r.branches[0].normalized_u_bracket[1] < r.branches[1].normalized_u_bracket[0]);
    let mut max_gap = 0.0_f64;
    for (i, branch) in r.branches.iter().enumerate() {
        let root = if i == 0 { 0.25 } else { 0.75 };
        assert!(branch.normalized_u_bracket[0] < root && root < branch.normalized_u_bracket[1]);
        assert!((branch.normalized_u - root).abs() < 1e-10);
        assert!(branch.min_height_derivative_mm > 1.99);
        assert!(
            branch.min_crossing_angle_deg > 10.
                && branch.independent_min_crossing_angle_deg >= branch.min_crossing_angle_deg
        );
        assert!(branch.paired.evidence.lift_gap_bound_mm < 1e-8);
        assert_ne!(branch.paired.a.poles(), branch.paired.b.poles());
        for j in 0..=128 {
            let f = j as f64 / 128.;
            let au = branch.paired.a.jet(f).unwrap()[0];
            let bu = branch.paired.b.jet(f).unwrap()[0];
            let p = a.jet_ordered(au[0], au[1], 0).unwrap()[0][0];
            let q = b.jet_ordered(bu[0], bu[1], 0).unwrap()[0][0];
            let gap = p
                .iter()
                .zip(q)
                .map(|(x, y)| (x - y).powi(2))
                .sum::<f64>()
                .sqrt();
            max_gap = max_gap.max(gap);
            assert!(gap <= branch.paired.evidence.lift_gap_bound_mm);
            assert!((p[0] - (2. + 8. * root)).abs() < 1e-8);
            assert!((p[1] - (-3. + 6. * f)).abs() < 1e-8);
        }
        println!("DISCONNECTED-GRAPH root={:.12e} bracket={:?} crossing_bound_deg={:.12e} observed_angle_deg={:.12e} lift_bound_mm={:.12e}",branch.normalized_u,branch.normalized_u_bracket,branch.min_crossing_angle_deg,branch.independent_min_crossing_angle_deg,branch.paired.evidence.lift_gap_bound_mm);
    }
    assert!(max_gap < 1e-8);
    assert_eq!((a, b), immutable);
}

#[test]
fn refuses_tangent_varying_and_near_parallel_profiles_without_returning_branches() {
    let (a, b) = graphs([0.25, -0.25, 0.25], 0.);
    assert!(
        matches!(discover_disconnected_quadratic_graph_branches(&a,&b,1e-8,0.1),Err(DisconnectedGraphError::UnresolvedQuadratic{critical_height_mm,..}) if critical_height_mm==0.)
    );
    let (a, b) = graphs([0.75, -1.25, 0.75], 0.03125);
    assert!(
        matches!(discover_disconnected_quadratic_graph_branches(&a,&b,1e-8,0.1),Err(DisconnectedGraphError::UnsupportedProfile{feature:"exact V-independent height difference",residual}) if residual==0.03125)
    );
    let (a, b) = graphs([0.75 / 1024., -1.25 / 1024., 0.75 / 1024.], 0.);
    assert!(
        matches!(discover_disconnected_quadratic_graph_branches(&a,&b,1e-8,0.1),Err(DisconnectedGraphError::Tangential{min_crossing_angle_deg,target_deg,..}) if min_crossing_angle_deg<target_deg)
    );
}
