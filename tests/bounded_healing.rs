use witness_x::{
    healing::{audit_compatible_seam_gap, propose_bounded_seam_repair, SeamHealError},
    network::Edge,
    nurbs::{Axis, Surface},
};

fn fixture(moving: bool, gap: f64, reverse: bool) -> Surface {
    let u = Axis::new(1, vec![2., 2., 7., 7.]).unwrap();
    let v = Axis::new(2, vec![-3., -3., -3., 0., 3., 3., 3.]).unwrap();
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    for j in 0..4 {
        let k = if reverse { 3 - j } else { j };
        for i in 0..2 {
            poles.push([
                i as f64 + if moving { 1. } else { 0. },
                k as f64,
                (k * k) as f64 * 0.2 + if moving && i == 0 { gap } else { 0. },
            ]);
            weights.push([1., 0.7, 0.9, 1.][k]);
        }
    }
    Surface::new(u, v, poles, weights).unwrap()
}

#[test]
fn repairs_original_multispan_rational_edge_and_bounds_entire_support() {
    for reverse in [false, true] {
        let a = fixture(false, 0., false);
        let b = fixture(true, 0.002, reverse);
        let original = b.clone();
        let repair = propose_bounded_seam_repair(
            &a,
            Edge::UMax,
            &b,
            Edge::UMin,
            reverse,
            &[1, 3, 5, 7],
            0.003,
        )
        .unwrap();
        assert_eq!(repair.changed_moving_poles.len(), 4);
        assert_eq!(repair.after.whole_gap_upper_mm, 0.);
        assert_eq!(b, original);
        assert!(repair.matches_sources(&a, &b));
        assert!(!repair.matches_sources(&b, &a));
        assert_eq!(repair.before.fixed_edge, Edge::UMax);
        assert_eq!(repair.before.moving_edge, Edge::UMin);
        assert_eq!(repair.before.reverse, reverse);
        let candidate = repair.candidate();
        assert_eq!(candidate.axes(), b.axes());
        assert_eq!(candidate.weights(), b.weights());
        let mut max_gap = 0.0_f64;
        let mut max_displacement = 0.0_f64;
        for j in 0..=80 {
            let v = -3. + 6. * j as f64 / 80.;
            let other = if reverse { -v } else { v };
            let x = a.jet(7., v).unwrap()[0][0];
            let y = candidate.jet(2., other).unwrap()[0][0];
            let gap = (0..3).map(|d| (x[d] - y[d]).powi(2)).sum::<f64>().sqrt();
            max_gap = max_gap.max(gap);
            for i in 0..=10 {
                let u = 2. + 5. * i as f64 / 10.;
                let old = b.jet(u, other).unwrap()[0][0];
                let new = candidate.jet(u, other).unwrap()[0][0];
                let delta = (0..3)
                    .map(|d| (old[d] - new[d]).powi(2))
                    .sum::<f64>()
                    .sqrt();
                max_displacement = max_displacement.max(delta);
                assert!(delta <= repair.support_displacement_upper_mm + 1e-14);
            }
        }
        assert!(max_gap < 1e-13);
        println!("reverse={reverse} measured max gap {max_gap:e}, displacement {max_displacement:e}, analytic bound {:e}", repair.support_displacement_upper_mm);
    }
}

#[test]
fn rejects_outside_budget_and_protected_poles_without_mutation() {
    let a = fixture(false, 0., false);
    let b = fixture(true, 0.002, false);
    let original = b.clone();
    assert!(matches!(
        propose_bounded_seam_repair(&a, Edge::UMax, &b, Edge::UMin, false, &[], 0.001),
        Err(SeamHealError::OutsideBudget { .. })
    ));
    assert!(matches!(
        propose_bounded_seam_repair(&a, Edge::UMax, &b, Edge::UMin, false, &[2], 0.003),
        Err(SeamHealError::ProtectedPole { index: 2 })
    ));
    assert_eq!(b, original);
    assert_eq!(
        audit_compatible_seam_gap(&a, Edge::UMax, &b, Edge::VMin, false),
        Err(SeamHealError::IncompatibleBasis)
    );
    assert_eq!(
        audit_compatible_seam_gap(&a, Edge::UMax, &b, Edge::UMin, true),
        Err(SeamHealError::IncompatibleWeights)
    );
    assert!(matches!(
        propose_bounded_seam_repair(&a, Edge::UMax, &b, Edge::UMin, false, &[], 0.02),
        Err(SeamHealError::InvalidRequest)
    ));
}
