use witness_x::enclosure::{
    refine_surface_pair, screen_surface_pair, RefinedScreenState, SpanScreenState,
};
use witness_x::nurbs::{Axis, Surface};
use witness_x::refine::{insert_knot, Direction};

fn curved_sheet(shift: f64) -> Surface {
    let u = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let v = Axis::new(1, vec![0., 0., 0.01, 0.01]).unwrap();
    Surface::new(
        u,
        v,
        vec![
            [0., shift, 0.],
            [0.5, shift, 0.],
            [1., shift + 1., 0.],
            [0., shift, 0.1],
            [0.5, shift, 0.1],
            [1., shift + 1., 0.1],
        ],
        vec![1.; 6],
    )
    .unwrap()
}

#[test]
fn exact_subdivision_resolves_curved_parallel_sheets() {
    let a = curved_sheet(0.);
    let b = curved_sheet(0.2);
    assert_eq!(
        screen_surface_pair(&a, &b, 0., 1).unwrap().state,
        SpanScreenState::Unresolved
    );
    let before = (a.clone(), b.clone());
    let result = refine_surface_pair(&a, &b, 0., 1, 4096, 12).unwrap();
    assert_eq!(result.state, RefinedScreenState::Separated, "{result:?}");
    assert_eq!(result.initial_checked_pairs, 1);
    assert!(result.checked_nodes > 1);
    assert!(result.candidates.is_empty());
    assert_eq!((a, b), before);
}

#[test]
fn too_shallow_remains_unresolved_and_retains_native_uv() {
    let a = curved_sheet(0.);
    let b = curved_sheet(0.2);
    let result = refine_surface_pair(&a, &b, 0., 1, 10, 0).unwrap();
    assert_eq!(result.state, RefinedScreenState::Unresolved);
    assert_eq!(result.checked_nodes, 1);
    assert_eq!(result.candidates.len(), 1);
    assert_eq!(result.candidates[0].a_uv, [[0., 1.], [0., 0.01]]);
    assert_eq!(result.candidates[0].b_uv, [[0., 1.], [0., 0.01]]);
}

#[test]
fn node_budget_exhaustion_never_claims_separation() {
    let a = curved_sheet(0.);
    let b = curved_sheet(0.2);
    let r = refine_surface_pair(&a, &b, 0., 1, 1, 12).unwrap();
    assert_eq!(r.state, RefinedScreenState::BudgetExhausted);
    assert_eq!(r.checked_nodes, 1);
    assert!(!r.candidates.is_empty());
    assert!(r.candidates.iter().all(|c| c.depth <= 12));
}

#[test]
fn first_stage_exhaustion_is_preserved() {
    let a = insert_knot(&curved_sheet(0.), Direction::U, 0.5).unwrap();
    let b = curved_sheet(0.);
    let r = refine_surface_pair(&a, &b, 0., 1, 10, 4).unwrap();
    assert_eq!(r.state, RefinedScreenState::BudgetExhausted);
    assert_eq!(r.initial_checked_pairs, 1);
    assert_eq!(r.initial_total_pairs, 2);
    assert!(!r.candidates.is_empty());
}

#[test]
fn exact_contact_remains_unresolved_at_depth_limit() {
    let a = curved_sheet(0.);
    let r = refine_surface_pair(&a, &a, 0., 1, 1024, 4).unwrap();
    assert_eq!(r.state, RefinedScreenState::Unresolved);
    assert!(!r.candidates.is_empty());
}

#[test]
fn invalid_limits_and_tolerance_rejected() {
    let a = curved_sheet(0.);
    assert!(refine_surface_pair(&a, &a, 0., 0, 1, 1).is_err());
    assert!(refine_surface_pair(&a, &a, 0., 1, 0, 1).is_err());
    assert!(refine_surface_pair(&a, &a, 0., 1, 4097, 1).is_err());
    assert!(refine_surface_pair(&a, &a, 0., 1, 1, 13).is_err());
    for t in [-1., f64::NAN, f64::INFINITY] {
        assert!(refine_surface_pair(&a, &a, t, 1, 1, 1).is_err());
    }
}

#[test]
fn forty_rational_curved_separation_fixtures() {
    let source = curved_sheet(0.);
    let (u_axis, v_axis) = source.axes();
    let weights = [
        [1., 1., 1., 1., 1., 1.],
        [1., 0.8, 1.2, 1., 0.8, 1.2],
        [1.2, 1., 0.8, 1.2, 1., 0.8],
        [0.75, 1.1, 1.25, 0.75, 1.1, 1.25],
        [1.4, 0.9, 0.7, 1.4, 0.9, 0.7],
    ];
    let shifts = [0.12, 0.14, 0.16, 0.18, 0.20, 0.22, 0.24, 0.26];
    let mut checked = 0;
    for (i, row) in weights.iter().enumerate() {
        let a = Surface::new(
            u_axis.clone(),
            v_axis.clone(),
            source.poles().to_vec(),
            row.to_vec(),
        )
        .unwrap();
        for (j, &shift) in shifts.iter().enumerate() {
            let mut translated = a.poles().to_vec();
            for pole in &mut translated {
                pole[1] += shift;
            }
            let b = Surface::new(
                u_axis.clone(),
                v_axis.clone(),
                translated,
                row.to_vec(),
            )
            .unwrap();
            for t in [0., 0.25, 0.5, 0.75, 1.] {
                let p = a.jet_ordered(t, 0.005, 0).unwrap()[0][0];
                let q = b.jet_ordered(t, 0.005, 0).unwrap()[0][0];
                assert!((q[0] - p[0]).abs() < 1e-10);
                assert!((q[1] - p[1] - shift).abs() < 1e-10);
            }
            let r = refine_surface_pair(&a, &b, 0., 1, 4096, 12).unwrap();
            assert_eq!(r.state, RefinedScreenState::Separated, "fixture {i}:{j} {r:?}");
            checked += 1;
        }
    }
    assert_eq!(checked, 40);
}
