use witness_x::enclosure::{refine_surface_set, RefinedScreenState};
use witness_x::nurbs::{Axis, Surface};
use witness_x::refine::{insert_knot, Direction};

fn curved(shift: f64) -> Surface {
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
fn three_curved_sheets_are_separated_under_shared_budgets() {
    let surfaces = [curved(0.), curved(0.2), curved(0.4)];
    let before = surfaces.clone();
    let r = refine_surface_set(&surfaces, 0., 3, 4096, 12).unwrap();
    assert_eq!(
        r.pairs.iter().map(|p| (p.a, p.b)).collect::<Vec<_>>(),
        vec![(0, 1), (0, 2), (1, 2)]
    );
    assert_eq!(r.checked_pairs, 3);
    assert!(r.checked_nodes > 3);
    assert!(r.all_separated());
    assert!(r
        .pairs
        .iter()
        .all(|p| p.screening.state == RefinedScreenState::Separated));
    assert_eq!(surfaces, before);
}

#[test]
fn exhausted_node_budget_keeps_later_pairs_explicit() {
    let surfaces = [curved(0.), curved(0.2), curved(0.4)];
    let r = refine_surface_set(&surfaces, 0., 3, 1, 12).unwrap();
    assert_eq!(r.checked_nodes, 1);
    assert_eq!(r.pairs.len(), 3);
    assert!(r
        .pairs
        .iter()
        .all(|p| p.screening.state == RefinedScreenState::BudgetExhausted));
    assert!(!r.all_separated());
}

#[test]
fn exhausted_span_budget_keeps_unchecked_pair_explicit() {
    let a = insert_knot(&curved(0.), Direction::U, 0.5).unwrap();
    let surfaces = [a, curved(0.2), curved(0.4)];
    let r = refine_surface_set(&surfaces, 0., 1, 4096, 12).unwrap();
    assert_eq!(r.checked_pairs, 1);
    assert_eq!(
        r.pairs[0].screening.state,
        RefinedScreenState::BudgetExhausted
    );
    assert!(r.pairs[1..]
        .iter()
        .all(|p| p.screening.state == RefinedScreenState::BudgetExhausted));
}

#[test]
fn globally_separated_later_pair_consumes_no_remaining_budget() {
    let surfaces = [curved(0.), curved(0.2), curved(100.)];
    let r = refine_surface_set(&surfaces, 0., 1, 1, 12).unwrap();
    assert_eq!(r.checked_pairs, 1);
    assert_eq!(
        r.pairs[0].screening.state,
        RefinedScreenState::BudgetExhausted
    );
    assert!(r.pairs[1..]
        .iter()
        .all(|p| p.screening.state == RefinedScreenState::Separated));
}

#[test]
fn empty_singleton_and_invalid_limits() {
    assert!(refine_surface_set(&[], 0., 1, 1, 0)
        .unwrap()
        .all_separated());
    assert!(refine_surface_set(&[curved(0.)], 0., 1, 1, 0)
        .unwrap()
        .all_separated());
    assert!(refine_surface_set(&[], 0., 0, 1, 0).is_err());
    assert!(refine_surface_set(&[], 0., 1, 0, 0).is_err());
    assert!(refine_surface_set(&[], 0., 1, 4097, 0).is_err());
    assert!(refine_surface_set(&[], 0., 1, 1, 13).is_err());
    assert!(refine_surface_set(&vec![curved(0.); 129], 0., 1, 1, 0).is_err());
    for tolerance in [-1., f64::NAN, f64::INFINITY] {
        assert!(refine_surface_set(&[], tolerance, 1, 1, 0).is_err());
    }
}

#[test]
fn forty_weighted_curved_set_acceptance_cases() {
    let base = curved(0.);
    let (u, v) = base.axes();
    let weights = [
        [1., 1., 1., 1., 1., 1.],
        [1., 0.8, 1.2, 1., 0.8, 1.2],
        [1.2, 1., 0.8, 1.2, 1., 0.8],
        [0.75, 1.1, 1.25, 0.75, 1.1, 1.25],
        [1.4, 0.9, 0.7, 1.4, 0.9, 0.7],
    ];
    let offsets = [0.12, 0.14, 0.16, 0.18, 0.20, 0.22, 0.24, 0.26];
    let mut cases = 0;
    for (wi, row) in weights.iter().enumerate() {
        let a = Surface::new(u.clone(), v.clone(), base.poles().to_vec(), row.to_vec()).unwrap();
        for (oi, offset) in offsets.iter().enumerate() {
            let b = Surface::new(
                u.clone(),
                v.clone(),
                a.poles()
                    .iter()
                    .map(|p| [p[0], p[1] + offset, p[2]])
                    .collect(),
                row.to_vec(),
            )
            .unwrap();
            let result = refine_surface_set(&[a.clone(), b], 0., 1, 4096, 12).unwrap();
            assert!(result.all_separated(), "case {wi}:{oi} {result:?}");
            assert_eq!(result.pairs.len(), 1);
            assert_eq!(result.checked_pairs, 1);
            cases += 1;
        }
    }
    assert_eq!(cases, 40);
}
