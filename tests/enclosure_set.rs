use witness_x::enclosure::{screen_surface_set, SpanScreenState, MAX_SPAN_PAIR_CHECKS};
use witness_x::nurbs::{Axis, Surface};

fn panel(x: f64, y: f64, z: f64) -> Surface {
    let a = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    Surface::new(
        a.clone(),
        a,
        vec![
            [x, y, z],
            [x + 1., y, z],
            [x, y + 1., z],
            [x + 1., y + 1., z],
        ],
        vec![1., 0.5, 0.75, 1.],
    )
    .unwrap()
}

fn bent_wall() -> Surface {
    let u = Axis::new(1, vec![-2., -2., 0.5, 3., 3.]).unwrap();
    let v = Axis::new(1, vec![4., 4., 9., 9.]).unwrap();
    Surface::new(
        u,
        v,
        vec![
            [0., 0., 0.],
            [0., 10., 0.],
            [10., 10., 0.],
            [0., 0., 2.],
            [0., 10., 2.],
            [10., 10., 2.],
        ],
        vec![1., 0.5, 0.8, 0.7, 1., 0.3],
    )
    .unwrap()
}

#[test]
fn empty_singleton_and_invalid_input() {
    assert!(screen_surface_set(&[], 0., 1).unwrap().pairs.is_empty());
    assert!(screen_surface_set(&[panel(0., 0., 0.)], 0., 1)
        .unwrap()
        .all_separated());
    for t in [-1., f64::NAN, f64::INFINITY] {
        assert!(screen_surface_set(&[], t, 1).is_err());
    }
    assert!(screen_surface_set(&[], 0., 0).is_err());
    assert!(screen_surface_set(&[], 0., MAX_SPAN_PAIR_CHECKS + 1).is_err());
    assert!(screen_surface_set(&vec![panel(0., 0., 0.); 129], 0., 1).is_err());
}

#[test]
fn complete_ordered_pair_inventory_and_original_indices() {
    let s = [
        panel(-10., 0., 0.),
        panel(0., 0., 0.),
        panel(0., 0., 0.),
        panel(30., 0., 0.),
    ];
    let before = s.clone();
    let result = screen_surface_set(&s, 0., 6).unwrap();
    assert_eq!(s, before);
    assert_eq!(
        result.pairs.iter().map(|p| (p.a, p.b)).collect::<Vec<_>>(),
        vec![(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    );
    assert_eq!(result.pairs[3].screening.state, SpanScreenState::Unresolved);
    assert!(result
        .pairs
        .iter()
        .enumerate()
        .all(|(i, p)| { i == 3 || p.screening.state == SpanScreenState::Separated }));
    assert!(!result.all_separated());
    assert_eq!(result, screen_surface_set(&s, 0., 6).unwrap());
}

#[test]
fn aggregate_budget_does_not_turn_unchecked_pairs_into_separation() {
    let a = panel(0., 0., 0.);
    let set = [a.clone(), a.clone(), a];
    let result = screen_surface_set(&set, 0., 1).unwrap();
    assert_eq!(result.checked_pairs, 1);
    assert_eq!(result.pairs.len(), 3);
    assert_eq!(result.pairs[0].screening.state, SpanScreenState::Unresolved);
    for pair in &result.pairs[1..] {
        assert_eq!(pair.screening.state, SpanScreenState::BudgetExhausted);
        assert_eq!(pair.screening.checked_pairs, 0);
        assert_eq!(pair.screening.total_pairs, 1);
        assert!(pair.screening.candidates.is_empty());
    }
    assert!(!result.all_separated());
    assert_eq!(screen_surface_set(&set, 0., 3).unwrap().checked_pairs, 3);
}

#[test]
fn later_global_separation_is_valid_after_budget_exhaustion() {
    let a = panel(0., 0., 0.);
    let result = screen_surface_set(&[a.clone(), a, panel(20., 0., 0.)], 0., 1).unwrap();
    assert_eq!(result.pairs[0].screening.state, SpanScreenState::Unresolved);
    assert!(result.pairs[1..].iter().all(|p| {
        p.screening.state == SpanScreenState::Separated && p.screening.checked_pairs == 0
    }));
}

#[test]
fn local_disjoint_hulls_need_complete_aggregate_work() {
    let a = bent_wall();
    let b = panel(5., 3., 1.);
    let one = screen_surface_set(&[a.clone(), b.clone()], 0., 1).unwrap();
    assert_eq!(
        one.pairs[0].screening.state,
        SpanScreenState::BudgetExhausted
    );
    assert_eq!(one.pairs[0].screening.total_pairs, 2);
    assert!(!one.all_separated());
    let complete = screen_surface_set(&[a, b], 0., 2).unwrap();
    assert_eq!(complete.checked_pairs, 2);
    assert_eq!(
        complete.pairs[0].screening.state,
        SpanScreenState::Separated
    );
    assert!(complete.all_separated());
}

#[test]
fn unresolved_native_uv_and_reversed_inputs() {
    let a = bent_wall();
    let b = panel(5., 10., 1.);
    let first = screen_surface_set(&[a.clone(), b.clone()], 0., 2).unwrap();
    let reverse = screen_surface_set(&[b, a], 0., 2).unwrap();
    let p = first.pairs[0].screening.candidates[0];
    let q = reverse.pairs[0].screening.candidates[0];
    assert_eq!(p.a_uv, [[0.5, 3.], [4., 9.]]);
    assert_eq!(p.b_uv, [[0., 1.], [0., 1.]]);
    assert_eq!(p.a_uv, q.b_uv);
    assert_eq!(p.b_uv, q.a_uv);
}

#[test]
fn tolerance_and_signed_coordinates() {
    let a = panel(-4., -8., -2.);
    let b = panel(-4., -8., -1.999);
    assert!(screen_surface_set(&[a.clone(), b.clone()], 0.0001, 2)
        .unwrap()
        .all_separated());
    assert_eq!(
        screen_surface_set(&[a, b], 0.01, 2).unwrap().pairs[0]
            .screening
            .state,
        SpanScreenState::Unresolved
    );
}

#[test]
fn max_face_count_of_distant_surfaces_is_bounded() {
    let set = (0..128)
        .map(|i| panel(i as f64 * 10., 0., 0.))
        .collect::<Vec<_>>();
    let result = screen_surface_set(&set, 0., 1).unwrap();
    assert_eq!(result.pairs.len(), 8128);
    assert_eq!(result.checked_pairs, 0);
    assert!(result.all_separated());
}
