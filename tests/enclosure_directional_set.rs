use witness_x::enclosure::{screen_surface_set_directions, SpanScreenState};
use witness_x::nurbs::{Axis, Surface};

fn strip(offset: f64) -> Surface {
    let a = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    Surface::new(
        a.clone(),
        a,
        vec![
            [0., offset, 0.],
            [2., 2. + offset, 0.],
            [0., offset, 1.],
            [2., 2. + offset, 1.],
        ],
        vec![1., 0.5, 1., 0.75],
    )
    .unwrap()
}

#[test]
fn set_can_prove_diagonal_separation_under_shared_budget() {
    let set = [strip(0.), strip(0.5), strip(1.)];
    let before = set.clone();
    let r = screen_surface_set_directions(&set, &[[-1., 1., 0.]], 0., 3).unwrap();
    assert_eq!(
        r.pairs.iter().map(|p| (p.a, p.b)).collect::<Vec<_>>(),
        vec![(0, 1), (0, 2), (1, 2)]
    );
    assert_eq!(r.checked_pairs, 3);
    assert!(r.all_separated());
    assert!(r
        .pairs
        .iter()
        .all(|p| p.screening.state == SpanScreenState::Separated));
    assert_eq!(set, before);
    assert_eq!(
        r,
        screen_surface_set_directions(&set, &[[-1., 1., 0.]], 0., 3).unwrap()
    );
}

#[test]
fn exhausted_set_keeps_untested_diagonal_pairs_explicit() {
    let set = [strip(0.), strip(0.5), strip(1.)];
    let r = screen_surface_set_directions(&set, &[[-1., 1., 0.]], 0., 1).unwrap();
    assert_eq!(r.checked_pairs, 1);
    assert_eq!(r.pairs[0].screening.state, SpanScreenState::Separated);
    assert!(r.pairs[1..]
        .iter()
        .all(|p| p.screening.state == SpanScreenState::BudgetExhausted));
    assert!(!r.all_separated());
}

#[test]
fn uncertain_set_keeps_original_native_uv_candidates() {
    let s = strip(0.);
    let r = screen_surface_set_directions(&[s.clone(), s], &[[0., 0., 1.]], 0., 1).unwrap();
    assert_eq!(r.pairs[0].screening.state, SpanScreenState::Unresolved);
    let c = r.pairs[0].screening.candidates[0];
    assert_eq!(c.a_uv, [[0., 1.], [0., 1.]]);
    assert_eq!(c.b_uv, [[0., 1.], [0., 1.]]);
    assert!(!r.all_separated());
}

#[test]
fn invalid_direction_is_rejected_for_empty_or_distant_set() {
    assert!(screen_surface_set_directions(&[], &[], 0., 1).is_err());
    assert!(screen_surface_set_directions(&[], &[[0., 0., 0.]], 0., 1).is_err());
    assert!(
        screen_surface_set_directions(&[strip(0.), strip(100.)], &[[f64::NAN, 0., 0.]], 0., 1)
            .is_err()
    );
}
