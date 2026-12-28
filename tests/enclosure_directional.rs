use witness_x::enclosure::{
    screen_surface_pair, screen_surface_pair_directions, BoundsRelation, ProjectedBounds,
    SpanScreenState, SurfaceBounds,
};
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

fn multispan_strip(offset: f64) -> Surface {
    let u = Axis::new(1, vec![0., 0., 1., 2., 2.]).unwrap();
    let v = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    Surface::new(
        u,
        v,
        vec![
            [0., offset, 0.],
            [1., 1. + offset, 0.],
            [2., 2. + offset, 0.],
            [0., offset, 1.],
            [1., 1. + offset, 1.],
            [2., 2. + offset, 1.],
        ],
        vec![1., 0.5, 2., 0.8, 1., 0.6],
    )
    .unwrap()
}

#[test]
fn diagonal_projection_proves_separation_with_overlapping_boxes() {
    let a = strip(0.);
    let b = strip(0.5);
    let ga = SurfaceBounds::from_surface(&a).unwrap();
    let gb = SurfaceBounds::from_surface(&b).unwrap();
    assert_eq!(ga.relation(&gb, 0.).unwrap(), BoundsRelation::Candidate);
    assert_eq!(
        screen_surface_pair(&a, &b, 0., 1).unwrap().state,
        SpanScreenState::Unresolved
    );
    let before = (a.clone(), b.clone());
    let r = screen_surface_pair_directions(&a, &b, &[[-1., 1., 0.]], 0., 1).unwrap();
    assert_eq!(r.state, SpanScreenState::Separated);
    assert_eq!(r.checked_pairs, 1);
    assert!(r.candidates.is_empty());
    assert_eq!((a, b), before);
}

#[test]
fn projection_is_invariant_under_direction_scale_and_sign() {
    let a = strip(-2.);
    let b = strip(-1.5);
    for direction in [[-1., 1., 0.], [-10., 10., 0.], [1., -1., 0.]] {
        let p = ProjectedBounds::from_surface(&a, direction).unwrap();
        let q = ProjectedBounds::from_surface(&b, direction).unwrap();
        assert_eq!(p.relation(&q, 0.).unwrap(), BoundsRelation::Separated);
        assert_eq!(q.relation(&p, 0.).unwrap(), BoundsRelation::Separated);
    }
}

#[test]
fn unresolved_contact_and_tolerance_are_preserved() {
    let a = strip(0.);
    let b = strip(0.001);
    let d = [-1., 1., 0.];
    assert_eq!(
        screen_surface_pair_directions(&a, &a, &[d], 0., 1)
            .unwrap()
            .state,
        SpanScreenState::Unresolved
    );
    assert_eq!(
        screen_surface_pair_directions(&a, &b, &[d], 0.01, 1)
            .unwrap()
            .state,
        SpanScreenState::Unresolved
    );
    assert_eq!(
        screen_surface_pair_directions(&a, &b, &[d], 0., 1)
            .unwrap()
            .state,
        SpanScreenState::Separated
    );
}

#[test]
fn partial_budget_cannot_prove_separation() {
    let a = multispan_strip(0.);
    let b = strip(0.5);
    let r = screen_surface_pair_directions(&a, &b, &[[-1., 1., 0.]], 0., 1).unwrap();
    assert_eq!(r.state, SpanScreenState::BudgetExhausted);
    assert_eq!(r.checked_pairs, 1);
    assert_eq!(r.total_pairs, 2);
    assert!(r.candidates.is_empty());
    let full = screen_surface_pair_directions(&a, &b, &[[-1., 1., 0.]], 0., 2).unwrap();
    assert_eq!(full.state, SpanScreenState::Separated);
    assert_eq!(full.checked_pairs, 2);
}

#[test]
fn other_directions_retain_original_uv_and_deterministic_order() {
    let a = multispan_strip(0.);
    let b = strip(0.5);
    let dirs = [[1., 0., 0.], [0., 0., 1.]];
    let r = screen_surface_pair_directions(&a, &b, &dirs, 0., 2).unwrap();
    assert_eq!(r.state, SpanScreenState::Unresolved);
    assert_eq!(r.candidates.len(), 2);
    assert_eq!(r.candidates[0].a_uv, [[0., 1.], [0., 1.]]);
    assert_eq!(r.candidates[1].a_uv, [[1., 2.], [0., 1.]]);
    assert_eq!(
        r,
        screen_surface_pair_directions(&a, &b, &dirs, 0., 2).unwrap()
    );
}

#[test]
fn rejects_invalid_directions_and_tolerance_even_for_separated_boxes() {
    let a = strip(0.);
    let b = strip(100.);
    for d in [[0., 0., 0.], [f64::NAN, 0., 1.], [f64::INFINITY, 0., 1.]] {
        assert!(ProjectedBounds::from_surface(&a, d).is_err());
        assert!(screen_surface_pair_directions(&a, &b, &[d], 0., 1).is_err());
    }
    assert!(screen_surface_pair_directions(&a, &b, &[], 0., 1).is_err());
    assert!(screen_surface_pair_directions(&a, &b, &vec![[1., 0., 0.]; 17], 0., 1).is_err());
    for t in [-1., f64::NAN, f64::INFINITY] {
        assert!(screen_surface_pair_directions(&a, &b, &[[1., 0., 0.]], t, 1).is_err());
    }
}

#[test]
fn rejects_unrepresentable_projection_without_false_finite_bound() {
    let axis = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    let s = Surface::new(
        axis.clone(),
        axis,
        vec![[f64::MAX, f64::MAX, 0.]; 4],
        vec![1.; 4],
    )
    .unwrap();
    assert!(ProjectedBounds::from_surface(&s, [1., 1., 0.]).is_err());
}
