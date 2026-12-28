use witness_x::enclosure::{
    screen_surface_pair, surface_span_bounds, BoundsRelation, SpanScreenState, SurfaceBounds,
};
use witness_x::nurbs::{Axis, Surface};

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
fn panel(x: f64, y: f64) -> Surface {
    let a = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    Surface::new(
        a.clone(),
        a,
        vec![[x, y, 0.], [x + 1., y, 0.], [x, y, 2.], [x + 1., y, 2.]],
        vec![1.; 4],
    )
    .unwrap()
}

#[test]
fn local_support_proves_disjoint_despite_overlapping_global_hulls() {
    let a = bent_wall();
    let b = panel(5., 3.);
    let ga = SurfaceBounds::from_surface(&a).unwrap();
    let gb = SurfaceBounds::from_surface(&b).unwrap();
    assert_eq!(ga.relation(&gb, 0.).unwrap(), BoundsRelation::Candidate);
    let result = screen_surface_pair(&a, &b, 0., 20).unwrap();
    assert_eq!(result.state, SpanScreenState::Separated);
    assert_eq!(result.checked_pairs, 2);
    assert_eq!(result.total_pairs, 2);
    assert!(result.candidates.is_empty());
}

#[test]
fn retains_contact_and_reports_native_parameter_region() {
    let a = bent_wall();
    let b = panel(5., 10.);
    let result = screen_surface_pair(&a, &b, 0., 20).unwrap();
    assert_eq!(result.state, SpanScreenState::Unresolved);
    assert_eq!(result.candidates.len(), 1);
    assert_eq!(result.candidates[0].a_uv, [[0.5, 3.], [4., 9.]]);
    assert_eq!(result.candidates[0].b_uv, [[0., 1.], [0., 1.]]);
    let reverse = screen_surface_pair(&b, &a, 0., 20).unwrap();
    assert_eq!(reverse.candidates[0].a_uv, result.candidates[0].b_uv);
    assert_eq!(reverse.candidates[0].b_uv, result.candidates[0].a_uv);
}

#[test]
fn incomplete_search_never_claims_separation() {
    let a = bent_wall();
    let b = panel(5., 3.);
    let result = screen_surface_pair(&a, &b, 0., 1).unwrap();
    assert_eq!(result.state, SpanScreenState::BudgetExhausted);
    assert_eq!(result.checked_pairs, 1);
    assert_eq!(result.total_pairs, 2);
    assert!(result.candidates.is_empty());
}

#[test]
fn tolerance_keeps_nearby_regions_and_rejects_invalid_input() {
    let a = bent_wall();
    let b = panel(5., 9.995);
    assert_eq!(
        screen_surface_pair(&a, &b, 0.001, 20).unwrap().state,
        SpanScreenState::Separated
    );
    assert_eq!(
        screen_surface_pair(&a, &b, 0.01, 20).unwrap().state,
        SpanScreenState::Unresolved
    );
    for t in [-1., f64::NAN, f64::INFINITY] {
        assert!(screen_surface_pair(&a, &b, t, 20).is_err());
    }
    assert!(screen_surface_pair(&a, &b, 0., 0).is_err());
    assert!(screen_surface_pair(&a, &b, 0., usize::MAX).is_err());
}

#[test]
fn weighted_multispan_bounds_include_closed_cell_samples() {
    let u = Axis::new(2, vec![-2., -2., -2., 0., 0., 3., 3., 3.]).unwrap();
    let v = Axis::new(2, vec![1., 1., 1., 2., 4., 4., 4.]).unwrap();
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    for j in 0..4 {
        for i in 0..5 {
            poles.push([i as f64 * 2. - 7., j as f64 * 3. - 4., ((i + j) % 4) as f64]);
            weights.push(0.1 + ((i * 3 + j) % 7) as f64 / 7.);
        }
    }
    let s = Surface::new(u, v, poles, weights).unwrap();
    let cells = surface_span_bounds(&s).unwrap();
    assert_eq!(cells.len(), 4);
    assert_eq!(cells[0].uv, [[-2., 0.], [1., 2.]]);
    assert_eq!(cells[3].uv, [[0., 3.], [2., 4.]]);
    for cell in cells {
        for i in 0..=8 {
            for j in 0..=8 {
                let t = |r: [f64; 2], k| r[0] + (r[1] - r[0]) * k as f64 / 8.;
                let point = s
                    .jet_ordered(t(cell.uv[0], i), t(cell.uv[1], j), 0)
                    .unwrap()[0][0];
                assert!(cell.bounds.contains(point), "{:?} {:?}", cell.uv, point);
            }
        }
    }
}

#[test]
fn globally_separated_pairs_do_not_consume_span_budget() {
    let a = bent_wall();
    let b = panel(50., 30.);
    let result = screen_surface_pair(&a, &b, 0., 1).unwrap();
    assert_eq!(result.state, SpanScreenState::Separated);
    assert_eq!(result.checked_pairs, 0);
    assert_eq!(result.total_pairs, 2);
}
