use witness_x::enclosure::{BoundsRelation, SurfaceBounds};
use witness_x::nurbs::{Axis, Surface};

fn surface(z: f64, x: f64) -> Surface {
    let a = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    Surface::new(
        a.clone(),
        a,
        vec![
            [x, 0., z],
            [x + 1., 0., z],
            [x, 1., z],
            [x + 1., 1., z + 1.],
        ],
        vec![1., 0.75, 0.5, 1.],
    )
    .unwrap()
}

#[test]
fn positive_weight_hull_contains_samples() {
    let s = surface(0., 0.);
    let b = SurfaceBounds::from_surface(&s).unwrap();
    for i in 0..=20 {
        for j in 0..=20 {
            assert!(b.contains(s.jet(i as f64 / 20., j as f64 / 20.).unwrap()[0][0]));
        }
    }
}

#[test]
fn separated_hulls_are_disjoint() {
    let a = SurfaceBounds::from_surface(&surface(0., 0.)).unwrap();
    let b = SurfaceBounds::from_surface(&surface(2., 0.)).unwrap();
    assert_eq!(a.relation(&b, 0.).unwrap(), BoundsRelation::Separated);
}

#[test]
fn touching_hulls_remain_candidates() {
    let a = SurfaceBounds::from_surface(&surface(0., 0.)).unwrap();
    let b = SurfaceBounds::from_surface(&surface(1., 0.)).unwrap();
    assert_eq!(a.relation(&b, 0.).unwrap(), BoundsRelation::Candidate);
}

#[test]
fn tolerance_retains_nearby_hulls() {
    let a = SurfaceBounds::from_surface(&surface(0., 0.)).unwrap();
    let b = SurfaceBounds::from_surface(&surface(1.001, 0.)).unwrap();
    assert_eq!(a.relation(&b, 0.01).unwrap(), BoundsRelation::Candidate);
}

#[test]
fn invalid_tolerance_is_rejected() {
    let a = SurfaceBounds::from_surface(&surface(0., 0.)).unwrap();
    for t in [-1., f64::NAN, f64::INFINITY] {
        assert!(a.relation(&a, t).is_err());
    }
}

#[test]
fn broad_phase_candidates_are_deterministic() {
    use witness_x::enclosure::candidate_pairs;
    let bounds = [
        SurfaceBounds::from_surface(&surface(0., 0.)).unwrap(),
        SurfaceBounds::from_surface(&surface(2., 0.)).unwrap(),
        SurfaceBounds::from_surface(&surface(1., 0.)).unwrap(),
        SurfaceBounds::from_surface(&surface(0., 10.)).unwrap(),
    ];
    assert_eq!(candidate_pairs(&bounds, 0.).unwrap(), vec![(0, 2), (1, 2)]);
}

#[test]
fn broad_phase_rejects_invalid_tolerance_even_when_empty() {
    use witness_x::enclosure::candidate_pairs;
    assert!(candidate_pairs(&[], f64::NAN).is_err());
    assert!(candidate_pairs(&[], 0.).unwrap().is_empty());
}

#[test]
fn broad_phase_rejects_oversized_shell() {
    use witness_x::enclosure::candidate_pairs;
    let bound = SurfaceBounds::from_surface(&surface(0., 0.)).unwrap();
    assert!(candidate_pairs(&vec![bound; 129], 0.).is_err());
}

#[test]
fn separation_is_symmetric_and_tolerance_boundary_is_candidate() {
    let a = SurfaceBounds::from_surface(&surface(-2., -5.)).unwrap();
    let b = SurfaceBounds::from_surface(&surface(0., -5.)).unwrap();
    assert_eq!(a.relation(&b, 1.).unwrap(), BoundsRelation::Candidate);
    assert_eq!(b.relation(&a, 1.).unwrap(), BoundsRelation::Candidate);
    assert_eq!(a.relation(&b, 0.5).unwrap(), BoundsRelation::Separated);
    assert_eq!(b.relation(&a, 0.5).unwrap(), BoundsRelation::Separated);
}

#[test]
fn nonfinite_point_is_not_contained() {
    let b = SurfaceBounds::from_surface(&surface(0., 0.)).unwrap();
    assert!(!b.contains([f64::NAN, 0., 0.]));
    assert!(!b.contains([0., f64::INFINITY, 0.]));
}

#[test]
fn negative_multispan_weighted_surface_stays_inside_hull() {
    let u = Axis::new(2, vec![-2., -2., -2., 0., 3., 3., 3.]).unwrap();
    let v = Axis::new(1, vec![1., 1., 2., 2.]).unwrap();
    let poles = vec![
        [-9., -3., -4.],
        [-8., -4., -7.],
        [-6., -4., -3.],
        [-4., -2., -5.],
        [-9., -1., -2.],
        [-8., -1., -6.],
        [-6., -1., -3.],
        [-4., -1., -5.],
    ];
    let s = Surface::new(u, v, poles, vec![1., 0.5, 0.1, 1., 0.75, 1., 0.3, 0.4]).unwrap();
    let b = SurfaceBounds::from_surface(&s).unwrap();
    for i in 0..=32 {
        for j in 0..=8 {
            assert!(b.contains(
                s.jet(-2. + 5. * i as f64 / 32., 1. + j as f64 / 8.)
                    .unwrap()[0][0]
            ));
        }
    }
}

#[test]
fn unrepresentable_outward_bound_is_rejected() {
    let a = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    let s = Surface::new(a.clone(), a, vec![[f64::MAX, 0., 0.]; 4], vec![1.; 4]).unwrap();
    assert!(SurfaceBounds::from_surface(&s).is_err());
}
