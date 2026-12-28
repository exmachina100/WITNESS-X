use witness_x::enclosure::{SurfaceBounds, BoundsRelation};
use witness_x::nurbs::{Axis, Surface};

fn surface(z: f64, x: f64) -> Surface {
    let a = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    Surface::new(
        a.clone(),
        a,
        vec![[x, 0., z], [x + 1., 0., z], [x, 1., z], [x + 1., 1., z + 1.]],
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
