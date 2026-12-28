use witness_x::{
    nurbs::{Axis, Surface},
    step, step_compat,
};

fn surface() -> Surface {
    let u = Axis::new(2, vec![2., 2., 2., 3., 4., 4., 4.]).unwrap();
    let v = Axis::new(1, vec![-3., -3., 5., 5.]).unwrap();
    Surface::new(
        u,
        v,
        (0..8)
            .map(|i| [(i % 4) as f64, (i / 4) as f64, (i * i) as f64 * 0.1])
            .collect(),
        (0..8).map(|i| 1. + i as f64 * 0.1).collect(),
    )
    .unwrap()
}

#[test]
fn both_profiles_admit_identical_explicit_open_rational_multispan_geometry() {
    let original = surface();
    // The compatibility writer explicitly declares F (not closed/intersecting).
    // This is the intersection of the two documented admitted profiles.
    let encoded = step_compat::export_surface(&original);
    let a = step::StepFile::parse(&encoded).unwrap();
    let b = step_compat::StepFile::parse(&encoded).unwrap();
    let ids_a = a.surface_ids();
    let ids_b = b.surface_ids();
    assert_eq!(ids_a.len(), 1);
    assert_eq!(ids_a, ids_b);
    let x = a.surface(ids_a[0]).unwrap();
    let y = b.surface(ids_b[0]).unwrap();
    assert_eq!(x, original);
    assert_eq!(y, original);
    for u in [2., 2.5, 3., 3.5, 4.] {
        for v in [-3., 0., 5.] {
            assert_eq!(x.jet(u, v).unwrap(), y.jet(u, v).unwrap());
        }
    }
}

#[test]
fn canonical_unknown_flags_are_explicitly_not_admitted_by_compatibility_profile() {
    let original = surface();
    let encoded = step::export_surface(&original);
    assert!(encoded.contains(".U.,.U.,.U."));
    let a = step::StepFile::parse(&encoded).unwrap();
    let b = step_compat::StepFile::parse(&encoded).unwrap();
    let ids = a.surface_ids();
    assert_eq!(ids.len(), 1);
    assert_eq!(ids, b.surface_ids());
    assert_eq!(a.surface(ids[0]).unwrap(), original);
    // The experimental compatibility parser requires F; do not loosen the guard
    // or claim this canonical export has proven closedness/self-intersection.
    assert_eq!(
        b.surface(ids[0]),
        Err(step_compat::StepError::UnsupportedEntity(ids[0]))
    );
}
