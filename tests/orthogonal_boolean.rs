use witness_x::orthogonal::{BooleanOp, Box3, OrthogonalSolid, PointLocation};
fn cube(a: [f64; 3], b: [f64; 3]) -> Box3 {
    Box3::new(a, b).unwrap()
}
fn solid(a: [f64; 3], b: [f64; 3]) -> OrthogonalSolid {
    OrthogonalSolid::from_boxes(&[cube(a, b)]).unwrap()
}
#[test]
fn invalid_box_extents() {
    for (a, b) in [
        ([0.0; 3], [0.0; 3]),
        ([1.0; 3], [0.0; 3]),
        ([f64::NAN, 0.0, 0.0], [1.0; 3]),
        ([-f64::MAX; 3], [f64::MAX; 3]),
    ] {
        assert!(Box3::new(a, b).is_err());
    }
}
#[test]
fn bounded_complex_and_overlap() {
    let b = cube([0.0; 3], [2.0; 3]);
    let c = cube([1.0; 3], [3.0; 3]);
    let s = OrthogonalSolid::from_boxes(&[b, c, b]).unwrap();
    assert_eq!(s.volume_mm3(), 15.0);
    let many: Vec<_> = (0..33)
        .map(|i| cube([i as f64, 0.0, 0.0], [i as f64 + 0.5, 1.0, 1.0]))
        .collect();
    assert!(OrthogonalSolid::from_boxes(&many).is_err());
}
#[test]
fn classify_interior_shared_plane_and_boundary() {
    let s = OrthogonalSolid::from_boxes(&[
        cube([0.0; 3], [1.0; 3]),
        cube([1.0, 0.0, 0.0], [2.0, 1.0, 1.0]),
    ])
    .unwrap();
    assert_eq!(s.classify([1.0, 0.5, 0.5]).unwrap(), PointLocation::Inside);
    assert_eq!(
        s.classify([1.0, 0.0, 0.5]).unwrap(),
        PointLocation::Boundary
    );
    assert_eq!(s.classify([2.1, 0.5, 0.5]).unwrap(), PointLocation::Outside);
    assert!(s.classify([f64::NAN; 3]).is_err());
}
#[test]
fn regularized_union() {
    let a = solid([0.0; 3], [2.0; 3]);
    let b = solid([1.0; 3], [3.0; 3]);
    let u = a.boolean(&b, BooleanOp::Union).unwrap();
    assert_eq!(u.volume_mm3(), 15.0);
    assert_eq!(u.body_count(), 1);
    let c = solid([2.0, 0.0, 0.0], [3.0, 2.0, 2.0]);
    let u = a.boolean(&c, BooleanOp::Union).unwrap();
    assert_eq!(u.volume_mm3(), 12.0);
    assert_eq!(u.area_mm2(), 32.0);
}
#[test]
fn regularized_intersection_and_contact() {
    let a = solid([0.0; 3], [2.0; 3]);
    let b = solid([1.0; 3], [3.0; 3]);
    let i = a.boolean(&b, BooleanOp::Intersection).unwrap();
    assert_eq!(i.volume_mm3(), 1.0);
    assert_eq!(i.area_mm2(), 6.0);
    let c = solid([2.0, 0.0, 0.0], [3.0, 2.0, 2.0]);
    assert!(a.boolean(&c, BooleanOp::Intersection).unwrap().is_empty());
}
#[test]
fn cavity_and_through_cut() {
    let a = solid([0.0; 3], [3.0; 3]);
    let b = solid([1.0; 3], [2.0; 3]);
    let d = a.boolean(&b, BooleanOp::Difference).unwrap();
    assert_eq!(d.volume_mm3(), 26.0);
    assert_eq!(d.area_mm2(), 60.0);
    assert_eq!(d.body_count(), 1);
    assert_eq!(d.shell_count(), 2);
    assert_eq!(d.classify([1.5; 3]).unwrap(), PointLocation::Outside);
    assert_eq!(
        d.classify([1.0, 1.5, 1.5]).unwrap(),
        PointLocation::Boundary
    );
    let c = solid([1.0, 1.0, -1.0], [2.0, 2.0, 4.0]);
    let d = a.boolean(&c, BooleanOp::Difference).unwrap();
    assert_eq!(d.volume_mm3(), 24.0);
    assert_eq!(d.area_mm2(), 64.0);
    assert_eq!(d.shell_count(), 1);
}
#[test]
fn measures_and_empty() {
    let a = solid([0.0; 3], [2.0, 3.0, 4.0]);
    assert_eq!(a.volume_mm3(), 24.0);
    assert_eq!(a.area_mm2(), 52.0);
    let e = a.boolean(&a, BooleanOp::Difference).unwrap();
    assert!(e.is_empty());
    assert_eq!(e.area_mm2(), 0.0);
    assert_eq!(e.shell_count(), 0);
}
#[test]
fn boundary_quad_orientation_and_nurbs_support() {
    let s = solid([0.0; 3], [2.0, 3.0, 4.0]);
    let faces = s.faces();
    assert_eq!(faces.len(), 6);
    let mut area = 0.0;
    for face in faces {
        let patch = face.surface().unwrap();
        let j = patch.jet(0.5, 0.5).unwrap();
        let p = j[0][0];
        let u = j[1][0];
        let v = j[0][1];
        let n = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ];
        let mag = n.iter().map(|x| x * x).sum::<f64>().sqrt();
        area += mag;
        let outward = std::array::from_fn(|i| p[i] + 0.01 * n[i] / mag);
        let inward = std::array::from_fn(|i| p[i] - 0.01 * n[i] / mag);
        assert_eq!(s.classify(outward).unwrap(), PointLocation::Outside);
        assert_eq!(s.classify(inward).unwrap(), PointLocation::Inside);
    }
    assert_eq!(area, 52.0);
}
#[test]
fn nonmanifold_contacts_and_disjoint_bodies() {
    let a = solid([0.0; 3], [1.0; 3]);
    for p in [[1.0, 1.0, 0.0], [1.0; 3]] {
        let b = solid(p, p.map(|x| x + 1.0));
        assert!(a.boolean(&b, BooleanOp::Union).is_err());
    }
    let b = solid([2.0; 3], [3.0; 3]);
    let u = a.boolean(&b, BooleanOp::Union).unwrap();
    assert_eq!(u.body_count(), 2);
    assert_eq!(u.shell_count(), 2);
}
#[test]
fn deterministic_boolean_algebra() {
    let a = solid([0.0; 3], [2.0; 3]);
    let b = solid([1.0; 3], [3.0; 3]);
    let ab = a.boolean(&b, BooleanOp::Union).unwrap();
    let ba = b.boolean(&a, BooleanOp::Union).unwrap();
    assert_eq!(ab, ba);
    assert_eq!(ab.faces(), ba.faces());
    let i = a.boolean(&b, BooleanOp::Intersection).unwrap();
    let d = a.boolean(&b, BooleanOp::Difference).unwrap();
    assert_eq!(i.volume_mm3() + d.volume_mm3(), a.volume_mm3());
    assert_eq!(
        ab.volume_mm3() + i.volume_mm3(),
        a.volume_mm3() + b.volume_mm3()
    );
}
